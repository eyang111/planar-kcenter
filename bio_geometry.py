"""Characterize the geometry of the exact normalized inputs exported by suite."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import ConvexHull, QhullError, cKDTree
from scipy.spatial.distance import cdist


def enclosing_radius(hull):
    """Minimum enclosing disk by incremental boundary constraints."""
    center = hull[0]
    radius = 0.0
    for i, point in enumerate(hull):
        if np.linalg.norm(center - point) <= radius + 1e-12:
            continue
        center, radius = point, 0.0
        for j, other in enumerate(hull[:i]):
            if np.linalg.norm(center - other) <= radius + 1e-12:
                continue
            center = (point + other) / 2
            radius = np.linalg.norm(center - point)
            for third in hull[:j]:
                if np.linalg.norm(center - third) <= radius + 1e-12:
                    continue
                a, b = other - point, third - point
                center = point + np.linalg.solve(2 * np.stack((a, b)), [a @ a, b @ b])
                radius = np.linalg.norm(center - point)
    return max(radius, np.linalg.norm(hull - center, axis=1).max())


def type_radii(points):
    unique = np.unique(points, axis=0)
    if len(unique) == 1:
        return 0.0, 0.0
    try:
        hull = unique[ConvexHull(unique).vertices]
    except QhullError:
        # Include all points in the distance calculation in the near-collinear case.
        hull = unique
    hull = hull[np.random.default_rng(42).permutation(len(hull))]
    # The farthest point from any center lies on the hull. Keep the candidate set intact.
    input_radius = min(cdist(points[i:i + 256], hull).max(axis=1).min()
                       for i in range(0, len(points), 256))
    return input_radius, enclosing_radius(hull)


def silhouette(points, labels, queries):
    """Exact scores for the chosen query cells, against every reference cell."""
    order = np.argsort(labels, kind="stable")
    counts = np.bincount(labels)
    starts = np.r_[0, np.cumsum(counts)[:-1]]
    scores = np.full(len(points), np.nan)
    for indices in np.array_split(queries, max(1, (len(queries) + 63) // 64)):
        distances = cdist(points[indices], points[order])
        sums = np.add.reduceat(distances, starts, axis=1)
        rows = np.arange(len(indices))
        own = labels[indices]
        within = sums[rows, own] / np.maximum(counts[own] - 1, 1)
        means = sums / counts
        means[rows, own] = np.inf
        between = means.min(axis=1)
        denominator = np.maximum(within, between)
        score = np.divide(between - within, denominator, out=np.zeros(len(indices)), where=denominator > 0)
        scores[indices] = np.where(counts[own] > 1, score, 0)
    return scores


def measure(dataset, split, points, labels, types, cell_ids, radii):
    labels_present, labels = np.unique(labels, return_inverse=True)
    types = types[labels_present]
    if len(types) < 2 or len(points) < 2:
        raise ValueError(f"Need at least two types in {dataset} {split}")
    rng = np.random.default_rng(42)
    queries = np.arange(len(points))
    if len(points) > 5_000:
        queries = np.concatenate([
            rng.choice(group, size=min(len(group), 384), replace=False)
            for label in range(len(types)) if len(group := np.flatnonzero(labels == label))
        ])
    silhouettes = silhouette(points, labels, queries)
    neighbor_count = min(10, len(points) - 1)
    _, neighbors = cKDTree(points).query(points, k=neighbor_count + 1)
    nonself = neighbors != np.arange(len(points))[:, None]
    first_neighbors = nonself & (np.cumsum(nonself, axis=1) <= neighbor_count)
    purity = ((labels[neighbors] == labels[:, None]) & first_neighbors).sum(axis=1) / neighbor_count

    margin = np.empty(len(points))
    nearest_same = np.full(len(points), np.nan)
    type_rows = []
    for code, name in enumerate(types):
        same = labels == code
        population = points[same]
        between, _ = cKDTree(points[~same]).query(population)
        margin[same] = between
        cv = np.nan
        eigen_ratio = np.nan
        if len(population) > 1:
            internal, _ = cKDTree(population).query(population, k=2)
            nearest_same[same] = internal[:, 1]
            density_mean = internal[:, 1].mean()
            cv = internal[:, 1].std() / density_mean if density_mean else np.nan
            eigen = np.linalg.eigvalsh(np.cov(population.T))
            if eigen[1] > 0:
                eigen_ratio = max(eigen[0], 0) / eigen[1]
        input_radius, disk_radius = type_radii(population)
        type_rows.append(dict(
            dataset=dataset, split=split, celltype=name, cells=len(population),
            margin_min=between.min(), margin_median=np.median(between),
            margin_mean=between.mean(), margin_max=between.max(),
            mean_purity=purity[same].mean(), silhouette=np.nanmean(silhouettes[same]),
            silhouette_queries=np.isfinite(silhouettes[same]).sum(),
            input_center_radius=input_radius, enclosing_disk_radius=disk_radius,
            covariance_minor_major=eigen_ratio, same_type_nn_cv=cv,
        ))
    populations = pd.DataFrame(type_rows)
    counts = populations.cells.to_numpy()
    imbalanced = np.sort(counts).dot(2 * np.arange(1, len(types) + 1) - len(types) - 1) / (
        len(types) * len(points))
    curves = []
    for radius in radii:
        overlapping = margin <= radius
        overlap_by_type = np.bincount(labels, weights=overlapping) / counts
        separated = (populations.input_center_radius <= radius) & (radius < populations.margin_min)
        guaranteed = radius < populations.margin_max
        curves.append(dict(dataset=dataset, split=split, radius=radius, cells=len(points),
                           types=len(types), size_max_min=counts.max() / counts.min(), size_gini=imbalanced,
                           overlap_macro=overlap_by_type.mean(), overlap_micro=overlapping.mean(),
                           separated_one_center=separated.mean(), margin_guaranteed=guaranteed.mean()))
    cells = pd.DataFrame(dict(dataset=dataset, cell_index=cell_ids, celltype=types[labels],
                              margin=margin, knn_purity=purity, same_type_nn=nearest_same,
                              silhouette=silhouettes))
    return populations, pd.DataFrame(curves), cells


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path, help="directory written by suite bio-panel-inputs")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    # Include the fixed-radius benchmark points exactly alongside the plotting grid.
    radii = sorted(set(np.linspace(0, 0.24, 97)) | {0.03, 0.06, 0.12})
    for path in sorted(args.inputs.glob("*.json")):
        dataset = path.stem
        type_path = args.output / f"{dataset}_types.csv"
        curve_path = args.output / f"{dataset}_curves.csv"
        cell_path = args.output / f"{dataset}_cells.csv.gz"
        if all(p.exists() for p in (type_path, curve_path, cell_path)):
            continue
        data = json.loads(path.read_text())
        points, labels, types = (np.array(data[key]) for key in ("coordinates", "labels", "types"))
        full = np.arange(len(points))
        summaries, curves = [], []
        for split, ids in [("full", full), *enumerate(data["train_indices"])]:
            ids = np.asarray(ids)
            summary, curve, cells = measure(dataset, split, points[ids], labels[ids], types, ids, radii)
            summaries.append(summary)
            curves.append(curve)
            if split == "full":
                cells.to_csv(cell_path, index=False, compression={"method": "gzip", "mtime": 0})
        pd.concat(summaries).to_csv(type_path, index=False)
        pd.concat(curves).to_csv(curve_path, index=False)
        print(f"{dataset}: {len(points):,} cells, {len(types)} types", flush=True)


if __name__ == "__main__":
    main()
