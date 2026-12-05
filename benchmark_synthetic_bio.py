"""Change one property of separated labeled disks and replay the planar bio panel."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from benchmark_bio_geometry import ROOT, run_panel
from bio_geometry import measure
from plot_labels import PLANAR_COMPARISON_METHODS
from report_bio_scvalue import evaluate

RADIUS = 0.043
POPULATIONS = 8
CELLS_PER_TYPE = 220
SEEDS = tuple(range(701, 707))
SPLITS = 3
RADII = [RADIUS * ratio for ratio in (1.15, 1.5, 1.85)]
BUDGETS = list(range(6, 11))
METHODS = (*PLANAR_COMPARISON_METHODS, "treehopper", "uniform-sample")
# Each first entry is the reference value. The reference cloud is reused across sweeps.
LEVELS = {
    "spacing": (6, 4, 3, 2.25, 1.5),
    "gaussian": (0, 1.25, 2, 3.33, 5),  # R/sigma, with 0 denoting uniform density
    "elongation": (1, 1.5, 2, 3, 4),
    "imbalance": (1, 2, 4, 8, 16),
    "radius_spread": (0, 0.15, 0.30, 0.45, 0.60),
    "mixed_labels": (0, 0.05, 0.10, 0.20, 0.40),
}


def make_cloud(seed, factor, level):
    settings = {name: values[0] for name, values in LEVELS.items()}
    if factor != "reference":
        settings[factor] = LEVELS[factor][level]
    counts = np.full(POPULATIONS, CELLS_PER_TYPE)
    small = round(2 * CELLS_PER_TYPE / (1 + settings["imbalance"]))
    # Put four small and four large populations on alternating sites.
    small_sites = np.array([0, 2, 5, 7])
    counts[:] = 2 * CELLS_PER_TYPE - small
    counts[small_sites] = small
    radii = np.full(POPULATIONS, RADIUS * (1 + settings["radius_spread"]))
    radii[small_sites] = RADIUS * (1 - settings["radius_spread"])

    labels = np.repeat(np.arange(POPULATIONS), counts)
    clouds = []
    for group, (count, radius) in enumerate(zip(counts, radii)):
        rng = np.random.default_rng([seed, group])
        angles = 2 * np.pi * rng.random(2 * CELLS_PER_TYPE)[:count]
        quantiles = rng.random(2 * CELLS_PER_TYPE)[:count]
        inverse_sigma = settings["gaussian"]
        if inverse_sigma:
            mass = -np.expm1(-0.5 * inverse_sigma**2)
            distance = np.sqrt(-2 * np.log1p(-mass * quantiles)) / inverse_sigma
        else:
            distance = np.sqrt(quantiles)
        axis_scale = np.sqrt(settings["elongation"])
        offset = np.column_stack((np.cos(angles) * axis_scale, np.sin(angles) / axis_scale))
        site = np.array([group % 4 - 1.5, group // 4 - 0.5])
        center = 0.5 + site * (settings["spacing"] * RADIUS)
        clouds.append(center + radius * distance[:, None] * offset)
    points = np.concatenate(clouds)
    if settings["mixed_labels"]:
        rng = np.random.default_rng([seed, POPULATIONS])
        n_swap = round(CELLS_PER_TYPE * settings["mixed_labels"])
        for group in range(0, POPULATIONS, 2):
            first = rng.permutation(np.flatnonzero(labels == group))[:n_swap]
            second = rng.permutation(np.flatnonzero(labels == group + 1))[:n_swap]
            labels[first], labels[second] = group + 1, group
    return points, labels


def write_clouds(labeled):
    labeled.mkdir(parents=True, exist_ok=True)
    designs = [("reference", 0)]
    designs.extend((factor, level) for factor, values in LEVELS.items() for level in range(1, len(values)))
    rows = []
    for seed in SEEDS:
        for factor, level in designs:
            dataset = f"{factor}-{level}-{seed}"
            points, labels = make_cloud(seed, factor, level)
            if not ((0 <= points) & (points <= 1)).all():
                raise ValueError("Synthetic input left the common coordinate frame")
            path = labeled / f"{dataset}_labels.csv"
            pd.DataFrame({"barcode": np.arange(len(points)), "x": points[:, 0], "y": points[:, 1],
                          "celltype": [f"P{label+1}" for label in labels]}).to_csv(path, index=False)
            value = LEVELS[factor][level] if factor != "reference" else np.nan
            rows.append(dict(dataset=dataset, seed=seed, factor=factor, level=level, value=value,
                             input_sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
    return pd.DataFrame(rows)


def uniform_sketches(train, points, seed, split):
    order = np.random.default_rng([seed, split, 137]).permutation(train)
    for budget in BUDGETS:
        yield "matched-k", 0, budget, order[:budget]
    nearest = np.full(len(train), np.inf)
    remaining_radii = RADII[::-1]
    for count, index in enumerate(order, start=1):
        difference = points[train] - points[index]
        nearest = np.minimum(nearest, np.einsum("ij,ij->i", difference, difference))
        while remaining_radii and nearest.max() <= remaining_radii[0]**2:
            yield "radius", remaining_radii[0], 0, order[:count]
            remaining_radii = remaining_radii[1:]
        if not remaining_radii:
            break


def score(runs, manifest, inputs, output):
    rows, geometry = [], []
    seeds = manifest.set_index("dataset").seed
    for dataset, group in runs.groupby("dataset"):
        data = json.loads((inputs / f"{dataset}.json").read_text())
        points, labels = (np.array(data[name]) for name in ("coordinates", "labels"))
        types = np.array(data["types"])
        # When populations tie, keep the two types that are rare in the imbalance sweep.
        priority = np.array([name not in ("P1", "P3") for name in types])
        rare = np.lexsort((types, priority, np.bincount(labels)))[:2]
        population_counts = np.bincount(labels)
        _, curve, _ = measure(dataset, "full", points, labels, types, np.arange(len(points)), RADII)
        geometry.append(curve)
        for split, train in enumerate(data["train_indices"]):
            train = np.array(train)
            saved = group[group.split.eq(split)]
            for row in saved.to_dict("records"):
                selected = np.fromstring(row["representative_indices"], dtype=int, sep="|")
                if len(selected) != row["k"]:
                    raise ValueError(f"Invalid center count for {dataset}, split {split}")
                rows.append(score_sketch(row, points, labels, train, selected, rare, population_counts))
            for regime, radius, budget, selected in uniform_sketches(train, points, int(seeds[dataset]), split):
                row = dict(dataset=dataset, split=split, algorithm="uniform-sample", regime=regime,
                           d=radius, budget=budget, k=len(selected), native_k=len(selected),
                           representative_indices="|".join(map(str, selected)))
                rows.append(score_sketch(row, points, labels, train, selected, rare, population_counts))
    scores = pd.DataFrame(rows).merge(manifest.drop(columns="input_sha256"), on="dataset", validate="many_to_one")
    expected = len(manifest) * SPLITS * len(METHODS) * (len(BUDGETS) + len(RADII))
    keys = ["dataset", "split", "algorithm", "regime", "d", "budget"]
    if len(scores) != expected or scores.duplicated(keys).any():
        raise ValueError("Missing or duplicate synthetic benchmark runs")
    scores.drop(columns=["median_ms", "runtimes_ms"]).to_csv(output / "runs.csv", index=False)
    pd.concat(geometry).to_csv(output / "geometry.csv", index=False)


def score_sketch(row, points, labels, train, selected, rare, population_counts):
    hd, recall, accuracy, _, counts, _, _ = evaluate(points, labels, train, selected)
    if "hausdorff_distance" in row:
        np.testing.assert_allclose([hd, recall, accuracy],
                                   [row["hausdorff_distance"], row["macro_recall"], row["accuracy"]],
                                   rtol=0, atol=2e-12)
    if row["regime"] == "radius":
        train_radius = cKDTree(points[selected]).query(points[train])[0].max()
        if train_radius > row["d"] + 1e-12:
            raise ValueError(f"Invalid fixed-radius cover for {row}")
    elif len(selected) != row["budget"] or not 0 < row["native_k"] <= row["budget"]:
        raise ValueError(f"Invalid matched-budget sketch for {row}")
    native_fraction = row["native_k"] / row["k"]
    return dict(row, macro_recall=recall, hausdorff_distance=hd, accuracy=accuracy,
                native_fraction=native_fraction, rare_preservation=np.mean(counts[rare] > 0),
                types_represented=np.count_nonzero(counts), min_type_cells=population_counts.min())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--out", type=Path, default=ROOT / "results/bio_synthetic")
    args = parser.parse_args()
    work = args.work.resolve()
    args.out.mkdir(parents=True, exist_ok=True)
    manifest = write_clouds(work / "labeled")
    manifest.to_csv(args.out / "design.csv", index=False)
    config = json.loads((ROOT / "config.json").read_text())
    config["suite"]["bio_panel"].update(splits=SPLITS, normalize_coordinates=False, timing_repeats=1)
    runs = run_panel(config, work / "labeled", work, manifest.dataset.to_list(), METHODS[:-1], RADII, BUDGETS)
    score(runs, manifest, work / "inputs", args.out)


if __name__ == "__main__":
    main()
