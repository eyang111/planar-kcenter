"""Plot the two rarest cell types on the saved benchmark embeddings."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from plot_bio_panel import TITLES


RESULTS = Path("results/bio_panel/scvalue/rerun")
RARE_COLORS = ("#0072B2", "#D55E00")


def plot_embedding(ax, dataset, cells, expected_types):
    xy = cells[["x", "y"]].to_numpy()
    labels, names = pd.factorize(cells.celltype, sort=False)
    if (labels < 0).any() or not np.isfinite(xy).all():
        raise ValueError(f"Missing coordinates or labels for {dataset}")
    counts = np.bincount(labels)
    # The benchmark assigns IDs in input order and breaks count ties by ID.
    rare = np.argsort(counts, kind="stable")[:2]
    if set(names[rare]) != expected_types:
        raise ValueError(f"Rare cell types do not match the saved benchmark for {dataset}")

    background = xy[~np.isin(labels, rare)]
    ax.scatter(*background.T, s=2, color="#a4abb3", alpha=0.28, linewidths=0,
               rasterized=True, zorder=1)
    tree = cKDTree(xy)
    for rank, (label, color) in enumerate(zip(rare, RARE_COLORS, strict=True), start=1):
        indices = np.flatnonzero(labels == label)
        name, count = names[label], counts[label]
        share = 100 * count / len(cells)
        share_label = f"{share:.3f}%" if share < 1 else f"{share:.2f}%"
        ax.scatter(*xy[indices].T, s=12, color=color, edgecolors="white", linewidths=0.22,
                   label=f"{name} ({count:,} cells, {share_label})", zorder=2 + rank)

        neighbors = tree.query(xy[indices], k=11)[1]
        same_type = [(labels[near[near != i][:10]] == label).mean()
                     for i, near in zip(indices, neighbors, strict=True)]
        print(f"{dataset}\t{rank}\t{name}\t{count}\t{share:.3f}%\t{100*np.mean(same_type):.1f}%")

    ax.set(title=TITLES[dataset], aspect="equal")
    ax.set_xticks([])
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_color("#c6cbd0")
    ax.margins(0.035)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.025), fontsize=8,
              frameon=False, handletextpad=0.25, labelspacing=0.2, scatterpoints=1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path, help="directory containing the original labeled embedding CSVs")
    args = parser.parse_args()
    panel = json.loads(Path("config.json").read_text())["suite"]["bio_panel"]
    saved = pd.read_csv(RESULTS / "per_type.csv", usecols=["dataset", "celltype", "rare"])
    saved = saved[saved.rare].groupby("dataset").celltype.agg(set)

    fig, axes = plt.subplots(2, 4, figsize=(13.6, 6.2), layout="constrained")
    fig.suptitle("Spatial distribution of rare cell types", fontsize=16, fontweight="normal")
    print("dataset\trarity rank\tcell type\tcount\tpopulation share\tsame-type 10-neighbor share")
    for dataset, ax in zip(panel["datasets"], axes.flat, strict=True):
        cells = pd.read_csv(args.inputs / f"{dataset}_labels.csv")
        plot_embedding(ax, dataset, cells, saved.loc[dataset])

    for extension in ("png", "pdf"):
        fig.savefig(RESULTS / f"rare_type_embeddings.{extension}", dpi=240)
    plt.close(fig)


if __name__ == "__main__":
    main()
