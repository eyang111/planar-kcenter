"""Summarize the controlled geometry sweeps and draw the paper figures."""
import argparse
from itertools import product
from pathlib import Path

import numpy as np
import pandas as pd

from benchmark_synthetic_bio import (
    LEVELS, METHODS, POPULATIONS, RADII, RADIUS, SEEDS, make_cloud,
)
from plot_bio_panel import AM, AM_BIO, COLORS, STYLES, plt
from plot_labels import read_csv
from report_bio_geometry import name_of
from report_scatlashcl_sweep import MARKERS, save

W = "CLUSTERFUCKS-W"
METRICS = ["k", "hausdorff_distance", "macro_recall", "rare_preservation", "native_fraction",
           "types_represented"]
FIXED_METRICS = ("k", "hausdorff_distance", "macro_recall", "rare_preservation")
MATCHED_METRICS = ("hausdorff_distance", "macro_recall", "rare_preservation", "native_fraction")
TITLES = {
    "k": "Centers / populations", "hausdorff_distance": "Hausdorff distance / $R$",
    "macro_recall": "Macro recall (%)", "rare_preservation": "Rare-type preservation (%)",
    "native_fraction": "Native representatives (%)",
}
FACTORS = {
    "spacing": "Center spacing / $R$",
    "gaussian": "$R/\\sigma$ (0 = uniform)",
    "elongation": "Ellipse aspect ratio",
    "imbalance": "Large-to-small population size",
    "radius_spread": "Radius deviation $a$ in $R(1\\pm a)$",
    "mixed_labels": "Labels exchanged (%)",
}
PALETTE = {**COLORS, "uniform-sample": "#3e3e3e"}
SYMBOLS = {**MARKERS, "treehopper": "X", "uniform-sample": "h"}
CONDITIONS = ["factor", "level", "regime", "d", "budget"]


def method_label(method):
    return {"treehopper": "Treehopper", "uniform-sample": "Uniform sampling"}.get(method, name_of(method))


def summarize(runs, output):
    # A shared cloud is the experimental replicate. Splits within that cloud are repeated measurements.
    keys = [*CONDITIONS, "algorithm"]
    by_seed = runs.groupby([*keys, "seed"])[METRICS].mean().reset_index()
    means = by_seed.groupby(keys)[METRICS].agg(["mean", "std"])
    means.columns = [f"{metric}_{stat}" for metric, stat in means.columns]
    means = means.reset_index()
    means.to_csv(output / "setting_means.csv", index=False)

    matched = runs[runs.regime.eq("matched-k")]
    pairs = []
    for setting, group in matched.groupby(CONDITIONS):
        for lead, baseline in product((AM, AM_BIO, W), METHODS):
            if baseline == lead:
                continue
            first = group[group.algorithm.eq(lead)].set_index(["seed", "split"])
            second = group[group.algorithm.eq(baseline)].set_index(first.index.names)
            recall = 100 * (first.macro_recall - second.macro_recall)
            rare = 100 * (first.rare_preservation - second.rare_preservation)
            hd = (first.hausdorff_distance - second.hausdorff_distance) / RADIUS
            native = first.native_fraction.eq(1) & second.native_fraction.eq(1)
            full = pd.DataFrame({"recall": recall, "rare": rare, "hd": hd})
            for subset, values in (("all", full), ("both_native", full[native])):
                if len(values):
                    per_seed = values.groupby("seed").mean()
                    estimates = per_seed.mean()
                else:
                    per_seed = values
                    estimates = values.mean()
                pairs.append(dict(zip(CONDITIONS, setting), algorithm=lead, comparator=baseline,
                                  subset=subset, pairs=len(values), seeds=len(per_seed),
                                  recall_gap_pp=estimates.recall, rare_gap_pp=estimates.rare,
                                  hausdorff_gap_over_R=estimates.hd,
                                  recall_gap_seed_sd_pp=per_seed.recall.std(),
                                  recall_wins=(values.recall > 1e-12).sum(),
                                  recall_ties=(values.recall.abs() <= 1e-12).sum(),
                                  recall_losses=(values.recall < -1e-12).sum()))
    pd.DataFrame(pairs).to_csv(output / "paired_matched.csv", index=False)
    return means


def plot_sweeps(means, output, matched):
    if matched:
        metrics = MATCHED_METRICS
        panel = means[means.budget.eq(POPULATIONS)]
        title = f"Matched budget · $k=m={POPULATIONS}$"
        stem = "matched_geometry_sweep"
    else:
        metrics = FIXED_METRICS
        panel = means[np.isclose(means.d, RADII[1])]
        title = "Fixed-radius covering · $d=1.5R$"
        stem = "fixed_radius_geometry_sweep"
    fig, axes = plt.subplots(len(FACTORS), len(metrics), sharey="col", figsize=(12.6, 12.1),
                             layout="constrained")
    for i, (factor, label) in enumerate(FACTORS.items()):
        values = LEVELS[factor]
        ticks = [f"{100*value:g}" if factor == "mixed_labels" else f"{value:g}" for value in values]
        settings = panel[panel.factor.isin((factor, "reference"))].sort_values("level")
        for j, (metric, ax) in enumerate(zip(metrics, axes[i])):
            scale = 1 / POPULATIONS if metric == "k" else 1 / RADIUS if metric == "hausdorff_distance" else 100
            for method in METHODS:
                group = settings[settings.algorithm.eq(method)]
                mean = group[f"{metric}_mean"].to_numpy() * scale
                sd = group[f"{metric}_std"].to_numpy() * scale
                ax.plot(group.level, mean, color=PALETTE[method], marker=SYMBOLS[method],
                        ms=3.5, lw=1.1, ls=STYLES.get(method, "-"), label=method_label(method))
                # Bands show across-cloud variability for the focal heuristic and Hopper.
                if method in (AM_BIO, "hopper"):
                    high = mean + sd
                    low = mean - sd
                    if metric in ("macro_recall", "rare_preservation", "native_fraction"):
                        low = low.clip(0, 100)
                        high = high.clip(0, 100)
                    ax.fill_between(group.level, low, high, color=PALETTE[method], alpha=0.10)
            if i == 0:
                ax.set_title(TITLES[metric])
            ax.set_xticks(range(len(ticks)), ticks)
            ax.set_xlabel(label, fontsize=8)
            if metric == "k":
                ax.set_yscale("log")
                ax.axhline(1, color="0.62", lw=0.7, ls=":")
            elif metric in ("rare_preservation", "native_fraction"):
                ax.set_ylim(-2, 103)
            ax.grid(axis="y", alpha=0.2)
    fig.suptitle(title, fontsize=12)
    fig.legend(*axes[0, 0].get_legend_handles_labels(), loc="outside lower center", ncol=4,
               frameon=False, fontsize=8)
    save(fig, output, stem)


def examples(runs, output):
    fig, axes = plt.subplots(2, 4, figsize=(11.8, 3.9), layout="constrained")
    settings = [("reference", 0), *((factor, len(values)-1) for factor, values in LEVELS.items())]
    titles = ["Separated uniform disks", "Closest populations", "Truncated Gaussian", "Elongated populations",
              "Unequal sizes", "Unequal radii", "40% exchanged labels"]
    shown = runs[runs.seed.eq(SEEDS[0]) & runs.split.eq(0) & runs.budget.eq(POPULATIONS)]
    methods = (AM, AM_BIO, W)
    for (factor, level), title, ax in zip(settings, titles, axes.flat):
        points, labels = make_cloud(SEEDS[0], factor, level)
        ax.scatter(*points.T, s=2, c=labels, cmap="tab10", vmin=0, vmax=9, lw=0, alpha=0.45)
        selected = shown[shown.factor.eq(factor) & shown.level.eq(level)].set_index("algorithm")
        for method in methods:
            ids = np.fromstring(selected.at[method, "representative_indices"], sep="|", dtype=int)
            ax.scatter(*points[ids].T, marker=SYMBOLS[method], s=44, facecolors="none",
                       edgecolors=PALETTE[method], linewidths=1.3)
        ax.set_title(title, fontsize=9)
        ax.set_aspect("equal")
        ax.set_xlim(0.01, 0.99)
        ax.set_ylim(0.27, 0.73)
        ax.axis("off")
    axes.flat[-1].axis("off")
    handles = [plt.Line2D([], [], color=PALETTE[method], ls="", marker=SYMBOLS[method],
                          markerfacecolor="none", label=method_label(method)) for method in methods]
    axes.flat[-1].legend(handles=handles, loc="center", frameon=False, fontsize=8)
    fig.suptitle(f"Labeled clouds and selected representatives · seed {SEEDS[0]}, split 0, $k={POPULATIONS}$",
                 fontsize=11)
    save(fig, output, "geometry_placements")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("results/bio_synthetic"))
    args = parser.parse_args()
    plt.rcParams.update({"font.size": 8.5, "pdf.fonttype": 42, "axes.spines.top": False,
                         "axes.spines.right": False, "axes.titleweight": "normal"})
    runs = read_csv(args.out / "runs.csv")
    means = summarize(runs, args.out)
    plot_sweeps(means, args.out, matched=False)
    plot_sweeps(means, args.out, matched=True)
    examples(runs, args.out)


if __name__ == "__main__":
    main()
