"""Validate and plot the SCAtlasHCL adaptive integer-budget sweep."""
import argparse
import json
from itertools import product
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.ticker import NullFormatter, ScalarFormatter
from matplotlib.colors import to_rgb
from matplotlib.patches import Patch

from benchmark_scatlashcl import DATASET
from plot_bio_panel import AM, AM_BIO, plt
from plot_labels import algorithm_legend, is_beetle, plot_algorithm, scatter_algorithm
from plot_labels import PLANAR_COMPARISON_METHODS as METHODS
from plot_labels import algorithm_order, color, display_name, read_csv, scatter_style
from report_bio_scvalue import evaluate

PLOT_COMPARATORS = ("hopper", AM, "CLUSTERFUCKS-W")
BUDGETS = range(8, 43)
PAPER_BUDGETS = (8, 12, 16, 20, 24, 28, 32, 36, 40, 42)
KEYS = ["budget", "split", "algorithm"]
BATCHES = {"Original cohort": 1, "Adaptive pilot": 0, "Integer sweep": .45}
METRICS = {
    "macro_recall": "Held-out macro recall (%)",
    "normalized_recall": "Recall relative to ceiling (%)",
    "lines_represented": "Distinct cell lines represented",
    "native_fraction": "Native representatives (%)",
    "hausdorff_distance": "Hausdorff distance",
    "median_ms": "Construction runtime (ms)",
}
PERCENT_METRICS = {"macro_recall", "normalized_recall", "native_fraction"}
TIE_TOLERANCE = 1e-14  # Absorb floating-point summation differences between saved sources.


def combine_runs(output, fresh, inputs):
    original = read_csv(output / "bio_runs.csv", float_precision="round_trip")
    original = original.query("protocol == 'adaptive' and regime == 'matched-k'")
    original = original[original.budget.isin(BUDGETS) & original.algorithm.isin(METHODS)]
    pilot = read_csv(output / "adaptive_pilot_runs.csv", float_precision="round_trip")
    sweep = read_csv(fresh, float_precision="round_trip").assign(protocol="adaptive")
    runs = pd.concat([frame.assign(timing_batch=batch) for frame, batch in
                      zip((original, pilot, sweep), BATCHES)], ignore_index=True)
    expected = set(product(BUDGETS, range(5), METHODS))
    if (runs.duplicated(KEYS).any() or set(runs[KEYS].itertuples(index=False, name=None)) != expected
            or not runs.dataset.eq(DATASET).all() or not runs.protocol.eq("adaptive").all()
            or not runs.regime.eq("matched-k").all()):
        raise ValueError("Expected one SCAtlasHCL adaptive run per budget, split, and method")

    data = json.loads(inputs.read_text())
    points, labels, train = (np.asarray(data[key]) for key in ("coordinates", "labels", "train_indices"))
    n_lines = len(data["types"])
    if n_lines != 42 or len(train) != 5 or not runs.native_k.between(1, runs.budget).all():
        raise ValueError("Unexpected line count, split count, or native center count")
    lines_represented = []
    cache = {}
    for row in runs.itertuples():
        selected = np.fromstring(row.representative_indices, dtype=int, sep="|")
        if len(selected) != row.k or row.k != row.budget:
            raise ValueError(f"Wrong sketch size for {row.algorithm}, k={row.budget}, split {row.split}")
        key = row.split, row.representative_indices
        if key not in cache:
            cache[key] = evaluate(points, labels, train[row.split], selected)
        hd, recall, accuracy, _, counts, _, _ = cache[key]
        np.testing.assert_allclose([hd, recall, accuracy],
                                   [row.hausdorff_distance, row.macro_recall, row.accuracy],
                                   atol=2e-12, rtol=0)
        line_count = np.count_nonzero(counts)
        if pd.notna(row.lines_represented) and row.lines_represented != line_count:
            raise ValueError("Saved line count disagrees with representatives")
        repeats = np.fromstring(row.runtimes_ms, sep="|")
        if len(repeats) != 5 or (repeats <= 0).any():
            raise ValueError("Expected five positive construction times")
        np.testing.assert_allclose(np.median(repeats), row.median_ms, rtol=1e-12, atol=1e-12)
        lines_represented.append(line_count)

    runs["lines_represented"] = lines_represented
    runs["native_fraction"] = runs.native_k / runs.budget
    runs["normalized_recall"] = runs.macro_recall / np.minimum(1, runs.budget / n_lines)
    if (runs.normalized_recall > 1 + TIE_TOLERANCE).any():
        raise ValueError("Recall exceeded the budget ceiling")
    return runs.drop(columns=["status", "gini", "rare_preservation"]).sort_values(KEYS)


def summarize(runs, output):
    summary = runs.groupby(["budget", "algorithm", "timing_batch"])[list(METRICS)].agg(["mean", "std"])
    summary.columns = [f"{metric}_{stat}" for metric, stat in summary.columns]
    summary = summary.reset_index()
    for metric, direction in (("macro_recall", "max"), ("hausdorff_distance", "min")):
        values = summary[f"{metric}_mean"]
        best = summary.groupby("budget")[values.name].transform(direction)
        summary[f"{metric}_best"] = np.isclose(values, best, rtol=0, atol=TIE_TOLERANCE)

    base = runs[runs.algorithm.eq(AM_BIO)].set_index(["budget", "split"])
    comparisons = []
    for method in METHODS:
        if method == AM_BIO:
            continue
        other = runs[runs.algorithm.eq(method)].set_index(base.index.names)
        delta = 100 * (base.macro_recall - other.macro_recall)
        delta = delta.mask(delta.abs() < 100 * TIE_TOLERANCE, 0)
        comparisons.append(pd.DataFrame({
            "comparator": method, "recall_difference_pp": delta,
            "am_bio_native_k": base.native_k, "comparator_native_k": other.native_k,
            "both_fully_native": (base.native_fraction.eq(1) & other.native_fraction.eq(1)),
        }).reset_index())
    paired = pd.concat(comparisons, ignore_index=True)
    summary.to_csv(output / "adaptive_sweep_summary.csv", index=False)
    paired.to_csv(output / "adaptive_sweep_paired.csv", index=False)
    return summary, paired


def save(fig, output, stem):
    for extension in ("png", "pdf"):
        fig.savefig(output / f"{stem}.{extension}", dpi=240)
    plt.close(fig)


def plot_compact(summary, output):
    summary = summary[summary.budget.isin(PAPER_BUDGETS)]
    if len(summary) != len(PAPER_BUDGETS) * len(METHODS):
        raise ValueError("Missing saved settings for the paper sweep")
    fig, axes = plt.subplots(1, 3, figsize=(11.2, 3.55), sharex=True)
    colors = {"Original cohort": "#eeeeee", "Adaptive pilot": "#e3edf8", "Integer sweep": "white"}
    runtime_ax = axes[-1]
    for budget, batch in summary[["budget", "timing_batch"]].drop_duplicates().itertuples(index=False):
        runtime_ax.axvspan(budget - 0.85, budget + 0.85, color=colors[batch], lw=0, zorder=0)
    for ax, metric in zip(axes, ("normalized_recall", "hausdorff_distance", "median_ms")):
        for method in sorted(METHODS, key=algorithm_order):
            group = summary[summary.algorithm.eq(method)].sort_values("budget")
            options = {"linestyle": "none"} if metric == "median_ms" else {}
            plot_algorithm(ax, group.budget,
                           group[f"{metric}_mean"] * (100 if metric == "normalized_recall" else 1),
                           method, lw=1.25, **options)
        title = "Macro recall / theoretical ceiling (%)" if metric == "normalized_recall" else METRICS[metric]
        ax.set_title(title, fontsize=9.5)
        ax.set_xticks(PAPER_BUDGETS)
        ax.tick_params(axis="x", labelsize=8, labelrotation=30)
        ax.grid(axis="y", alpha=0.2)
    axes[0].axhline(100, color="0.48", lw=0.7, ls="--", zorder=0)
    runtime_ax.set_yscale("log")
    runtime_ax.set_yticks([2, 3, 5, 10, 20])
    runtime_ax.yaxis.set_major_formatter(ScalarFormatter())
    runtime_ax.yaxis.set_minor_formatter(NullFormatter())
    handles, _ = axes[0].get_legend_handles_labels()
    handles.extend(Patch(facecolor=color, edgecolor="0.65", lw=0.5, label=f"Timing · {batch.lower()}")
                   for batch, color in colors.items())
    fig.subplots_adjust(left=0.054, right=0.986, top=0.90, bottom=0.27, wspace=0.25)
    fig.supxlabel("Sketch budget $k$", y=0.135, fontsize=9)
    algorithm_legend(fig, handles=handles, sort=False, loc="lower center", bbox_to_anchor=(0.5, 0.012),
               ncol=5, frameon=False, fontsize=7.5)
    save(fig, output, "adaptive_sweep_paper")


def plot(summary, paired, output):
    plt.rcParams.update({"font.size": 9, "axes.titleweight": "normal", "pdf.fonttype": 42,
                         "axes.spines.top": False, "axes.spines.right": False})
    fig, axes = plt.subplots(2, 3, figsize=(11.4, 6.6), sharex=True)
    for ax, (metric, title) in zip(axes.flat, METRICS.items()):
        for method in sorted(METHODS, key=algorithm_order):
            group = summary[summary.algorithm.eq(method)]
            values = group[f"{metric}_mean"]
            if metric == "median_ms":
                # Preserve the algorithm glyph and distinguish timing batches by fill.
                for batch, fill in BATCHES.items():
                    in_batch = group.timing_batch.eq(batch)
                    if is_beetle(method):
                        scatter_algorithm(ax, group.budget[in_batch], values[in_batch], method,
                                          alpha=.45 + .55 * fill, label="_nolegend_")
                        continue
                    style = scatter_style(method)
                    shade = style.pop("color")
                    style["s"] *= .6
                    ax.scatter(group.budget[in_batch], values[in_batch],
                               facecolors=(*to_rgb(shade), fill), **style)
            else:
                plot_algorithm(ax, group.budget, values * (100 if metric in PERCENT_METRICS else 1), method,
                        lw=1.3, label=display_name(method))
        if metric in ("normalized_recall", "native_fraction"):
            ax.axhline(100, color="0.55", lw=0.7, ls="--", zorder=0)
        if metric == "median_ms":
            ax.set_yscale("log")
            ax.set_yticks([2, 3, 5, 10, 20])
            ax.yaxis.set_major_formatter(ScalarFormatter())
            ax.yaxis.set_minor_formatter(NullFormatter())
        ax.set_title(title, loc="left")
        ax.grid(axis="y", alpha=0.2)
        ax.set_xticks([8, 16, 24, 32, 42])
    for ax in axes[1]:
        ax.set_xlabel("Sketch budget $k$")
    fig.suptitle("SCAtlasHCL · Adaptive sketch budget sweep", fontsize=13, y=0.98)
    algorithm_legend(fig, *axes[0, 0].get_legend_handles_labels(), sort=False, loc="upper center",
               bbox_to_anchor=(0.5, 0.93), ncol=3, frameon=False)
    handles = [plt.Line2D([], [], color="0.3", ls="", marker="o", ms=4, label=batch,
                          markerfacecolor=(.3, .3, .3, fill)) for batch, fill in BATCHES.items()]
    fig.legend(handles=handles, title="Runtime batches", loc="lower right", bbox_to_anchor=(0.98, 0.015),
               ncol=3, frameon=False, fontsize=8, title_fontsize=8)
    fig.tight_layout(rect=(0.012, 0.09, 0.99, 0.88))
    save(fig, output, "adaptive_sweep_metrics")
    plot_compact(summary, output)

    fig, axes = plt.subplots(1, 3, figsize=(11.4, 3.5), sharex=True, sharey=True)
    for ax, method in zip(axes, PLOT_COMPARATORS):
        differences = paired[paired.comparator.eq(method)].groupby("budget").recall_difference_pp
        mean, sd = differences.mean(), differences.std()
        ax.axhline(0, color="0.5", lw=0.8, ls="--")
        ax.fill_between(mean.index, mean - sd, mean + sd, color=color(method), alpha=0.16)
        plot_algorithm(ax, mean.index, mean, method, label="_nolegend_", lw=1.4)
        ax.set_title(f"vs. {display_name(method)}")
        ax.set_xlabel("Sketch budget $k$")
        ax.set_xticks([8, 16, 24, 32, 42])
        ax.grid(axis="y", alpha=0.2)
    axes[0].set_ylabel("Paired macro recall difference (pp)")
    fig.suptitle(f"{AM_BIO} · Macro recall advantage", fontsize=13)
    fig.text(0.5, 0.035, "Mean paired difference across five splits · shading shows ±1 split SD",
             ha="center", fontsize=8)
    fig.tight_layout(rect=(0, 0.07, 1, 0.91))
    save(fig, output, "adaptive_sweep_recall_advantage")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("results/scatlashcl"))
    parser.add_argument("--fresh-runs", type=Path)
    parser.add_argument("--inputs", type=Path)
    parser.add_argument("--compact-only", action="store_true", help="plot the paper sweep from saved means")
    parser.add_argument("--plots-only", action="store_true")
    args = parser.parse_args()
    if args.plots_only:
        plot(read_csv(args.out / "adaptive_sweep_summary.csv"),
             read_csv(args.out / "adaptive_sweep_paired.csv"), args.out)
        return
    if args.compact_only:
        plot_compact(read_csv(args.out / "adaptive_sweep_summary.csv"), args.out)
        return
    if bool(args.fresh_runs) != bool(args.inputs):
        parser.error("--fresh-runs and --inputs must be supplied together")
    saved = args.out / "adaptive_sweep_runs.csv"
    if args.fresh_runs:
        runs = combine_runs(args.out, args.fresh_runs, args.inputs)
        runs.to_csv(saved, index=False)
    else:
        runs = read_csv(saved, float_precision="round_trip")
    summary, paired = summarize(runs, args.out)
    plot(summary, paired, args.out)


if __name__ == "__main__":
    main()
