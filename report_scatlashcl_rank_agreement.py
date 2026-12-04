"""Compare the geometry and recall rankings of the SCAtlasHCL adaptive sweep."""
import argparse
import json
from itertools import combinations, product
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import kendalltau, spearmanr

from plot_bio_panel import plt
from plot_labels import (
    PLANAR_COMPARISON_METHODS as METHODS,
    algorithm_legend, color, display_name, line_style, read_csv, scatter_algorithm,
)
from report_bio_scvalue import evaluate

INPUT = Path("results/scatlashcl/adaptive_sweep_runs.csv")
EMBEDDING = Path("saved_inputs/bio/scatlashcl_umap_labels.csv")
PANEL_INPUT = EMBEDDING.with_name("scatlashcl_umap.json")
EXTRA_SKETCHES = {
    "scValue": Path("results/scatlashcl/scvalue_rank_sweep_sketches.csv"),
    "treehopper": Path("results/scatlashcl/treehopper_rank_sweep_sketches.csv"),
}
OUTPUT = Path("results/scatlashcl")
PAPER = Path("paper_plots/bio")
STEM = "adaptive_rank_agreement"
MEAN_STEM = "scatlashcl_geometry_rank_agreement"
BUDGETS = range(8, 43)
METRICS = ["hausdorff_distance", "macro_recall"]
RANKS = ["hausdorff_rank", "recall_rank"]
# Algorithm IDs included in panels (b) and (c) of the three-panel figure.
MEAN_FIGURE_METHODS = (*METHODS,)
SHORT_NAMES = {"CLUSTERFUCKS-AM": "AM", "CLUSTERFUCKS-AM-bio": "AM-bio",
               "CLUSTERFUCKS-L": "L", "CLUSTERFUCKS-W": "W"}


def rankings(runs):
    means = runs.groupby(["budget", "algorithm"], as_index=False)[METRICS].mean()
    by_budget = means.groupby("budget")
    means[RANKS[0]] = by_budget[METRICS[0]].rank()
    means[RANKS[1]] = by_budget[METRICS[1]].rank(ascending=False)
    return means


def correlations(group):
    return pd.Series({
        "spearman_rho": spearmanr(group[RANKS[0]], group[RANKS[1]]).statistic,
        "kendall_tau_b": kendalltau(group[RANKS[0]], group[RANKS[1]]).statistic,
    })


def extra_method_metrics(method):
    data = json.loads(PANEL_INPUT.read_text())
    points, labels = (np.asarray(data[key]) for key in ("coordinates", "labels"))
    sketches = read_csv(EXTRA_SKETCHES[method])
    expected = set(product(BUDGETS, range(5)))
    observed = list(sketches[["budget", "split"]].itertuples(index=False, name=None))
    if (len(observed) != len(expected) or set(observed) != expected
            or not sketches.algorithm.eq(method).all()
            or ("status" in sketches and not sketches.status.eq("ok").all())):
        raise ValueError(f"Expected one valid {method} sketch per budget and split")
    scores = []
    for row in sketches.itertuples():
        selected = np.fromstring(row.representative_indices, dtype=int, sep="|")
        if len(selected) != row.budget:
            raise ValueError(f"Wrong {method} sketch size at k={row.budget}, split {row.split}")
        hd, recall, *_ = evaluate(points, labels, data["train_indices"][row.split], selected)
        scores.append((row.budget, method, hd, recall))
    return pd.DataFrame(scores, columns=["budget", "algorithm", *METRICS])


def native_pairs(runs):
    values = runs.loc[runs.native_k.eq(runs.budget)].set_index(["budget", "split", "algorithm"])[METRICS]
    rows = []
    for first, second in combinations(METHODS, 2):
        a, b = (values.xs(method, level="algorithm") for method in (first, second))
        differences = a.sub(b).dropna()
        for budget, group in differences.groupby("budget"):
            hd, recall = group.mean()
            rows.append((budget, first, second, len(group), hd, recall,
                         "tie" if hd == 0 or recall == 0 else "discordant" if hd * recall > 0 else "concordant"))
    return pd.DataFrame(rows, columns=[
        "budget", "algorithm_a", "algorithm_b", "matched_native_splits",
        "hausdorff_a_minus_b", "recall_a_minus_b", "agreement",
    ])


def draw_figure(ranks, agreement):
    plt.rcParams.update({"font.size": 8.5, "pdf.fonttype": 42,
                         "axes.spines.top": False, "axes.spines.right": False})
    fig, (slope, sweep) = plt.subplots(1, 2, figsize=(7.2, 2.8),
                                      width_ratios=(1, 1.35), layout="constrained")
    focus = ranks.loc[ranks.budget.eq(32)].set_index("algorithm")
    for method in METHODS:
        y = focus.loc[method, RANKS].to_numpy(dtype=float)
        slope.plot([0, 1], y, color=color(method), linestyle=line_style(method), lw=1, alpha=.75)
        scatter_algorithm(slope, [0, 1], y, method, marker_scale=.85, zorder=3)
    slope.set(xlim=(-.07, 1.07), ylim=(6.5, .5), yticks=range(1, 7),
              ylabel="Rank (1 = best)", xticks=[0, 1],
              xticklabels=["Hausdorff distance", "Macro recall"])
    slope.set_title("(a)  Sketch budget $k=32$", loc="left", fontsize=9)
    slope.grid(axis="y", alpha=.22)
    for column, label, shade, style, symbol in (
        ("spearman_rho", "Spearman ρ", "#242424", "-", "o"),
        ("kendall_tau_b", "Kendall τ", "#666666", "--", "s"),
    ):
        sweep.plot(agreement.index, agreement[column], label=label, color=shade,
                   linestyle=style, marker=symbol, markersize=2.7, lw=1)
    sweep.axhline(0, color=".75", lw=.7, zorder=0)
    sweep.set(xlim=(7.5, 42.5), ylim=(-1.05, 1.05), xticks=[8, 16, 24, 32, 42],
              xlabel="Sketch budget", ylabel="Rank correlation")
    sweep.set_title("(b)  Agreement across budgets", loc="left", fontsize=9)
    sweep.legend(loc="upper right", frameon=False, fontsize=8, borderaxespad=.3)
    algorithm_legend(fig, *slope.get_legend_handles_labels(), loc="outside lower center",
                     ncol=3, frameon=False, fontsize=8, columnspacing=1.35, labelspacing=.35)
    PAPER.mkdir(parents=True, exist_ok=True)
    for suffix in ("pdf", "png"):
        fig.savefig(PAPER / f"{STEM}.{suffix}", dpi=300)
    plt.close(fig)


def label_mean_ranks(ax, column, endpoint, direction):
    ordered = column.sort_values()
    # Spread only the labels; markers and slope lines remain at the fractional ranks.
    gap = .42
    positions = np.maximum.accumulate(ordered.to_numpy() - gap * np.arange(len(ordered)))
    positions += gap * np.arange(len(ordered))
    positions -= (positions - ordered.to_numpy()).mean()
    for method, rank, position in zip(ordered.index, ordered, positions, strict=True):
        shade = color(method)
        edge = endpoint + direction * .025
        ax.plot([endpoint, edge], [rank, position], color=shade, lw=.7, zorder=2)
        name = SHORT_NAMES.get(method, display_name(method))
        ax.annotate(f"{name} {rank:.2f}", (edge, position), xytext=(direction * 3, 0),
                    textcoords="offset points", ha="left" if direction > 0 else "right",
                    va="center", fontsize=9.5)


def draw_mean_rank_figure(ranks, agreement):
    plt.rcParams.update({"font.size": 10, "pdf.fonttype": 42,
                         "axes.spines.top": False, "axes.spines.right": False})
    fig, (umap, slope, sweep) = plt.subplots(1, 3, figsize=(10.3, 3.0),
                                            width_ratios=(1, 1.45, 1), layout="constrained")
    fig.get_layout_engine().set(w_pad=.09)
    cells = pd.read_csv(EMBEDDING)
    palette = np.concatenate([plt.get_cmap(name).colors for name in ("tab20", "tab20b", "tab20c")])
    groups = cells.groupby("celltype")
    for shade, cell_type in zip(palette, groups.size().sort_values(ascending=False).index):
        points = groups.get_group(cell_type)
        umap.scatter(points.x, points.y, s=2, color=shade, linewidths=0, alpha=.83)
    umap.set(aspect="equal", xticks=[], yticks=[], xlabel="UMAP 1", ylabel="UMAP 2")
    umap.spines[:].set_visible(False)

    mean_ranks = ranks.groupby("algorithm")[RANKS].mean()
    endpoints = [.38, .62]
    for method, row in mean_ranks.iterrows():
        y = row.to_numpy()
        slope.plot(endpoints, y, color=color(method), linestyle=line_style(method), lw=1.2)
        scatter_algorithm(slope, endpoints, y, method, marker_scale=.88, zorder=3)
    for column, endpoint, direction in zip(RANKS, endpoints, (-1, 1), strict=True):
        label_mean_ranks(slope, mean_ranks[column], endpoint, direction)
    count = len(mean_ranks)
    slope.set(xlim=(0, 1), ylim=(count + .25, .75), yticks=range(1, count + 1),
              ylabel="Mean rank (1 = best)", xticks=[.32, .68],
              xticklabels=["Hausdorff distance", "Macro recall"])
    slope.grid(axis="y", alpha=.20)
    slope.set_axisbelow(True)

    sweep.axhline(0, color=".66", lw=.8)
    sweep.plot(agreement.index, agreement.spearman_rho, color="#242424",
               marker="o", markersize=3, lw=1.1)
    sweep.set(xlim=(7.5, 42.5), ylim=(-1, 1), xticks=[8, 16, 24, 32, 42],
              xlabel="Sketch budget $k$", ylabel="Spearman rank correlation")
    for ax, letter, title in zip((umap, slope, sweep), "abc",
                                 ("SCAtlasHCL UMAP", "Mean ranks across budgets",
                                  "Rank correlation versus budget"), strict=True):
        ax.set_title(f"({letter})  {title}", loc="left", fontsize=10)
    PAPER.mkdir(parents=True, exist_ok=True)
    for suffix in ("pdf", "png"):
        fig.savefig(PAPER / f"{MEAN_STEM}.{suffix}", dpi=300)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mean-rank-figure-only", action="store_true")
    args = parser.parse_args()
    runs = read_csv(INPUT)
    keys = ["budget", "split", "algorithm"]
    expected = set(product(BUDGETS, range(5), METHODS))
    observed = list(runs[keys].itertuples(index=False, name=None))
    if len(observed) != len(expected) or set(observed) != expected or runs[METRICS].isna().any().any():
        raise ValueError("Expected one record per budget, split, and algorithm with both metrics")
    if args.mean_rank_figure_only:
        methods = set(MEAN_FIGURE_METHODS)
        if len(methods) < 2 or not methods.issubset({*METHODS, *EXTRA_SKETCHES}):
            parser.error("MEAN_FIGURE_METHODS must include at least two available algorithm IDs")
        extras = [extra_method_metrics(method) for method in EXTRA_SKETCHES if method in methods]
        runs = pd.concat([runs, *extras], ignore_index=True)
        runs = runs[runs.algorithm.isin(methods)]
    ranks = rankings(runs)
    agreement = pd.DataFrame({
        budget: correlations(group) for budget, group in ranks.groupby("budget")
    }).T.rename_axis("budget")
    if args.mean_rank_figure_only:
        draw_mean_rank_figure(ranks, agreement)
        return
    complete = runs.groupby(["budget", "split"])["native_k"].transform(
        "min"
    ).eq(runs.budget)
    native = runs.loc[complete]
    native_sizes = native.groupby("budget").split.nunique()
    agreement["all_native_splits"] = native_sizes.reindex(agreement.index, fill_value=0)
    for budget, group in rankings(native).groupby("budget"):
        agreement.loc[budget, ["native_spearman_rho", "native_kendall_tau_b"]] = correlations(group).to_numpy()
    ranks.to_csv(OUTPUT / f"{STEM}_rankings.csv", index=False)
    agreement.to_csv(OUTPUT / f"{STEM}.csv")
    native_pairs(runs).to_csv(OUTPUT / f"{STEM}_native_pairs.csv", index=False)
    draw_figure(ranks, agreement)


if __name__ == "__main__":
    main()
