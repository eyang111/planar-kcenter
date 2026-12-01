"""Render biological paper figures from saved measurements and sketches."""
import argparse
import json
from pathlib import Path
from string import ascii_lowercase

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

from plot_bio_panel import nondominated, plt
from plot_labels import algorithm_legend, algorithm_order, color, display_name, marker, plot_algorithm, scatter_algorithm
from report_bio_multiobjective import OBJECTIVES, SHORT_LABELS, costs, plot_membership, plot_tradeoffs
from report_bio_cf_rates import plot_family_rates, plot_severity

ROOT = Path("results")
BIO = ROOT / "bio_main"
OPT = BIO / "optimized_panel_comparison"
OUT = BIO / "publication"
PANEL = {
    "cellbench5_umap": "CellBench",
    "scatlashcl_umap": "SCAtlasHCL",
    "muraro_umap": "Muraro pancreas",
    "macparland_umap": "MacParland liver",
    "pbmc3k_umap_paired": "PBMC3k UMAP",
    "pbmc3k_tsne_paired": "PBMC3k t-SNE",
    "zheng68k_tsne_paired": "Zheng68k t-SNE",
    "marrow_umap": "Tabula Sapiens bone marrow",
}
BUDGETS = (32, 64, 128)
LABELS = {"k": ("Centers", 1), "macro_recall": ("Macro recall (%)", 100),
          "hausdorff_distance": ("Hausdorff distance", 1), "median_ms": ("Construction time (ms)", 1),
          "rare_preservation": ("Two-rarest-type preservation (%)", 100),
          "accuracy": ("Accuracy (%)", 100), "gini": ("Gini coefficient", 1)}
PRIMARY = ("macro_recall", "hausdorff_distance", "median_ms", "rare_preservation")


def selected(name):
    rows = pd.read_csv(OPT / f"{name}.csv", float_precision="round_trip")
    return rows.loc[rows.panel.eq("selected8_optimized")].copy()


def method_order(data):
    return sorted(data.algorithm.unique(), key=algorithm_order)


def save(fig, name, output=OUT):
    for suffix in ("png", "pdf"):
        fig.savefig(output / f"{name}.{suffix}", dpi=350)
    plt.close(fig)


def legend(fig, ax):
    handles, labels = ax.get_legend_handles_labels()
    algorithm_legend(fig, handles, labels, loc="outside lower center", ncol=4, frameon=False, fontsize=8)


def panel_title(ax, i, title):
    ax.set_title(f"({ascii_lowercase[i]})  {title}", loc="left", fontsize=9)


def curves(ax, data, metric, x, methods):
    ylabel, scale = LABELS[metric]
    for method in methods:
        rows = data.loc[data.algorithm.eq(method)].sort_values(x)
        plot_algorithm(ax, rows[x], rows[metric] * scale, method, lw=1.2)
    ax.set_ylabel(ylabel)
    if x == "budget":
        ax.set_xticks(BUDGETS)
    else:
        ax.set_xticks([.03, .06, .12])
    if metric == "median_ms":
        ax.set_yscale("log")
    ax.grid(axis="y", alpha=.22)


def metric_grid(data, metrics, x, name):
    methods = method_order(data)
    fig, axes = plt.subplots(len(metrics) // 2, 2, figsize=(8.3, 2.35 * len(metrics) / 2 + 1),
                             sharex=True, layout="constrained")
    for i, (ax, metric) in enumerate(zip(axes.flat, metrics, strict=True)):
        curves(ax, data, metric, x, methods)
        panel_title(ax, i, "")
    for ax in axes.flat:
        if ax.get_subplotspec().is_last_row():
            ax.set_xlabel("Sketch budget" if x == "budget" else "Input radius")
    legend(fig, axes.flat[0])
    save(fig, name)


def embedding_grids(means, methods):
    for metric in (*PRIMARY, "accuracy", "gini"):
        fig, axes = plt.subplots(2, 4, figsize=(11, 5.3), sharex=True, sharey=True,
                                 layout="constrained")
        for i, (dataset, ax) in enumerate(zip(PANEL, axes.flat, strict=True)):
            curves(ax, means.loc[means.dataset.eq(dataset)], metric, "budget", methods)
            ax.set_ylabel("")
            panel_title(ax, i, PANEL[dataset].replace("Tabula Sapiens bone marrow", "Bone marrow"))
        fig.supylabel(LABELS[metric][0])
        for ax in axes[-1]:
            ax.set_xlabel("Sketch budget")
        legend(fig, axes.flat[0])
        save(fig, f"optimized_{metric}_by_embedding")


PARETO_PAIRS = (
    ("median_ms", "hausdorff_distance"),
    ("median_ms", "macro_recall"),
    ("macro_recall", "hausdorff_distance"),
    ("macro_recall", "rare_preservation"),
)


def pareto_panel(ax, rows, pair, methods):
    x, y = pair
    xlabel, xscale = LABELS[x]
    ylabel, yscale = LABELS[y]
    front = rows.loc[nondominated(costs(rows, pair))].sort_values(x)
    ax.plot(front[x] * xscale, front[y] * yscale, "--", color=".5", lw=1)
    for method in methods:
        row = rows.loc[method]
        scatter_algorithm(ax, row[x] * xscale, row[y] * yscale, method,
                   zorder=4 if method in front.index else 3)
    if x == "median_ms":
        ax.set_xscale("log")
    ax.set(xlabel=xlabel, ylabel=ylabel)
    ax.grid(alpha=.18)
    ax.set_axisbelow(True)


def pareto(means, methods, *, aggregate_only=False):
    metrics = list(PRIMARY)
    overall = means.groupby("algorithm")[metrics].mean()

    fig, axes = plt.subplots(2, 2, figsize=(8.3, 6.1), layout="constrained")
    for i, (ax, pair) in enumerate(zip(axes.flat, PARETO_PAIRS, strict=True)):
        pareto_panel(ax, overall, pair, methods)
        panel_title(ax, i, "")
    legend(fig, axes[0, 0])
    save(fig, "optimized_pareto_aggregate")
    if aggregate_only:
        return

    by_budget = means.groupby(["budget", "algorithm"])[metrics].mean()

    fig, axes = plt.subplots(3, 3, figsize=(9, 7.2), sharex="row", sharey="row",
                             layout="constrained")
    for i, pair in enumerate(PARETO_PAIRS[:3]):
        for j, budget in enumerate(BUDGETS):
            ax = axes[i, j]
            pareto_panel(ax, by_budget.xs(budget), pair, methods)
            # Share the limits while keeping a readable x-axis on every row.
            ax.tick_params(axis="x", labelbottom=True)
            if j != 0:
                ax.set_ylabel("")
            if j != 1:
                ax.set_xlabel("")
            if i == 0:
                ax.set_title(f"$k = {budget}$")
    legend(fig, axes[0, 0])
    save(fig, "optimized_pareto_by_budget")


def legacy_pareto(aggregate, methods):
    fig, axes = plt.subplots(1, 3, figsize=(9.6, 3.45), sharex=True, sharey=True, layout="constrained")
    for i, (budget, ax) in enumerate(zip(BUDGETS, axes, strict=True)):
        rows = aggregate.loc[aggregate.budget.eq(budget)].set_index("algorithm")
        front = rows.loc[nondominated(rows[["median_ms", "hausdorff_distance"]].to_numpy())]
        front = front.sort_values("median_ms")
        ax.plot(front.median_ms, front.hausdorff_distance, "--", color=".5", lw=.9)
        for method in methods:
            row = rows.loc[method]
            scatter_algorithm(ax, row.median_ms, row.hausdorff_distance, method, zorder=3)
        ax.set_xscale("log")
        ax.set_xlabel("Construction time (ms)")
        ax.grid(alpha=.18)
        panel_title(ax, i, f"$k={budget}$")
    fig.supylabel("Hausdorff distance")
    legend(fig, axes[0])
    save(fig, "optimized_pareto")


def per_embedding_pareto(means, methods):
    for budget in BUDGETS:
        fig, axes = plt.subplots(2, 4, figsize=(12, 5.1), layout="constrained")
        for dataset, ax in zip(PANEL, axes.flat, strict=True):
            rows = means.loc[means.dataset.eq(dataset) & means.budget.eq(budget)].set_index("algorithm")
            pareto_panel(ax, rows, PARETO_PAIRS[0], methods)
            ax.set(title=PANEL[dataset], ylabel="")
            if not ax.get_subplotspec().is_last_row():
                ax.set_xlabel("")
        fig.supylabel("Hausdorff distance")
        fig.suptitle(f"Selected optimized panel · $k={budget}$")
        legend(fig, axes[0, 0])
        save(fig, f"selected_optimized_pareto_k{budget}", OPT)


def dominance(methods):
    counts = selected("frontier_counts").set_index("algorithm")
    rates = selected("cf_rates").query("algorithm == 'CLUSTERFUCKS family'")
    rates = rates.pivot(index="baseline", columns="objective", values="wins")
    objectives = list(OBJECTIVES)[:4]
    panels = [
        (counts.loc[methods, objectives], "Settings on the Pareto frontier"),
        (rates.loc[["hopper", "treehopper", "scValue", "centroid", "centroid-best4"], objectives],
         "Settings clusterfucked by the family"),
    ]
    fig, axes = plt.subplots(1, 2, figsize=(9.9, 4.3), layout="constrained")
    for i, (ax, (data, title)) in enumerate(zip(axes, panels, strict=True)):
        heat = ax.pcolormesh(data, cmap="Blues", vmin=0, vmax=24, edgecolor="white", linewidth=.5)
        ax.set_xticks(np.arange(4) + .5, SHORT_LABELS[:4])
        ax.set_yticks(np.arange(len(data)) + .5, [display_name(m) for m in data.index])
        ax.invert_yaxis()
        ax.tick_params(length=0)
        panel_title(ax, i, title)
        for (row, col), value in np.ndenumerate(data.to_numpy()):
            ax.text(col + .5, row + .5, f"{value}/24", ha="center", va="center",
                    color="white" if value >= 16 else "#17243a", fontsize=8)
    fig.colorbar(heat, ax=axes, ticks=[0, 6, 12, 18, 24], shrink=.8, label="Settings")
    save(fig, "optimized_dominance")


def placements():
    views = [
        ("scatlashcl_umap", 32, ("CLUSTERFUCKS-W", "CLUSTERFUCKS-AM-bio")),
        ("macparland_umap", 16, ("CLUSTERFUCKS-AM", "CLUSTERFUCKS-AM-bio")),
    ]
    runs = pd.read_csv(BIO / "placement_runs.csv")
    rng = np.random.default_rng(42)
    fig, axes = plt.subplots(2, 2, figsize=(7.2, 6.8), layout="constrained")
    for i, (dataset, k, methods) in enumerate(views):
        data = pd.read_csv(Path("saved_inputs/bio") / f"{dataset}_labels.csv")
        points = data[["x", "y"]].to_numpy()
        np.testing.assert_allclose(points, np.loadtxt(Path("saved_inputs/bio") / f"{dataset}.csv", delimiter=","))
        labels, types = pd.factorize(data.celltype, sort=True)
        rare = np.argsort(np.bincount(labels), kind="stable")[:2]
        subset = runs.loc[runs.dataset.eq(dataset) & runs.budget.eq(k) & runs.split.eq(0)]
        order = rng.permutation(len(data))
        for j, method in enumerate(methods):
            ax = axes[i, j]
            run, = list(subset.loc[subset.algorithm.eq(method)].itertuples())
            chosen = np.fromstring(run.representative_indices, sep="|", dtype=int)
            assert len(chosen) == k
            counts = np.bincount(labels[chosen], minlength=len(types))
            assert np.count_nonzero(counts) == run.lines_represented
            colors = np.full(len(types), "#bfc8cd")
            colors[counts == 0] = "#e9e9e9"
            colors[rare] = ["#0072b2", "#d55e00"]
            ax.scatter(*points[order].T, c=colors[labels[order]], s=2, lw=0, alpha=.7, rasterized=True)
            for start, end, linestyle in ((0, int(run.native_k), "-"), (int(run.native_k), k, "--")):
                idx = chosen[start:end]
                ax.scatter(*points[idx].T, c=colors[labels[idx]], edgecolor=color(method), marker=marker(method),
                           s=29, linewidth=.65, linestyle=linestyle, zorder=3)
            panel_title(ax, 2 * i + j, f"{PANEL[dataset]}, $k={k}$ · {method}")
            ax.set(xlabel=f"{run.macro_recall:.1%} recall · {np.count_nonzero(counts)} types · "
                          f"rarest counts {counts[rare[0]]}, {counts[rare[1]]}", aspect="equal",
                   xticks=[], yticks=[])
            ax.spines[:].set_visible(False)
    handles = [Line2D([], [], marker=symbol, linestyle="", markerfacecolor=shade,
                      markeredgecolor=edge, label=label)
               for symbol, shade, edge, label in [
                   ("o", "#fff", "#222", "Native representative (solid outline)"),
                   ("o", "#fff", "#222", "Gonzalez top-up (dashed outline)"),
                   (".", "#0072b2", "#0072b2", "Rarest type"),
                   (".", "#d55e00", "#d55e00", "Second-rarest type"),
                   (".", "#bfc8cd", "#bfc8cd", "Other represented type"),
                   (".", "#e9e9e9", "#e9e9e9", "Other omitted type"),
               ]]
    fig.legend(handles=handles, loc="outside lower center", ncol=3, frameon=False, fontsize=8)
    save(fig, "population_placement")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--aggregate-pareto-only", action="store_true")
    args = parser.parse_args()
    plt.rcParams.update({"font.size": 9, "pdf.fonttype": 42, "axes.spines.top": False,
                         "axes.spines.right": False})
    OUT.mkdir(exist_ok=True)
    means = selected("setting_means")
    methods = method_order(means)
    if args.aggregate_pareto_only:
        pareto(means, methods, aggregate_only=True)
        return
    expected = pd.MultiIndex.from_product([PANEL, BUDGETS, methods], names=["dataset", "budget", "algorithm"])
    observed = pd.MultiIndex.from_frame(means[["dataset", "budget", "algorithm"]])
    config = json.loads((OPT / "panel_config.json").read_text())
    assert set(methods) == {*config["algorithms"], "scValue"} and len(methods) == 11
    assert len(observed) == len(expected) and set(observed) == set(expected)

    aggregate = selected("metric_means").query("budget != 'overall'").copy()
    aggregate["budget"] = aggregate.budget.astype(int)
    metrics = [metric for metric in LABELS if metric != "k"]
    keys = ["budget", "algorithm"]
    expected_means = means.groupby(keys)[metrics].mean().sort_index()
    pd.testing.assert_frame_equal(aggregate.set_index(keys)[metrics].sort_index(), expected_means)

    fixed = pd.read_csv(BIO / "fixed_embedding_means.csv")
    assert set(fixed.dataset) == set(PANEL) and set(fixed.d) == {.03, .06, .12}
    assert set(fixed.algorithm) == {"centroid", "hopper", "farthest", "CLUSTERFUCKS-AM",
                                    "CLUSTERFUCKS-AM-bio", "CLUSTERFUCKS-L", "CLUSTERFUCKS-W"}
    assert fixed.groupby(["d", "algorithm"]).dataset.nunique().eq(8).all()
    metric_grid(fixed.groupby(["d", "algorithm"], as_index=False).mean(numeric_only=True),
                ("k", "macro_recall", "median_ms", "hausdorff_distance"), "d", "fixed_radius")
    metric_grid(aggregate, PRIMARY, "budget", "optimized_matched_budget")
    metric_grid(aggregate, ("accuracy", "gini"), "budget", "optimized_secondary_metrics")
    embedding_grids(means, methods)
    pareto(means, methods)
    legacy_pareto(aggregate, methods)
    per_embedding_pareto(means, methods)
    plot_tradeoffs(means, methods, OPT, "selected_optimized_tradeoffs")
    dominance(methods)
    plot_membership(selected("frontier_counts"), methods, 24, OPT, "selected_optimized_frontiers")
    rates = selected("cf_rates").assign(protocol="optimized").rename(columns={"objective": "objectives"})
    plot_family_rates(rates, output=OPT, stem="selected_optimized_cf_rates")
    plot_severity(selected("severity_summary").assign(protocol="optimized"),
                  output=OPT, stem="selected_optimized_cf_severity")
    placements()


if __name__ == "__main__":
    main()
