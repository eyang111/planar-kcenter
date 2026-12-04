"""Render biological paper figures from saved measurements and sketches."""
import argparse
import json
from math import ceil
from pathlib import Path
from shutil import copyfile
from string import ascii_lowercase

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.path import Path as MarkerPath
from matplotlib.ticker import LogLocator, MaxNLocator, StrMethodFormatter

from plot_bio_panel import nondominated, plt
from plot_labels import (
    BEETLE_SIZE, algorithm_legend, algorithm_order, color, display_name, is_beetle,
    marker, plot_algorithm, scatter_algorithm,
)
from report_bio_multiobjective import DIRECTIONS, OBJECTIVES, SHORT_LABELS, costs, plot_membership, plot_tradeoffs
from report_bio_cf_rates import plot_family_rates, plot_severity

ROOT = Path("results")
BIO = ROOT / "bio_main"
OPT = BIO / "optimized_panel_comparison"
OUT = BIO / "publication"
PAPER_OUT = Path("paper_plots/bio")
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
# Paper figure configuration. Entries use the algorithm IDs from the saved CSVs.
# A per-figure tuple replaces the default. Only saved methods for that figure are drawn.
DEFAULT_ALGORITHMS = (
    "CLUSTERFUCKS-AM", "CLUSTERFUCKS-AM-bio", "CLUSTERFUCKS-L", "CLUSTERFUCKS-W",
    "CLUSTERFUCKS-W-best4", "CLUSTERFUCKS-W11", "centroid", "centroid-best4",
    "farthest", "hopper", "scValue", "treehopper",
)
MATCHED_PAPER_ALGORITHMS = ("CLUSTERFUCKS-AM-bio", "CLUSTERFUCKS-L", "CLUSTERFUCKS-W", "centroid",
                            "hopper", "treehopper", "scValue")
FIGURE_ALGORITHMS = {
    # 1: ("CLUSTERFUCKS-AM-bio", "CLUSTERFUCKS-W", "centroid", "hopper"),
    # 1: MATCHED_PAPER_ALGORITHMS,
    1: (
        # "CLUSTERFUCKS-AM",
        "CLUSTERFUCKS-AM-bio",
        "CLUSTERFUCKS-L",
        "CLUSTERFUCKS-W",
        "centroid",
        "farthest",
        "hopper",
    ),
    2: MATCHED_PAPER_ALGORITHMS,
    3: MATCHED_PAPER_ALGORITHMS,
    8: ("CLUSTERFUCKS-W", "CLUSTERFUCKS-AM", "CLUSTERFUCKS-AM-bio"),
}

SCALING_FACTOR = 1.2
# Figure sizes are (width, height) in inches. Box aspects are height / width.
CURVE_LAYOUT = {
    "figsize": (9.4 * SCALING_FACTOR, 2.6 * SCALING_FACTOR),
    "panel_aspect": None,  # Fixed bounds below give corresponding panels identical sizes.
    "width_ratios": (1, 1, 1, 1.08),
    "subplots": dict(left=.064, right=.987, bottom=.285, top=.915, wspace=.44),
    "legend_top": .108,
}
PARETO_LAYOUT = {"figsize": (9 * SCALING_FACTOR, 2.5 * SCALING_FACTOR), "panel_aspect": 1, "w_pad": .11, "h_pad": 0}
PLACEMENT_LAYOUT = {"figsize": (8, 2.94), "panel_aspect": 1.04, "h_pad": .075}
PAPER_SPACING = dict(w_pad=.065, wspace=.02)
PAPER_FONT = 8
PAPER_MARKER_SCALE = .88
PLACEMENT_POINT_AREA = 2
PLACEMENT_REP_AREA = 29
PAPER_LEGEND_COLUMNS = 4
PAPER_ALGORITHM_LEGEND_COLUMNS = 7
PLACEMENT_LEGEND_COLUMNS = 3
PAPER_LEGEND_SPACING = dict(labelspacing=.35, columnspacing=1.35, borderaxespad=.25)

COMPACT_LABELS = dict(LABELS, rare_preservation=("Two rarest types (%)", 100))


def selected(name):
    rows = pd.read_csv(OPT / f"{name}.csv", float_precision="round_trip")
    return rows.loc[rows.panel.eq("selected8_optimized")].copy()


def method_order(data):
    return sorted(data.algorithm.unique(), key=algorithm_order)


def configured_algorithms(number):
    configured = FIGURE_ALGORITHMS[number]
    return DEFAULT_ALGORITHMS if configured is None else configured


def figure_methods(number, available):
    methods = set(available).intersection(configured_algorithms(number))
    if not methods:
        raise ValueError(f"Figure {number} has no available algorithms in its configured list")
    return sorted(methods, key=algorithm_order)


def save(fig, name, output=OUT, *, paper=False):
    if paper:
        PAPER_OUT.mkdir(parents=True, exist_ok=True)
    for suffix in ("png", "pdf"):
        filename = f"{name}.{suffix}"
        fig.savefig(output / filename, dpi=350)
        if paper:
            copyfile(output / filename, PAPER_OUT / filename)
    plt.close(fig)


def legend(fig, ax, *, columns=PAPER_LEGEND_COLUMNS, loc="outside lower center", **kwargs):
    handles, labels = ax.get_legend_handles_labels()
    algorithm_legend(fig, handles, labels, loc=loc, ncol=columns,
                     frameon=False, fontsize=PAPER_FONT, **kwargs)


def panel_title(ax, i, title, *, fontsize=9):
    ax.set_title(f"({ascii_lowercase[i]})  {title}".rstrip(), loc="left", fontsize=fontsize)


def curves(ax, data, metric, x, methods, *, marker_scale=1):
    ylabel, scale = LABELS[metric]
    for method in methods:
        rows = data.loc[data.algorithm.eq(method)].sort_values(x)
        plot_algorithm(ax, rows[x], rows[metric] * scale, method, lw=1.2, marker_scale=marker_scale)
    ax.set_ylabel(ylabel)
    if x == "budget":
        ax.set_xticks(BUDGETS)
    else:
        ax.set_xticks([.03, .06, .12])
    if metric == "median_ms":
        ax.set_yscale("log")
    ax.grid(axis="y", alpha=.22)


def paper_row(layout):
    fig = plt.figure(figsize=layout["figsize"], layout="constrained")
    fig.get_layout_engine().set(**PAPER_SPACING)
    return fig


def paper_curves(data, metrics, x, name, number, *, output=OUT):
    methods = figure_methods(number, data.algorithm.unique())
    # Reserve matching space in both figures, including when the method lists grow.
    width, height = CURVE_LAYOUT["figsize"]
    columns = PAPER_ALGORITHM_LEGEND_COLUMNS
    rows = max(ceil(len(configured_algorithms(n)) / columns) for n in (1, 2))
    extra_height = (rows - 1) * (PAPER_FONT / 72) * 1.4
    full_height = height + extra_height

    def move_up(y):
        return (y * height + extra_height) / full_height

    fig, axes = plt.subplots(1, 4, figsize=(width, full_height), sharex=True,
                             width_ratios=CURVE_LAYOUT["width_ratios"], layout="none")
    bounds = CURVE_LAYOUT["subplots"]
    fig.subplots_adjust(**(bounds | dict(bottom=move_up(bounds["bottom"]), top=move_up(bounds["top"]))))
    xlabel = "Sketch budget" if x == "budget" else "Input radius"
    for i, (ax, metric) in enumerate(zip(axes, metrics, strict=True)):
        curves(ax, data, metric, x, methods, marker_scale=PAPER_MARKER_SCALE)
        ax.set_xlabel(xlabel, fontsize=PAPER_FONT)
        ax.set_ylabel(COMPACT_LABELS[metric][0], fontsize=PAPER_FONT)
        ax.set_box_aspect(CURVE_LAYOUT["panel_aspect"])
        ax.tick_params(labelsize=PAPER_FONT)
        if x == "d" and metric == "median_ms":
            ax.yaxis.set_minor_locator(LogLocator(subs=(2, 3, 4, 6)))
            ax.yaxis.set_minor_formatter(StrMethodFormatter("{x:g}"))
        panel_title(ax, i, "", fontsize=PAPER_FONT)
    legend(fig, axes[0], columns=columns, loc="upper center",
           bbox_to_anchor=(.5, move_up(CURVE_LAYOUT["legend_top"])), **PAPER_LEGEND_SPACING)
    save(fig, name, output, paper=True)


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


def matched_budget_rows(data, *, leaves=False):
    methods = sorted(MATCHED_PAPER_ALGORITHMS, key=algorithm_order)
    budget_colors = ("#22AD91", "#F07867", "#9481F0")
    offsets = np.array([-.30, 0, .30])
    rows = np.arange(len(methods), dtype=float)
    boundary = methods.index("hopper")
    rows[boundary:] += .35
    leaf = MarkerPath(
        [(-.52, -.36), (-.35, .44), (.24, .10), (.57, .43),
         (.37, -.27), (-.08, -.52), (-.52, -.36), (-.52, -.36)],
        [MarkerPath.MOVETO, *([MarkerPath.CURVE4] * 6), MarkerPath.CLOSEPOLY],
    )

    fig, axes = plt.subplots(1, 4, figsize=(10.55, 4.05), sharey=True, layout="constrained")
    fig.get_layout_engine().set(w_pad=.065)
    for i, (ax, metric) in enumerate(zip(axes, PRIMARY, strict=True)):
        label, scale = COMPACT_LABELS[metric]
        if metric == "rare_preservation":
            label = "Rare-type preservation (%)"
        if metric == "median_ms":
            label = "Runtime (ms)"
            ax.set_xscale("log")
        else:
            ax.xaxis.set_major_locator(MaxNLocator(4))
        direction = "higher" if DIRECTIONS[metric] < 0 else "lower"
        panel_title(ax, i, f"{label}\n     ({direction} is better)", fontsize=9.5)
        values = data.pivot(index="algorithm", columns="budget", values=metric).loc[methods, list(BUDGETS)]
        for method, row in zip(methods, rows, strict=True):
            x = values.loc[method].to_numpy() * scale
            y = row + offsets
            ax.plot(x, y, color="black", linestyle=":", lw=.75, zorder=2)
            for value, position, shade in zip(x, y, budget_colors, strict=True):
                if is_beetle(method):
                    if leaves:
                        ax.plot(value, position, marker=leaf, markersize=15, linestyle="none",
                                markerfacecolor=shade, markeredgecolor="white", markeredgewidth=.45,
                                zorder=3)
                    scatter_algorithm(ax, value, position, method, color=color(method) if leaves else shade,
                                      s=(BEETLE_SIZE+2)**2, zorder=4)
                else:
                    ax.scatter(value, position, marker=marker(method), color=shade,
                               s=1.5 * (34 if marker(method) == "^" else (24 if marker(method) == "s" else 30)),
                               edgecolors="#252525", linewidths=.45, zorder=3)
        for separator in (boundary, methods.index("scValue")):
            ax.axhline((rows[separator - 1] + rows[separator]) / 2, color=".86", lw=.65)
        ax.grid(axis="x", color=".90", linewidth=.6)
        ax.set_axisbelow(True)
        ax.tick_params(axis="y", length=0, labelleft=i == 0, labelsize=9.5)
        ax.tick_params(axis="x", labelsize=9)
        ax.margins(x=.07)
    axes[0].set_yticks(rows, [display_name(method).removeprefix("CLUSTERFUCKS-") for method in methods])
    axes[0].set_ylim(rows[-1] + .58, -.58)
    handles = [Line2D([], [], color=shade, marker="o", linestyle="none", markersize=5.5,
                      markeredgecolor="#252525", markeredgewidth=.45, label=f"$k = {budget}$")
               for budget, shade in zip(BUDGETS, budget_colors, strict=True)]
    fig.legend(handles=handles, loc="outside upper center", ncol=len(BUDGETS),
               frameon=False, fontsize=9.5, **PAPER_LEGEND_SPACING)
    name = "optimized_matched_budget_rows_leaves" if leaves else "optimized_matched_budget_rows"
    save(fig, name, paper=True)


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


def pareto_panel(ax, rows, pair, methods, *, marker_scale=1):
    x, y = pair
    xlabel, xscale = LABELS[x]
    ylabel, yscale = LABELS[y]
    front = rows.loc[nondominated(costs(rows, pair))].sort_values(x)
    ax.plot(front[x] * xscale, front[y] * yscale, "--", color=".5", lw=1)
    for method in methods:
        row = rows.loc[method]
        scatter_algorithm(ax, row[x] * xscale, row[y] * yscale, method,
                          marker_scale=marker_scale, zorder=4 if method in front.index else 3)
    if x == "median_ms":
        ax.set_xscale("log")
    ax.set(xlabel=xlabel, ylabel=ylabel)
    ax.grid(alpha=.18)
    ax.set_axisbelow(True)


def aggregate_pareto(means, *, name="optimized_pareto_aggregate", output=OUT):
    methods = figure_methods(3, means.algorithm.unique())
    overall = means.groupby("algorithm")[list(PRIMARY)].mean().loc[methods]

    fig = paper_row(PARETO_LAYOUT)
    fig.get_layout_engine().set(w_pad=PARETO_LAYOUT["w_pad"])
    axes = fig.subplots(1, 4)
    for i, (ax, pair) in enumerate(zip(axes, PARETO_PAIRS, strict=True)):
        pareto_panel(ax, overall, pair, methods, marker_scale=PAPER_MARKER_SCALE)
        for setter, metric in zip((ax.set_xlabel, ax.set_ylabel), pair, strict=True):
            label = COMPACT_LABELS[metric][0]
            direction = "higher" if DIRECTIONS[metric] < 0 else "lower"
            setter(f"{label}\n({direction} is better)", fontsize=PAPER_FONT)
        ax.set_box_aspect(PARETO_LAYOUT["panel_aspect"])
        ax.tick_params(labelsize=PAPER_FONT)
        panel_title(ax, i, "", fontsize=PAPER_FONT)
    legend(fig, axes[0], columns=PAPER_ALGORITHM_LEGEND_COLUMNS, **PAPER_LEGEND_SPACING)
    save(fig, name, output, paper=True)


def pareto_by_budget(means, methods):
    metrics = list(PRIMARY)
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
    displayed = figure_methods(8, {method for _, _, methods in views for method in methods})
    runs = pd.read_csv(BIO / "placement_runs.csv")
    rng = np.random.default_rng(42)
    fig = paper_row(PLACEMENT_LAYOUT)
    fig.get_layout_engine().set(h_pad=PLACEMENT_LAYOUT["h_pad"])
    groups = fig.subfigures(1, 2)
    for i, (dataset, k, methods) in enumerate(views):
        group = groups[i]
        if set(methods).intersection(displayed):
            group.suptitle(f"{PANEL[dataset]}, $k={k}$", fontsize=PAPER_FONT)
        axes = group.subplots(1, 2)
        data = pd.read_csv(Path("saved_inputs/bio") / f"{dataset}_labels.csv")
        points = data[["x", "y"]].to_numpy()
        np.testing.assert_allclose(points, np.loadtxt(Path("saved_inputs/bio") / f"{dataset}.csv", delimiter=","))
        labels, types = pd.factorize(data.celltype, sort=True)
        rare = np.argsort(np.bincount(labels), kind="stable")[:2]
        subset = runs.loc[runs.dataset.eq(dataset) & runs.budget.eq(k) & runs.split.eq(0)]
        order = rng.permutation(len(data))
        for j, method in enumerate(methods):
            ax = axes[j]
            if method not in displayed:
                ax.set_axis_off()
                continue
            run, = list(subset.loc[subset.algorithm.eq(method)].itertuples())
            chosen = np.fromstring(run.representative_indices, sep="|", dtype=int)
            assert len(chosen) == k
            counts = np.bincount(labels[chosen], minlength=len(types))
            assert np.count_nonzero(counts) == run.lines_represented
            colors = np.full(len(types), "#bfc8cd")
            colors[counts == 0] = "#e9e9e9"
            colors[rare] = ["#0072b2", "#d55e00"]
            ax.scatter(*points[order].T, c=colors[labels[order]], s=PLACEMENT_POINT_AREA, lw=0, alpha=.7)
            for start, end, linestyle in ((0, int(run.native_k), "-"), (int(run.native_k), k, "--")):
                idx = chosen[start:end]
                ax.scatter(*points[idx].T, c=colors[labels[idx]], edgecolor=color(method), marker=marker(method),
                           s=PLACEMENT_REP_AREA * PAPER_MARKER_SCALE ** 2, linewidth=.65, linestyle=linestyle, zorder=3)
            panel_title(ax, 2 * i + j, method, fontsize=PAPER_FONT)
            ax.set_xlabel(f"{run.macro_recall:.1%} recall · {np.count_nonzero(counts)} types\n"
                          f"Rarest counts {counts[rare[0]]}, {counts[rare[1]]}", fontsize=PAPER_FONT)
            ax.set_box_aspect(PLACEMENT_LAYOUT["panel_aspect"])
            ax.set(aspect="equal", xticks=[], yticks=[])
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
    fig.legend(handles=handles, loc="outside lower center", ncol=PLACEMENT_LEGEND_COLUMNS,
               frameon=False, fontsize=PAPER_FONT, **PAPER_LEGEND_SPACING)
    save(fig, "population_placement", paper=True)


def matched_aggregate(means, methods):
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
    return aggregate


def fixed_radius():
    fixed = pd.read_csv(BIO / "fixed_embedding_means.csv")
    assert set(fixed.dataset) == set(PANEL) and set(fixed.d) == {.03, .06, .12}
    assert set(fixed.algorithm) == {"centroid", "hopper", "farthest", "CLUSTERFUCKS-AM",
                                    "CLUSTERFUCKS-AM-bio", "CLUSTERFUCKS-L", "CLUSTERFUCKS-W"}
    assert fixed.groupby(["d", "algorithm"]).dataset.nunique().eq(8).all()
    aggregate = fixed.groupby(["d", "algorithm"], as_index=False).mean(numeric_only=True)
    paper_curves(aggregate, ("k", "macro_recall", "median_ms", "hausdorff_distance"),
                 "d", "fixed_radius", 1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--aggregate-pareto-only", action="store_true")
    mode.add_argument("--horizontal-only", action="store_true", help="Render Figures 1, 2, 3, and 8")
    mode.add_argument("--figure", type=int, choices=FIGURE_ALGORITHMS, help="Render one paper figure")
    mode.add_argument("--matched-budget-rows", action="store_true", help="Render the row-based matched-budget alternative")
    args = parser.parse_args()
    plt.rcParams.update({"font.size": 9, "pdf.fonttype": 42, "axes.spines.top": False,
                         "axes.spines.right": False})
    OUT.mkdir(exist_ok=True)
    if args.matched_budget_rows:
        means = selected("setting_means")
        aggregate = matched_aggregate(means, method_order(means))
        matched_budget_rows(aggregate)
        matched_budget_rows(aggregate, leaves=True)
        return
    figures = (args.figure,) if args.figure else (3,) if args.aggregate_pareto_only else (1, 2, 3, 8)
    if 1 in figures:
        fixed_radius()
    if 2 in figures or 3 in figures:
        means = selected("setting_means")
        methods = method_order(means)
    if 2 in figures:
        aggregate = matched_aggregate(means, methods)
        paper_curves(aggregate, PRIMARY, "budget", "optimized_matched_budget", 2)
    if 3 in figures:
        aggregate_pareto(means)
    if 8 in figures:
        placements()
    if args.figure or args.aggregate_pareto_only or args.horizontal_only:
        return

    metric_grid(aggregate, ("accuracy", "gini"), "budget", "optimized_secondary_metrics")
    embedding_grids(means, methods)
    pareto_by_budget(means, methods)
    legacy_pareto(aggregate, methods)
    per_embedding_pareto(means, methods)
    plot_tradeoffs(means, methods, OPT, "selected_optimized_tradeoffs")
    dominance(methods)
    plot_membership(selected("frontier_counts"), methods, 24, OPT, "selected_optimized_frontiers")
    rates = selected("cf_rates").assign(protocol="optimized").rename(columns={"objective": "objectives"})
    plot_family_rates(rates, output=OPT, stem="selected_optimized_cf_rates")
    plot_severity(selected("severity_summary").assign(protocol="optimized"),
                  output=OPT, stem="selected_optimized_cf_severity")


if __name__ == "__main__":
    main()
