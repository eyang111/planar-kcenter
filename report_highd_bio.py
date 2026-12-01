"""Report matched PBMC3k PCA results from the saved runs."""
import argparse
from pathlib import Path
from string import ascii_lowercase

import numpy as np
import pandas as pd
from matplotlib.ticker import MaxNLocator, NullFormatter, NullLocator

from benchmark_highd_bio import BUDGETS, MATCHED_DIMENSIONS as DIMENSIONS, SMALL_50D_BUDGET
from plot_highd import plt
from plot_labels import algorithm_legend, BEETLE_SIZE, is_beetle, plot_algorithm, scatter_algorithm
from plot_labels import algorithm_order, color, display_name, line_style, marker
from report_bio_cf_rates import FAMILY, LOG_METRICS, log_severity, severity_summary
from report_bio_multiobjective import DIRECTIONS, OBJECTIVES, costs


OUTPUT = Path("results/highd_bio")
SETTING = ["D", "budget"]
PCA_CLUSTERFUCKS = ("CLUSTERFUCKS-L-pc", "CLUSTERFUCKS-AM-pc", "CLUSTERFUCKS-W-pc",
                    "CLUSTERFUCKS-W11-pc", "CLUSTERFUCKS-W-pc-best4")
METHODS = (*PCA_CLUSTERFUCKS, "centroid-pc", "centroid-pc-best4",
           "hopper", "treehopper", "scValue", "uniform-sample")
METRICS = ("hausdorff_distance", "median_ms", "macro_recall", "rare_preservation", "accuracy")
PLOT_METRICS = METRICS[:4]
PAPER_METHODS = ("CLUSTERFUCKS-AM-pc", "CLUSTERFUCKS-L-pc", "CLUSTERFUCKS-W-pc",
                 "centroid-pc", "hopper", "scValue")
BUDGETS_50D = (SMALL_50D_BUDGET, *BUDGETS)


def load_means(dimensions=DIMENSIONS, budgets=BUDGETS):
    runs = pd.read_csv(OUTPUT / "pbmc3k_transductive.csv", float_precision="round_trip")
    runs = runs.loc[runs.protocol.eq("transductive") & runs.dataset.eq("pbmc3k_pca")
                    & runs.D.isin(dimensions) & runs.budget.isin(budgets)]
    runs = runs.rename(columns={"hausdorff": "hausdorff_distance", "rare_kept": "rare_preservation"})
    keys = [*SETTING, "split", "algorithm"]
    expected = pd.MultiIndex.from_product([dimensions, budgets, range(10), METHODS], names=keys)
    if not pd.MultiIndex.from_frame(runs[keys]).sort_values().equals(expected.sort_values()):
        raise ValueError("Expected one row per dimension, budget, split, and algorithm")
    if not runs.status.eq("ok").all() or not np.isfinite(runs[list(METRICS)]).all().all():
        raise ValueError("Invalid sketch or metric in the saved PBMC3k results")
    runs = runs.assign(top_up_k=runs.budget - runs.native_k)
    return runs.groupby([*SETTING, "algorithm"], as_index=False)[[*METRICS, "native_k", "top_up_k"]].mean()


def comparisons(means):
    objective_sets = {name: metrics for name, metrics in OBJECTIVES.items()
                      if set(metrics).issubset(METRICS)}
    variants = [name for name in METHODS if name.startswith("CLUSTERFUCKS-")]
    subjects = {name: [name] for name in (*variants, "centroid-pc", "centroid-pc-best4")}
    subjects[FAMILY] = variants
    dominance, severity = [], []
    for (dimension, budget), group in means.groupby(SETTING):
        rows = group.set_index("algorithm")
        for algorithm, members in subjects.items():
            for baseline in METHODS:
                if baseline in members:
                    continue
                keys = dict(D=dimension, budget=budget, algorithm=algorithm, baseline=baseline)
                for name, metrics in objective_sets.items():
                    values = costs(rows.loc[members], metrics)
                    reference = costs(rows.loc[[baseline]], metrics)[0]
                    wins = (values <= reference).all(axis=1) & (values < reference).any(axis=1)
                    dominance.append(dict(**keys, objectives=name, dominates=wins.any()))
                for metric in METRICS:
                    direction = DIRECTIONS[metric]
                    best = (rows.loc[members, metric] * direction).idxmin()
                    value, reference = rows.at[best, metric], rows.at[baseline, metric]
                    difference = (reference - value) * direction
                    logarithmic = metric in LOG_METRICS
                    severity.append(dict(
                        **keys, protocol="transductive", metric=metric,
                        unit="log2_factor" if logarithmic else "percentage_points",
                        family_best_variant=best if algorithm == FAMILY else "",
                        algorithm_value=value, baseline_value=reference,
                        severity=log_severity(reference, value) if logarithmic else 100 * difference,
                        outcome="win" if difference > 0 else "loss" if difference < 0 else "tie",
                    ))
    return pd.DataFrame(dominance), pd.DataFrame(severity)


def save_figure(fig, stem):
    with plt.rc_context({"pdf.fonttype": 42}):
        for extension in ("png", "pdf"):
            fig.savefig(OUTPUT / f"{stem}.{extension}", dpi=300)
    plt.close(fig)


def plot_dimensions(means):
    labels = ("Hausdorff distance", "Construction time (ms)",
              "Held-out macro recall (%)", "Rare-type preservation (%)")
    fig = plt.figure(figsize=(10.8, 9.7), layout="constrained")
    grid = fig.add_gridspec(2, 1, height_ratios=[0.55, 8.8])
    legend_ax = fig.add_subplot(grid[0])
    legend_ax.set_axis_off()
    axes = grid[1].subgridspec(4, 3).subplots(sharex=True, sharey="row")
    fig.suptitle("Matched-budget sketching on PBMC3k PCA", fontsize=15, fontweight="normal")
    for row, (metric, label) in enumerate(zip(PLOT_METRICS, labels, strict=True)):
        percentage = metric in ("macro_recall", "rare_preservation")
        for column, budget in enumerate(BUDGETS):
            ax = axes[row, column]
            for method in sorted(METHODS, key=algorithm_order):
                values = means.loc[means.budget.eq(budget) & means.algorithm.eq(method)]
                plot_algorithm(ax, values.D, values[metric] * (100 if percentage else 1), method,
                        linewidth=1.7, label=display_name(method))
            ax.grid(alpha=0.25)
            if metric == "median_ms":
                ax.set_yscale("log")
            if metric == "rare_preservation":
                ax.set_ylim(0, 105)
                ax.set_yticks([0, 25, 50, 75, 100])
                ax.axhline(100, color="0.65", linestyle=":", linewidth=0.8, zorder=0)
            if column == 0:
                ax.set_ylabel(label)
            if row == 0:
                ax.set_title(f"k = {budget}", fontsize=11)
            ax.set_xscale("log")
            ax.set_xticks(DIMENSIONS, [str(dimension) for dimension in DIMENSIONS])
            ax.xaxis.set_minor_locator(plt.NullLocator())

    fig.supxlabel("PCA dimension D", fontsize=10)
    handles, legend = axes[0, 0].get_legend_handles_labels()
    family_size = len(PCA_CLUSTERFUCKS)
    family_legend = algorithm_legend(legend_ax, handles[:family_size], legend[:family_size], sort=False,
                                     loc="center", bbox_to_anchor=(0.5, 0.75),
                                     ncol=family_size, fontsize=8, frameon=False)
    legend_ax.add_artist(family_legend)
    algorithm_legend(legend_ax, handles[family_size:], legend[family_size:], sort=False,
                     loc="center", bbox_to_anchor=(0.5, 0.25),
                     ncol=len(METHODS) - family_size, fontsize=8, frameon=False)
    for extension in ("png", "pdf"):
        fig.savefig(OUTPUT / f"pbmc3k_matched_dimensions.{extension}", dpi=180)
    plt.close(fig)


def plot_paper_dimensions(means):
    labels = ("Hausdorff distance\n/ Hopper", "Construction runtime\n/ Hopper",
              "Held-out macro\nrecall (%)", "Rare-type\npreservation (%)")
    values = means.loc[:, list(PLOT_METRICS)].copy()
    for metric in PLOT_METRICS[:2]:
        hopper = values[metric].xs("hopper", level="algorithm")
        values[metric] = values[metric].div(hopper)

    fig, axes = plt.subplots(4, 3, figsize=(8.3, 8), sharex=True, sharey="row",
                             layout="constrained")
    for column, budget in enumerate(BUDGETS):
        budget_values = values.xs(budget, level="budget")
        axes[0, column].set_title(f"$k = {budget}$", fontsize=11)
        for row, (metric, label) in enumerate(zip(PLOT_METRICS, labels, strict=True)):
            ax = axes[row, column]
            panel = ascii_lowercase[row * len(BUDGETS) + column]
            ax.set_title(f"({panel})", loc="left", fontsize=9)
            scale = 100 if metric in PLOT_METRICS[2:] else 1
            for method in sorted(PAPER_METHODS, key=algorithm_order):
                series = budget_values[metric].xs(method, level="algorithm").reindex(DIMENSIONS)
                plot_algorithm(ax, series.index, scale * series, method, label=display_name(method),
                        linewidth=1.9 if method == "CLUSTERFUCKS-AM-pc" else 1.45)

            if column == 0:
                ax.set_ylabel(label, fontsize=9)
            ax.set_xscale("log")
            ax.set_xticks(DIMENSIONS, [str(dimension) for dimension in DIMENSIONS])
            ax.xaxis.set_minor_locator(NullLocator())
            ax.tick_params(labelsize=8.5)
            ax.grid(axis="y", color="0.9", linewidth=0.6)
            ax.set_axisbelow(True)
            if metric in PLOT_METRICS[:2]:
                ax.set_yscale("log")
                ax.axhline(1, color="0.68", linewidth=0.8, linestyle="--", zorder=1)
            if metric == "hausdorff_distance":
                ax.set_yticks([1, 2, 4, 8], ["1", "2", "4", "8"])
                ax.yaxis.set_minor_formatter(NullFormatter())
            elif metric == "rare_preservation":
                ax.set_ylim(-3, 104)
                ax.set_yticks([0, 25, 50, 75, 100])

    fig.supxlabel("PCA dimension $D$", fontsize=10)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    algorithm_legend(fig, handles, labels, sort=False, loc="outside upper center", ncol=3, fontsize=8, frameon=False)
    save_figure(fig, "pbmc3k_paper_dimensions")


def plot_legacy_dimensions(means):
    titles = ("Hausdorff distance relative to Hopper\n(lower is better)",
              "Construction runtime relative to Hopper\n(lower is better)",
              "Held-out macro recall (%)\n(higher is better)",
              "Rare-type preservation (%)\n(higher is better)")
    values = means.xs(64, level="budget").loc[:, list(PLOT_METRICS)].copy()
    for metric in PLOT_METRICS[:2]:
        values[metric] = values[metric].div(values[metric].xs("hopper", level="algorithm"), level="D")

    fig = plt.figure(figsize=(8.0, 5.9), layout="constrained")
    grid = fig.add_gridspec(2, 1, height_ratios=[0.50, 4.95])
    legend_ax = fig.add_subplot(grid[0])
    legend_ax.set_axis_off()
    axes = grid[1].subgridspec(2, 2).subplots(sharex=True)
    fig.suptitle("Effect of dimensionality on biological sketching · k = 64", fontsize=13)

    for ax, metric, title in zip(axes.flat, PLOT_METRICS, titles, strict=True):
        for method in PAPER_METHODS:
            series = values[metric].xs(method, level="algorithm").reindex(DIMENSIONS)
            scale = 100 if metric in PLOT_METRICS[2:] else 1
            plot_algorithm(ax, series.index, scale * series, method, label=display_name(method),
                    linewidth=1.9 if method == "CLUSTERFUCKS-AM-pc" else 1.45)

        ax.set_title(title, fontsize=9.5, pad=6)
        ax.set_xscale("log")
        ax.set_xticks(DIMENSIONS, [str(dimension) for dimension in DIMENSIONS])
        ax.xaxis.set_minor_locator(NullLocator())
        ax.tick_params(labelsize=8.5)
        ax.grid(axis="y", color="0.9", linewidth=0.6)
        ax.set_axisbelow(True)
        if metric in PLOT_METRICS[:2]:
            ax.set_yscale("log")
            ax.axhline(1, color="0.68", linewidth=0.8, linestyle="--", zorder=1)
        if metric == "hausdorff_distance":
            ax.set_yticks([1, 2, 3], ["1", "2", "3"])
            ax.yaxis.set_minor_formatter(NullFormatter())
        elif metric == "rare_preservation":
            ax.set_ylim(-3, 104)
            ax.set_yticks([0, 25, 50, 75, 100])

    fig.supxlabel("PCA dimension D", fontsize=9)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    algorithm_legend(legend_ax, handles, labels, loc="center", ncol=3, fontsize=8, frameon=False)
    save_figure(fig, "pbmc3k_paper_dimensions_k64")


def hausdorff_ranges(values):
    distances = values["hausdorff_distance"]
    geometric = distances[distances.index.get_level_values("algorithm") != "scValue"]
    ordered = np.unique(distances)
    gaps = np.diff(ordered)
    span = np.ptp(ordered)
    candidates = np.flatnonzero((ordered[:-1] >= geometric.max()) & (gaps > 0.08 * span))
    if not len(candidates):
        return None
    gap = candidates[0]
    left_pad = max(0.003, 0.15 * (ordered[gap] - ordered[0]))
    right_pad = max(0.003, 0.09 * (ordered[-1] - ordered[gap + 1]))
    return ((ordered[0] - left_pad, ordered[gap] + min(left_pad, gaps[gap] / 4)),
            (ordered[gap + 1] - min(right_pad, gaps[gap] / 4), ordered[-1] + right_pad))


def budget_marker(ax, x, y, method, budget_color, *, inset=False):
    if is_beetle(method):
        ax.scatter(x, y, s=BEETLE_SIZE**2, facecolors="none", edgecolors=budget_color,
                   linewidths=.65, zorder=3)
        scatter_algorithm(ax, x, y, method, label="_nolegend_", zorder=4)
    elif inset:
        ax.scatter(x, y, s=9, marker=marker(method), color=budget_color)
    else:
        ax.scatter(x, y, s=30 if marker(method) == "^" else 24, marker=marker(method),
                   color=budget_color, edgecolors="white", linewidths=.5, zorder=3)


def plot_paper_50d(means):
    titles = ("Hausdorff distance\n(lower is better)",
              "Construction runtime (ms)\n(lower is better)",
              "Held-out macro recall (%)\n(higher is better)",
              "Rare-type preservation (%)\n(higher is better)")
    methods = sorted((method for method in METHODS if method != "uniform-sample"), key=algorithm_order)
    values = means.xs(50, level="D")
    values = values.loc[values.index.get_level_values("algorithm").isin(methods)]
    rows = np.arange(len(methods), dtype=float)
    group_boundaries = (len(PCA_CLUSTERFUCKS), len(PCA_CLUSTERFUCKS) + 2)
    for boundary in group_boundaries:
        rows[boundary:] += 0.35
    budget_colors = ("#00876C", "#0072B2", "#D55E00", "#7B3F98")
    offsets = np.array([-0.27, -0.09, 0.09, 0.27])
    ranges = hausdorff_ranges(values)

    fig = plt.figure(figsize=(11.6, 5.2), layout="constrained")
    grid = fig.add_gridspec(3, 1, height_ratios=[0.24, 0.30, 4.15])
    subtitle = fig.add_subplot(grid[0])
    subtitle.set_axis_off()
    subtitle.text(0.5, 0.45, "PBMC3k PCA · Mean over 10 matched splits.", ha="center", va="center",
                  fontsize=9, color="0.35")
    legend_ax = fig.add_subplot(grid[1])
    legend_ax.set_axis_off()
    if ranges:
        panels = grid[2].subgridspec(1, 5, width_ratios=[1.15, 0.60, 1, 1, 1])
        left = fig.add_subplot(panels[0])
        right = fig.add_subplot(panels[1], sharey=left)
        distance_axes = (left, right)
    else:
        panels = grid[2].subgridspec(1, 4, width_ratios=[1.45, 1, 1, 1])
        left = fig.add_subplot(panels[0])
        distance_axes = (left,)
    axes = [left, *(fig.add_subplot(panel, sharey=left) for panel in list(panels)[len(distance_axes):])]
    fig.suptitle("Matched-budget sketching at 50D", fontsize=13)

    for main_ax, metric, title in zip(axes, PLOT_METRICS, titles, strict=True):
        scale = 100 if metric in PLOT_METRICS[2:] else 1
        matrix = scale * values[metric].unstack("budget").reindex(index=methods, columns=BUDGETS_50D).to_numpy()
        metric_axes = distance_axes if metric == "hausdorff_distance" else (main_ax,)
        metric_ranges = ranges if len(metric_axes) == 2 else (None,)
        main_ax.set_title(title, fontsize=9, pad=8, x=0.78 if len(metric_axes) == 2 else 0.5)
        for ax, span in zip(metric_axes, metric_ranges, strict=True):
            visible = (matrix >= span[0]) & (matrix <= span[1]) if span else np.ones(matrix.shape, dtype=bool)
            for method, row, distances, shown in zip(methods, rows, matrix, visible, strict=True):
                # NaNs disconnect consecutive budgets that fall in different segments.
                ax.plot(np.where(shown, distances, np.nan), row + offsets, color=color(method),
                        linestyle=line_style(method), linewidth=0.75, zorder=2)
            for column, budget_color in enumerate(budget_colors):
                for i, method in enumerate(methods):
                    if visible[i, column]:
                        budget_marker(ax, matrix[i, column], rows[i] + offsets[column],
                                      method, budget_color)


            for boundary in group_boundaries:
                ax.axhline((rows[boundary - 1] + rows[boundary]) / 2, color="0.86", linewidth=0.65)
            ax.grid(axis="x", color="0.91", linewidth=0.6)
            ax.set_axisbelow(True)
            ax.tick_params(axis="y", length=0, labelsize=8.5, labelleft=ax is left)
            ax.tick_params(axis="x", labelsize=8.5)
            if span:
                ax.set_xlim(span)
                ax.xaxis.set_major_locator(MaxNLocator(3, min_n_ticks=2))
            elif metric == "median_ms":
                ax.set_xscale("log")
            elif metric == "macro_recall":
                ax.set_xticks([40, 60, 80, 100])
                ax.set_xlim(min(38, matrix.min() - 3), 103)
            elif metric == "rare_preservation":
                ax.set_xticks([0, 25, 50, 75, 100])
                ax.set_xlim(-4, 105)

    if ranges:
        left.spines["right"].set_visible(False)
        right.spines["left"].set_visible(False)
        for ax, x in ((left, 1), (right, 0)):
            ax.plot([x, x], [0, 1], transform=ax.transAxes, marker=[(-1, -0.65), (1, 0.65)],
                    linestyle="none", color="0.28", markersize=5, clip_on=False, zorder=5)
    else:
        # Keep the complete axis and magnify the geometric range in an inset.
        geometric = values.loc[values.index.get_level_values("algorithm") != "scValue", "hausdorff_distance"]
        zoom = left.inset_axes([0.46, 0.65, 0.49, 0.28], facecolor="white")
        for budget, budget_color, offset in zip(BUDGETS_50D, budget_colors, offsets, strict=True):
            distances = values["hausdorff_distance"].xs(budget).reindex(methods)
            for method, distance, row in zip(methods, distances, rows, strict=True):
                budget_marker(zoom, distance, row + offset, method, budget_color, inset=True)
        zoom.xaxis.set_major_locator(MaxNLocator(3))
        zoom.tick_params(axis="x", labelsize=6)
        zoom.title.set_fontsize(7)
    left.set_yticks(rows, [display_name(method) for method in methods])
    left.set_ylim(rows[-1] + 0.66, -0.66)
    handles = [plt.Line2D([], [], color=budget_color, marker="o", linestyle="none",
                          markersize=4.5, label=f"k = {budget}")
               for budget, budget_color in zip(BUDGETS_50D, budget_colors, strict=True)]
    legend_ax.legend(handles=handles, loc="center", ncol=4, fontsize=8.5, frameon=False)
    save_figure(fig, "pbmc3k_paper_budgets_50d")


def write_comparisons(means, stem):
    dominance, details = comparisons(means)
    n_settings = len(means[SETTING].drop_duplicates())
    rates = (dominance.groupby(["algorithm", "baseline", "objectives"], as_index=False)
             .agg(dominance_count=("dominates", "sum"), settings=("dominates", "size")))
    if not rates.settings.eq(n_settings).all():
        raise ValueError("Incomplete pairwise settings")
    rates["cf_rate"] = rates.dominance_count / n_settings
    rates["cf_percent"] = 100 * rates.cf_rate
    rates.to_csv(OUTPUT / f"{stem}_clusterfuck_rates.csv", index=False)
    details.to_csv(OUTPUT / f"{stem}_clusterfuck_severity_by_setting.csv", index=False)
    summary = pd.DataFrame(severity_summary(details, n_settings, SETTING))
    summary.to_csv(OUTPUT / f"{stem}_clusterfuck_metric_summary.csv", index=False, na_rep="undefined")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--paper-figures", action="store_true", help="plot only from saved measurements")
    parser.add_argument("--50d-analysis", dest="analysis_50d", action="store_true", help="report the four 50D budgets")
    parser.add_argument("--supplementary-figure", action="store_true",
                        help="plot the eleven-algorithm dimensional comparison from saved means")
    args = parser.parse_args()
    if args.supplementary_figure:
        plot_dimensions(pd.read_csv(OUTPUT / "pbmc3k_matched_setting_means.csv"))
        return
    if args.paper_figures or args.analysis_50d:
        means_50d = load_means((50,), BUDGETS_50D)
        if args.paper_figures:
            means = load_means().set_index([*SETTING, "algorithm"])
            plot_paper_dimensions(means)
            plot_legacy_dimensions(means)
            plot_paper_50d(means_50d.set_index([*SETTING, "algorithm"]))
        if args.analysis_50d:
            means_50d.to_csv(OUTPUT / "pbmc3k_50d_setting_means.csv", index=False)
            write_comparisons(means_50d, "pbmc3k_50d")
        return

    means = load_means()
    means.to_csv(OUTPUT / "pbmc3k_matched_setting_means.csv", index=False)
    write_comparisons(means, "pbmc3k")
    plot_dimensions(means)


if __name__ == "__main__":
    main()
