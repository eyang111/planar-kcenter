"""Summarize the verified planar sketching runs without rerunning selection."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from plot_labels import algorithm_legend, plot_algorithm
from plot_labels import display_name
from plot_bio_panel import nondominated
from plot_labels import canonical_name, read_csv, AM, AM_BIO


PANEL = Path("results/bio_panel/scvalue/rerun")
OUTPUT = PANEL / "multiobjective"
PROTOCOLS = ("coarse", "adaptive", "optimized")
BASELINES = ("hopper", "treehopper", "scValue")
SETTING = ["dataset", "budget"]
DIRECTIONS = dict(hausdorff_distance=1, median_ms=1, macro_recall=-1,
                  gini=1, rare_preservation=-1, accuracy=-1)
OBJECTIVES = {
    "hausdorff_runtime": ("hausdorff_distance", "median_ms"),
    "recall_runtime": ("macro_recall", "median_ms"),
    "hausdorff_recall": ("hausdorff_distance", "macro_recall"),
    "primary_three": ("hausdorff_distance", "median_ms", "macro_recall"),
    "gini_runtime": ("gini", "median_ms"),
    "rare_runtime": ("rare_preservation", "median_ms"),
    "all_six": tuple(DIRECTIONS),
}
SHORT_LABELS = ["Hausdorff\n+ time", "Recall\n+ time", "Hausdorff\n+ recall", "Primary\nthree",
                "Gini\n+ time", "Rare types\n+ time", "All six"]
AXIS_LABELS = {"hausdorff_distance": "Hausdorff distance (lower is better)",
               "median_ms": "Construction time (ms, lower is better)",
               "macro_recall": "Macro recall (%) (higher is better)"}


def setting_means(panel):
    raw = read_csv(PANEL / "evaluated_runs.csv", float_precision="round_trip")
    source_keys = SETTING + ["split", "algorithm"]
    methods = panel["algorithms"] + ["scValue"]
    matched = raw.loc[raw.regime.eq("matched-k") & raw.budget.isin(panel["budgets"])
                      & raw.algorithm.isin(methods)]
    scvalue = matched[matched.protocol.eq("scValue")]
    expected = pd.MultiIndex.from_product(
        [panel["datasets"], panel["budgets"], range(panel["splits"]), methods], names=source_keys)
    for protocol in PROTOCOLS:
        source = pd.concat([matched[matched.protocol.eq(protocol)], scvalue], ignore_index=True)
        if not pd.MultiIndex.from_frame(source[source_keys]).sort_values().equals(expected.sort_values()):
            raise ValueError(f"Incomplete or duplicate split records for {protocol}")
        if not source.k.eq(source.budget).all() or not np.isfinite(source[list(DIRECTIONS)]).all().all():
            raise ValueError(f"Invalid matched sketches or objective values for {protocol}")
        yield protocol, source.groupby(SETTING + ["algorithm"], as_index=False)[list(DIRECTIONS)].mean()


def costs(rows, objectives):
    return rows[list(objectives)].to_numpy() * [DIRECTIONS[objective] for objective in objectives]


def compare_settings(protocol, means):
    frontiers = []
    pairs = []
    for _, group in means.groupby(SETTING, sort=False):
        keys = group[SETTING + ["algorithm"]]
        flags = {name: nondominated(costs(group, metrics)) for name, metrics in OBJECTIVES.items()}
        frontiers.append(keys.assign(protocol=protocol, **flags))
        primary = OBJECTIVES["primary_three"]
        values = costs(group, primary)
        for baseline in BASELINES:
            other = group[group.algorithm.eq(baseline)]
            reference = costs(other, primary)[0]
            win = (values <= reference).all(axis=1) & (values < reference).any(axis=1)
            loss = (values >= reference).all(axis=1) & (values > reference).any(axis=1)
            pairs.append(keys.assign(protocol=protocol, baseline=baseline, dominates=win,
                                      dominated=loss))
    return pd.concat(frontiers), pd.concat(pairs)


def correlations(protocol, means):
    rows = []
    for label, subset in (("all_methods", means), ("label_free", means[means.algorithm.ne("scValue")])):
        # Remove the mean of the algorithm values within each embedding-budget setting.
        residuals = subset[list(DIRECTIONS)] - subset.groupby(SETTING)[list(DIRECTIONS)].transform("mean")
        for first, second in (("hausdorff_distance", "macro_recall"), ("gini", "rare_preservation")):
            rows.append(dict(protocol=protocol, methods=label, first=first, second=second,
                             pearson_r=residuals[first].corr(residuals[second]),
                             settings=subset[SETTING].drop_duplicates().shape[0], observations=len(subset)))
    return rows


def scvalue_tradeoffs(protocol, means):
    wide = means.pivot(index=SETTING, columns="algorithm", values=list(DIRECTIONS))
    return pd.concat([
        pd.DataFrame({
            "protocol": protocol, "reference": method,
            "recall_gain_pp": 100 * (wide.macro_recall.scValue - wide.macro_recall[method]),
            "runtime_ratio": wide.median_ms.scValue / wide.median_ms[method],
            "hausdorff_ratio": wide.hausdorff_distance.scValue / wide.hausdorff_distance[method],
        }).reset_index()
        for method in ("CLUSTERFUCKS-L", AM, AM_BIO, "hopper", "treehopper")
    ], ignore_index=True)


def save(fig, stem, output=OUTPUT):
    for suffix in ("png", "pdf"):
        fig.savefig(output / f"{stem}.{suffix}", dpi=170)
    plt.close(fig)


def plot_tradeoffs(means, methods, output=OUTPUT, stem="primary_tradeoffs"):
    aggregate = means.groupby("algorithm")[list(DIRECTIONS)].mean().reindex(methods)
    fig, axes = plt.subplots(1, 3, figsize=(12, 4.4), layout="constrained")
    legend = {}
    for ax, objectives in zip(axes, list(OBJECTIVES.values())[:3], strict=True):
        x, y = objectives
        frontier = aggregate.loc[nondominated(costs(aggregate, objectives))].sort_values(x)
        x_scale = 100 if x == "macro_recall" else 1
        y_scale = 100 if y == "macro_recall" else 1
        ax.plot(x_scale * frontier[x], y_scale * frontier[y], color="0.45", linewidth=1)
        for method, values in aggregate.iterrows():
            artist = plot_algorithm(ax, x_scale * values[x], y_scale * values[y], method,
                                    linestyle="none", zorder=3)
            legend.setdefault(display_name(method), artist)
        ax.set(xlabel=AXIS_LABELS[x], ylabel=AXIS_LABELS[y])
        if x == "median_ms":
            ax.set_xscale("log")
        if y == "median_ms":
            ax.set_yscale("log")
        ax.grid(alpha=0.2)
    fig.suptitle("Optimized protocol · means across 24 settings\nLines connect the frontiers of the displayed means")
    algorithm_legend(fig, legend.values(), legend.keys(), loc="outside lower center", ncol=5, fontsize=8)
    save(fig, stem, output)


def plot_membership(counts, methods, n_settings, output=OUTPUT, stem="frontier_membership"):
    matrix = counts.set_index("algorithm").loc[methods, list(OBJECTIVES)].to_numpy()
    fig, ax = plt.subplots(figsize=(9, 5.4), layout="constrained")
    heat = ax.pcolormesh(matrix, cmap="Blues", vmin=0, vmax=n_settings)
    ax.set_xticks(np.arange(len(SHORT_LABELS)) + 0.5, SHORT_LABELS)
    ax.set_yticks(np.arange(len(methods)) + 0.5, [display_name(method) for method in methods])
    ax.invert_yaxis()
    for (i, j), count in np.ndenumerate(matrix):
        ax.text(j + 0.5, i + 0.5, f"{count}/{n_settings}", ha="center", va="center",
                color="white" if count > 0.6 * n_settings else "#181818", fontsize=9)
    ax.set_title("Optimized protocol · per-setting Pareto frontier membership")
    colorbar = fig.colorbar(heat, ax=ax, label="Settings on frontier")
    colorbar.solids.set_rasterized(False)
    save(fig, stem, output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plots-only", action="store_true")
    args = parser.parse_args()
    panel = json.loads(Path("config.json").read_text())["suite"]["bio_panel"]
    methods = panel["algorithms"] + ["scValue"]
    OUTPUT.mkdir(parents=True, exist_ok=True)
    if args.plots_only:
        settings = read_csv(OUTPUT / "per_setting.csv").query("protocol == 'optimized'")
        counts = read_csv(OUTPUT / "frontier_counts.csv").query("protocol == 'optimized'")
        plot_tradeoffs(settings, methods)
        plot_membership(counts, methods, len(panel["datasets"]) * len(panel["budgets"]))
        return
    frontiers, pairs, correlation_rows, tradeoffs = [], [], [], []
    for protocol, means in setting_means(panel):
        membership, comparisons = compare_settings(protocol, means)
        frontiers.append(means.merge(membership, on=SETTING + ["algorithm"], validate="one_to_one"))
        pairs.append(comparisons)
        correlation_rows.extend(correlations(protocol, means))
        tradeoffs.append(scvalue_tradeoffs(protocol, means))
    settings = pd.concat(frontiers, ignore_index=True)
    settings.to_csv(OUTPUT / "per_setting.csv", index=False)
    counts = settings.groupby(["protocol", "algorithm"], as_index=False)[list(OBJECTIVES)].sum()
    counts.to_csv(OUTPUT / "frontier_counts.csv", index=False)
    pairs = pd.concat(pairs, ignore_index=True)
    pairs.to_csv(OUTPUT / "primary_dominance_by_setting.csv", index=False)
    pairs.groupby(["protocol", "algorithm", "baseline"], as_index=False).agg(
        dominates=("dominates", "sum"), dominated=("dominated", "sum"),
        settings=("dominates", "size")).to_csv(OUTPUT / "primary_dominance_counts.csv", index=False)
    pd.DataFrame(correlation_rows).to_csv(OUTPUT / "conditional_correlations.csv", index=False)
    pd.concat(tradeoffs, ignore_index=True).to_csv(OUTPUT / "scvalue_tradeoffs.csv", index=False)
    plot_tradeoffs(settings[settings.protocol.eq("optimized")], methods)
    plot_membership(counts[counts.protocol.eq("optimized")], methods,
                    len(panel["datasets"]) * len(panel["budgets"]))


if __name__ == "__main__":
    main()
