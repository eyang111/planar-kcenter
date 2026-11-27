"""Compute empirical clusterfuck rates and severity from the verified single-cell panel."""
import argparse
import json
import numpy as np
import pandas as pd
from matplotlib import pyplot as plt
from matplotlib.ticker import PercentFormatter

from report_bio_multiobjective import BASELINES, DIRECTIONS, OBJECTIVES, OUTPUT, PANEL, SETTING, costs, save, setting_means


COMPARATORS = (*BASELINES, "centroid", "centroid-best4")
FAMILY = "CLUSTERFUCKS family"


def dominance_rows(panel):
    variants = [name for name in panel["algorithms"] if name.startswith("CLUSTERFUCKS-")]
    for protocol, means in setting_means(panel):
        for _, group in means.groupby(SETTING, sort=False):
            family = group[group.algorithm.isin(variants)]
            keys = family[SETTING + ["algorithm"]]
            for comparator in COMPARATORS:
                baseline = group[group.algorithm.eq(comparator)]
                for label, objectives in OBJECTIVES.items():
                    values = costs(family, objectives)
                    reference = costs(baseline, objectives)[0]
                    wins = (values <= reference).all(axis=1) & (values < reference).any(axis=1)
                    yield keys.assign(protocol=protocol, baseline=comparator, objectives=label,
                                      dominates=wins)


def verify(individual):
    keys = ["protocol", *SETTING, "algorithm", "baseline"]
    saved = pd.read_csv(OUTPUT / "primary_dominance_by_setting.csv").set_index(keys).sort_index()
    primary = individual[individual.objectives.eq("primary_three") & individual.baseline.isin(BASELINES)]
    original = saved.loc[saved.index.get_level_values("algorithm").str.startswith("CLUSTERFUCKS-"),
                         "dominates"]
    pd.testing.assert_series_equal(primary.set_index(keys).dominates.sort_index(), original)

    keys = ["protocol", "budget", "algorithm"]
    saved = pd.read_csv(PANEL / "dominance_counts.csv").set_index(keys).sort_index()
    for objective, column in (
        ("hausdorff_runtime", "hausdorff_runtime_baseline_dominates"),
        ("primary_three", "coverage_recall_runtime_baseline_dominates"),
        ("gini_runtime", "gini_runtime_baseline_dominates"),
    ):
        pair = individual[individual.objectives.eq(objective) & individual.baseline.eq("scValue")]
        counts = pair.groupby(keys).dominates.sum()
        pd.testing.assert_series_equal(counts, saved.loc[counts.index, column], check_names=False)


def describe_colorbar(colorbar, labels):
    for value, label in labels:
        colorbar.ax.annotate(label, xy=(value, 0), xycoords=colorbar.ax.get_xaxis_transform(),
                             xytext=(0, -22), textcoords="offset points", ha="center",
                             va="top", fontsize=9, annotation_clip=False)


def plot_family_rates():
    rates = pd.read_csv(OUTPUT / "clusterfuck_rates.csv", float_precision="round_trip")
    rows = rates[rates.protocol.eq("optimized") & rates.algorithm.eq(FAMILY)]
    order = ["hopper", "treehopper", "scValue", "centroid", "centroid-best4"]
    values = rows.pivot(index="baseline", columns="objectives", values="cf_percent")
    values = values.reindex(index=order, columns=list(OBJECTIVES)).to_numpy()
    if len(rows) != values.size or not rows.settings.eq(24).all() or pd.isna(values).any():
        raise ValueError("Expected family-wise rates for the complete 24-setting panel")

    fig, ax = plt.subplots(figsize=(7.4, 4.2))
    fig.subplots_adjust(left=0.20, right=0.96, bottom=0.32, top=0.77)
    fig.suptitle("Family-wise clusterfuck rates", y=0.96, fontsize=16, fontweight="semibold")
    fig.text(0.5, 0.855, "Optimized protocol · 24 embedding–budget settings",
             ha="center", color="#384860", fontsize=10)
    heat = ax.pcolormesh(values, cmap="Blues", vmin=0, vmax=100,
                         edgecolors="white", linewidth=1)
    ax.set_xticks([i + 0.5 for i in range(7)],
                  ["H + T", "R + T", "H + R", "Primary 3", "G + T", "Rare + T", "All six"])
    ax.set_yticks([i + 0.5 for i in range(5)],
                  ["Hopper", "Treehopper", "scValue", "Centroid", "Centroid-best4"])
    ax.invert_yaxis()
    ax.tick_params(length=0, pad=7, labelsize=10)
    for spine in ax.spines.values():
        spine.set_visible(False)
    for i, row in enumerate(values):
        for j, percent in enumerate(row):
            ax.text(j + 0.5, i + 0.5, f"{percent:.0f}%", ha="center", va="center",
                    fontsize=11, color="white" if percent >= 65 else "#16253b")

    color_axis = fig.add_axes([0.30, 0.196, 0.56, 0.028])
    colorbar = fig.colorbar(heat, cax=color_axis, orientation="horizontal",
                            ticks=[0, 25, 50, 75, 100], format=PercentFormatter(xmax=100))
    colorbar.ax.tick_params(length=3, pad=4, labelsize=9)
    describe_colorbar(colorbar, [(0, "Unclusterfucked"), (100, "Completely clusterfucked")])
    colorbar.outline.set_visible(False)
    colorbar.solids.set_rasterized(False)
    fig.text(0.5, 0.047, "H = Hausdorff distance, T = runtime, R = macro recall, G = Gini coefficient.",
             ha="center", color="#384860", fontsize=9)
    save(fig, "familywise_clusterfuck_rates")


METRICS = {
    "hausdorff_distance": "Hausdorff",
    "median_ms": "Runtime",
    "gini": "Gini",
    "macro_recall": "Macro recall",
    "rare_preservation": "Rare types",
    "accuracy": "Accuracy",
}


def metric_comparisons(panel):
    variants = [name for name in panel["algorithms"] if name.startswith("CLUSTERFUCKS-")]
    for protocol, means in setting_means(panel):
        for setting, results in means.groupby(SETTING, sort=False):
            results = results.set_index("algorithm")
            for baseline in COMPARATORS:
                for metric in METRICS:
                    reference = results.at[baseline, metric]
                    values = results.loc[variants, metric]
                    relative = DIRECTIONS[metric] == 1
                    best = values.idxmin() if relative else values.idxmax()
                    for algorithm in [*variants, FAMILY]:
                        chosen = best if algorithm == FAMILY else algorithm
                        value = values.loc[chosen]
                        difference = (reference - value) * DIRECTIONS[metric]
                        undefined = relative and reference == 0
                        severity = None if undefined else 100 * (difference / reference if relative else difference)
                        yield {
                            "protocol": protocol, **dict(zip(SETTING, setting)), "algorithm": algorithm,
                            "baseline": baseline, "metric": metric,
                            "unit": "percent" if relative else "percentage_points",
                            "family_best_variant": best if algorithm == FAMILY else "",
                            "algorithm_value": value, "baseline_value": reference,
                            "oriented_absolute_difference": difference,
                            "undefined_zero_baseline": undefined, "severity": severity,
                            "outcome": "win" if difference > 0 else "loss" if difference < 0 else "tie",
                        }


def severity_summary(details, settings):
    keys = ["protocol", "algorithm", "baseline", "metric", "unit"]
    for names, rows in details.groupby(keys):
        if len(rows) != settings or rows.duplicated(SETTING).any():
            raise ValueError(f"Incomplete or duplicate severity settings for {names}")
        wins = rows.outcome.eq("win")
        zero = rows.undefined_zero_baseline
        scores = rows.severity
        # An undefined instance makes the corresponding summary undefined.
        yield {
            **dict(zip(keys, names)), "settings": len(rows), "wins": wins.sum(),
            "ties": rows.outcome.eq("tie").sum(), "losses": rows.outcome.eq("loss").sum(),
            "cf_rate": wins.mean(), "cf_percent": 100 * wins.mean(),
            "mean_severity": scores.mean(skipna=False),
            "median_severity": scores.median(skipna=False),
            "min_severity": scores.min(skipna=False),
            "max_severity": scores.max(skipna=False),
            "mean_severity_when_winning": scores[wins].mean(skipna=False),
            "undefined_zero_baseline_count": zero.sum(),
            "undefined_wins": (wins & zero).sum(),
            "zero_baseline_mean_absolute_difference": rows.loc[zero, "oriented_absolute_difference"].mean(),
        }


def plot_severity(summary):
    family = summary[summary.protocol.eq("optimized") & summary.algorithm.eq(FAMILY)]
    means = family.pivot(index="baseline", columns="metric", values="mean_severity")
    comparators = ["hopper", "treehopper", "scValue", "centroid", "centroid-best4"]
    labels = ["Hopper", "Treehopper", "scValue", "Centroid", "Centroid-best4"]
    fig, axes = plt.subplots(1, 2, figsize=(10.4, 4.3))
    fig.subplots_adjust(left=0.14, right=0.96, top=0.80, bottom=0.33, wspace=0.42)
    fig.suptitle("Clusterfuck severity", y=0.96, fontsize=16, fontweight="semibold")
    for ax, metrics, title, suffix in zip(
        axes, [list(METRICS)[:3], list(METRICS)[3:]],
        ["Relative improvement (%)", "Absolute improvement (percentage points)"],
        ["%", " pp"], strict=True,
    ):
        values = means.loc[comparators, metrics].to_numpy()
        limit = max(1, np.nanmax(np.abs(values))) if np.isfinite(values).any() else 1
        heat = ax.pcolormesh(values, cmap="RdBu", vmin=-limit, vmax=limit,
                             edgecolors="white", linewidth=1)
        ax.set_title(title, fontsize=12)
        ax.set_xticks([0.5, 1.5, 2.5], [METRICS[metric] for metric in metrics])
        ax.set_yticks([i + 0.5 for i in range(5)], labels)
        ax.invert_yaxis()
        ax.tick_params(length=0, pad=6)
        for spine in ax.spines.values():
            spine.set_visible(False)
        for i, row in enumerate(values):
            for j, value in enumerate(row):
                label = "Undefined" if np.isnan(value) else f"{value:+.1f}{suffix}"
                ax.text(j + 0.5, i + 0.5, label, ha="center", va="center", fontsize=10,
                        color="white" if abs(value) > 0.62 * limit else "#202630")
        bounds = ax.get_position()
        color_axis = fig.add_axes([bounds.x0 + 0.02, 0.19, bounds.width - 0.04, 0.028])
        colorbar = fig.colorbar(heat, cax=color_axis, orientation="horizontal")
        colorbar.ax.tick_params(length=3, pad=4, labelsize=9)
        describe_colorbar(colorbar, [(heat.norm.vmin, "Reverse-clusterfucked"),
                                     (0, "Neutral"), (heat.norm.vmax, "Clusterfucked")])
        colorbar.solids.set_rasterized(False)
    save(fig, "clusterfuck_severity")


def report_severity(panel):
    details = pd.DataFrame(metric_comparisons(panel))
    summary = pd.DataFrame(severity_summary(details, len(panel["datasets"]) * len(panel["budgets"])))
    keys = ["protocol", "baseline", "metric", *SETTING]
    family = details[details.algorithm.eq(FAMILY)].set_index(keys)
    variants = details[details.algorithm.ne(FAMILY)]
    expected = variants.groupby(keys).outcome.agg(lambda values: values.eq("win").any())
    pd.testing.assert_series_equal(family.outcome.eq("win").sort_index(), expected)
    details.to_csv(OUTPUT / "clusterfuck_severity_by_setting.csv", index=False, na_rep="undefined")
    summary.to_csv(OUTPUT / "clusterfuck_metric_summary.csv", index=False, na_rep="undefined")
    plot_severity(summary)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plot", action="store_true", help="Plot the saved rates")
    parser.add_argument("--severity-plot", action="store_true", help="Plot the saved severity summary")
    parser.add_argument("--severity", action="store_true", help="Compute and plot metric-specific severity")
    args = parser.parse_args()
    if args.plot:
        plot_family_rates()
        return
    if args.severity_plot:
        summary = pd.read_csv(OUTPUT / "clusterfuck_metric_summary.csv", na_values=["undefined"])
        plot_severity(summary)
        return
    with open("config.json") as config:
        panel = json.load(config)["suite"]["bio_panel"]
    if args.severity:
        report_severity(panel)
        return
    individual = pd.concat(dominance_rows(panel), ignore_index=True)
    verify(individual)
    family = (individual.groupby(["protocol", *SETTING, "baseline", "objectives"], as_index=False)
              .dominates.any().assign(algorithm=FAMILY))
    rates = (pd.concat([individual, family], ignore_index=True)
             .groupby(["protocol", "algorithm", "baseline", "objectives"], as_index=False)
             .agg(dominance_count=("dominates", "sum"), settings=("dominates", "size")))
    if not rates.settings.eq(len(panel["datasets"]) * len(panel["budgets"])).all():
        raise ValueError("Incomplete evaluation settings")
    rates["cf_rate"] = rates.dominance_count / rates.settings
    rates["cf_percent"] = 100 * rates.cf_rate
    am = rates.query("protocol == 'optimized' and algorithm == 'CLUSTERFUCKS-AM' "
                     "and baseline == 'scValue' and objectives == 'hausdorff_runtime'")
    if len(am) != 1 or am.cf_rate.iloc[0] != 1:
        raise ValueError("Optimized AM did not reproduce complete dominance over scValue")
    rates.to_csv(OUTPUT / "clusterfuck_rates.csv", index=False)


if __name__ == "__main__":
    main()
