"""Compute empirical clusterfuck rates and severity from the verified single-cell panel."""
import argparse
import json
import math
import numpy as np
import pandas as pd

from plot_labels import display_name, read_csv
from matplotlib import pyplot as plt
from matplotlib.ticker import PercentFormatter

from report_bio_multiobjective import BASELINES, DIRECTIONS, OBJECTIVES, OUTPUT, PANEL, SETTING, costs, save, setting_means


COMPARATORS = (*BASELINES, "centroid", "centroid-best4")
FAMILY = "CLUSTERFUCKS family"


def dominance_rows(panel, comparators=COMPARATORS):
    variants = [name for name in panel["algorithms"] if name.startswith("CLUSTERFUCKS-")]
    for protocol, means in setting_means(panel):
        for _, group in means.groupby(SETTING, sort=False):
            family = group[group.algorithm.isin(variants)]
            keys = family[SETTING + ["algorithm"]]
            for comparator in comparators:
                baseline = group[group.algorithm.eq(comparator)]
                for label, objectives in OBJECTIVES.items():
                    values = costs(family, objectives)
                    reference = costs(baseline, objectives)[0]
                    wins = (values <= reference).all(axis=1) & (values < reference).any(axis=1)
                    yield keys.assign(protocol=protocol, baseline=comparator, objectives=label,
                                      dominates=wins)


def verify(individual):
    keys = ["protocol", *SETTING, "algorithm", "baseline"]
    saved = read_csv(OUTPUT / "primary_dominance_by_setting.csv").set_index(keys).sort_index()
    primary = individual[individual.objectives.eq("primary_three") & individual.baseline.isin(BASELINES)]
    original = saved.loc[saved.index.get_level_values("algorithm").str.startswith("CLUSTERFUCKS-"),
                         "dominates"]
    pd.testing.assert_series_equal(primary.set_index(keys).dominates.sort_index(), original)

    keys = ["protocol", "budget", "algorithm"]
    saved = read_csv(PANEL / "dominance_counts.csv").set_index(keys).sort_index()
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


def plot_family_rates(rates=None, family=FAMILY, *, output=OUTPUT, stem="familywise_clusterfuck_rates"):
    if rates is None:
        rates = read_csv(OUTPUT / "clusterfuck_rates.csv", float_precision="round_trip")
    rows = rates[rates.protocol.eq("optimized") & rates.algorithm.eq(family)]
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
                  [display_name(method) for method in order])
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
    save(fig, stem, output)


METRICS = {
    "hausdorff_distance": "Hausdorff",
    "median_ms": "Runtime",
    "gini": "Gini",
    "macro_recall": "Macro recall",
    "rare_preservation": "Rare types",
    "accuracy": "Accuracy",
}


LOG_METRICS = ("hausdorff_distance", "median_ms")


def log_severity(reference, value):
    if reference < 0 or value < 0:
        raise ValueError("Logarithmic severity requires nonnegative metric values")
    if reference == value:
        return 0.0
    if not value:
        return math.inf
    if not reference:
        return -math.inf
    high, low = max(reference, value), min(reference, value)
    relative_gap = (high - low) / low
    magnitude = (math.log1p(relative_gap) / math.log(2) if math.isfinite(relative_gap)
                 else math.log2(high) - math.log2(low))
    return math.copysign(magnitude, reference - value)


def severity_mean(scores):
    if scores.empty:
        return math.nan, "undefined_no_wins"
    positive = scores.eq(math.inf).any()
    negative = scores.eq(-math.inf).any()
    if positive and negative:
        return math.nan, "undefined_mixed_infinities"
    if positive or negative:
        return (math.inf if positive else -math.inf), "infinite"
    return scores.mean(), "finite"


def metric_comparisons(panel, comparators=COMPARATORS):
    variants = [name for name in panel["algorithms"] if name.startswith("CLUSTERFUCKS-")]
    for protocol, means in setting_means(panel):
        for setting, results in means.groupby(SETTING, sort=False):
            results = results.set_index("algorithm")
            for baseline in comparators:
                for metric in METRICS:
                    reference = results.at[baseline, metric]
                    values = results.loc[variants, metric]
                    minimize = DIRECTIONS[metric] == 1
                    logarithmic = metric in LOG_METRICS
                    best = values.idxmin() if minimize else values.idxmax()
                    for algorithm in [*variants, FAMILY]:
                        chosen = best if algorithm == FAMILY else algorithm
                        value = values.loc[chosen]
                        difference = (reference - value) * DIRECTIONS[metric]
                        severity = log_severity(reference, value) if logarithmic else 100 * difference
                        yield {
                            "protocol": protocol, **dict(zip(SETTING, setting)), "algorithm": algorithm,
                            "baseline": baseline, "metric": metric,
                            "unit": ("log2_factor" if logarithmic else "gini_points" if metric == "gini"
                                     else "percentage_points"),
                            "family_best_variant": best if algorithm == FAMILY else "",
                            "algorithm_value": value, "baseline_value": reference,
                            "oriented_absolute_difference": difference,
                            "severity": severity,
                            "outcome": "win" if difference > 0 else "loss" if difference < 0 else "tie",
                        }


def severity_summary(details, settings, setting_columns=SETTING):
    keys = ["protocol", "algorithm", "baseline", "metric", "unit"]
    for names, rows in details.groupby(keys):
        if len(rows) != settings or rows.duplicated(setting_columns).any():
            raise ValueError(f"Incomplete or duplicate severity settings for {names}")
        wins = rows.outcome.eq("win")
        scores = rows.severity
        mean, mean_status = severity_mean(scores)
        winning_mean, winning_status = severity_mean(scores[wins])
        middle = (len(scores) - 1) // 2
        median, median_status = severity_mean(scores.sort_values().iloc[middle:len(scores) // 2 + 1])
        logarithmic = names[-1] == "log2_factor"
        yield {
            **dict(zip(keys, names)), "settings": len(rows), "wins": wins.sum(),
            "ties": rows.outcome.eq("tie").sum(), "losses": rows.outcome.eq("loss").sum(),
            "cf_rate": wins.mean(), "cf_percent": 100 * wins.mean(),
            "mean_severity": mean, "mean_status": mean_status,
            "median_severity": median, "median_status": median_status,
            "min_severity": scores.min(), "max_severity": scores.max(),
            "mean_severity_when_winning": winning_mean, "winning_mean_status": winning_status,
            "geometric_mean_improvement_factor": np.exp2(mean) if logarithmic else math.nan,
            "positive_infinite_cases": scores.eq(math.inf).sum(),
            "negative_infinite_cases": scores.eq(-math.inf).sum(),
        }


def factor_label(exponent, precision):
    if np.isnan(exponent):
        return "Undefined"
    if not np.isfinite(exponent):
        return "∞×" if exponent > 0 else "0×"
    magnitude = f"{2 ** abs(exponent):.{precision}f}".rstrip("0").rstrip(".") if precision else f"{2 ** abs(exponent):.0f}"
    return f"{'1/' if exponent < 0 else ''}{magnitude}×"


def plot_severity(summary, family=FAMILY, *, output=OUTPUT, stem="clusterfuck_severity"):
    rows = summary[summary.protocol.eq("optimized") & summary.algorithm.eq(family)]
    means = rows.pivot(index="baseline", columns="metric", values="mean_severity")
    comparators = ["hopper", "treehopper", "scValue", "centroid", "centroid-best4"]
    labels = [display_name(method) for method in comparators]
    fig, axes = plt.subplots(1, 2, figsize=(10.4, 4.3))
    fig.subplots_adjust(left=0.14, right=0.96, top=0.80, bottom=0.33, wspace=0.42)
    fig.suptitle("Clusterfuck severity", y=0.96, fontsize=16, fontweight="semibold")
    for ax, metrics, title in zip(
        axes, [LOG_METRICS, [metric for metric in METRICS if metric not in LOG_METRICS]],
        ["Geometric mean improvement factor", "Absolute severity (points)"], strict=True,
    ):
        logarithmic = ax is axes[0]
        values = means.loc[comparators, list(metrics)].to_numpy()
        finite = values[np.isfinite(values)]
        limit = max(1, np.max(np.abs(finite))) if finite.size else 1
        if logarithmic:
            limit = 2 * math.ceil(limit / 2)
        heat = ax.pcolormesh(np.clip(values, -limit, limit), cmap="RdBu", vmin=-limit, vmax=limit,
                             edgecolors="white", linewidth=1)
        ax.set_title(title, fontsize=12)
        ax.set_xticks(np.arange(len(metrics)) + 0.5, [METRICS[metric] for metric in metrics])
        ax.set_yticks([i + 0.5 for i in range(5)], labels)
        ax.invert_yaxis()
        ax.tick_params(length=0, pad=6)
        for spine in ax.spines.values():
            spine.set_visible(False)
        for i, row in enumerate(values):
            for j, value in enumerate(row):
                if logarithmic:
                    label = factor_label(value, 2 if abs(value) < 1 else 1)
                else:
                    unit = " Gini pts" if metrics[j] == "gini" else " pp"
                    label = "Undefined" if np.isnan(value) else f"{value:+.1f}{unit}"
                ax.text(j + 0.5, i + 0.5, label, ha="center", va="center", fontsize=9,
                        color="white" if abs(value) > 0.62 * limit else "#202630")
        bounds = ax.get_position()
        color_axis = fig.add_axes([bounds.x0 + 0.02, 0.19, bounds.width - 0.04, 0.028])
        colorbar = fig.colorbar(heat, cax=color_axis, orientation="horizontal")
        if logarithmic:
            ticks = sorted({-limit, limit, *(tick for tick in (-4, -2, 0, 2, 4) if abs(tick) <= limit)})
            colorbar.set_ticks(ticks, labels=[factor_label(tick, 0) for tick in ticks])
        colorbar.ax.tick_params(length=3, pad=4, labelsize=9)
        describe_colorbar(colorbar, [(-limit, "Reverse-clusterfucked"),
                                     (0, "Neutral"), (limit, "Clusterfucked")])
        colorbar.solids.set_rasterized(False)
    save(fig, stem, output)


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


def write_supplement(panel):
    rates = read_csv(OUTPUT / "clusterfuck_rates.csv").query("protocol == 'optimized'")
    severity = read_csv(OUTPUT / "clusterfuck_metric_summary.csv", na_values=["undefined"])
    severity = severity.query("protocol == 'optimized'")
    variants = [name for name in panel["algorithms"] if name.startswith("CLUSTERFUCKS-")]
    primary = list(OBJECTIVES)[:4]
    objectives = ["Hausdorff + time", "Recall + time", "Hausdorff + recall", "Primary three",
                  "Gini + time", "Rare types + time", "All six"]
    metrics = ["Hausdorff", "Runtime", "Macro recall", "Gini", "Rare types", "Accuracy"]
    lines = [
        "# Clusterfuck rates and severity supplement", "",
        "These tables use five saved splits per setting in the optimized planar panel. "
        "The family includes both finalized planar AM configurations. "
        "[Definitions and heatmaps](../../../../../RESULTS.md#clusterfuck-rates-and-severity)", "",
    ]

    def table(title, header, rows):
        lines.extend([f"**{title}**", "", "| " + " | ".join(header) + " |",
                      "| " + " | ".join(["---"] * len(header)) + " |"])
        lines.extend("| " + " | ".join(row) + " |" for row in rows)
        lines.append("")

    def rate(row, wins):
        return f"{row[wins]:g}/{row.settings:g} ({row.cf_percent:.2f}%)"

    def magnitude(row):
        if row.unit == "log2_factor":
            return factor_label(row.mean_severity, 2)
        unit = "Gini pts" if row.unit == "gini_points" else "pp"
        return f"{row.mean_severity:+.2f} {unit}"

    by_rate = rates.set_index(["algorithm", "baseline", "objectives"])
    by_metric = severity.set_index(["algorithm", "baseline", "metric"])
    table("Individual CF rates", ["Variant", "Comparator", *objectives[:4]],
          ([name, baseline, *(rate(by_rate.loc[name, baseline, key], "dominance_count")
                             for key in primary)]
           for name in variants for baseline in BASELINES))
    table("Family-wise CF rates", ["Comparator", *objectives],
          ([baseline, *(rate(by_rate.loc[FAMILY, baseline, key], "dominance_count")
                        for key in OBJECTIVES)] for baseline in COMPARATORS))
    table("Family-wise metric-specific CF", ["Comparator", *metrics],
          ([baseline, *(rate(by_metric.loc[FAMILY, baseline, metric], "wins")
                        for metric in METRICS)] for baseline in COMPARATORS))
    table("Family-wise unconditional mean CS", ["Comparator", *metrics],
          ([baseline, *(magnitude(by_metric.loc[FAMILY, baseline, metric])
                        for metric in METRICS)] for baseline in COMPARATORS))

    best = severity[severity.algorithm.isin(variants)]
    best = best.loc[best.groupby(["baseline", "metric"]).mean_severity.idxmax()]
    best = best.set_index(["baseline", "metric"])
    table("Highest individual unconditional mean CS", ["Comparator", *metrics],
          ([baseline, *(f"{best.loc[baseline, metric].algorithm} ({magnitude(best.loc[baseline, metric])})"
                        for metric in METRICS)] for baseline in COMPARATORS))

    lines.extend(["Hausdorff and runtime severities are geometric mean improvement factors. "
                  "Bounded metrics use Gini points or percentage points.", "",
                  "[All objective-set rates](clusterfuck_rates.csv) · "
                  "[All metric-specific summaries](clusterfuck_metric_summary.csv) · "
                  "[Setting-level severities and family winners](clusterfuck_severity_by_setting.csv)", ""])
    (OUTPUT / "clusterfuck_supplement.md").write_text("\n".join(lines))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plot", action="store_true", help="Plot the saved rates")
    parser.add_argument("--severity-plot", action="store_true", help="Plot the saved severity summary")
    parser.add_argument("--supplement", action="store_true", help="Refresh tables from the saved rates and severity")
    parser.add_argument("--severity", action="store_true", help="Compute and plot metric-specific severity")
    args = parser.parse_args()
    if args.plot:
        plot_family_rates()
        return
    if args.severity_plot:
        summary = read_csv(OUTPUT / "clusterfuck_metric_summary.csv", na_values=["undefined"])
        plot_severity(summary)
        return
    with open("config.json") as config:
        panel = json.load(config)["suite"]["bio_panel"]
    if args.supplement:
        write_supplement(panel)
        return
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
    rates.to_csv(OUTPUT / "clusterfuck_rates.csv", index=False)


if __name__ == "__main__":
    main()
