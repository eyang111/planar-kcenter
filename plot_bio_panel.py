"""Plot and summarize the as-supplied eight-embedding comparison."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from plot_labels import canonical_name, read_csv, AM, AM_BIO, algorithm_order, display_name, line_style_kwargs, ordered_legend

BASELINES = ("hopper", "treehopper")
TITLES = {
    "cellbench5_umap": "CellBench five-line",
    "pbmc3k_umap_paired": "PBMC3k · UMAP",
    "pbmc3k_tsne_paired": "PBMC3k · t-SNE",
    "zheng68k_umap_paired": "Zheng68k · UMAP",
    "zheng68k_tsne_paired": "Zheng68k · t-SNE",
    "muraro_umap": "Muraro pancreas",
    "marrow_umap": "Tabula Sapiens bone marrow",
    "Enteroendocrine": "Enteroendocrine",
}


def validate(runs, panel):
    for regime, setting, settings in (("radius", "d", panel["radii"]),
                                      ("matched-k", "budget", panel["budgets"])):
        keys = ["dataset", "split", "algorithm", setting]
        actual = pd.MultiIndex.from_frame(runs.loc[runs.regime == regime, keys])
        expected = pd.MultiIndex.from_product(
            [panel["datasets"], range(panel["splits"]), panel["algorithms"], settings], names=keys)
        if not actual.sort_values().equals(expected.sort_values()):
            raise ValueError(f"Missing or duplicate {regime} measurements")
    for row in runs.itertuples():
        centers = row.representative_indices.split("|")
        times = np.array(row.runtimes_ms.split("|"), dtype=float)
        if (len(set(centers)) != len(centers) or len(centers) != row.k
                or (row.budget and row.k != row.budget)):
            raise ValueError(f"Invalid sketch size: {row.dataset}, {row.algorithm}")
        if (len(times) != panel["timing_repeats"] or not np.isfinite(times).all()
                or min(times) <= 0 or not np.isclose(row.median_ms, np.median(times))):
            raise ValueError(f"Invalid runtime: {row.dataset}, {row.algorithm}")


def dominates(time, quality, other_time, other_quality):
    return ((time <= other_time) & (quality <= other_quality)
            & ((time < other_time) | (quality < other_quality)))


def nondominated(values):
    dominates = (values[:, None, :] <= values[None, :, :]).all(axis=2)
    dominates &= (values[:, None, :] < values[None, :, :]).any(axis=2)
    return ~dominates.any(axis=0)


def pareto(group, quality):
    frontier = nondominated(group[["median_ms", quality]].to_numpy())
    return group.loc[frontier].sort_values("median_ms")


def figure(data, panel, output, filename, x, y, xlabel, ylabel, title,
           frontier=False, reference=None, shared_labels=False,
           formats=("png", "pdf"), percentage_axis=False):
    fig, axes = plt.subplots(4, 2, figsize=(10.6, 12.1), layout="constrained")
    legend = {}
    for dataset, ax in zip(panel["datasets"], axes.flat, strict=True):
        rows = data[data.dataset == dataset]
        if percentage_axis:
            ax.set(ylim=(0, 100), yticks=[0, 25, 50, 75, 100])
            ax.spines["top"].set_visible(False)
            ax.axhline(100, color="0.6", linewidth=0.8, linestyle="--", zorder=1)
        if reference is not None and dataset in reference.index:
            line = ax.axhline(reference.loc[dataset], color="#777777", linestyle=":")
            legend.setdefault("Full-training 1-NN", line)
        for method in panel["algorithms"]:
            values = rows[rows.algorithm == method]
            style = line_style_kwargs(method)
            if frontier:
                style["linestyle"] = "none"
            artist, = ax.plot(values[x], values[y], **style)
            legend.setdefault(display_name(method), artist)
        if frontier:
            points = pareto(rows, y)
            ax.plot(points[x], points[y], color="0.55", linewidth=0.9, zorder=1)
        ax.set(title=TITLES[dataset], xscale="log")
        if not shared_labels:
            ax.set(xlabel=xlabel, ylabel=ylabel)
        if x == "budget":
            ax.set_xticks(panel["budgets"], [str(k) for k in panel["budgets"]])
            ax.minorticks_off()
        elif x == "d":
            ax.set_xticks(panel["radii"], [f"{d:g}" for d in panel["radii"]])
            ax.minorticks_off()
        ax.grid(alpha=0.22)
    if shared_labels:
        fig.get_layout_engine().set(rect=(0, 0.08, 1, 0.92))
        legend_columns = 4 if len(legend) > 9 else 3
        fig.supxlabel(xlabel, y=0.065 if legend_columns == 4 else 0.057)
        fig.supylabel(ylabel)
        fig.legend(*ordered_legend(legend.values(), legend.keys()), loc="lower center", ncol=legend_columns, fontsize=8)
    else:
        fig.legend(*ordered_legend(legend.values(), legend.keys()), loc="outside lower center", ncol=3, fontsize=8)
    fig.suptitle(title)
    for suffix in formats:
        fig.savefig(output / f"{filename}.{suffix}", dpi=165)
    plt.close(fig)


def compare(data, keys, algorithm=AM, baselines=BASELINES):
    target = data[data.algorithm == algorithm]
    comparisons = []
    for method in baselines:
        other = data[data.algorithm == method]
        pair = target.merge(other, on=keys, suffixes=("_am", "_baseline"), validate="one_to_one")
        comparisons.append(pair[keys].assign(
            baseline=method,
            hausdorff_improvement_pct=100 * (1 - pair.hausdorff_distance_am / pair.hausdorff_distance_baseline),
            speedup=pair.median_ms_baseline / pair.median_ms_am,
            recall_delta=pair.macro_recall_am - pair.macro_recall_baseline,
            accuracy_delta=pair.accuracy_am - pair.accuracy_baseline,
            dominates=dominates(pair.median_ms_am, pair.hausdorff_distance_am,
                                pair.median_ms_baseline, pair.hausdorff_distance_baseline),
        ))
    return pd.concat(comparisons, ignore_index=True)


def summarize(runs, fixed, matched, output, repeats):
    keys = ["dataset", "budget"]
    methods = (AM, AM_BIO)
    result_keys = keys + ["algorithm", "baseline"]
    splits = pd.concat([
        compare(runs[runs.regime.eq("matched-k")], keys + ["split"], method).assign(algorithm=method)
        for method in methods
    ], ignore_index=True)
    splits.to_csv(output / "am_paired_splits.csv", index=False)
    variability = splits.groupby(result_keys).agg(
        split_hausdorff_improvement_sd=("hausdorff_improvement_pct", "std"),
        split_speedup_sd=("speedup", "std"),
        split_recall_delta_sd=("recall_delta", "std"),
        split_accuracy_delta_sd=("accuracy_delta", "std"),
        split_dominance_count=("dominates", "sum"),
    ).reset_index()
    pairs = pd.concat([compare(matched, keys, method).assign(algorithm=method)
                       for method in methods], ignore_index=True)
    pairs = pairs.merge(variability, on=result_keys, validate="one_to_one")
    pairs.to_csv(output / "am_paired_summary.csv", index=False)

    lines = [
        "# CLUSTERFUCKS-AM on eight single-cell embeddings", "",
        "The panel uses the saved five stratified splits and train-order seeds. Hausdorff distance "
        "measures coverage of the full normalized embedding by training representatives. Recall and "
        "accuracy use the held-out labels.", "",
        f"Each time is the median of {repeats} identical-seed constructions after one warm-up. "
        "Radius-based matched sketches time all configured radii, any fallback, and farthest-first "
        "top-up. Hopper and Treehopper stop at the requested budget. Evaluation is outside the timer. "
        "The two AM variants were timed in separate batches.",
        "",
        "| Method | k | Baseline | Mean Hausdorff improvement | Mean speedup | Panels dominated | "
        "Mean within-panel split SD (improvement, speedup) |",
        "|---|---:|---|---:|---:|---:|---:|",
    ]
    for (method, budget, baseline), rows in pairs.groupby(["algorithm", "budget", "baseline"]):
        lines.append(f"| {method} | {budget} | {baseline} | {rows.hausdorff_improvement_pct.mean():+.2f}% | "
                     f"{rows.speedup.mean():.2f}× | {rows.dominates.sum()}/{len(rows)} | "
                     f"{rows.split_hausdorff_improvement_sd.mean():.2f} pp, "
                     f"{rows.split_speedup_sd.mean():.2f}× |")
    lines += ["", "Averages weight embeddings equally. Improvement is positive when AM has smaller "
              "Hausdorff distance. Speedup is baseline time divided by AM time. Dominance requires "
              "neither metric to be worse and at least one to be better, using split means per panel.",
              "", "## Pareto settings and CLUSTERFUCKS comparisons", ""]
    settings = []
    for table, setting, quality in ((fixed, "d", "k"), (matched, "budget", "hausdorff_distance")):
        for (dataset, value), rows in table.groupby(["dataset", setting], sort=False):
            for method in methods:
                am = rows[rows.algorithm.eq(method)].iloc[0]
                others = rows[rows.algorithm.str.startswith("CLUSTERFUCKS-") & rows.algorithm.ne(method)]
                beaten = others[dominates(am.median_ms, am[quality], others.median_ms, others[quality])]
                settings.append({
                    "dataset": dataset, "setting": setting, "value": value, "algorithm": method,
                    "pareto_optimal": method in set(pareto(rows, quality).algorithm),
                    "variants_dominated": "|".join(beaten.algorithm),
                    "variants_beaten_on_quality": "|".join(others[others[quality] > am[quality]].algorithm),
                })
    settings = pd.DataFrame(settings)
    settings.to_csv(output / "am_pareto_settings.csv", index=False)
    for setting, label in (("d", "Fixed radius, centers and time"),
                           ("budget", "Matched budget, Hausdorff and time")):
        for method in methods:
            front = settings[settings.setting.eq(setting) & settings.algorithm.eq(method) & settings.pareto_optimal]
            where = ", ".join(f"{TITLES[row.dataset]} ({setting}={row.value:g})"
                              for row in front.itertuples()) or "none"
            lines.append(f"- **{method}, {label}** — {where}.")
    lines += ["", "The paired CSVs show per-split differences and per-panel standard deviations. "
              "am_pareto_settings.csv lists the CLUSTERFUCKS variants AM beats at each setting.", ""]

    historical_runs = output / "hausdorff_runtime_runs.csv"
    historical_summary = output / "hausdorff_runtime_summary.csv"
    if historical_runs.exists() and historical_summary.exists():
        old = read_csv(historical_runs)
        old_summary = read_csv(historical_summary)
        old_count = old_summary.loc[old_summary.algorithm == AM, "pareto_dominates_hopper"].sum()
        fresh = runs[(runs.budget == 128) & ~runs.algorithm.isin(BASELINES)]
        check = fresh.merge(old, on=["dataset", "split", "algorithm", "k"],
                            suffixes=("", "_old"), validate="one_to_one")
        same = check.representative_indices == check.representative_indices_old
        am_check = check.algorithm == AM
        now = pairs[(pairs.budget == 128) & (pairs.baseline == "hopper") & pairs.algorithm.eq(AM)]
        lines += ["## Reproducibility at k = 128", "",
                  f"The saved radius-search comparison reported {old_count}/8 panels dominated "
                  f"versus Hopper. With native fixed-k Hopper the count is {now.dominates.sum()}/{len(now)}. "
                  f"The radius-based methods reproduced {same.sum()}/{len(check)} ordered sketches, "
                  f"including {same[am_check].sum()}/{am_check.sum()} for AM. The timing and "
                  "baseline protocol changed, so the dominance counts are protocol-specific.", ""]
    replay_path = output / "am_replay_k128.csv"
    if replay_path.exists():
        replay = read_csv(replay_path)
        replay_means = replay.groupby(["dataset", "algorithm", "budget"], as_index=False)[
            ["median_ms", "hausdorff_distance", "macro_recall", "accuracy"]].mean()
        replay_comparison = compare(replay_means, keys)
        for baseline, rows in replay_comparison.groupby("baseline"):
            lines.append(f"Replaying the old radius-search protocol with repeated timings yielded "
                         f"{rows.dominates.sum()}/{len(rows)} panels dominated versus {baseline}.")
        if historical_runs.exists():
            check = replay.merge(read_csv(historical_runs),
                                 on=["dataset", "split", "algorithm", "k"],
                                 suffixes=("", "_old"), validate="one_to_one")
            equal = check.representative_indices.eq(check.representative_indices_old)
            lines.append(f"The replay reproduced {equal.sum()}/{len(check)} historical ordered sketches.")
        lines.append("")
    (output / "am_summary.md").write_text("\n".join(lines))


def plot_doublet_qc(results, output):
    runs = read_csv(results / "bio_metrics.csv")
    names = {dataset.removesuffix("_paired") + "_doublet_qc": dataset for dataset in TITLES}
    runs["dataset"] = runs.dataset.map(names)
    if runs.dataset.isna().any():
        raise ValueError("Unknown doublet-QC embedding")
    datasets = [dataset for dataset in TITLES if dataset in set(runs.dataset)]
    methods = sorted(set(runs.query("regime == 'radius'").algorithm), key=algorithm_order)
    reference = runs.query("regime == 'reference'").groupby("dataset").macro_recall.mean()
    plots = (
        ("radius", "k", "macro_recall", "Fixed-radius label transfer",
         "Mean centers (radius sweep)", "Mean macro recall", "fixed_radius"),
        ("radius", "d", "k", "Center count at fixed input radius · mean ± split SD",
         "Input covering radius $d$", "Mean center count", "centers_vs_input_radius"),
        ("matched-k", "budget", "macro_recall", "Matched-size label transfer · farthest-first top-up",
         "Matched center budget $k$", "Mean macro recall", "matched_k"),
        ("matched-k", "budget", "training_radius", "Achieved training radius after farthest-first top-up · mean ± split SD",
         "Matched center budget $k$", "Mean achieved training radius", "achieved_radius_vs_budget"),
    )
    for regime, x, y, title, xlabel, ylabel, filename in plots:
        shape = (4, 2) if regime == "radius" else (3, 3)
        size = (11, 10.6) if regime == "radius" else (16.5, 7.95)
        fig, axes = plt.subplots(*shape, figsize=size, layout="constrained")
        legend = {}
        for dataset, ax in zip(datasets, axes.flat):
            rows = runs.loc[runs.dataset.eq(dataset) & runs.regime.eq(regime)]
            setting = "d" if regime == "radius" else "budget"
            splits = rows.split.nunique()
            for method in methods:
                group = rows.loc[rows.algorithm.eq(method)].groupby(setting)
                style = line_style_kwargs(method)
                if y == "macro_recall":
                    artist, = ax.plot(group[x].mean(), group[y].mean(), **style)
                else:
                    artist = ax.errorbar(group[x].mean(), group[y].mean(), yerr=group[y].std(),
                                         capsize=2, **style)
                legend.setdefault(display_name(method), artist)
            if y == "macro_recall":
                artist = ax.axhline(reference[dataset], color=".5", linestyle=":", linewidth=1)
                legend.setdefault("Full-training 1-NN", artist)
            ax.set(title=f"{TITLES[dataset]}\n{splits} splits", xlabel=xlabel, ylabel=ylabel, xscale="log")
            if x == "budget":
                ax.set_xticks([32, 64, 128], ["32", "64", "128"])
                ax.minorticks_off()
            ax.grid(alpha=.2)
        for ax in axes.flat[len(datasets):]:
            ax.set_visible(False)
        fig.suptitle(f"{title}\nAll five cohorts screened for doublets before re-embedding")
        fig.legend(*ordered_legend(legend.values(), legend.keys()),
                   loc="outside lower center", ncol=3, fontsize=8)
        fig.savefig(output / f"{filename}_qc.png", dpi=165)
        plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path, nargs="?", default=Path("results/bio_panel"))
    parser.add_argument("--doublet-qc", action="store_true", help="Render the saved doublet-QC panel")
    args = parser.parse_args()
    output = args.results
    if args.doublet_qc:
        plot_doublet_qc(output.with_name("bio_panel_doublet_qc"), output)
        return
    panel = json.loads(Path("config.json").read_text())["suite"]["bio_panel"]
    runs = read_csv(output / "am_comparison_runs.csv")
    validate(runs, panel)
    metrics = ["k", "hausdorff_distance", "macro_recall", "accuracy", "median_ms"]
    fixed = runs[runs.regime == "radius"].groupby(["dataset", "algorithm", "d"])[metrics].mean().reset_index()
    matched = runs[runs.regime == "matched-k"].groupby(["dataset", "algorithm", "budget"])[metrics].mean().reset_index()

    reference = None
    if (output / "bio_metrics.csv").exists():
        saved = read_csv(output / "bio_metrics.csv")
        reference = saved[saved.algorithm == "all-train-1nn"].groupby("dataset").macro_recall.mean()
    figure(fixed, panel, output, "fixed_radius", "k", "macro_recall",
           "Mean center count", "Mean macro recall", "Fixed-radius label transfer", reference=reference)
    figure(fixed, panel, output, "centers_vs_input_radius", "d", "k",
           "Input radius d", "Mean center count", "Center count across input radii")
    figure(matched, panel, output, "matched_k", "budget", "macro_recall",
           "Sketch size k", "Mean macro recall", "Matched-size label transfer", reference=reference)

    relative = fixed[fixed.d == 0.06].copy()
    relative["relative_centers"] = relative.k / relative.groupby("dataset").k.transform("min")
    runtime = "Mean construction time (ms)"
    figure(relative, panel, output, "quality_runtime_pareto", "median_ms", "relative_centers",
           runtime, "Mean centers / best observed", "Fixed-radius center count and runtime · d = 0.06", frontier=True)
    figure(matched[matched.budget == 128], panel, output, "hausdorff_runtime_pareto",
           "median_ms", "hausdorff_distance", runtime, "Mean Hausdorff distance",
           "Matched-size Hausdorff distance and runtime · k = 128", frontier=True)
    figure(matched, panel, output, "achieved_radius_vs_budget", "budget", "hausdorff_distance",
           "Sketch size k", "Mean Hausdorff distance", "Hausdorff distance across matched budgets")
    summarize(runs, fixed, matched, output, panel["timing_repeats"])


if __name__ == "__main__":
    main()
