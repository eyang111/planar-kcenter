"""Check fixed-budget equivalence and report end-to-end wrapper timings."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from plot_bio_panel import AM, BASELINES, compare, figure, pareto

STAGES = ["original", "sort_once", "cutoff", "reuse_buffers", "unique_radii", "optimized"]
KEYS = ["dataset", "split", "algorithm", "budget"]
SKETCH = ["k", "native_k", "chosen_d", "representative_indices",
          "hausdorff_distance", "macro_recall", "accuracy"]
QUALITY = ["hausdorff_distance", "macro_recall", "accuracy", "median_ms"]


PARETO_STYLE = {
    "centroid": ("#0072B2", "s"),
    "centroid-best4": ("#56B4E9", "D"),
    "CLUSTERFUCKS-L": ("#E69F00", "o"),
    AM: ("#AA3377", "^"),
    "CLUSTERFUCKS-W": ("#009E73", "P"),
    "CLUSTERFUCKS-W11": ("#D55E00", "v"),
    "CLUSTERFUCKS-W-best4": ("#6A51A3", "X"),
    "hopper": ("#222222", "h"),
    "treehopper": ("#F0E442", "*"),
    f"{AM} (original)": ("#999999", "p"),
}


def verify(runs, historical_path, panel):
    expected = [(dataset, split, method, budget, stage)
                for dataset in panel["datasets"]
                for split in range(panel["splits"])
                for method in panel["algorithms"]
                for budget in panel["budgets"]
                for stage in (["native"] if method in BASELINES else STAGES)]
    keys = KEYS + ["stage"]
    if sorted(runs[keys].itertuples(index=False, name=None)) != sorted(expected):
        raise ValueError("Incomplete or duplicate wrapper benchmark rows")
    for row in runs.itertuples():
        centers = row.representative_indices.split("|")
        times = [float(t) for t in row.runtimes_ms.split("|")]
        if len(centers) != row.budget or len(set(centers)) != row.budget or row.k != row.budget:
            raise ValueError(f"Invalid representative count for {row.dataset}, {row.algorithm}")
        if len(times) != panel["timing_repeats"] or min(times) <= 0 or np.median(times) != row.median_ms:
            raise ValueError(f"Invalid runtime for {row.dataset}, {row.algorithm}")
    reference = runs[runs.stage == "original"].set_index(KEYS)[SKETCH].sort_index()
    for stage in STAGES[1:]:
        actual = runs[runs.stage == stage].set_index(KEYS)[SKETCH].sort_index()
        pd.testing.assert_frame_equal(actual, reference, check_exact=True)

    saved = pd.read_csv(historical_path, float_precision="round_trip")
    saved = saved[saved.regime == "matched-k"].set_index(KEYS)[SKETCH].sort_index()
    fresh = runs[runs.stage.isin(["optimized", "native"])].set_index(KEYS)[SKETCH].sort_index()
    pd.testing.assert_frame_equal(fresh, saved, check_exact=True)
    replay_path = historical_path.with_name("hausdorff_runtime_runs.csv")
    replay_count = 0
    if replay_path.exists():
        replay = pd.read_csv(replay_path, float_precision="round_trip")
        replay = replay[~replay.algorithm.isin(BASELINES)].assign(budget=lambda rows: rows.k)
        replay = replay.set_index(KEYS).sort_index()
        pd.testing.assert_series_equal(fresh.loc[replay.index, "representative_indices"],
                                       replay.representative_indices, check_exact=True)
        replay_count = len(replay)
    return len(reference), len(fresh), replay_count


def summarize_profiles(profiles):
    trial_keys = KEYS + ["trial"]
    compared = ["d", "fallback", "infeasible"]
    original = profiles[profiles.stage == "original"].set_index(trial_keys)[compared].sort_index()
    optimized = profiles[profiles.stage == "optimized"].set_index(trial_keys).sort_index()
    pd.testing.assert_frame_equal(optimized[compared], original, check_exact=True)
    rejected = optimized[optimized.infeasible.astype(bool)].reset_index()
    if not (rejected.centers == rejected.budget + 1).all():
        raise ValueError("Infeasible cover did not stop at k+1")
    phases = ["radius_ms", "setup_ms", "enumeration_ms", "scoring_ms", "marking_ms",
              "winner_ms", "top_up_ms", "added_centers", "duplicate_trials", "infeasible", "fallback"]
    groups = profiles.groupby(KEYS + ["stage"], as_index=False)
    constructions = groups[phases].sum()
    constructions["radius_trials"] = groups.size()["size"]
    return constructions.groupby(["algorithm", "budget", "stage"], as_index=False)[
        phases + ["radius_trials"]].mean()


def report(runs, profiles, output, verified, historical, replay_count):
    means = runs.groupby(["dataset", "algorithm", "budget", "stage"], as_index=False)[QUALITY].mean()
    stage_times = means.pivot(index=["dataset", "algorithm", "budget"], columns="stage",
                              values="median_ms").dropna(subset=["original"])
    stage_times = stage_times[STAGES].copy()
    stage_times["overall_speedup"] = stage_times.original / stage_times.optimized
    stage_times.to_csv(output / "wrapper_stage_times.csv")

    summary = summarize_profiles(profiles)
    summary.to_csv(output / "wrapper_profile_summary.csv", index=False)
    candidates = means[means.stage.isin(["optimized", "native"])]
    pairs = compare(candidates, ["dataset", "budget"])
    pairs.to_csv(output / "wrapper_baseline_comparison.csv", index=False)
    frontier = candidates.groupby(["dataset", "budget"], group_keys=False)[candidates.columns].apply(
        lambda group: pareto(group, "hausdorff_distance"))
    frontier.to_csv(output / "wrapper_frontiers.csv", index=False)

    lines = [
        "# Exact fixed-budget wrapper optimizations", "",
        f"All five optimization stages exactly reproduced the ordered representatives, chosen radius, "
        f"native count, Hausdorff distance, macro recall, and accuracy for {verified} reference "
        f"constructions. All {historical} matched sketches, including the native baselines, exactly "
        "matched the saved benchmark. Every sketch has exactly k distinct representatives.", "",
        "Each construction had one warm-up and five timed repeats. Time is the median per split, "
        "then averaged over the five splits per panel. Dataset loading, validation, evaluation, "
        "and instrumented profiling runs are outside the timed samples.", "",
        "## AM construction time (ms)", "",
        "| k | Original | Sort once | Cutoff | Reuse buffers | Unique radii | Top-up | Speedup |",
        "|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for budget, values in stage_times.xs(AM, level="algorithm").groupby("budget"):
        average = values.mean()
        timings = " | ".join(f"{average[stage]:.3f}" for stage in STAGES)
        lines.append(f"| {budget} | {timings} | {average.original / average.optimized:.2f}× |")
    lines += [
        "", "Timings above weight the eight embeddings equally. Sorting is shared per orientation, "
        "and grid neighborhoods are still built for each distinct radius. A cover that reaches "
        "k+1 centers cannot qualify, so the wrapper stops it then. The fallback always runs to "
        "completion with its original seed. Duplicate trials are skipped in the seeded sweep "
        "schedule. There are no duplicate scheduled radii in this panel.", "",
        "## AM versus native fixed-k baselines", "",
        "| k | Baseline | Mean Hausdorff improvement | Mean speedup | Panels dominated |",
        "|---:|---|---:|---:|---:|",
    ]
    for (budget, baseline), rows in pairs.groupby(["budget", "baseline"]):
        lines.append(f"| {budget} | {baseline} | {rows.hausdorff_improvement_pct.mean():+.2f}% | "
                     f"{rows.speedup.mean():.2f}× | {rows.dominates.sum()}/{len(rows)} |")
    lines += ["", "Baseline comparisons average per-panel improvement and speedup ratios. "
              "The frontiers use mean construction time and mean full-input Hausdorff distance.", "",
              "## AM phase profile (mean ms per construction)", "",
              "| Stage | Budget | Trials | Infeasible | Fallback | Added centers | Setup | "
              "Enumeration | Scoring | Marking | Winner | Top-up |",
              "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|"]
    am_profile = summary[summary.algorithm == AM]
    for row in am_profile.itertuples():
        lines.append(f"| {row.stage} | {row.budget} | {row.radius_trials:.2f} | {row.infeasible:.2f} | "
                     f"{row.fallback:.2f} | {row.added_centers:.1f} | {row.setup_ms:.3f} | "
                     f"{row.enumeration_ms:.3f} | {row.scoring_ms:.3f} | {row.marking_ms:.3f} | "
                     f"{row.winner_ms:.4f} | {row.top_up_ms:.3f} |")
    lines += ["", "Profile phases omit uninstrumented work and add clock-call overhead. "
              "Individual radius trials and fallback rows are recorded in wrapper_profiles.csv. "
              "Times by method and optimization stage are in wrapper_stage_times.csv.", ""]
    if replay_count:
        lines += [f"The {replay_count} radius-based sketches in the earlier k=128 replay also "
                  "matched exactly. That replay's Hopper and Treehopper used radius search.", ""]
    grid_path = output / "am_grid_probe.csv"
    if grid_path.exists():
        grid = pd.read_csv(grid_path)
        grid_wins = (grid.grid_ms < grid.strip_ms).sum()
        ratio = (grid.strip_ms / grid.grid_ms).median()
        lines += ["## Grid investigation", "",
                  f"A prototype used a fresh radius-sized hash grid for AM scoring and marking "
                  f"while preserving strip candidate order. It matched every ordered sketch in "
                  f"{len(grid)} cases (split 0 on four embeddings, all three budgets), and was "
                  f"faster in {grid_wins} cases with a median strip/grid speedup of {ratio:.2f}×. "
                  "The production wrapper retains the strip traversal.", ""]
    (output / "wrapper_summary.md").write_text("\n".join(lines))
    return means


COMPARISON_METRICS = ["hausdorff_improvement_pct", "speedup", "recall_delta", "accuracy_delta"]
FRONTIER_KEYS = ["dataset", "budget"]
L = "CLUSTERFUCKS-L"


def analyze(runs, means, panel, output):
    """Compare the same five splits within each embedding before averaging embeddings."""
    current = runs[runs.stage.isin(["optimized", "native"])]
    candidates = means[means.stage.isin(["optimized", "native"])]
    methods = panel["algorithms"]
    panel_pairs = pd.concat([
        compare(candidates, FRONTIER_KEYS, method).assign(algorithm=method) for method in methods
    ], ignore_index=True)
    split_pairs = pd.concat([
        compare(current, FRONTIER_KEYS + ["split"], method).assign(algorithm=method) for method in methods
    ], ignore_index=True)
    pair_keys = FRONTIER_KEYS + ["algorithm", "baseline"]
    split_pairs = split_pairs.sort_values(pair_keys + ["split"])
    split_pairs.to_csv(output / "wrapper_paired_splits.csv", index=False)
    variability = (split_pairs.groupby(pair_keys)[COMPARISON_METRICS]
                   .std(ddof=1).add_suffix("_split_sd").reset_index())
    panel_pairs = panel_pairs.merge(variability, on=pair_keys, validate="one_to_one")
    panel_pairs.to_csv(output / "wrapper_embedding_comparisons.csv", index=False)

    ranks = []
    for _, rows in candidates.groupby(FRONTIER_KEYS, sort=False):
        foreground = pareto(rows, "hausdorff_distance")
        ranks.append(rows[FRONTIER_KEYS + ["algorithm"]].assign(
            frontier=rows.algorithm.isin(foreground.algorithm),
            best_hausdorff=rows.hausdorff_distance.eq(rows.hausdorff_distance.min()),
        ))
    ranks = pd.concat(ranks, ignore_index=True)
    ranks.to_csv(output / "wrapper_embedding_ranks.csv", index=False)
    statistics = []
    for budget in [*panel["budgets"], "all"]:
        pair = panel_pairs if budget == "all" else panel_pairs[panel_pairs.budget == budget]
        rank = ranks if budget == "all" else ranks[ranks.budget == budget]
        summary = pair.groupby(["algorithm", "baseline"], as_index=False).agg(
            **{metric: (metric, "mean") for metric in COMPARISON_METRICS},
            **{f"{metric}_split_sd": (f"{metric}_split_sd", "mean") for metric in COMPARISON_METRICS},
            dominates=("dominates", "sum"),
            settings=("dominates", "size"),
        )
        counts = rank.groupby("algorithm", as_index=False)[["frontier", "best_hausdorff"]].sum()
        statistics.append(summary.merge(counts, on="algorithm", validate="many_to_one").assign(budget=budget))
    statistics = pd.concat(statistics, ignore_index=True)
    statistics.to_csv(output / "wrapper_algorithm_summary.csv", index=False)

    am = runs[(runs.algorithm == AM) & runs.stage.isin(["original", "optimized"])]
    am_timing = am.pivot(index=FRONTIER_KEYS + ["split"], columns="stage", values="median_ms")
    am_means = am_timing.groupby(FRONTIER_KEYS).mean()
    slower = am_means[am_means.optimized >= am_means.original]
    split_slower = am_timing[am_timing.optimized >= am_timing.original]
    am_means.assign(speedup=am_means.original / am_means.optimized).to_csv(output / "wrapper_am_equivalence.csv")

    write_analysis(statistics, candidates, panel, slower, split_slower, output)
    return candidates, slower.empty


def write_analysis(statistics, candidates, panel, slower, split_slower, output):
    lines = [
        "# Optimized fixed-budget benchmark analysis", "",
        "Each setting is one embedding and budget. Quality and time are means across the same "
        "five splits, using the median repeat time per split. Hausdorff improvement and speedup "
        "are ratios of those setting means. Embeddings have equal weight. The overall figures "
        "weight all 24 settings equally. Recall and accuracy differences are in percentage points.",
        "",
        "Each comparison value is followed by the mean within-setting sample SD of its paired split-level "
        "values. These SDs describe split variability. Frontiers and pairwise dominance use "
        "unrounded mean Hausdorff distance and runtime. Exact ties for smallest Hausdorff distance "
        "count for every tied method.",
        "",
        "## Original versus optimized AM", "",
        f"All {len(panel['datasets']) * len(panel['budgets']) * panel['splits']} paired splits "
        "have identical ordered representatives, Hausdorff distance, macro recall, and accuracy.",
        f"Optimized AM was strictly faster on the split-mean runtime in "
        f"{len(panel['datasets']) * len(panel['budgets']) - len(slower)} of "
        f"{len(panel['datasets']) * len(panel['budgets'])} settings.",
    ]
    for label, exceptions in (("Embedding-budget exceptions", slower), ("Individual split exceptions", split_slower)):
        lines += ["", f"**{label}**"]
        if exceptions.empty:
            lines[-1] += " — none."
        for key, row in exceptions.iterrows():
            where = ", ".join(map(str, key))
            lines.append(f"- {where} — {row.original:.3f} ms original, {row.optimized:.3f} ms optimized.")

    for budget in [*panel["budgets"], "all"]:
        selected = statistics[statistics.budget == budget]
        lines += ["", f"## {'All 24 settings' if budget == 'all' else f'k = {budget}'}", "",
                  "| Method | Frontier | Smallest Hausdorff | Dominates Hopper | Dominates Treehopper |",
                  "|---|---:|---:|---:|---:|"]
        counts = selected.pivot(index="algorithm", columns="baseline", values="dominates")
        for method in panel["algorithms"]:
            row = selected[selected.algorithm == method].iloc[0]
            lines.append(f"| {method} | {row.frontier}/{row.settings} | {row.best_hausdorff}/{row.settings} | "
                         f"{counts.loc[method, 'hopper']}/{row.settings} | "
                         f"{counts.loc[method, 'treehopper']}/{row.settings} |")
        for baseline in BASELINES:
            lines += ["", f"### Against {baseline.capitalize()}", "",
                      "| Method | Hausdorff improvement (%) | Speedup (×) | Macro recall Δ (pp) | Accuracy Δ (pp) |",
                      "|---|---:|---:|---:|---:|"]
            rows = selected[selected.baseline == baseline].set_index("algorithm")
            for method in panel["algorithms"]:
                row = rows.loc[method]
                values = []
                for metric in COMPARISON_METRICS:
                    scale = 100 if metric.endswith("_delta") else 1
                    values.append(f"{scale * row[metric]:.2f} ± {scale * row[f'{metric}_split_sd']:.2f}")
                lines.append(f"| {method} | " + " | ".join(values) + " |")

    lines += ["", f"## {L} head-to-head over all settings", "",
              "| Opponent | L Hausdorff improvement | L speedup | L recall Δ (pp) | L accuracy Δ (pp) | "
              "L dominates | Opponent dominates |",
              "|---|---:|---:|---:|---:|---:|---:|"]
    opponents = [AM, "centroid"]
    direct = compare(candidates, FRONTIER_KEYS, L, opponents)
    for method, rows in direct.groupby("baseline", sort=False):
        reverse = compare(candidates, FRONTIER_KEYS, method, [L])
        lines.append(f"| {method} | {rows.hausdorff_improvement_pct.mean():+.2f}% | "
                     f"{rows.speedup.mean():.2f}× | {100 * rows.recall_delta.mean():+.2f} | "
                     f"{100 * rows.accuracy_delta.mean():+.2f} | {rows.dominates.sum()}/{len(rows)} | "
                     f"{reverse.dominates.sum()}/{len(reverse)} |")
    (output / "wrapper_algorithm_analysis.md").write_text("\n".join(lines) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, nargs="?", default=Path("results/bio_panel/wrapper"))
    parser.add_argument("--historical", type=Path, default=Path("results/bio_panel/am_comparison_runs.csv"))
    args = parser.parse_args()
    panel = json.loads(Path("config.json").read_text())["suite"]["bio_panel"]
    runs = pd.read_csv(args.output / "wrapper_runs.csv", float_precision="round_trip")
    profiles = pd.read_csv(args.output / "wrapper_profiles.csv", float_precision="round_trip")
    verification = verify(runs, args.historical, panel)
    means = report(runs, profiles, args.output, *verification)

    comparison, am_always_faster = analyze(runs, means, panel, args.output)
    figure_panel = panel
    colors = {name: color for name, (color, _) in PARETO_STYLE.items()}
    markers = {name: marker for name, (_, marker) in PARETO_STYLE.items()}
    if not am_always_faster:
        original_label = f"{AM} (original)"
        original = means[(means.algorithm == AM) & (means.stage == "original")].assign(algorithm=original_label)
        comparison = pd.concat([comparison, original])
        figure_panel = dict(panel, algorithms=[*panel["algorithms"], original_label])
    for budget in panel["budgets"]:
        filename = "hausdorff_runtime_pareto" if budget == 128 else f"hausdorff_runtime_pareto_k{budget}"
        figure(comparison[comparison.budget == budget], figure_panel, args.output, filename,
               "median_ms", "hausdorff_distance", "Mean construction time (ms)",
               "Mean Hausdorff distance", f"Fixed-budget sketch construction · k = {budget}",
               frontier=True, colors=colors, shared_labels=True, markers=markers)


if __name__ == "__main__":
    main()
