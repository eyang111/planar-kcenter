"""Verify and compare the paired adaptive and optimized biological benchmarks."""
import json
from itertools import product
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

import plot_bio_publication as publication
from report_bio_optimized_panels import KEYS, evaluate_runs
from report_bio_scvalue import evaluate

OUTPUT = Path("results/bio_main/adaptive_panel_comparison")
INPUTS = Path("saved_inputs/bio")
OPTIMIZED = Path("results/bio_main/optimized_panel_comparison/runs.csv")
HISTORICAL_ADAPTIVE = (
    Path("results/bio_panel/scvalue/rerun/adaptive/am_comparison_runs.csv"),
    Path("results/scatlashcl/adaptive_sweep_runs.csv"),
    Path("results/bio_geometry/benchmark_runs.csv"),
)
WRAPPERS = ("optimized", "adaptive")
QUALITY = ["macro_recall", "accuracy", "hausdorff_distance", "rare_preservation", "gini"]
ALLOCATION = ["native_k", "native_fraction", "topup_k", "fully_native",
              "lines_represented", "native_lines_represented", "topup_lines_added",
              "topup_recall_gain", "topup_hausdorff_reduction"]
METRICS = QUALITY + ["median_ms"] + ALLOCATION
FIXED_K = {"hopper", "treehopper", "scValue"}


def validate_repeats(runs, repeats):
    for row in runs.itertuples():
        times = np.fromstring(row.runtimes_ms, sep="|")
        if len(times) != repeats or not np.isfinite(times).all() or (times <= 0).any():
            raise ValueError(f"Invalid timing samples for {row.dataset}, {row.algorithm}")
        np.testing.assert_allclose(row.median_ms, np.median(times), rtol=1e-12, atol=1e-12)


def load():
    panel = json.loads((OUTPUT / "config.json").read_text())["suite"]["bio_panel"]
    scvalue = pd.concat([pd.read_csv(OUTPUT / "scvalue" / f"{dataset}_sketches.csv")
                         for dataset in panel["datasets"]], ignore_index=True)
    assert scvalue.status.eq("ok").all()
    scvalue = scvalue.assign(stage="native", native_k=scvalue.k, chosen_d=0, d=0)
    geometric = pd.read_csv(OUTPUT / "adaptive_comparison_runs.csv")
    raw = pd.concat([geometric, scvalue], ignore_index=True)
    validate_repeats(raw, panel["timing_repeats"])
    expected = set(product(panel["datasets"], panel["budgets"],
                           [*panel["algorithms"], "scValue"], range(panel["splits"])))
    results = []
    for wrapper in WRAPPERS:
        rows = raw[raw.stage.isin((wrapper, "native"))].copy()
        observed = list(rows[KEYS].itertuples(index=False, name=None))
        assert len(observed) == len(expected) and set(observed) == expected
        assert rows.k.eq(rows.budget).all() and rows.native_k.between(1, rows.k).all()
        assert rows.loc[rows.algorithm.isin(FIXED_K), "native_k"].eq(
            rows.loc[rows.algorithm.isin(FIXED_K), "k"]).all()
        results.append(evaluate_runs(rows, INPUTS).assign(wrapper=wrapper))
    return pd.concat(results, ignore_index=True)


def verify_history(runs):
    observed = runs[runs.wrapper.eq("optimized")]
    saved = pd.read_csv(OPTIMIZED)
    history = observed.merge(saved, on=KEYS, suffixes=("", "_saved"), validate="one_to_one")
    assert len(history) == len(observed)
    ordered = history.representative_indices.eq(history.representative_indices_saved)
    np.testing.assert_allclose(history[QUALITY], history[[f"{m}_saved" for m in QUALITY]], atol=2e-12, rtol=0)
    assert ordered.all() and history.native_k.eq(history.native_k_saved).all()

    adaptive = runs[runs.wrapper.eq("adaptive")]
    checks = []
    for path in HISTORICAL_ADAPTIVE:
        old = pd.read_csv(path).query("regime == 'matched-k'")
        comparison = adaptive.merge(old, on=KEYS, suffixes=("", "_saved"), validate="one_to_many")
        if not comparison.empty:
            exact = comparison.representative_indices.eq(comparison.representative_indices_saved)
            metrics = ["hausdorff_distance", "macro_recall", "accuracy"]
            same_quality = np.isclose(comparison[metrics], comparison[[f"{m}_saved" for m in metrics]],
                                      atol=2e-12, rtol=0).all(axis=1)
            checks.append(comparison[KEYS].assign(source=str(path), ordered_match=exact,
                          quality_match=same_quality,
                          native_count_match=comparison.native_k.eq(comparison.native_k_saved)))
    pd.concat(checks, ignore_index=True).to_csv(OUTPUT / "historical_adaptive_checks.csv", index=False)


def allocation(runs):
    results = []
    for dataset, group in runs.groupby("dataset"):
        payload = json.loads((INPUTS / f"{dataset}.json").read_text())
        points, labels = (np.asarray(payload[key]) for key in ("coordinates", "labels"))
        cache = {}
        for row in group.itertuples():
            selected = np.fromstring(row.representative_indices, dtype=int, sep="|")
            native = selected[:int(row.native_k)]
            total_types = len(np.unique(labels[selected]))
            native_types = len(np.unique(labels[native]))
            if len(native) == len(selected):
                hd, recall = row.hausdorff_distance, row.macro_recall
            else:
                key = row.split, tuple(native)
                if key not in cache:
                    cache[key] = evaluate(points, labels, payload["train_indices"][row.split], native)[:2]
                hd, recall = cache[key]
            results.append(dict(dataset=dataset, budget=row.budget, algorithm=row.algorithm,
                                split=row.split, wrapper=row.wrapper,
                                lines_represented=total_types, native_lines_represented=native_types,
                                topup_lines_added=total_types-native_types,
                                topup_recall_gain=row.macro_recall-recall,
                                topup_hausdorff_reduction=hd-row.hausdorff_distance))
    runs = runs.merge(pd.DataFrame(results), on=[*KEYS, "wrapper"], validate="one_to_one")
    return runs.assign(native_fraction=runs.native_k / runs.budget,
                       topup_k=runs.budget - runs.native_k, fully_native=runs.native_k.eq(runs.budget))


def summary(runs):
    key = ["wrapper", "dataset", "budget", "algorithm"]
    settings = runs.groupby(key)[METRICS].mean().reset_index()
    by_budget = settings.groupby(["wrapper", "budget", "algorithm"])[METRICS].mean().reset_index()
    wide = by_budget.pivot(index=["algorithm", "budget"], columns="wrapper", values=METRICS)
    for metric in METRICS:
        wide[(metric, "adaptive_minus_optimized")] = wide[(metric, "adaptive")] - wide[(metric, "optimized")]
    wide.columns = [f"{metric}_{wrapper}" for metric, wrapper in wide.columns]
    timing = settings.pivot(index=key[1:], columns="wrapper", values="median_ms")
    wide["mean_paired_adaptive_over_optimized_time"] = (
        timing.adaptive / timing.optimized).groupby(["algorithm", "budget"]).mean()
    wide.to_csv(OUTPUT / "by_algorithm_budget.csv")
    settings.to_csv(OUTPUT / "setting_means.csv", index=False)

    rows = []
    for (wrapper, dataset, budget), group in settings.groupby(key[:3]):
        for methods, subset in (("all", group), ("radius methods", group[~group.algorithm.isin(FIXED_K)])):
            rho = spearmanr(-subset.hausdorff_distance, subset.macro_recall).statistic
            rows.append((wrapper, dataset, budget, methods, len(subset), rho))
    pd.DataFrame(rows, columns=[*key[:3], "methods", "algorithm_count", "spearman_rho"]).to_csv(
        OUTPUT / "coverage_recall_correlations.csv", index=False)
    comparisons = []
    benchmarks = settings.set_index([*key[:3], "algorithm"])
    for baseline in sorted(FIXED_K):
        reference = benchmarks.xs(baseline, level="algorithm")
        differences = benchmarks[QUALITY + ["lines_represented"]].sub(
            reference[QUALITY + ["lines_represented"]])
        differences["speedup"] = reference.median_ms.div(benchmarks.median_ms)
        differences["wins_hd_recall_and_time"] = (
            differences.hausdorff_distance.lt(0)
            & differences.macro_recall.gt(0)
            & differences.speedup.gt(1))
        comparisons.append(differences.reset_index().assign(baseline=baseline))
    pd.concat(comparisons, ignore_index=True).to_csv(OUTPUT / "baseline_comparisons.csv", index=False)
    return settings, by_budget


def main():
    runs = load()
    verify_history(runs)
    runs = allocation(runs)
    runs.to_csv(OUTPUT / "verified_runs.csv", index=False)
    settings, by_budget = summary(runs)

    publication.plt.rcParams.update({"font.size": 9, "pdf.fonttype": 42,
                                     "axes.spines.top": False, "axes.spines.right": False})
    publication.paper_curves(by_budget[by_budget.wrapper.eq("adaptive")], publication.PRIMARY,
                             "budget", "adaptive_matched_budget", 2, output=OUTPUT)
    publication.aggregate_pareto(settings[settings.wrapper.eq("adaptive")],
                                 name="adaptive_pareto_aggregate", output=OUTPUT)


if __name__ == "__main__":
    main()
