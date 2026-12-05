"""Compare the original and selected panels using one optimized timing campaign."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

from report_bio_cf_rates import COMPARATORS, FAMILY, LOG_METRICS, log_severity, severity_summary
from report_bio_main import PANEL as SELECTED
from report_bio_multiobjective import DIRECTIONS, OBJECTIVES, compare_settings, correlations, costs
from report_bio_scvalue import evaluate

HISTORY = Path("results/bio_panel/scvalue/rerun")
MANIFEST = Path("results/bio_geometry/sources.csv")
KEYS = ["dataset", "budget", "algorithm", "split"]
OUTPUT = Path("results/bio_main/optimized_panel_comparison")


def load_runs(work, original):
    geometric = pd.read_csv(work / "geometric/wrapper_runs.csv", float_precision="round_trip")
    ids = pd.concat([pd.read_csv(path) for path in sorted((work / "scvalue").glob("*_sketches.csv"))])
    assert ids.status.eq("ok").all()
    ids = ids.assign(stage="native", native_k=ids.k, d=0, chosen_d=0)
    keep = geometric[geometric.stage.isin(["optimized", "native"])]
    runs = pd.concat([keep, ids], ignore_index=True)
    old = pd.read_csv(HISTORY / "wrapper/wrapper_runs.csv", float_precision="round_trip")
    old = old[old.stage.isin(["optimized", "native"])]
    old = pd.concat([old, *[pd.read_csv(HISTORY / f"{d}_sketches.csv") for d in original]])
    runs["timing_batch"] = np.where(runs.algorithm.eq("scValue"), "controlled scValue", "controlled C++")
    return runs, old


def evaluate_runs(runs, inputs):
    manifest = pd.read_csv(MANIFEST).set_index("dataset")
    scores = []
    for dataset, group in runs.groupby("dataset"):
        payload = (inputs / f"{dataset}.json").read_bytes()
        assert hashlib.sha256(payload).hexdigest() == manifest.at[dataset, "suite_input_sha256"], dataset
        data = json.loads(payload)
        coordinates, labels = map(np.asarray, (data["coordinates"], data["labels"]))
        rare = np.argsort(np.bincount(labels), kind="stable")[:2]
        evaluated = {}
        for row in group.itertuples():
            selected = np.fromstring(row.representative_indices, dtype=int, sep="|")
            assert len(selected) == row.budget == row.k
            key = row.split, row.representative_indices
            if key not in evaluated:
                evaluated[key] = evaluate(coordinates, labels, data["train_indices"][row.split], selected)
            hd, recall, accuracy, gini, counts, _, _ = evaluated[key]
            if row.algorithm != "scValue":
                np.testing.assert_allclose([hd, recall, accuracy],
                                           [row.hausdorff_distance, row.macro_recall, row.accuracy], atol=2e-12, rtol=0)
            scores.append(dict(dataset=dataset, budget=row.budget, algorithm=row.algorithm, split=row.split,
                               hausdorff_distance=hd, macro_recall=recall, accuracy=accuracy, gini=gini,
                               rare_preservation=(counts[rare] > 0).mean()))
    return runs.drop(columns=["hausdorff_distance", "macro_recall", "accuracy"]).merge(
        pd.DataFrame(scores), on=KEYS, validate="one_to_one")


def clusterfuck_statistics(protocol, means):
    dominance, severity = [], []
    for (dataset, budget), group in means.groupby(["dataset", "budget"]):
        family = group[group.algorithm.str.startswith("CLUSTERFUCKS-")].set_index("algorithm")
        meta = dict(protocol=protocol, dataset=dataset, budget=budget)
        for baseline in COMPARATORS:
            reference = group[group.algorithm.eq(baseline)]
            for name, objectives in OBJECTIVES.items():
                values, comparator = costs(family, objectives), costs(reference, objectives)[0]
                flags = (values <= comparator).all(axis=1) & (values < comparator).any(axis=1)
                dominance.extend(dict(**meta, algorithm=method, baseline=baseline, objective=name, dominates=win)
                                 for method, win in zip([*family.index, FAMILY], [*flags, flags.any()]))
            for metric, direction in DIRECTIONS.items():
                b = reference[metric].iloc[0]
                unit = "log2_factor" if metric in LOG_METRICS else "gini_points" if metric == "gini" else "percentage_points"
                values = family[metric].apply(lambda x: log_severity(b, x) if metric in LOG_METRICS else 100*direction*(b-x))
                values.loc[FAMILY] = values.max()
                for method, value in values.items():
                    severity.append(dict(**meta, algorithm=method, baseline=baseline, metric=metric, unit=unit, severity=value,
                                         outcome="win" if value > 0 else "loss" if value < 0 else "tie"))
    counts = pd.DataFrame(dominance).groupby(["protocol", "algorithm", "baseline", "objective"]).dominates.agg(
        wins="sum", settings="size").reset_index()
    counts["cf_percent"] = 100 * counts.wins / counts.settings
    details = pd.DataFrame(severity)
    return counts, details, pd.DataFrame(severity_summary(details, 24))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    args = parser.parse_args()
    original = json.loads(Path("config.json").read_text())["suite"]["bio_panel"]
    roster = original["algorithms"] + ["scValue"]
    datasets = original["datasets"]
    runs, old = load_runs(args.work, datasets)
    expected = pd.MultiIndex.from_product([sorted(set(datasets) | set(SELECTED)), [32, 64, 128], roster, range(5)], names=KEYS)
    assert pd.MultiIndex.from_frame(runs[KEYS]).sort_values().equals(expected.sort_values())
    assert runs.runtimes_ms.str.split("|").str.len().eq(5).all() and (runs.median_ms > 0).all()
    medians = runs.runtimes_ms.map(lambda samples: np.median(np.fromstring(samples, sep="|")))
    np.testing.assert_allclose(runs.median_ms, medians, atol=1e-12, rtol=1e-12)
    runs = evaluate_runs(runs, args.work / "inputs")
    verification = runs.merge(old[KEYS + ["representative_indices"]], on=KEYS, suffixes=("", "_historical"),
                              validate="one_to_one")
    verification["ordered_match"] = verification.representative_indices.eq(verification.representative_indices_historical)
    historic = pd.read_csv(HISTORY / "evaluated_runs.csv", float_precision="round_trip")
    historic = historic.query("protocol in ['optimized', 'scValue'] and budget in [32,64,128]")
    check = verification.merge(historic, on=KEYS, suffixes=("", "_historical"), validate="one_to_one")
    quality = [metric for metric in DIRECTIONS if metric != "median_ms"]
    check["quality_match"] = np.isclose(check[quality], check[[m+"_historical" for m in quality]], atol=2e-12, rtol=0).all(axis=1)
    for column in quality:
        check[column+"_difference"] = check[column] - check[column+"_historical"]
    assert len(check) == len(datasets) * 3 * len(roster) * 5
    # Reuse historical quality only where both the ordered sketch and all metrics agree.
    same = check[check.ordered_match & check.quality_match].set_index(KEYS)
    runs = runs.set_index(KEYS)
    runs.loc[same.index, quality] = same[[m+"_historical" for m in quality]].to_numpy()
    runs["quality_source"] = np.where(runs.index.isin(same.index), "historical_verified", "fresh")
    runs = runs.reset_index()
    OUTPUT.mkdir(parents=True, exist_ok=True)
    config = json.loads((args.work / "config.json").read_text())["suite"]["bio_panel"]
    assert all(config[key] == original[key] for key in original if key != "datasets")
    assert set(config["datasets"]) == set(datasets) | set(SELECTED)
    (OUTPUT / "panel_config.json").write_text(json.dumps(config, indent=2) + "\n")
    check[KEYS + ["ordered_match", "quality_match", "median_ms", "median_ms_historical"] +
          [m+"_difference" for m in quality]].to_csv(
        OUTPUT / "historical_verification.csv", index=False)
    runs.to_csv(OUTPUT / "runs.csv", index=False)
    # scValue is native fixed-k, so its sketches can also be checked on the two added views.
    expanded = pd.read_csv("results/zero_am/runs.csv").query("algorithm == 'scValue'")
    native = runs.query("algorithm == 'scValue' and dataset not in @datasets").merge(
        expanded[KEYS + ["representative_indices"]], on=KEYS, suffixes=("", "_expanded"),
        validate="one_to_one")
    assert len(native) == 30
    native["ordered_match"] = native.representative_indices.eq(native.representative_indices_expanded)
    native[KEYS + ["ordered_match"]].to_csv(OUTPUT / "added_scvalue_verification.csv", index=False)
    tables = {}
    for panel, members in [("original8_optimized", datasets), ("selected8_optimized", SELECTED)]:
        means = runs[runs.dataset.isin(members)].groupby(KEYS[:-1], as_index=False)[list(DIRECTIONS)].mean()
        assert len(means) == 24*len(roster)
        fronts, pairs = compare_settings(panel, means)
        rates, details, severity = clusterfuck_statistics(panel, means)
        wide = means.pivot(index=["dataset", "budget"], columns="algorithm", values=list(DIRECTIONS))
        pairwise = []
        for baseline in COMPARATORS:
            for method in roster:
                diff = wide.xs(method, axis=1, level="algorithm") - wide.xs(baseline, axis=1, level="algorithm")
                diff["paired_speedup"] = wide[("median_ms", baseline)] / wide[("median_ms", method)]
                diff["relative_hd_reduction"] = 1 - wide[("hausdorff_distance", method)] / wide[("hausdorff_distance", baseline)]
                pairwise.append(diff.reset_index().assign(algorithm=method, baseline=baseline))
        summary = pd.concat([means.groupby(["budget", "algorithm"], as_index=False)[list(DIRECTIONS)].mean(),
                             means.groupby("algorithm", as_index=False)[list(DIRECTIONS)].mean().assign(budget="overall")])
        for metric, direction in DIRECTIONS.items():
            summary[metric+"_rank"] = summary.groupby("budget")[metric].rank(method="min", ascending=direction == 1)
        pairwise = pd.concat(pairwise, ignore_index=True)
        differences = list(DIRECTIONS) + ["paired_speedup", "relative_hd_reduction"]
        pairwise_summary = pd.concat([
            pairwise.groupby(["budget", "algorithm", "baseline"], as_index=False)[differences].mean(),
            pairwise.groupby(["algorithm", "baseline"], as_index=False)[differences].mean().assign(budget="overall"),
        ])
        for name, table in dict(setting_means=means, metric_means=summary, frontiers=fronts,
                                frontier_counts=fronts.groupby("algorithm", as_index=False)[list(OBJECTIVES)].sum(),
                                primary_dominance=pairs, cf_rates=rates, severity_by_setting=details,
                                severity_summary=severity, correlations=correlations(panel, means),
                                pairwise=pairwise, pairwise_summary=pairwise_summary).items():
            tables.setdefault(name, []).append(pd.DataFrame(table).assign(panel=panel))
    for name, parts in tables.items():
        pd.concat(parts, ignore_index=True).to_csv(OUTPUT / f"{name}.csv", index=False)


if __name__ == "__main__":
    main()
