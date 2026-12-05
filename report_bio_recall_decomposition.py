"""Replay saved planar sketches and separate recall differences by type representation."""
import argparse
import hashlib
import json
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

from plot_bio_panel import AM_BIO
from plot_labels import PLANAR_COMPARISON_METHODS as METHODS, read_csv
from report_bio_geometry import COHORTS
from report_bio_scvalue import evaluate

W = "CLUSTERFUCKS-W"
PLACEMENT_METHODS = ("CLUSTERFUCKS-AM", AM_BIO, W, "centroid", "hopper")
PRIMARY = ((W, "hopper"), (AM_BIO, "hopper"), (AM_BIO, W), (AM_BIO, "CLUSTERFUCKS-AM"))
COMPARISONS = (*PRIMARY, *(pair for pair in combinations(PLACEMENT_METHODS, 2)
                          if pair not in PRIMARY and pair[::-1] not in PRIMARY))
KEYS = ["dataset", "budget", "split"]
CATEGORIES = ["neither", "second_only", "first_only", "both"]
COMPONENTS = [f"{name}_pp" for name in CATEGORIES]
FEATURES = ["cells", "margin_min", "margin_median", "enclosing_disk_radius",
            "elongation", "input_center_radius"]
PAIR_VIEWS = ("pbmc3k", "zheng68k")
RADIUS = 0.06


def load_saved(root):
    combined = read_csv(root / "bio_geometry/benchmark_runs.csv", float_precision="round_trip")
    atlas = read_csv(root / "scatlashcl/adaptive_sweep_runs.csv", float_precision="round_trip")
    missing = ~atlas.budget.isin(combined.loc[combined.dataset.eq("scatlashcl_umap"), "budget"])
    atlas = atlas[missing].assign(schedule="relative", relative_budget=lambda x: x.budget / 42,
                                  topup_k=lambda x: x.k - x.native_k,
                                  timing_batch=lambda x: "SCAtlasHCL · " + x.timing_batch)
    combined = pd.concat([combined, atlas[combined.columns]], ignore_index=True)
    prior = root / "bio_panel/scvalue/rerun"
    cached_runs = read_csv(prior / "adaptive/am_comparison_runs.csv").query("regime == 'matched-k'")
    cached_runs = cached_runs.set_index([*KEYS, "algorithm"]).representative_indices
    cached_types = read_csv(prior / "per_type.csv").query("protocol == 'adaptive' and regime == 'matched-k'")
    cached_types = dict(tuple(cached_types.groupby([*KEYS, "algorithm"])))
    return combined, cached_runs, cached_types


def replay(runs, inputs, root, cached_runs, cached_types):
    manifest = read_csv(root / "bio_geometry/sources.csv").set_index("dataset")
    rows, data_by_dataset = [], {}
    for dataset, subset in runs.query("regime == 'matched-k'").groupby("dataset"):
        payload = (inputs / f"{dataset}.json").read_bytes()
        if hashlib.sha256(payload).hexdigest() != manifest.at[dataset, "suite_input_sha256"]:
            raise ValueError(f"Saved split or embedding changed for {dataset}")
        data = json.loads(payload)
        points, labels, types = (np.asarray(data[key]) for key in ("coordinates", "labels", "types"))
        train = list(map(np.asarray, data["train_indices"]))
        data_by_dataset[dataset] = points, labels, types, train
        rare = np.argsort(np.bincount(labels), kind="stable")[:2]
        outcomes = {}
        for row in subset.itertuples():
            selected = np.fromstring(row.representative_indices, dtype=int, sep="|")
            if len(selected) != row.budget or len(set(selected)) != row.budget or not np.isin(selected, train[row.split]).all():
                raise ValueError(f"Invalid representatives in {dataset}, budget {row.budget}, split {row.split}")
            key = (dataset, row.budget, row.split, row.algorithm)
            cached = cached_types.get(key)
            source = "replayed"
            if cached is not None and cached_runs.get(key) == row.representative_indices:
                cached = cached.set_index("celltype").reindex(types)
                counts, tested, correct = (cached[col].to_numpy() for col in ("selected", "tested", "correct"))
                source = "saved"
            else:
                outcome_key = (row.split, row.representative_indices)
                if outcome_key not in outcomes:
                    outcomes[outcome_key] = evaluate(points, labels, train[row.split], selected)
                hd, _, accuracy, _, counts, tested, correct = outcomes[outcome_key]
                np.testing.assert_allclose([hd, accuracy], [row.hausdorff_distance, row.accuracy], atol=2e-12, rtol=0)
            np.testing.assert_array_equal(counts, np.bincount(labels[selected], minlength=len(types)))
            tested_mask = tested > 0
            scores = np.divide(correct, tested, out=np.full(len(types), np.nan), where=tested_mask)
            assert np.isclose(scores[tested_mask].mean(), row.macro_recall, rtol=0, atol=2e-12), key
            rows.append(pd.DataFrame(dict(
                dataset=dataset, budget=row.budget, split=row.split, algorithm=row.algorithm, celltype=types,
                selected=counts, tested=tested, correct=correct, recall=scores, native_k=row.native_k,
                rare=np.isin(np.arange(len(types)), rare), source=source,
            )))
    return pd.concat(rows, ignore_index=True), data_by_dataset


def performance(runs, types, overlap):
    matched = runs[runs.regime.eq("matched-k")].copy()
    radius = runs[runs.regime.eq("radius")].copy()
    baseline = radius[radius.algorithm.eq("farthest")].set_index(["dataset", "d", "split"]).k
    radius = radius.join(baseline.rename("gonzalez_centers"), on=["dataset", "d", "split"])
    radius["centers_over_gonzalez"] = radius.k / radius.gonzalez_centers
    groups = types.groupby([*KEYS, "algorithm"])
    composition = groups.agg(types=("celltype", "size"), represented_types=("selected", lambda x: (x > 0).sum()))
    composition["population_fraction"] = composition.represented_types / composition.types
    composition["rare_preservation"] = (types[types.rare].assign(preserved=lambda x: x.selected > 0)
                                          .groupby([*KEYS, "algorithm"]).preserved.mean())
    matched = matched.join(composition, on=[*KEYS, "algorithm"])
    matched["native_fraction"] = matched.native_k / matched.budget
    matched = matched.merge(matched[matched.algorithm.eq("hopper")][[*KEYS, "macro_recall", "hausdorff_distance",
                                                                    "median_ms", "timing_batch"]].rename(
        columns={"macro_recall": "hopper_recall", "hausdorff_distance": "hopper_hd",
                 "median_ms": "hopper_ms", "timing_batch": "hopper_timing_batch"}), on=KEYS, validate="many_to_one")
    matched["hausdorff_over_hopper"] = matched.hausdorff_distance / matched.hopper_hd
    matched["recall_gap_pp"] = 100 * (matched.macro_recall - matched.hopper_recall)
    matched["runtime_over_hopper"] = matched.median_ms / matched.hopper_ms
    matched["same_recorded_batch"] = matched.timing_batch.eq(matched.hopper_timing_batch)
    return (frame.join(overlap, on="dataset").sort_values(["overlap_macro", "budget", "split", "algorithm"])
            for frame in (radius, matched))


def decompose(types, matched):
    rows = []
    keys = [*KEYS, "celltype"]
    evaluated = types[types.tested.gt(0)]
    meta = matched[matched.algorithm.eq("hopper")].set_index(KEYS)[["relative_budget", "schedule", "overlap_macro"]]
    for first, second in COMPARISONS:
        a = evaluated[evaluated.algorithm.eq(first)].set_index(keys)
        b = evaluated[evaluated.algorithm.eq(second)].set_index(keys).reindex(a.index)
        np.testing.assert_array_equal(a.tested, b.tested)
        status = (a.selected.gt(0).astype(int) * 2 + b.selected.gt(0)).map(dict(enumerate(CATEGORIES)))
        cells = pd.DataFrame({"category": status, "delta": a.recall - b.recall}).reset_index()
        cells["absolute_delta"] = cells.delta.abs()
        categories = cells.groupby([*KEYS, "category"]).agg(delta=("delta", "sum"),
                         absolute_delta=("absolute_delta", "sum"), types=("delta", "size")).unstack(fill_value=0)
        total = cells.groupby(KEYS).delta.size()
        out = meta.copy()
        out["first"], out["second"] = first, second
        for category in CATEGORIES:
            out[f"{category}_pp"] = 100 * categories.delta.get(category, 0) / total
            out[f"{category}_types"] = categories.types.get(category, 0)
        out["evaluated_types"] = total
        out["omission_pp"] = out.first_only_pp + out.second_only_pp
        absolute = categories.absolute_delta
        denominator = absolute.sum(axis=1)
        out["omission_share_absolute"] = (absolute.get("first_only", 0) + absolute.get("second_only", 0)) / denominator.where(denominator > 0)
        recalled = matched.set_index([*KEYS, "algorithm"])
        a_runs = recalled.xs(first, level="algorithm")
        b_runs = recalled.xs(second, level="algorithm")
        out["recall_gap_pp"] = 100 * (a_runs.macro_recall - b_runs.macro_recall)
        out["first_native_k"], out["second_native_k"] = a_runs.native_k, b_runs.native_k
        out["both_native"] = a_runs.native_fraction.eq(1) & b_runs.native_fraction.eq(1)
        out["hd_gap"] = a_runs.hausdorff_distance - b_runs.hausdorff_distance
        out["represented_gap"] = a_runs.represented_types - b_runs.represented_types
        out["rare_gap_pp"] = 100 * (a_runs.rare_preservation - b_runs.rare_preservation)
        np.testing.assert_allclose(out[COMPONENTS].sum(axis=1), out.recall_gap_pp, rtol=0, atol=2e-10)
        np.testing.assert_array_equal(out[[f"{c}_types" for c in CATEGORIES]].sum(axis=1), total.reindex(out.index))
        rows.append(out.reset_index())
    return pd.concat(rows, ignore_index=True)


def omission_geometry(types, root, output):
    tables = [read_csv(root / f"bio_geometry/{dataset}_types.csv") for dataset in COHORTS]
    geometry = pd.concat(tables).query("split != 'full'").assign(
        split=lambda x: x.split.astype(int), elongation=lambda x: 1 - x.covariance_minor_major)
    rows = []
    frame = types.merge(geometry[["dataset", "split", "celltype", *FEATURES]],
                        on=["dataset", "split", "celltype"], validate="many_to_one")
    for setting, group in frame.groupby([*KEYS, "algorithm"]):
        for feature in FEATURES:
            data = group.dropna(subset=[feature])
            omitted = data.selected.eq(0)
            n, m = omitted.sum(), (~omitted).sum()
            if n and m:
                ranks = data[feature].rank()
                auc = (ranks[omitted].sum() - n*(n+1)/2)/(n*m)
                rows.append(dict(zip([*KEYS, "algorithm"], setting), feature=feature, n_omitted=n,
                                 n_represented=m, omitted_vs_represented_auc=auc))
    scores = pd.DataFrame(rows)
    scores.to_csv(output / "omission_geometry_auc.csv", index=False)
    by_cohort = scores.groupby(["algorithm", "feature", "dataset"]).omitted_vs_represented_auc.mean()
    by_cohort.groupby(level=[0, 1]).agg(["mean", "count"]).to_csv(output / "omission_geometry_summary.csv")


def paired_views(data, raw, decomposed, labeled, output):
    rows = []
    for cohort in PAIR_VIEWS:
        umap, tsne = (f"{cohort}_{view}_paired" for view in ("umap", "tsne"))
        u = pd.read_csv(labeled / f"{umap}_labels.csv")[["barcode", "celltype"]]
        t = pd.read_csv(labeled / f"{tsne}_labels.csv")[["barcode", "celltype"]]
        pd.testing.assert_frame_equal(u.sort_values("barcode").reset_index(drop=True),
                                      t.sort_values("barcode").reset_index(drop=True))
        for us, ts in zip(data[umap][3], data[tsne][3]):
            np.testing.assert_array_equal(u.barcode.iloc[us].sort_values().to_numpy(),
                                          t.barcode.iloc[ts].sort_values().to_numpy())
        for frame, keys, values, analysis in (
            (raw, ["budget", "split", "algorithm"], ["macro_recall", "hausdorff_distance",
                                                  "population_fraction", "rare_preservation"], "metric"),
            (decomposed, ["budget", "split", "first", "second"], ["recall_gap_pp", "omission_pp", "both_pp"], "decomposition"),
        ):
            u, t = (frame[frame.dataset.eq(dataset)].set_index(keys)[values] for dataset in (umap, tsne))
            set_name = pd.concat([u.add_suffix("_umap"), t.add_suffix("_tsne"), (t-u).add_suffix("_tsne_minus_umap")], axis=1)
            rows.append(set_name.reset_index().assign(cohort=cohort, analysis=analysis))
    pd.concat(rows, ignore_index=True).to_csv(output / "paired_embedding_differences.csv", index=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path)
    parser.add_argument("labeled", type=Path, help="labeled CSVs for the four paired views")
    parser.add_argument("--results", type=Path, default=Path("results"))
    args = parser.parse_args()
    root = args.results
    output = root / "bio_geometry/recall_decomposition"
    output.mkdir(parents=True, exist_ok=True)
    runs, cached_runs, cached_types = load_saved(root)
    types, data = replay(runs, args.inputs, root, cached_runs, cached_types)
    types.to_csv(output / "per_population.csv.gz", index=False, compression={"method":"gzip", "mtime":0})
    profiles = read_csv(root / "bio_geometry/embedding_profiles.csv").set_index("dataset")
    radius, matched = performance(runs, types, profiles.overlap_macro)
    for name, frame in (("fixed_radius", radius), ("matched_budget", matched)):
        frame.drop(columns=["representative_indices", "runtimes_ms"]).to_csv(output / f"{name}.csv", index=False)
    decomposed = decompose(types, matched)
    decomposed.to_csv(output / "paired_contributions.csv", index=False)
    omission_geometry(types, root, output)
    paired_views(data, matched, decomposed, args.labeled, output)
    print(f"Verified {len(decomposed):,} pairs. Per-type rows by source: {types.source.value_counts().to_dict()}")


if __name__ == "__main__":
    main()
