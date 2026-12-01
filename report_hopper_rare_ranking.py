"""Audit rare-type rankings and paired recall using saved sketches only."""
from pathlib import Path

import numpy as np
import pandas as pd

source = Path("results/zero_am")
history = Path("results/bio_panel/scvalue/rerun")
out = source / "hopper_audit"
out.mkdir(exist_ok=True)

keys = ["dataset", "split", "budget"]
type_keys = keys + ["celltype"]
metrics = ["two_rarest_recall", "two_rarest_representation"]
comparators = ["CLUSTERFUCKS-AM-bio", "CLUSTERFUCKS-L", "CLUSTERFUCKS-AM (zero offset)"]
runs = pd.read_csv(source / "runs.csv")
types = pd.read_csv(source / "per_population.csv.gz")
hopper = runs.query("algorithm == 'hopper'")
gonzalez = runs.query("algorithm == 'farthest'")
assert len(hopper.merge(gonzalez, on=keys + ["representative_indices"])) == 240

old_types = pd.read_csv(history / "per_type.csv").query("budget in [32, 64, 128]")
old_paths = {
    "coarse": "am_comparison_runs.csv",
    "adaptive": "adaptive/am_comparison_runs.csv",
    "optimized": "wrapper/wrapper_runs.csv",
}
verification = []
historical = []
for protocol, filename in old_paths.items():
    old = pd.read_csv(history / filename).query("budget in [32, 64, 128] and algorithm == 'hopper'")
    matched = hopper.merge(old, on=keys, suffixes=("", "_old"), validate="one_to_one")
    past = old_types.query("protocol == @protocol")
    past_hopper = past.query("algorithm == 'hopper'")
    current_hopper = types.query("algorithm == 'hopper'")
    matched_types = past_hopper.merge(current_hopper, on=type_keys, suffixes=("_old", ""), validate="one_to_one")
    assert len(matched) == 120 and len(matched_types) == len(past_hopper)
    checks = {
        "ordered_sketch_matches": matched.representative_indices.eq(matched.representative_indices_old).sum(),
        "distinct_full_budget_and_native": sum(
            len(indices.split("|")) == len(set(indices.split("|"))) == k == native
            for indices, k, native in zip(matched.representative_indices, matched.budget, matched.native_k)
        ),
        "macro_recall_matches": np.isclose(matched.macro_recall, matched.macro_recall_old, atol=1e-12, rtol=0).sum(),
        "hausdorff_matches": np.isclose(matched.hausdorff_distance, matched.hausdorff_distance_old, atol=1e-12, rtol=0).sum(),
        "per_type_rows": len(matched_types),
        "per_type_matches": (
            matched_types.selected.eq(matched_types.selected_old)
            & matched_types.tested.eq(matched_types.tested_old)
            & matched_types.two_rarest.eq(matched_types.rare)
            & np.isclose(matched_types.recall, matched_types.recall_old, atol=1e-12, rtol=0, equal_nan=True)
        ).sum(),
    }
    verification.append(dict(protocol=protocol, sketches=len(matched), **checks))
    rare = past[past.rare].copy()
    rare["two_rarest_recall"] = rare.recall.where(rare.tested.gt(0))
    rare["two_rarest_representation"] = rare.selected.gt(0)
    values = rare.groupby(keys + ["algorithm"], as_index=False)[metrics].mean()
    historical.append(values.assign(panel=protocol))

pd.DataFrame(verification).to_csv(out / "hopper_verification.csv", index=False)
original = set(old.dataset)
common = set(runs.query("algorithm == 'maxcov'").dataset)
panels = {
    "available": runs,
    "common14": runs[runs.dataset.isin(common)],
    "full16": runs[runs.algorithm.ne("maxcov")],
    "original8": runs[runs.dataset.isin(original)],
    "added8": runs[~runs.dataset.isin(original)],
}
summaries = []
for group in [*(data.assign(panel=panel) for panel, data in panels.items()), *historical]:
    for budget in [32, 64, 128, "overall"]:
        data = group if budget == "overall" else group[group.budget.eq(budget)]
        settings = data.groupby(["dataset", "budget", "algorithm"], as_index=False)[metrics].mean()
        embeddings = settings.groupby(["dataset", "algorithm"], as_index=False)[metrics].mean()
        summary = embeddings.groupby("algorithm")[metrics].mean()
        summary["embeddings"] = embeddings.groupby("algorithm").size()
        for metric in metrics:
            summary[metric + "_rank"] = summary[metric].rank(method="min", ascending=False).astype(int)
        summaries.append(summary.reset_index().assign(panel=group.panel.iloc[0], budget=budget))
pd.concat(summaries).to_csv(out / "rankings.csv", index=False)

paired = types.query("algorithm == 'hopper'").merge(
    types[types.algorithm.isin(comparators)], on=type_keys, suffixes=("_hopper", "_other")
)
for col in ["two_rarest", "tested", "training_fraction"]:
    assert paired[col + "_hopper"].equals(paired[col + "_other"])
paired = paired.rename(columns={"algorithm_other": "comparison", "two_rarest_hopper": "two_rarest"})
paired["representation"] = np.select(
    [paired.selected_hopper.gt(0) & paired.selected_other.gt(0), paired.selected_hopper.gt(0), paired.selected_other.gt(0)],
    ["both", "only_hopper", "only_comparator"], default="neither"
)
paired["hopper_minus_comparator_pp"] = 100 * (paired.recall_hopper - paired.recall_other)
paired.to_csv(out / "population_split_differences.csv.gz", index=False)
evaluated = paired[paired.tested_hopper.gt(0)]
population = evaluated.groupby(["dataset", "budget", "comparison", "celltype", "two_rarest"])
population.agg(
    splits=("split", "size"), training_fraction=("training_fraction_hopper", "mean"),
    hopper_recall=("recall_hopper", "mean"), comparator_recall=("recall_other", "mean"),
    hopper_minus_comparator_pp=("hopper_minus_comparator_pp", "mean"),
).to_csv(out / "population_means.csv")

rare = evaluated[evaluated.two_rarest].copy()
pair_keys = keys + ["comparison"]
categories = ["both", "only_hopper", "only_comparator", "neither"]
for category in categories:
    rare[category + "_pp"] = rare.hopper_minus_comparator_pp.where(rare.representation.eq(category), 0)
contributions = [category + "_pp" for category in categories]
columns = ["hopper_minus_comparator_pp"] + contributions
decomposition = rare.groupby(pair_keys)[columns].mean().reset_index()
expected = runs[runs.algorithm.isin(comparators)].merge(hopper, on=keys, suffixes=("", "_hopper"))
expected = expected.rename(columns={"algorithm": "comparison"})
check = decomposition.merge(expected, on=pair_keys, validate="one_to_one")
assert len(check) == len(expected) == 720
assert np.allclose(check[contributions].sum(axis=1), check.hopper_minus_comparator_pp, atol=1e-12)
assert np.allclose(check.hopper_minus_comparator_pp, 100 * (check.two_rarest_recall_hopper - check.two_rarest_recall), atol=1e-12)
decomposition.to_csv(out / "split_decomposition.csv", index=False)
by_dataset = decomposition.groupby(["dataset", "budget", "comparison"])[columns].mean().reset_index()
by_dataset.to_csv(out / "dataset_budget_differences.csv", index=False)
overall = by_dataset.groupby(["dataset", "comparison"])[columns].mean().reset_index()
overall.to_csv(out / "dataset_differences.csv", index=False)
