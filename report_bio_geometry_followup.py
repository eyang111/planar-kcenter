"""Explore the real-data geometry hypothesis using saved benchmark and geometry CSVs."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.ticker import MaxNLocator

from plot_bio_panel import AM, AM_BIO, plt
from plot_labels import read_csv
from report_bio_geometry import COHORTS, DETAILED_BUDGETS, name_of, plot_geometry_curves
from report_scatlashcl_sweep import save

COMPARATORS = ("hopper", "CLUSTERFUCKS-W", AM)
PREDICTORS = {
    "overlap_macro": "Macro overlap $O(d)$",
    "median_inter_type_gap": "Median minimum inter-type gap",
    "median_input_center_radius": "Median input-centered radius",
    "elongation": "Mean elongation (1 − minor / major)",
    "size_gini": "Population size Gini",
}
DATASET_COLORS = dict(zip(COHORTS, plt.cm.tab20(np.arange(len(COHORTS)))))


def dataset_legend(fig):
    handles = [plt.Line2D([], [], marker="o", color=DATASET_COLORS[dataset], ls="", ms=4,
                          label=title) for dataset, title in COHORTS.items()]
    fig.legend(handles=handles, loc="outside lower center", ncol=4, frameon=False, fontsize=8)


def recall_associations(common, types, curves, output, *, write_tables=True):
    gaps = common.groupby(["dataset", "algorithm"]).macro_recall.mean().unstack()
    features = types.groupby("dataset").agg(
        median_inter_type_gap=("margin_min", "median"),
        median_input_center_radius=("input_center_radius", "median"),
        mean_covariance_ratio=("covariance_minor_major", "mean"),
    )
    features["elongation"] = 1 - features.mean_covariance_ratio
    records, points = [], []
    for radius in (0.03, 0.06, 0.12):
        geometry = curves[np.isclose(curves.radius, radius)].set_index("dataset")
        geometry = features.join(geometry[["overlap_macro", "separated_one_center", "size_gini"]])
        for method in COMPARATORS:
            frame = geometry.assign(gap_pp=100*(gaps[AM_BIO] - gaps[method]))
            points.append(frame.assign(radius=radius, comparator=method).reset_index())
            for predictor in (*PREDICTORS, "separated_one_center"):
                observed = frame[[predictor, "gap_pp"]].dropna()
                rho = observed[predictor].corr(observed.gap_pp, method="spearman")
                ranges = []
                for dataset in observed.index:
                    subset = observed.drop(dataset)
                    if subset[predictor].nunique() > 1 and subset.gap_pp.nunique() > 1:
                        ranges.append(subset[predictor].corr(subset.gap_pp, method="spearman"))
                without_atlas = observed.drop(index="scatlashcl_umap")
                rho_without = np.nan
                if without_atlas[predictor].nunique() > 1:
                    rho_without = without_atlas[predictor].corr(without_atlas.gap_pp, method="spearman")
                records.append(dict(radius=radius, predictor=predictor, comparator=method, n=len(observed),
                                    spearman_rho=rho, without_scatlashcl_rho=rho_without,
                                    omit_one_min=min(ranges, default=np.nan),
                                    omit_one_max=max(ranges, default=np.nan)))
    scatter_data = pd.concat(points, ignore_index=True)
    correlations = pd.DataFrame(records)
    if write_tables:
        scatter_data.to_csv(output / "recall_geometry_points.csv", index=False)
    if write_tables:
        correlations.to_csv(output / "recall_geometry_correlations.csv", index=False)

    fig, axes = plt.subplots(3, 5, figsize=(13.3, 7.5), sharey="row", layout="constrained")
    for method, row in zip(COMPARATORS, axes):
        frame = scatter_data[np.isclose(scatter_data.radius, 0.06) & scatter_data.comparator.eq(method)]
        coeffs = correlations[np.isclose(correlations.radius, 0.06) & correlations.comparator.eq(method)]
        for (key, label), ax in zip(PREDICTORS.items(), row):
            ax.scatter(frame[key], frame.gap_pp, c=frame.dataset.map(DATASET_COLORS), s=20,
                       edgecolors="0.2", linewidths=0.25)
            ax.axhline(0, color="0.6", lw=0.75)
            rho = coeffs.loc[coeffs.predictor.eq(key), "spearman_rho"].iloc[0]
            ax.text(0.04, 0.96, f"$\\rho$ = {rho:+.2f}", transform=ax.transAxes, va="top", fontsize=8)
            if method == COMPARATORS[-1]:
                ax.set_xlabel(label)
        row[0].set_ylabel(f"vs. {name_of(method)} (pp)")
    fig.suptitle(f"{AM_BIO} · recall differences at shared budgets", fontsize=11)
    dataset_legend(fig)
    save(fig, output, "recall_vs_population_geometry")


def cover_recall(common, output, *, write_tables=True):
    metrics = ["hausdorff_distance", "macro_recall"]
    common = common.copy()
    avg = common.groupby(["dataset", "budget"])[metrics].transform("mean")
    common[["hausdorff_centered", "recall_centered"]] = common[metrics] - avg
    if write_tables:
        common[["dataset", "budget", "algorithm", *metrics, "hausdorff_centered", "recall_centered"]].to_csv(
            output / "hausdorff_recall_points.csv", index=False)
    within = common.groupby(["dataset", "budget"])[metrics].corr(method="spearman")
    within = within.loc[(slice(None), slice(None), "hausdorff_distance"), "macro_recall"].droplevel(2)
    within = within.rename("within_embedding_rho").reset_index()
    if write_tables:
        within.to_csv(output / "hausdorff_recall_by_embedding.csv", index=False)
    records = []
    fig, axes = plt.subplots(2, 3, figsize=(10.6, 6.2), layout="constrained")
    for column, budget in enumerate(DETAILED_BUDGETS):
        data = common[common.budget.eq(budget)]
        rhos = within[within.budget.eq(budget)].within_embedding_rho
        record = dict(budget=budget,
                      raw_spearman=data.hausdorff_distance.corr(data.macro_recall, method="spearman"),
                      centered_pearson=data.hausdorff_centered.corr(data.recall_centered),
                      mean_within_embedding_spearman=rhos.mean(), embeddings_with_defined_rho=rhos.count())
        records.append(record)
        for row, (distance, recall) in enumerate((metrics, ["hausdorff_centered", "recall_centered"])):
            ax = axes[row, column]
            ax.scatter(data[distance], 100*data[recall], c=data.dataset.map(DATASET_COLORS),
                       s=18, edgecolors="0.25", linewidths=0.25, alpha=0.83)
            ax.grid(alpha=0.2)
            if row == 0:
                ax.set_title(f"$k={budget}$ · pooled $\\rho$ = {record['raw_spearman']:+.2f}")
                ax.set_xlabel("Hausdorff distance")
            else:
                ax.set_title(f"Mean within-embedding $\\rho$ = {rhos.mean():+.2f}")
                ax.set_xlabel("Hausdorff distance − embedding mean")
                ax.xaxis.set_major_locator(MaxNLocator(5))
                ax.axhline(0, color="0.65", lw=0.7)
                ax.axvline(0, color="0.65", lw=0.7)
    axes[0, 0].set_ylabel("Held-out macro recall (%)")
    axes[1, 0].set_ylabel("Macro recall − embedding mean (pp)")
    dataset_legend(fig)
    save(fig, output, "hausdorff_vs_recall")
    if write_tables:
        pd.DataFrame(records).to_csv(output / "hausdorff_recall_by_budget.csv", index=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("results/bio_geometry"))
    parser.add_argument("--plots-only", action="store_true")
    args = parser.parse_args()
    plt.rcParams.update({"font.size": 8.5, "pdf.fonttype": 42, "axes.spines.top": False,
                         "axes.spines.right": False, "axes.titleweight": "normal"})
    types = pd.concat([read_csv(args.out / f"{dataset}_types.csv").query("split == 'full'")
                       for dataset in COHORTS])
    curves = pd.concat([read_csv(args.out / f"{dataset}_curves.csv").query("split == 'full'")
                        for dataset in COHORTS])
    common = read_csv(args.out / "benchmark_means.csv").query("regime == 'matched-k' and schedule == 'common'")
    plot_geometry_curves(types, curves, args.out)
    recall_associations(common, types, curves, args.out, write_tables=not args.plots_only)
    cover_recall(common, args.out, write_tables=not args.plots_only)


if __name__ == "__main__":
    main()
