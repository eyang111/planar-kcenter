"""Compare sketching performance and embedding geometry on the expanded planar panel."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from plot_bio_panel import AM, AM_BIO, TITLES, plt
from plot_labels import algorithm_legend, plot_algorithm
from plot_labels import PLANAR_COMPARISON_METHODS as METHODS
from plot_labels import display_name as name_of, read_csv
from report_scatlashcl_sweep import save

EXPANDED_TITLES = {
    "scatlashcl_umap": "SCAtlasHCL",
    "macparland_umap": "MacParland liver",
    "scgpt_pancreas_umap": "Human pancreas query",
    "sc_celseq2_umap": "CEL-seq2 · 3 lines",
    "sc_celseq2_5cl_umap": "CEL-seq2 · 5 lines",
    "zhengmix4uneq_umap": "Zhengmix4uneq",
    "zhengmix8uneq_umap": "Zhengmix8uneq",
    "endocrinogenesis_umap": "Pancreatic endocrinogenesis",
}
COHORTS = {**TITLES, **EXPANDED_TITLES}
DETAILED_BUDGETS = (32, 64, 128)
COVER_METHODS = (*METHODS, "farthest")


def combined_runs(datasets, fresh, gonzalez, repo, fine):
    original = read_csv(repo / "bio_panel/adaptive/am_comparison_runs.csv")
    atlas = read_csv(repo / "scatlashcl/bio_runs.csv")
    pieces = [
        original.assign(timing_batch="Original eight · adaptive panel", schedule="common"),
        atlas.query("protocol == 'adaptive' and budget in @DETAILED_BUDGETS").assign(
            timing_batch="SCAtlasHCL · adaptive original cohort", schedule="common"),
        atlas.query("protocol == 'optimized' and regime == 'radius'").assign(
            timing_batch="SCAtlasHCL · fixed radius original cohort", schedule="common"),
        read_csv(fresh / "fixed_radius.csv").assign(timing_batch="New cohorts · fixed radius", schedule="common"),
        read_csv(fresh / "adaptive.csv").assign(timing_batch="New cohorts · adaptive", schedule="common"),
        read_csv(gonzalez / "fixed_radius.csv").assign(timing_batch="Gonzalez · fixed radius replay", schedule="common"),
    ]
    for path in fine:
        pieces.append(read_csv(path).assign(timing_batch=f"Relative sweep · {path.parent.name}", schedule="relative"))
    atlas_sweep = read_csv(repo / "scatlashcl/adaptive_sweep_runs.csv")
    pieces.append(atlas_sweep.query("21 <= budget <= 42 and budget not in @DETAILED_BUDGETS").assign(
        timing_batch="SCAtlasHCL · " + atlas_sweep.timing_batch, schedule="relative"))
    runs = pd.concat(pieces, ignore_index=True)
    runs = runs[runs.algorithm.isin(COVER_METHODS) & runs.dataset.isin(datasets)].copy()
    keys = ["dataset", "algorithm", "split", "regime", "d", "budget"]
    if runs.duplicated(keys).any():
        raise ValueError("Duplicate setting in expanded panel")
    for metric in ("relative_budget", "normalized_recall", "topup_k"):
        runs[metric] = np.nan
    for dataset, data in datasets.items():
        subset = runs[runs.dataset.eq(dataset)]
        expected = 5 * (len(COVER_METHODS) * 3 + len(METHODS) * len(DETAILED_BUDGETS))
        if len(subset[subset.schedule.eq("common")]) != expected:
            raise ValueError(f"Missing common-budget or fixed-radius results for {dataset}")
        labels = np.array(data["labels"])
        m = len(data["types"])
        for row in subset.itertuples():
            reps = np.fromstring(row.representative_indices, sep="|", dtype=int)
            if len(reps) != row.k or len(set(reps)) != row.k or not np.isin(
                    reps, data["train_indices"][row.split]).all():
                raise ValueError(f"Invalid sketch in {dataset}, {row.algorithm}, {row.split}")
            runs.at[row.Index, "lines_represented"] = len(np.unique(labels[reps]))
            if row.regime == "matched-k":
                if row.k != row.budget or not 0 < row.native_k <= row.k:
                    raise ValueError(f"Invalid native count or budget in {dataset}")
                runs.at[row.Index, "relative_budget"] = row.k / m
                runs.at[row.Index, "normalized_recall"] = row.macro_recall / min(1, row.k / m)
                runs.at[row.Index, "topup_k"] = row.k - row.native_k
    if runs.normalized_recall.gt(1 + 1e-12).any():
        raise ValueError("Observed recall exceeded the matched-budget ceiling")
    return runs[[*keys, "schedule", "k", "native_k", "topup_k", "chosen_d", "relative_budget", "macro_recall",
                 "normalized_recall", "lines_represented", "hausdorff_distance", "accuracy",
                 "timing_batch", "median_ms", "runtimes_ms", "representative_indices"]]


def summarize(runs, output):
    keys = ["dataset", "algorithm", "regime", "schedule", "d", "budget", "relative_budget"]
    metrics = ["k", "macro_recall", "normalized_recall", "lines_represented", "native_k",
               "topup_k", "hausdorff_distance", "median_ms"]
    summary = runs.groupby(keys, dropna=False)[metrics].mean().reset_index()
    matched = runs[runs.regime.eq("matched-k")]
    records = []
    for (dataset, budget), group in matched.groupby(["dataset", "budget"]):
        base = group[group.algorithm.eq(AM_BIO)].set_index("split")
        for method in METHODS:
            if method == AM_BIO:
                continue
            other = group[group.algorithm.eq(method)].set_index("split")
            delta = 100 * (base.macro_recall - other.macro_recall)
            native = delta[(base.topup_k == 0) & (other.topup_k == 0)]
            records.append(dict(dataset=dataset, budget=budget, comparator=method,
                                pairs=len(delta), mean_gap_pp=delta.mean(), split_sd_pp=delta.std(),
                                wins=(delta > 1e-12).sum(), ties=(delta.abs() <= 1e-12).sum(),
                                losses=(delta < -1e-12).sum(), native_pairs=len(native),
                                native_gap_pp=native.mean(), native_wins=(native > 1e-12).sum(),
                                native_ties=(native.abs() <= 1e-12).sum(), native_losses=(native < -1e-12).sum()))
    pd.DataFrame(records).to_csv(output / "paired_recall.csv", index=False)
    summary.to_csv(output / "benchmark_means.csv", index=False)
    return summary


def gallery(datasets, output, *, write_key=True):
    fig, axes = plt.subplots(4, 4, figsize=(13, 10), layout="constrained")
    key_rows = []
    for dataset, ax in zip(COHORTS, axes.flat):
        points = np.asarray(datasets[dataset]["coordinates"])
        labels = np.asarray(datasets[dataset]["labels"])
        types = datasets[dataset]["types"]
        # Color by type, reserving hue and a numeric label for dense panels.
        colors = plt.cm.tab20(np.arange(len(types)) % 20) if len(types) <= 20 else plt.cm.turbo(
            np.linspace(0.06, 0.94, len(types)))
        for i, label in enumerate(types):
            cells = points[labels == i]
            ax.scatter(*cells.T, color=colors[i], s=1.5 if len(points) > 10_000 else 3,
                       linewidths=0, alpha=0.65, rasterized=True)
            if len(types) <= 12 and len(cells) > 10:
                center = np.median(cells, axis=0)
                ax.annotate(str(i + 1), center, color="0.1", fontsize=7, ha="center", va="center",
                            bbox=dict(boxstyle="circle,pad=0.12", fc="white", ec="none", alpha=0.8))
            key_rows.append(dict(dataset=dataset, number=i+1, celltype=label,
                                 color=plt.matplotlib.colors.to_hex(colors[i]), cells=len(cells)))
        ax.set_title(f"{COHORTS[dataset]} · {len(types)} types", fontsize=9)
        ax.set_aspect("equal")
        ax.axis("off")
    fig.suptitle("Biological benchmark embeddings")
    save(fig, output, "embedding_gallery")
    if write_key:
        pd.DataFrame(key_rows).to_csv(output / "embedding_gallery_labels.csv", index=False)


def plot_geometry_curves(types, curves, output):
    fig, axes = plt.subplots(2, 2, figsize=(11, 7.1), sharex=True, sharey=True, layout="constrained")
    for col, group in enumerate((TITLES, EXPANDED_TITLES)):
        for i, dataset in enumerate(group):
            values = curves[curves.dataset.eq(dataset)]
            color = plt.cm.tab10(i)
            axes[0, col].plot(values.radius, values.overlap_macro, color=color, label=COHORTS[dataset])
            populations = types[types.dataset.eq(dataset)]
            intervals = populations[populations.input_center_radius < populations.margin_min]
            endpoints = np.r_[intervals.input_center_radius, intervals.margin_min]
            radii = np.unique(np.r_[0, endpoints[(0 < endpoints) & (endpoints < values.radius.max())],
                                    values.radius.max()])
            feasible = ((populations.input_center_radius.to_numpy() <= radii[:, None]) &
                        (radii[:, None] < populations.margin_min.to_numpy())).mean(axis=1)
            axes[1, col].step(radii, feasible, color=color, where="post")
        axes[0, col].set_title(["Original eight embeddings", "SCAtlasHCL and added embeddings"][col])
        axes[0, col].legend(loc="lower right", fontsize=7, frameon=False)
        axes[1, col].set_xlabel("Normalized radius $d$")
    axes[0, 0].set_ylabel("Macro overlap $O(d)$")
    axes[1, 0].set_ylabel("Separated one-center fraction $F(d)$")
    for ax in axes.flat:
        ax.grid(alpha=0.2)
        for radius in (0.03, 0.06, 0.12):
            ax.axvline(radius, color="0.7", lw=0.7, ls=":", zorder=0)
    save(fig, output, "overlap_and_separation")


def geometry_figures(types, curves, output, *, write_profile=True):
    plot_geometry_curves(types, curves, output)
    type_metrics = ["mean_purity", "silhouette", "covariance_minor_major", "same_type_nn_cv"]
    profile = types.groupby("dataset")[type_metrics].mean()
    profile = profile.join(curves[np.isclose(curves.radius, 0.06)].set_index("dataset")[
        ["overlap_macro", "separated_one_center", "margin_guaranteed", "types", "size_gini"]])
    profile = profile.reindex(COHORTS)
    if write_profile:
        profile.to_csv(output / "embedding_profiles.csv")
    panels = {
        "mean_purity": "Mean 10-NN purity", "overlap_macro": "$O(0.06)$",
        "covariance_minor_major": "Covariance minor / major", "same_type_nn_cv": "Same-type NN distance CV",
    }
    fig, axes = plt.subplots(1, 4, figsize=(11.2, 5.4), sharey=True, layout="constrained")
    positions = np.arange(len(profile))
    for ax, (metric, title) in zip(axes, panels.items()):
        ax.scatter(profile[metric], positions, c=["#365784"]*len(TITLES) + ["#bf452b"]*len(EXPANDED_TITLES), s=20)
        ax.set_title(title, fontsize=9)
        ax.grid(axis="y", alpha=0.2)
    axes[0].set_yticks(positions, [COHORTS[x] for x in profile.index])
    axes[0].invert_yaxis()
    fig.suptitle("Population geometry · equal weight per type")
    save(fig, output, "geometry_profiles")
    return profile


def performance_figures(summary, output):
    for fixed, stem, panels in (
        (True, "fixed_radius", {"k": "Center count", "macro_recall": "Macro recall (%)",
                               "hausdorff_distance": "Hausdorff distance"}),
        (False, "matched_budget", {"macro_recall": "Macro recall (%)",
                                   "normalized_recall": "Recall / ceiling (%)",
                                   "lines_represented": "Populations represented",
                                   "hausdorff_distance": "Hausdorff distance",
                                   "median_ms": "Construction time (ms)", "topup_k": "Gonzalez top-up"}),
    ):
        ncols = len(panels)
        fig, axes = plt.subplots(len(COHORTS), ncols, figsize=(max(7.5, ncols*1.92), 20),
                                 squeeze=False, layout="constrained")
        methods = COVER_METHODS if fixed else METHODS
        data = summary[summary.regime.eq("radius" if fixed else "matched-k")]
        legend = {}
        for dataset, row in zip(COHORTS, axes):
            values = data[data.dataset.eq(dataset)]
            for ax, (metric, title) in zip(row, panels.items()):
                x = "d" if fixed else "relative_budget"
                if not fixed and metric in ("lines_represented", "hausdorff_distance", "median_ms", "topup_k"):
                    x = "budget"
                for method in methods:
                    grouped = values[values.algorithm.eq(method)]
                    if x == "budget":
                        grouped = grouped[grouped.schedule.eq("common")]
                    if dataset == "scatlashcl_umap" and x == "relative_budget":
                        grouped = grouped[grouped.schedule.eq("common")]
                    grouped = grouped.sort_values(x)
                    scale = 100 if metric in ("macro_recall", "normalized_recall") else 1
                    line = plot_algorithm(ax, grouped[x], scale*grouped[metric], method, label="_nolegend_", lw=0.9)
                    legend.setdefault(name_of(method), line)
                ax.set_xscale("log")
                if x in ("budget", "d"):
                    ticks = (32, 64, 128) if x == "budget" else (0.03, 0.06, 0.12)
                    ax.set_xticks(ticks, [str(v) for v in ticks])
                ax.minorticks_off()
                if metric in ("k", "median_ms"):
                    ax.set_yscale("log")
                if dataset == next(iter(COHORTS)):
                    ax.set_title(title, fontsize=9)
                if dataset == next(reversed(COHORTS)):
                    ax.set_xlabel({"relative_budget": "$k/m$", "budget": "$k$", "d": "$d$"}[x])
                ax.grid(axis="y", alpha=0.18)
            row[0].set_ylabel(COHORTS[dataset], fontsize=7.5)
        algorithm_legend(fig, legend.values(), legend.keys(), loc="outside lower center", ncol=4, frameon=False, fontsize=8)
        fig.suptitle("Fixed-radius covering" if fixed else "Matched-budget sketching · adaptive search")
        save(fig, output, stem)


def associations(summary, profile, output, *, write_tables=True):
    fixed = summary[np.isclose(summary.d, 0.06)].pivot(index="dataset", columns="algorithm", values="k")
    common = summary[summary.schedule.eq("common") & summary.regime.eq("matched-k")]
    recall = common.groupby(["dataset", "algorithm"]).macro_recall.mean().unstack()
    associations = profile.assign(
        am_gonzalez_center_reduction=100*(1 - fixed[AM]/fixed["farthest"]),
        w_gonzalez_center_reduction=100*(1 - fixed["CLUSTERFUCKS-W"]/fixed["farthest"]),
        am_bio_hopper_pp=100*(recall[AM_BIO] - recall["hopper"]),
        am_bio_am_pp=100*(recall[AM_BIO] - recall[AM]),
        am_bio_w_pp=100*(recall[AM_BIO] - recall["CLUSTERFUCKS-W"]),
    )
    # Spearman correlation is undefined at budgets where every method ties.
    within_setting = common.groupby(["dataset", "budget"])[["macro_recall", "hausdorff_distance"]].corr(
        method="spearman").loc[(slice(None), slice(None), "macro_recall"), "hausdorff_distance"]
    within_setting.index = within_setting.index.droplevel(2)
    if write_tables:
        within_setting.rename("hausdorff_recall_rho").to_csv(output / "hausdorff_recall_rank.csv")
    associations["mean_hausdorff_recall_rho"] = within_setting.groupby("dataset").mean()
    if write_tables:
        associations.to_csv(output / "geometry_performance.csv")
    panels = [
        ("separated_one_center", "am_gonzalez_center_reduction", "$F(0.06)$", "AM centers saved vs. Gonzalez (%)"),
        ("overlap_macro", "w_gonzalez_center_reduction", "$O(0.06)$", "W centers saved vs. Gonzalez (%)"),
        ("mean_purity", "am_bio_hopper_pp", "Mean 10-NN purity", f"{AM_BIO} − Hopper recall (pp)"),
        ("overlap_macro", "am_bio_am_pp", "$O(0.06)$", f"{AM_BIO} − AM recall (pp)"),
        ("mean_purity", "am_bio_w_pp", "Mean 10-NN purity", f"{AM_BIO} − W recall (pp)"),
        ("overlap_macro", "mean_hausdorff_recall_rho", "$O(0.06)$", "Within-setting HD/recall rank correlation"),
    ]
    correlations = []
    fig, axes = plt.subplots(2, 3, figsize=(10.7, 6.3), layout="constrained")
    for ax, (x, y, xlabel, ylabel) in zip(axes.flat, panels):
        finite = associations[[x, y]].dropna()
        rho = spearmanr(finite[x], finite[y]).statistic
        correlations.append(dict(predictor=x, response=y, spearman_rho=rho, embeddings=len(finite)))
        ax.scatter(finite[x], finite[y], color="#365784", alpha=0.78, s=23)
        ax.axhline(0, color="0.7", lw=0.7)
        ax.set(xlabel=xlabel, ylabel=ylabel, title=f"Spearman $\\rho$ = {rho:.2f}")
    save(fig, output, "geometry_vs_performance")
    if write_tables:
        pd.DataFrame(correlations).to_csv(output / "exploratory_correlations.csv", index=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path)
    parser.add_argument("fresh", type=Path, nargs="?")
    parser.add_argument("gonzalez", type=Path, nargs="?")
    parser.add_argument("--fine", type=Path, nargs="*", default=[])
    parser.add_argument("--output", type=Path, default=Path("results/bio_geometry"))
    parser.add_argument("--plots-only", action="store_true")
    args = parser.parse_args()
    plt.rcParams.update({"font.size": 8.5, "pdf.fonttype": 42, "axes.spines.top": False,
                         "axes.spines.right": False, "axes.titleweight": "normal"})
    datasets = {name: json.loads((args.inputs / f"{name}.json").read_text()) for name in COHORTS}
    types = pd.concat([read_csv(args.output / f"{name}_types.csv").query("split == 'full'") for name in COHORTS])
    curves = pd.concat([read_csv(args.output / f"{name}_curves.csv").query("split == 'full'") for name in COHORTS])
    if args.plots_only:
        summary = read_csv(args.output / "benchmark_means.csv")
        gallery(datasets, args.output, write_key=False)
        profile = geometry_figures(types, curves, args.output, write_profile=False)
        performance_figures(summary, args.output)
        associations(summary, profile, args.output, write_tables=False)
        return
    if bool(args.fresh) != bool(args.gonzalez):
        parser.error("Supply both benchmark directories or use the saved combined CSV")
    saved = args.output / "benchmark_runs.csv"
    if args.fresh:
        runs = combined_runs(datasets, args.fresh, args.gonzalez, args.output.parent, args.fine)
        runs.to_csv(saved, index=False)
    else:
        runs = read_csv(saved)
    summary = summarize(runs, args.output)
    gallery(datasets, args.output)
    profile = geometry_figures(types, curves, args.output)
    performance_figures(summary, args.output)
    associations(summary, profile, args.output)


if __name__ == "__main__":
    main()
