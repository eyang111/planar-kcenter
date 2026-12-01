"""Inspect population allocation and plot saved split-zero placements."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.colors import to_hex
from scipy.stats import spearmanr

from plot_bio_panel import plt
from plot_labels import algorithm_legend, scatter_algorithm
from plot_labels import color
from plot_labels import read_csv
from report_bio_geometry import COHORTS, name_of
from report_bio_recall_decomposition import PLACEMENT_METHODS, PRIMARY, KEYS, load_saved
from report_scatlashcl_sweep import save

BUDGETS = {
    "scatlashcl_umap": (16, 32, 41, 42), "muraro_umap": (5, 8, 10, 32),
    "macparland_umap": (10, 16, 20), "scgpt_pancreas_umap": (6, 8, 11),
    "endocrinogenesis_umap": (4, 6, 8), "marrow_umap": (13, 19, 25),
    "pbmc3k_umap_paired": (32, 64, 128), "pbmc3k_tsne_paired": (32, 64, 128),
}


def placements(runs, inputs, output, budgets_by_dataset=BUDGETS, compact=False, *, write_key=True):
    color_key = []
    for dataset, budgets in budgets_by_dataset.items():
        data = json.loads((inputs / f"{dataset}.json").read_text())
        points, labels = np.asarray(data["coordinates"]), np.asarray(data["labels"])
        colors = plt.cm.turbo(np.linspace(0.06, .94, len(data["types"])))
        color_key.extend(dict(dataset=dataset, celltype=label, color=to_hex(color))
                         for label, color in zip(data["types"], colors))
        order = np.random.default_rng(42).permutation(len(points))
        subset = runs.query("dataset == @dataset and split == 0 and budget in @budgets").set_index(["budget", "algorithm"])
        height = 1.7 if compact else 2
        fig, axes = plt.subplots(len(budgets), 5, figsize=(12.3, height*len(budgets)+.75),
                                 squeeze=False, layout="constrained")
        for k, row in zip(budgets, axes):
            for method, ax in zip(PLACEMENT_METHODS, row):
                ax.set(xlim=(-.025, points[:, 0].max()+.025), ylim=(-.025, points[:, 1].max()+.025), aspect="equal")
                ax.set_xticks([])
                ax.set_yticks([])
                ax.spines[:].set_visible(False)
                if (k, method) not in subset.index:
                    ax.text(.5,.5,"Unavailable", transform=ax.transAxes, ha="center")
                    continue
                run = subset.loc[k, method]
                chosen = np.fromstring(run.representative_indices, sep="|", dtype=int)
                counts = np.bincount(labels[chosen], minlength=len(colors))
                cloud = colors.copy()
                cloud[counts == 0] = [.83,.83,.83,1]
                ax.scatter(*points[order].T, c=cloud[labels[order]], s=1.3, alpha=.52, lw=0)
                for i, center in enumerate(chosen):
                    duplicate = counts[labels[center]] > 1
                    ax.scatter(*points[center], marker="o" if i < run.native_k else "^",
                               s=28 if duplicate else 19, facecolor=colors[labels[center]] if duplicate else "white",
                               edgecolor=color(method), lw=.7, clip_on=False, zorder=5)
                ax.set_xlabel(f"{run.macro_recall:.1%} recall · HD {run.hausdorff_distance:.3f}\n"
                              f"{np.count_nonzero(counts)} types · {run.native_k:g}/{k} native", fontsize=7)
                if k == budgets[0]:
                    ax.set_title(name_of(method), fontsize=8)
                if method == PLACEMENT_METHODS[0]:
                    ax.set_ylabel(f"$k={k}$")
        handles = [Line2D([], [], marker=marker, linestyle="", color="black", markerfacecolor=fill, label=label)
                   for marker, fill, label in (("o","white","Native"), ("^","white","Gonzalez top-up"),
                                                ("o",".4","Color-filled · multiple representatives"),
                                                (".",".83","Gray · omitted population"))]
        fig.legend(handles=handles, loc="outside lower center", ncol=4, frameon=False, fontsize=8)
        fig.suptitle(f"{COHORTS[dataset]} · saved split 0")
        save(fig, output, f"placements_{dataset}")
    if write_key:
        pd.DataFrame(color_key).to_csv(output / "placement_color_key.csv", index=False)


def summaries(root, output):
    matched = read_csv(output / "matched_budget.csv")
    matched["duplicates"] = matched.k - matched.represented_types
    means = matched.groupby(["dataset","budget","schedule","relative_budget","overlap_macro","algorithm"])[
        ["macro_recall","normalized_recall","hausdorff_distance","population_fraction","rare_preservation",
         "duplicates","represented_types","median_ms","native_fraction"]].mean().reset_index()
    means.sort_values(["overlap_macro","budget","algorithm"]).to_csv(output/"allocation_means.csv",index=False)
    types = read_csv(output/"per_population.csv.gz")
    geometry = pd.concat([read_csv(root/f"bio_geometry/{d}_types.csv") for d in COHORTS])
    geometry = geometry.query("split != 'full'").assign(split=lambda x:x.split.astype(int), elongation=lambda x:1-x.covariance_minor_major)
    full = types.merge(geometry, on=["dataset","split","celltype"],validate="many_to_one")
    margins = []
    for dataset in COHORTS:
        cells = read_csv(root / f"bio_geometry/{dataset}_cells.csv.gz")
        value = cells.assign(within=cells.margin.le(.06)).groupby("celltype").within.mean()
        margins.append(value.rename("population_overlap").reset_index().assign(dataset=dataset))
    full = full.merge(pd.concat(margins),on=["dataset","celltype"],validate="many_to_one")
    full["allocation"] = np.select([full.selected.eq(0),full.selected.eq(1)],["omitted","single"],default="multiple")
    full.to_csv(output/"allocation_by_population.csv.gz",index=False,compression={"method":"gzip","mtime":0})
    full.groupby(["dataset","budget","algorithm","allocation"])[
        ["cells","enclosing_disk_radius","margin_min","input_center_radius","elongation","population_overlap","recall"]
    ].agg(["mean","count"]).to_csv(output/"allocation_geometry_means.csv")
    # Compare allocation categories inside the same embedding, budget, and split.
    sizes = full.groupby([*KEYS,"algorithm","allocation"]).enclosing_disk_radius.mean().unstack()
    sizes["multiple_minus_single"] = sizes["multiple"] - sizes["single"]
    sizes.reset_index().to_csv(output/"allocation_radius_contrasts.csv",index=False)
    paired_types = []
    for cohort in ("pbmc3k","zheng68k"):
        keys = ["budget","split","algorithm","celltype"]
        views = [full[full.dataset.eq(f"{cohort}_{view}_paired")].set_index(keys)[["selected","recall"]]
                 for view in ("umap","tsne")]
        paired_types.append(views[0].add_suffix("_umap").join(views[1].add_suffix("_tsne"),validate="one_to_one")
                            .reset_index().assign(cohort=cohort))
    pd.concat(paired_types).to_csv(output/"paired_population_allocation.csv",index=False)
    fixed = read_csv(output/"fixed_radius.csv").query("d == .06")
    pairs = read_csv(output/"paired_contributions.csv")
    metrics = ["recall_gap_pp","both_pp","first_only_pp","second_only_pp","neither_pp","omission_pp",
               "omission_share_absolute","represented_gap","hd_gap"]
    rows=[]
    for scope, frame in (("all",pairs),("both_native",pairs[pairs.both_native])):
        summary = frame.groupby(["dataset","budget","schedule","first","second","overlap_macro","relative_budget"])[metrics].mean()
        counts = frame.groupby(summary.index.names).size().rename("pairs")
        rows.append(summary.join(counts).reset_index().assign(scope=scope))
    pd.concat(rows).to_csv(output/"contribution_means.csv",index=False)
    rows=[]
    for (scope,k,a,b), group in pairs.groupby(["schedule","budget","first","second"]):
        if scope == "common":
            x = group.groupby("dataset")[["overlap_macro","omission_share_absolute"]].mean().dropna()
            rows.append(dict(budget=k,first=a,second=b,embeddings=len(x),
                             rho=spearmanr(x.overlap_macro,x.omission_share_absolute).statistic))
    pd.DataFrame(rows).to_csv(output/"overlap_correlations.csv",index=False)
    comparisons = []
    near = matched.query("schedule == 'relative' and .5 <= relative_budget <= 1")
    common = matched.query("schedule == 'common'")
    metrics_to_rank = ["hausdorff_over_hopper","recall_gap_pp","normalized_recall",
                       "population_fraction","rare_preservation","runtime_over_hopper"]
    for scope, frame, columns in (("common",common,metrics_to_rank),("near_m",near,metrics_to_rank),
                                  ("fixed",fixed,["centers_over_gonzalez"])):
        for method, group in frame.groupby("algorithm"):
            values = group.groupby(["dataset","overlap_macro"])[columns].mean().reset_index()
            for metric in columns:
                rho = values.overlap_macro.corr(values[metric], method="spearman") if values[metric].nunique() > 1 else np.nan
                comparisons.append(dict(scope=scope,algorithm=method,metric=metric,embeddings=len(values),rho=rho))
    pd.DataFrame(comparisons).to_csv(output/"performance_overlap_correlations.csv",index=False)
    common = matched.query("schedule == 'common'")
    settings=common.groupby(["dataset","overlap_macro","algorithm"])[["hausdorff_over_hopper","recall_gap_pp"]].mean().reset_index()
    fixed=fixed.groupby(["dataset","overlap_macro","algorithm"]).centers_over_gonzalez.mean().reset_index()
    plot_summaries(fixed, settings, pairs, metrics, output)


def plot_summaries(fixed, settings, pairs, metrics, output):
    fig, axes=plt.subplots(1,3,figsize=(10.5,3.2),layout="constrained")
    for ax,frame,y,title,ref in zip(axes,(fixed,settings,settings),("centers_over_gonzalez","hausdorff_over_hopper","recall_gap_pp"),
                                  ("Centers / Gonzalez at $d=0.06$","Hausdorff / Hopper","Recall − Hopper (pp)"),(1,1,0)):
        for method in PLACEMENT_METHODS:
            g=frame[frame.algorithm.eq(method)]
            scatter_algorithm(ax, g.overlap_macro,g[y], method,label=name_of(method))
        ax.axhline(ref,ls=":",color=".5")
        ax.set(title=title,xlabel="Macro overlap at $d=0.06$")
    algorithm_legend(fig, *axes[0].get_legend_handles_labels(),loc="outside lower center",ncol=3,frameon=False)
    save(fig,output,"performance_by_overlap")
    fig,axes=plt.subplots(1,len(PRIMARY),figsize=(12,3.45),sharex=True,layout="constrained")
    for ax,(a,b) in zip(axes,PRIMARY):
        g=pairs.query("schedule == 'common' and first == @a and second == @b").groupby("budget")[metrics].mean()
        neg=np.zeros(len(g)); pos=neg.copy()
        for col,label,color in (("second_only_pp","Second only","#bf452b"),("first_only_pp","First only","#148184"),("both_pp","Both","#72748a")):
            v=g[col].to_numpy()
            ax.bar(g.index,v,width=17,bottom=np.where(v<0,neg,pos),label=label,color=color)
            neg+=np.minimum(v,0)
            pos+=np.maximum(v,0)
        ax.scatter(g.index,g.recall_gap_pp,color="black",s=16,label="Net",zorder=3)
        ax.axhline(0,color=".4",lw=.65)
        ax.set(title=f"{name_of(a)}\nvs. {name_of(b)}",xticks=g.index,xlabel="Sketch budget")
    axes[0].set_ylabel("Macro recall contribution (pp)")
    fig.legend(*axes[0].get_legend_handles_labels(),loc="outside lower center",ncol=4,frameon=False)
    save(fig,output,"macro_recall_components")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs",type=Path)
    parser.add_argument("--results",type=Path,default=Path("results"))
    parser.add_argument("--plots-only", action="store_true")
    args=parser.parse_args()
    plt.rcParams.update({"font.size":8.5,"pdf.fonttype":42,"axes.titleweight":"normal"})
    output=args.results/"bio_geometry/recall_decomposition"
    runs,_,_=load_saved(args.results)
    requested=runs[runs.algorithm.isin(PLACEMENT_METHODS) & runs.regime.eq("matched-k")]
    for dataset,budgets in BUDGETS.items():
        available=set(requested[requested.dataset.eq(dataset)][["budget","split","algorithm"]].itertuples(index=False,name=None))
        for k in budgets:
            for method in PLACEMENT_METHODS:
                missing=sorted(set(range(5))-{s for b,s,a in available if b==k and a==method})
                if missing:
                    print(f"Unavailable: {dataset}, k={k}, {method}, splits {missing}")
    if args.plots_only:
        matched = read_csv(output / "matched_budget.csv").query("schedule == 'common'")
        settings = matched.groupby(["dataset", "overlap_macro", "algorithm"])[
            ["hausdorff_over_hopper", "recall_gap_pp"]].mean().reset_index()
        fixed = read_csv(output / "fixed_radius.csv").query("d == .06")
        fixed = fixed.groupby(["dataset", "overlap_macro", "algorithm"]).centers_over_gonzalez.mean().reset_index()
        pairs = read_csv(output / "paired_contributions.csv")
        metrics = ["recall_gap_pp", "first_only_pp", "second_only_pp", "both_pp"]
        plot_summaries(fixed, settings, pairs, metrics, output)
    else:
        summaries(args.results,output)
    placements(requested,args.inputs,output,write_key=not args.plots_only)


if __name__=="__main__":
    main()
