"""Compare zero-offset AM against saved and new selectors on the planar panel."""
import argparse
from copy import deepcopy
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from time import perf_counter

import numpy as np
import pandas as pd

from benchmark_bio_geometry import ROOT, run_panel
from plot_bio_panel import plt
from plot_labels import algorithm_legend, plot_algorithm
from plot_labels import HOPPER_GONZALEZ
from plot_labels import PLANAR_COMPARISON_METHODS, read_csv
from report_bio_geometry import COHORTS, DETAILED_BUDGETS, name_of
from report_bio_recall_decomposition import load_saved
from report_bio_scvalue import evaluate
from report_scatlashcl_sweep import save

ZERO = "CLUSTERFUCKS-AM (zero offset)"
METHODS = (ZERO,*PLANAR_COMPARISON_METHODS,"treehopper","scValue","GeoSketch","farthest","maxcov","uniform-sample")
KEYS = ["dataset","budget","split"]
RARE = ("two_rarest","under_1pct")
METRICS = ["macro_recall","hausdorff_distance","median_ms","native_k","chosen_d",
           *(f"{group}_{metric}" for group in RARE for metric in ("recall","representation"))]


def prepare_cpp(work,labeled,inputs,offset_work):
    saved,_,_=load_saved(ROOT/"results")
    baseline=saved.query("schedule=='common' and regime=='matched-k'").copy()
    pilot=pd.read_csv(ROOT/"results/am_offset_factorial/runs.csv")
    zero_pilot=pilot.query("algorithm=='alpha_0' and budget in @DETAILED_BUDGETS").rename(
        columns={"hausdorff":"hausdorff_distance"}).assign(algorithm=ZERO,timing_batch="Saved offset factorial")
    # Timings are in the pilot's immutable raw suite cache, when still available.
    for dataset in zero_pilot.dataset.unique():
        raw=offset_work/dataset/"runs/am_comparison_runs.csv"
        if raw.exists():
            times=read_csv(raw).query("algorithm=='alpha_0'").set_index(["budget","split"]).median_ms
            zero_pilot.loc[zero_pilot.dataset.eq(dataset),"median_ms"]=[
                times.loc[k,s] for k,s in zero_pilot[zero_pilot.dataset.eq(dataset)][["budget","split"]].itertuples(index=False,name=None)]
    historical=read_csv(ROOT/"results/bio_panel/adaptive/am_comparison_runs.csv").query(
        "regime=='matched-k' and algorithm=='treehopper'").assign(timing_batch="Saved eight-embedding adaptive panel")
    atlas=read_csv(ROOT/"results/scatlashcl/bio_runs.csv").query("regime=='matched-k' and budget in @DETAILED_BUDGETS")
    atlas_tree=atlas.query("protocol=='adaptive' and algorithm=='treehopper'").assign(timing_batch="Saved SCAtlasHCL adaptive")
    config=json.loads((ROOT/"config.json").read_text())
    config["suite"]["native_gonzalez"]=True
    config["suite"]["am_offset_ablation"]=[dict(name=ZERO,offset=0,backward=False)]
    parts=[baseline,zero_pilot,historical,atlas_tree]
    for dataset in COHORTS:
        data=json.loads((inputs/f"{dataset}.json").read_text())
        # Budget for the doubling search to reach d=0.24, using the suite's existing cap.
        max_training=max(map(len,data["train_indices"]))
        maxcov_work=np.pi*(max_training*.24)**2
        for method in (ZERO,"treehopper","farthest","maxcov"):
            if method=="maxcov" and maxcov_work > config["suite"]["maxcov_max_work"]:
                continue
            have=set()
            for frame in parts[:4]:
                have.update(frame.loc[frame.dataset.eq(dataset)&frame.algorithm.eq(method),"budget"])
            budgets=sorted(set(DETAILED_BUDGETS)-have)
            if budgets:
                method_config=config
                if method=="farthest":
                    method_config=deepcopy(config)
                    method_config["suite"]["bio_panel"]["native_gonzalez"]=True
                cache_name="farthest-direct" if method=="farthest" else method.replace(" ","_")
                directory=work/dataset/cache_name
                fresh=run_panel(method_config,labeled,directory,[dataset],[method],[],budgets)
                assert (directory/"inputs"/f"{dataset}.json").read_bytes()==(inputs/f"{dataset}.json").read_bytes()
                if method=="farthest":
                    assert fresh.native_k.eq(fresh.budget).all() and fresh.chosen_d.eq(0).all()
                parts.append(fresh.assign(timing_batch="Zero-offset panel · C++"))
    pd.concat(parts,ignore_index=True).to_csv(work/"cpp_sketches.csv",index=False)


def extra_sketches(work,inputs):
    from geosketch import gs

    cache=work/"python_sketches.csv"
    if cache.exists():
        return pd.read_csv(cache)
    saved_uniform=read_csv(ROOT/"results/scatlashcl/bio_runs.csv").query(
        "algorithm=='uniform-sample' and regime=='matched-k' and budget in @DETAILED_BUDGETS")
    rows=[]
    for dataset in COHORTS:
        blob=json.loads((inputs/f"{dataset}.json").read_text())
        coordinates=np.asarray(blob["coordinates"])
        for split,indices in enumerate(blob["train_indices"]):
            train=np.asarray(indices)
            points=coordinates[train]
            for budget in DETAILED_BUDGETS:
                for method in ("GeoSketch","uniform-sample"):
                    if dataset=="scatlashcl_umap" and method=="uniform-sample":
                        continue
                    def construct():
                        if method=="GeoSketch":
                            return train[np.asarray(gs(points,budget,seed=20260+split,replace=False))]
                        return np.random.default_rng(20260+split).choice(train,budget,replace=False)
                    selected=construct()
                    times=[]
                    for _ in range(5):
                        start=perf_counter()
                        repeated=construct()
                        times.append(1000*(perf_counter()-start))
                        np.testing.assert_array_equal(selected,repeated)
                    rows.append(dict(dataset=dataset,split=split,budget=budget,algorithm=method,
                                     k=len(selected),native_k=len(selected),median_ms=np.median(times),
                                     representative_indices="|".join(map(str,selected)),timing_batch="Zero-offset panel · Python"))
    result=pd.concat([pd.DataFrame(rows),saved_uniform.assign(timing_batch="Saved SCAtlasHCL uniform")],ignore_index=True)
    result.to_csv(cache,index=False)
    return result


def scvalue_sketches(work):
    rows=[]
    for dataset in COHORTS:
        if dataset=="scatlashcl_umap":
            path=ROOT/"results/scatlashcl/scvalue_sketches.csv"
        else:
            path=ROOT/f"results/bio_panel/scvalue/rerun/{dataset}_sketches.csv"
        saved=path.exists()
        if not saved:
            path=work/f"scvalue/sketches/{dataset}_sketches.csv"
        if path.exists():
            data=pd.read_csv(path)
            rows.append(data[data.budget.isin(DETAILED_BUDGETS)].assign(
                timing_batch="Saved scValue" if saved else "Zero-offset panel · scValue"))
    return pd.concat(rows,ignore_index=True)


def prepare_scvalue(work,inputs,source):
    present=set(scvalue_sketches(work).dataset)
    missing=[dataset for dataset in COHORTS if dataset not in present or
             (work/f"scvalue/sketches/{dataset}_sketches.csv").exists()]
    if not missing:
        return
    config=json.loads((ROOT/"config.json").read_text())
    config["suite"]["bio_panel"]["datasets"]=missing
    directory=work/"scvalue"
    directory.mkdir(exist_ok=True)
    (directory/"config.json").write_text(json.dumps(config))
    subprocess.run([sys.executable,ROOT/"bio_scvalue.py",inputs,"--source",source,"--out","sketches"],
                   cwd=directory,check=True)

def score(runs,inputs,out):
    runs=runs[runs.algorithm.isin(METHODS)&runs.budget.isin(DETAILED_BUDGETS)]
    keys=[*KEYS,"algorithm"]
    if runs.duplicated(keys).any():
        raise ValueError(runs[runs.duplicated(keys,keep=False)][keys])
    manifest=read_csv(ROOT/"results/bio_geometry/sources.csv").set_index("dataset")
    rows, population=[], []
    for dataset, group in runs.groupby("dataset"):
        raw=(inputs/f"{dataset}.json").read_bytes()
        assert hashlib.sha256(raw).hexdigest()==manifest.at[dataset,"suite_input_sha256"]
        data=json.loads(raw)
        points,labels,types=(np.asarray(data[k]) for k in ("coordinates","labels","types"))
        rare=np.argsort(np.bincount(labels),kind="stable")[:2]
        memo={}
        for row in group.itertuples():
            if pd.notna(row.status) and row.status!="ok":
                continue
            ids=np.fromstring(row.representative_indices,sep="|",dtype=int)
            assert len(ids)==row.budget
            train=np.asarray(data["train_indices"][row.split])
            key=row.split,row.representative_indices
            if key not in memo:
                memo[key]=evaluate(points,labels,train,ids)
            hd,recall,_,_,counts,tested,correct=memo[key]
            if pd.notna(row.macro_recall):
                np.testing.assert_allclose([recall,hd],[row.macro_recall,row.hausdorff_distance],rtol=0,atol=2e-12)
            abundance=np.bincount(labels[train],minlength=len(types))/len(train)
            active=tested>0
            rare_masks={"two_rarest":np.isin(np.arange(len(types)),rare),"under_1pct":abundance<.01}
            scores=np.divide(correct,tested,out=np.full(len(types),np.nan),where=active)
            native=int(row.native_k) if pd.notna(row.native_k) else row.budget
            record=dict(dataset=dataset,split=row.split,budget=row.budget,algorithm=row.algorithm,
                        macro_recall=recall,hausdorff_distance=hd,median_ms=row.median_ms,
                        native_k=native,chosen_d=row.chosen_d if row.chosen_d>0 else np.nan,
                        timing_batch=row.timing_batch,representative_indices=row.representative_indices)
            for name,mask in rare_masks.items():
                tested_rare=mask&active
                record[f"{name}_recall"]=scores[tested_rare].mean() if tested_rare.any() else np.nan
                record[f"{name}_representation"]=(counts[mask]>0).mean() if mask.any() else np.nan
            rows.append(record)
            population.append(pd.DataFrame(dict(dataset=dataset,split=row.split,budget=row.budget,algorithm=row.algorithm,
                         celltype=types,training_fraction=abundance,tested=tested,selected=counts,recall=scores,**rare_masks)))
    scored,types=pd.DataFrame(rows),pd.concat(population,ignore_index=True)
    availability=pd.MultiIndex.from_product([COHORTS,DETAILED_BUDGETS,range(5),METHODS],names=keys).to_frame(index=False)
    availability=availability.merge(scored[keys].assign(available=True),on=keys,how="left")
    availability=availability.merge(runs[keys+["status"]],on=keys,how="left")
    availability["available"]=availability.available.eq(True)
    availability.loc[availability.algorithm.eq("maxcov")&~availability.available,"status"]="cohort exceeds exact Max Coverage work cap"
    availability.to_csv(out/"availability.csv",index=False)
    scored.to_csv(out/"runs.csv",index=False)
    types.to_csv(out/"per_population.csv.gz",index=False,compression={"method":"gzip","mtime":0})
    return scored,types


def summarize(scored,types,out):
    settings=scored.groupby(["dataset","budget","algorithm"])[METRICS].mean()
    settings.to_csv(out/"dataset_budget_means.csv")
    complete=settings.groupby(level=[1,2]).agg(["mean","count"])
    complete.columns=[f"{x}_{y}" for x,y in complete.columns]
    complete.to_csv(out/"equal_embedding_by_budget.csv")
    by_dataset=settings.groupby(level=[0,2]).mean()
    by_dataset.groupby(level=1).mean().to_csv(out/"equal_embedding_means.csv")
    pilot={"scatlashcl_umap","muraro_umap","macparland_umap"}
    for scope,frame in (("pilot",by_dataset[by_dataset.index.isin(pilot,level="dataset")]),
                        ("remaining",by_dataset[~by_dataset.index.isin(pilot,level="dataset")])):
        frame.groupby(level=1).mean().to_csv(out/f"equal_embedding_{scope}.csv")

    abundance=types.assign(abundance=pd.cut(types.training_fraction,[0,.01,.05,.15,1],
                      right=False,include_lowest=True,labels=["<1%","1–5%","5–15%","≥15%"]))
    abundance=abundance.groupby(["dataset","budget","split","algorithm","abundance"],observed=True).recall.mean().reset_index()
    abundance=abundance.groupby(["dataset","budget","algorithm","abundance"],observed=True).recall.mean()
    abundance.to_csv(out/"abundance_recall.csv")
    abundance.groupby(level=[0,2,3],observed=True).mean().groupby(level=[1,2],observed=True).agg(
        ["mean","count"]).to_csv(out/"abundance_equal_embedding.csv")

    pairs=[]
    indexed=types.set_index([*KEYS,"celltype"])
    z=indexed[indexed.algorithm.eq(ZERO)]
    for method in METHODS[1:]:
        b=indexed[indexed.algorithm.eq(method)]
        both=z.join(b[["selected","recall"]],rsuffix="_baseline",how="inner",validate="one_to_one")
        for group in RARE:
            eligible=both[both[group]&both.tested.gt(0)].copy()
            if eligible.empty:
                continue
            a_present,b_present=eligible.selected.gt(0),eligible.selected_baseline.gt(0)
            d=100*(eligible.recall-eligible.recall_baseline)
            pieces=pd.DataFrame(dict(total_pp=d,both_pp=d.where(a_present&b_present,0),
                                 zero_only_pp=d.where(a_present&~b_present,0),
                                 baseline_only_pp=d.where(~a_present&b_present,0),
                                 neither_pp=d.where(~a_present&~b_present,0)))
            means=pieces.groupby(level=KEYS).mean()
            np.testing.assert_allclose(means.total_pp,means.iloc[:,1:].sum(axis=1),atol=2e-12)
            pairs.append(means.assign(baseline=method,definition=group).reset_index())
    paired=pd.concat(pairs,ignore_index=True).merge(
        scored[scored.algorithm.eq(ZERO)][KEYS+[f"{x}_recall" for x in RARE]],on=KEYS,validate="many_to_one")
    for group in RARE:
        baseline=scored.set_index([*KEYS,"algorithm"])[f"{group}_recall"]
        subset=paired[paired.definition.eq(group)]
        expected=subset[f"{group}_recall"]-baseline.reindex(pd.MultiIndex.from_frame(
            subset[[*KEYS,"baseline"]])).to_numpy()
        np.testing.assert_allclose(subset.total_pp,100*expected,atol=2e-12)
    paired.drop(columns=[f"{x}_recall" for x in RARE],inplace=True)
    native = scored.set_index([*KEYS,"algorithm"]).native_k
    baseline_index = pd.MultiIndex.from_frame(paired[[*KEYS,"baseline"]])
    zero_index = pd.MultiIndex.from_frame(paired[KEYS].assign(algorithm=ZERO))
    paired["both_native"] = (native.reindex(baseline_index).to_numpy()==paired.budget) & (
        native.reindex(zero_index).to_numpy()==paired.budget)
    paired.to_csv(out/"paired_decomposition.csv",index=False)
    cols=["total_pp","both_pp","zero_only_pp","baseline_only_pp","neither_pp"]
    pair_means=paired.groupby(["dataset","budget","baseline","definition"])[cols].mean()
    pair_means.to_csv(out/"paired_dataset_budget_means.csv")
    paired.groupby(["dataset","budget","baseline","definition"]).total_pp.agg(
        mean_pp="mean",split_sd_pp="std",splits="size",
        wins=lambda x:(x > 1e-12).sum(),ties=lambda x:(x.abs() <= 1e-12).sum(),
        losses=lambda x:(x < -1e-12).sum()).to_csv(out/"paired_split_variability.csv")
    pair_means.groupby(level=[0,2,3]).mean().groupby(level=[1,2]).agg(["mean","count"]).to_csv(out/"paired_equal_embedding.csv")
    native_pairs=paired[paired.both_native]
    native_mean=native_pairs.groupby(["dataset","budget","baseline","definition"])[cols].mean()
    native_mean.groupby(level=[0,2,3]).mean().groupby(level=[1,2]).agg(
        ["mean","count"]).to_csv(out/"paired_native_equal_embedding.csv")
    split_scope=pair_means.reset_index().assign(scope=lambda x:np.where(x.dataset.isin(pilot),"pilot","remaining"))
    split_scope.groupby(["scope","dataset","baseline","definition"])[cols].mean().groupby(
        level=[0,2,3])[cols].agg(["mean","count"]).to_csv(out/"paired_by_scope.csv")
    return rare_tradeoffs(complete.reset_index(), settings)


def rare_tradeoffs(complete, settings):
    for group in RARE:
        metric=f"{group}_recall"
        hd=settings[settings[metric].notna()].groupby(level=[1,2]).hausdorff_distance.mean()
        complete=complete.join(hd.rename(f"hausdorff_{group}"),on=["budget","algorithm"])
    return complete


def plot(means,out):
    fig,axes=plt.subplots(2,2,figsize=(10.2,6.2),layout="constrained")
    labels={"maxcov":"Max Coverage (14 embeddings)"}
    coordinates = ["budget", *(column for group in RARE
                               for column in (f"hausdorff_{group}", f"{group}_recall_mean"))]
    hopper, gonzalez = (
        means.loc[means.algorithm.eq(method), coordinates].sort_values("budget").reset_index(drop=True)
        for method in ("hopper", "farthest")
    )
    combined = not hopper.empty and hopper.equals(gonzalez)
    if combined:
        labels["hopper"] = HOPPER_GONZALEZ
    for (row,group) in zip(axes,RARE):
        for ax,x in zip(row,("budget",f"hausdorff_{group}")):
            for method in METHODS:
                if combined and method == "farthest":
                    continue
                g=means[means.algorithm.eq(method)]
                plot_algorithm(ax, g[x],100*g[f"{group}_recall_mean"], method,lw=2 if method==ZERO else 1,
                        label=labels.get(method,name_of(method)))
            ax.set(xlabel="Sketch budget" if x=="budget" else "Hausdorff distance",
                   ylabel="Rare-type macro recall (%)" if x=="budget" else None)
            if x=="budget":
                ax.set_xticks(DETAILED_BUDGETS)
            ax.grid(alpha=.18)
        row[0].set_title("Two least abundant types" if group=="two_rarest" else "Types below 1% of training cells")
    algorithm_legend(fig, *axes[0,0].get_legend_handles_labels(),loc="outside lower center",ncol=3,frameon=False,fontsize=8)
    save(fig,out,"rare_recall_tradeoffs")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs",type=Path,nargs="?")
    parser.add_argument("labeled",type=Path,nargs="?")
    parser.add_argument("--work",type=Path)
    parser.add_argument("--plots-only",action="store_true")
    parser.add_argument("--phase",choices=["cpp","scvalue","score"])
    parser.add_argument("--offset-work",type=Path,default=ROOT/"saved_inputs/am-offset-timings",
                        help="raw offset pilot timing cache")
    parser.add_argument("--scvalue-source",type=Path)
    parser.add_argument("--out",type=Path,default=ROOT/"results/zero_am")
    args=parser.parse_args()
    if args.plots_only:
        plt.rcParams.update({"font.size":8.5,"pdf.fonttype":42,"axes.titleweight":"normal"})
        means = pd.read_csv(args.out / "equal_embedding_by_budget.csv")
        settings = pd.read_csv(args.out / "dataset_budget_means.csv").set_index(["dataset", "budget", "algorithm"])
        plot(rare_tradeoffs(means, settings), args.out)
        return
    if None in (args.inputs, args.labeled, args.work, args.phase):
        parser.error("inputs, labeled, --work and --phase are required when running the experiment")
    args.work=args.work.resolve()
    args.work.mkdir(parents=True,exist_ok=True)
    if args.phase=="cpp":
        prepare_cpp(args.work,args.labeled.resolve(),args.inputs.resolve(),args.offset_work)
        return
    if args.phase=="scvalue":
        if args.scvalue_source is None:
            parser.error("--scvalue-source is required for the scvalue phase")
        prepare_scvalue(args.work,args.inputs.resolve(),args.scvalue_source.resolve())
        return
    args.out.mkdir(parents=True,exist_ok=True)
    plt.rcParams.update({"font.size":8.5,"pdf.fonttype":42,"axes.titleweight":"normal"})
    combined=pd.concat([pd.read_csv(args.work/"cpp_sketches.csv"),extra_sketches(args.work,args.inputs),
                        scvalue_sketches(args.work)],ignore_index=True)
    plot(summarize(*score(combined,args.inputs,args.out),args.out),args.out)


if __name__=="__main__":
    main()
