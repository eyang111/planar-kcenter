"""Complete the three-cohort AM offset × fallback experiment from saved runs."""
import argparse
import gzip
import json
from pathlib import Path
import subprocess

import numpy as np
import pandas as pd

from benchmark_bio_geometry import ROOT, run_panel
from plot_bio_panel import plt
from plot_labels import color as algorithm_color, line_style, read_csv
from report_am_offsets import BUDGETS, L, OFFSETS, VARIANTS as PILOT, trace_labels
from report_bio_geometry import COHORTS
from report_bio_scvalue import evaluate
from report_scatlashcl_sweep import save

VARIANTS = {**PILOT, **{f"alpha_{i}_backward": (alpha, True) for i,alpha in enumerate(OFFSETS)}}
MISSING = [name for name in VARIANTS if name not in PILOT]
METRICS = {
    "macro_recall":"Macro recall", "hausdorff":"Hausdorff distance", "k":"Centers",
    "represented":"Populations represented", "rare_recall":"Rare-type recall",
    "rare_representation":"Rare-type representation", "fallback_rate":"Fallback frequency",
    "candidate_cross_rate":"Cross-label | candidate", "fallback_cross_rate":"Cross-label | fallback",
    "native_extinctions":"Native extinction events",
}


def collect(pilot, work, labeled, inputs, out):
    prior = pd.read_csv(pilot/"runs.csv", float_precision="round_trip")
    with gzip.open(pilot/"traces.jsonl.gz", "rt") as stream:
        traces = {row["job"]: row["steps"] for line in stream if (row := json.loads(line))}
    requests = {job["id"]: job for job in json.loads((pilot/"trace_requests.json").read_text())}
    config = json.loads((ROOT/"config.json").read_text())
    config["suite"]["am_offset_ablation"] = [
        dict(name=name, offset=VARIANTS[name][0], backward=True) for name in MISSING
    ]
    parts, jobs = [], []
    next_id = int(prior.trace_id.max())+1
    for dataset,budgets in BUDGETS.items():
        fresh = run_panel(config,labeled,work/dataset,[dataset], MISSING,[.06],budgets)
        fresh = fresh.rename(columns={"hausdorff_distance":"hausdorff"})
        fresh["trace_id"] = np.arange(next_id,next_id+len(fresh))
        next_id += len(fresh)
        assert (work/dataset/"inputs"/f"{dataset}.json").read_bytes() == (inputs/f"{dataset}.json").read_bytes()
        for row in fresh.itertuples():
            jobs.append(dict(id=row.trace_id,input=str(inputs/f"{dataset}.json"),split=row.split,
                             radius=row.chosen_d,offset=VARIANTS[row.algorithm][0],backward=True))
        parts.append(fresh[["trace_id","dataset","budget","d","split","algorithm","chosen_d","k",
                            "native_k","macro_recall","hausdorff","representative_indices"]])
    assert len(jobs)==300
    scratch=work/"trace_requests.json"
    scratch.write_text(json.dumps(jobs))
    result=work/"traces.jsonl"
    subprocess.run([ROOT/"build/suite","bio-am-trace",scratch,result],cwd=work/next(iter(BUDGETS)),check=True)
    with result.open() as stream:
        for line in stream:
            row=json.loads(line)
            assert row["job"] not in traces
            traces[row["job"]]=row["steps"]
    for job in jobs:
        requests[job["id"]] = {**job, "input":Path(job["input"]).name}
    (out/"trace_requests.json").write_text(json.dumps(list(requests.values()),indent=2)+"\n")
    with (out/"traces.jsonl.gz").open("wb") as file, gzip.GzipFile(
            filename="",mode="wb",fileobj=file,mtime=0) as stream:
        for job,steps in traces.items():
            stream.write((json.dumps(dict(job=job,steps=steps),separators=(",",":"))+"\n").encode())
    prior = prior[parts[0].columns]
    return pd.concat([prior.assign(source="saved"),pd.concat(parts).assign(source="new")],ignore_index=True),traces


def measure(runs,traces,inputs,out):
    results, types = [], []
    for dataset,group in runs.groupby("dataset"):
        data=json.loads((inputs/f"{dataset}.json").read_text())
        points,labels,names=(np.asarray(data[key]) for key in ("coordinates","labels","types"))
        rare=np.argsort(np.bincount(labels),kind="stable")[:2]
        geometry=read_csv(ROOT/f"results/bio_geometry/{dataset}_types.csv")
        geometry=geometry.query("split != 'full'").assign(split=lambda x:x.split.astype(int))
        radii=geometry.pivot(index="split",columns="celltype",values="enclosing_disk_radius")[names]
        outcomes={}
        for row in group.itertuples(index=False):
            ids=np.fromstring(row.representative_indices,sep="|",dtype=int)
            train=np.asarray(data["train_indices"][row.split])
            cache_key=row.split,row.representative_indices
            if cache_key not in outcomes:
                outcomes[cache_key]=evaluate(points,labels,train,ids)
            hd,recall,_,_,counts,tested,correct=outcomes[cache_key]
            np.testing.assert_allclose([hd,recall],[row.hausdorff,row.macro_recall],rtol=0,atol=2e-12)
            steps=list(trace_labels(traces[row.trace_id],names[labels],train)) if row.algorithm!=L else []
            natives=np.bincount(labels[ids[:row.native_k]],minlength=len(names))
            values=row._asdict()
            recall_by_type=np.divide(correct,tested,out=np.full(len(names),np.nan),where=tested>0)
            alpha,backward=VARIANTS.get(row.algorithm,(np.nan,None))
            values.update(offset=alpha,fallback=("backward" if backward else "pivot") if backward is not None else "L",
                          represented=np.count_nonzero(counts),rare_recall=np.nanmean(recall_by_type[rare]),
                          rare_representation=(counts[rare]>0).mean())
            erased=set()
            if steps:
                np.testing.assert_array_equal([s["center"] for s in steps],ids[:row.native_k])
                for s in steps:
                    erased.update(s["erased"])
                candidate=[s for s in steps if not s["fallback"]]
                fallback=[s for s in steps if s["fallback"]]
                values.update(fallback_rate=len(fallback)/len(steps),
                              candidate_iterations=len(candidate),fallback_iterations=len(fallback),
                              candidate_cross=sum(s["cross_population"] for s in candidate),
                              fallback_cross=sum(s["cross_population"] for s in fallback),
                              candidate_cross_rate=np.mean([s["cross_population"] for s in candidate]) if candidate else np.nan,
                              fallback_cross_rate=np.mean([s["cross_population"] for s in fallback]) if fallback else np.nan,
                              native_extinctions=len(erased),
                              unrescued_extinctions=len(erased - set(names[counts > 0])))
            results.append(values)
            radius=radii.loc[row.split].to_numpy()
            prevalence=np.bincount(labels[train],minlength=len(names))/len(train)
            types.append(pd.DataFrame(dict(
                dataset=dataset,budget=row.budget,d=row.d,split=row.split,algorithm=row.algorithm,
                offset=alpha,fallback=values["fallback"],celltype=names, chosen_d=row.chosen_d,
                enclosing_radius=radius,d_over_R=np.divide(row.chosen_d,radius,out=np.full(len(names),np.inf),where=radius>0),
                prevalence=prevalence,rare=np.isin(np.arange(len(names)),rare),
                selected=counts,native_selected=natives,
                native_extinction=np.isin(names,list(erased)) if steps else np.nan,
                held_out=tested,recall=recall_by_type)))
    results,types=pd.DataFrame(results),pd.concat(types,ignore_index=True)
    assert len(results)==900 and not results.duplicated(["dataset","split","d","budget","algorithm"]).any()
    results.to_csv(out/"runs.csv",index=False)
    types.to_csv(out/"population_results.csv",index=False)
    types["radius_bin"]=pd.cut(types.d_over_R,[-np.inf,1,1.5,2,3,np.inf],right=False,
                               labels=["<1","1–1.5","1.5–2","2–3","≥3"]).astype("string")
    types.loc[np.isinf(types.d_over_R),"radius_bin"]="degenerate"
    types["abundance_bin"]=pd.cut(types.prevalence,[-np.inf,.01,.05,.15,np.inf],right=False,
                                  labels=["<1%","1–5%","5–15%","≥15%"])
    groups=["dataset","algorithm","budget","d","radius_bin","abundance_bin"]
    types["represented"]=types.selected.gt(0)
    types["native_represented"]=types.native_selected.gt(0)
    grouped=types.groupby(groups,observed=True).agg(
        observations=("represented","size"),representation=("represented","mean"),
        native_representation=("native_represented","mean"),extinction_rate=("native_extinction","mean")
    ).reset_index()
    grouped.to_csv(out/"population_representation_groups.csv",index=False)
    bins=["algorithm","radius_bin","abundance_bin","regime"]
    cohort_bins=grouped.assign(regime=np.where(grouped.budget.eq(0),"fixed","matched")).groupby(
        ["dataset",*bins],observed=True)[["representation","native_representation","extinction_rate"]].mean()
    equal_bins=cohort_bins.groupby(bins,observed=True).agg(["mean","count"])
    equal_bins.columns=[f"{metric}_{stat}" for metric,stat in equal_bins.columns]
    equal_bins.reset_index().to_csv(out/"equal_cohort_representation_groups.csv",index=False)
    return results


def report(runs,out):
    keys=["dataset","algorithm","offset","fallback","budget","d"]
    settings=runs.groupby(keys,dropna=False)[list(METRICS)].mean().reset_index()
    settings.to_csv(out/"setting_means.csv",index=False)
    plotting=settings.assign(regime=np.where(settings.budget.eq(0),"fixed","matched"))
    cohort=plotting.groupby(["dataset","algorithm","offset","fallback","regime"],dropna=False)[list(METRICS)].mean()
    aggregate=cohort.groupby(level=[1,2,3,4],dropna=False).mean()
    aggregate.reset_index().to_csv(out/"equal_cohort_means.csv",index=False)
    table=cohort.reset_index()
    table.to_csv(out/"cohort_means.csv",index=False)
    effects=[]
    for frame in (table,aggregate.reset_index().assign(dataset="Equal-cohort mean")):
        pivot=frame[frame.offset.notna()].pivot(index=["dataset","regime","offset"],columns="fallback",values=list(METRICS))
        effects.append(pivot.xs("backward",axis=1,level=1)-pivot.xs("pivot",axis=1,level=1))
    pd.concat(effects).reset_index().to_csv(out/"backward_minus_pivot.csv",index=False)
    plot_factorial(table, aggregate.reset_index(), out)


def plot_factorial(table, aggregate, out):
    for regime,metrics in (("matched",[m for m in METRICS if m!="k"]),
                           ("fixed",[m for m in METRICS if m!="represented"])):
        fig,axes=plt.subplots(3,3,figsize=(10.1,7.0),layout="constrained")
        for ax,metric in zip(axes.flat,metrics):
            for (dataset,rule),g in table.query("regime==@regime and offset==offset").groupby(["dataset","fallback"]):
                color=dict(zip(BUDGETS,("#148184","#aa3377","#365784")))[dataset]
                ax.plot(g.offset,g[metric],color=color,ls="-" if rule=="pivot" else "--",lw=.85,alpha=.62)
            for rule in ("pivot","backward"):
                g=aggregate.query("regime==@regime and fallback==@rule")
                ax.plot(g.offset,g[metric],color=".15",marker="o" if rule=="pivot" else "s",ms=3,
                        lw=1.6,ls="-" if rule=="pivot" else "--")
            baseline=aggregate.query("regime==@regime and algorithm==@L")[metric].iloc[0]
            if pd.notna(baseline):
                ax.axhline(baseline,color=algorithm_color(L),ls=line_style(L),lw=.8)
            ax.set(title=METRICS[metric],xticks=[0,.25,.5,.75,1],xlabel="Offset fraction α")
            ax.grid(axis="y",alpha=.18)
        colors=("#148184","#aa3377","#365784")
        handles=[plt.Line2D([],[],color=c,label=COHORTS[name]) for c,name in zip(colors,BUDGETS)]
        handles.extend(plt.Line2D([],[],color=".15",ls=style,label=label) for style,label in
                       (("-","Equal weight · pivot"),("--","Equal weight · backward")))
        handles.append(plt.Line2D([],[],color=algorithm_color(L),ls=line_style(L),label=f"{L} mean"))
        fig.legend(handles=handles,loc="outside lower center",ncol=3,frameon=False,fontsize=8)
        fig.suptitle("Fixed radius d = 0.06" if regime=="fixed" else "Matched budgets · mean across each cohort’s three budgets")
        save(fig,out,f"offset_factorial_{regime}")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs",type=Path,nargs="?")
    parser.add_argument("labeled",type=Path,nargs="?")
    parser.add_argument("--work",type=Path)
    parser.add_argument("--plots-only",action="store_true")
    parser.add_argument("--pilot",type=Path,default=ROOT/"results/am_offsets")
    parser.add_argument("--out",type=Path,default=ROOT/"results/am_offset_factorial")
    args=parser.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    plt.rcParams.update({"font.size":8,"pdf.fonttype":42,"axes.titleweight":"normal"})
    if args.plots_only:
        plot_factorial(read_csv(args.out / "cohort_means.csv"),
                       read_csv(args.out / "equal_cohort_means.csv"), args.out)
        return
    if args.inputs is None or args.labeled is None or args.work is None:
        parser.error("inputs, labeled and --work are required when running the experiment")
    runs,traces=collect(args.pilot,args.work.resolve(),args.labeled.resolve(),args.inputs.resolve(),args.out)
    report(measure(runs,traces,args.inputs,args.out),args.out)


if __name__=="__main__":
    main()
