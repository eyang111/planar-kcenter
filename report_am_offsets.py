"""Run the small AM offset ablation and replay the selected native covers."""
import argparse
from collections import Counter
import gzip
import json
from pathlib import Path
import subprocess

import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from matplotlib.patches import Circle

from benchmark_bio_geometry import ROOT, run_panel
from plot_bio_panel import AM, AM_BIO, plt
from plot_labels import color, marker, read_csv
from report_bio_geometry import COHORTS
from report_bio_recall_decomposition import load_saved
from report_bio_scvalue import evaluate
from report_scatlashcl_sweep import save

BUDGETS = {"macparland_umap": [10, 16, 20], "muraro_umap": [5, 8, 10],
           "scatlashcl_umap": [16, 32, 42]}
OFFSETS = (0, 1/4, 1/3, 1/2, 2/3, 3/4, 1)
VARIANTS = {f"alpha_{i}": (offset, False) for i, offset in enumerate(OFFSETS)}
VARIANTS.update(alpha_4_backward=(2/3, True), alpha_6_backward=(1, True))
REFERENCES = {"alpha_4": AM_BIO, "alpha_6_backward": AM}
L = "CLUSTERFUCKS-L"


def collect(work, labeled, inputs, out):
    config = json.loads((ROOT/"config.json").read_text())
    config["suite"]["am_offset_ablation"] = [dict(name=name, offset=offset, backward=backward)
                                             for name,(offset,backward) in VARIANTS.items()]
    saved, _, _ = load_saved(ROOT/"results")
    parts = []
    for dataset,budgets in BUDGETS.items():
        fresh = run_panel(config,labeled,work/dataset,[dataset], [*VARIANTS, L], [.06], budgets)
        cache = saved[(saved.dataset == dataset) & (saved.budget.isin(budgets) |
                      (saved.budget.eq(0) & np.isclose(saved.d,.06)))]
        key = ["algorithm","budget","split","regime"]
        indices = cache.set_index(key).representative_indices
        for name,reference in {**REFERENCES,L:L}.items():
            matching = fresh[fresh.algorithm.eq(name)].assign(algorithm=reference).set_index(key)
            pd.testing.assert_series_equal(matching.representative_indices,
                                           indices.reindex(matching.index),check_names=False)
        parts.append(fresh)
        assert (work/dataset/"inputs"/f"{dataset}.json").read_bytes() == (inputs/f"{dataset}.json").read_bytes()
    runs = pd.concat(parts,ignore_index=True)
    jobs = []
    for row in runs.itertuples():
        if row.algorithm in VARIANTS:
            alpha, backward = VARIANTS[row.algorithm]
            jobs.append(dict(id=row.Index,input=str(inputs/f"{row.dataset}.json"),split=row.split,
                             radius=row.chosen_d,offset=alpha,backward=backward))
    focus = saved.query("dataset == 'macparland_umap' and budget == 16 and split == 0 and algorithm in [@AM,@AM_BIO]")
    assert focus.native_k.eq(16).all() and focus.chosen_d.nunique() == 1
    for name in ("alpha_4","alpha_4_backward","alpha_6","alpha_6_backward"):
        alpha, backward = VARIANTS[name]
        jobs.append(dict(id=name,input=str(inputs/"macparland_umap.json"),split=0,
                         radius=focus.chosen_d.iloc[0],offset=alpha,backward=backward))
    request=out/"trace_requests.json"
    # Keep requests portable. The runner receives absolute input paths in a scratch copy.
    request.write_text(json.dumps([{**job, "input":Path(job["input"]).name} for job in jobs],indent=2)+"\n")
    scratch=work/"trace_requests.json"
    scratch.write_text(json.dumps(jobs))
    result=work/"traces.jsonl"
    subprocess.run([ROOT/"build/suite","bio-am-trace",scratch,result],cwd=work/next(iter(BUDGETS)),check=True)
    traces={row["job"]:row["steps"] for line in result.open() if (row:=json.loads(line))}
    (out/"traces.jsonl.gz").write_bytes(gzip.compress(result.read_bytes(),mtime=0))
    for name,method in REFERENCES.items():
        assert "|".join(str(step["center"]) for step in traces[name]) == focus[focus.algorithm.eq(method)].representative_indices.iloc[0]
    return runs,traces,focus.chosen_d.iloc[0]


def trace_labels(steps, labels, train):
    left=Counter(labels[train])
    represented=set()
    for step in steps:
        center=labels[step["center"]]
        pivot=labels[step["p"]]
        represented.add(center)
        covered=Counter(labels[step["covered"]])
        left.subtract(covered)
        erased=[label for label in covered if left[label]==0 and label not in represented]
        yield dict(step,population_p=pivot,population_center=center,
                   candidate_labels=labels[step["candidates"]].tolist(),
                   newly_covered=dict(covered),erased=erased,cross_population=pivot!=center)


def score(runs,traces,inputs,out):
    rows, omissions=[],[]
    for dataset, group in runs.groupby("dataset"):
        data=json.loads((inputs/f"{dataset}.json").read_text())
        pts, codes, types=(np.asarray(data[key]) for key in ("coordinates","labels","types"))
        labels=types[codes]
        geometry=read_csv(ROOT/f"results/bio_geometry/{dataset}_types.csv")
        geometry=geometry.query("split != 'full'").assign(split=lambda x:x.split.astype(int))
        for row in group.itertuples():
            train=np.asarray(data["train_indices"][row.split])
            ids=np.fromstring(row.representative_indices,dtype=int,sep="|")
            hd, recall, _, _, counts, _, _ = evaluate(pts,codes,train,ids)
            np.testing.assert_allclose([hd,recall],[row.hausdorff_distance,row.macro_recall],rtol=0,atol=2e-12)
            values=dict(trace_id=row.Index,dataset=dataset,budget=row.budget,d=row.d,split=row.split,algorithm=row.algorithm,
                        chosen_d=row.chosen_d,k=row.k,native_k=row.native_k,macro_recall=recall,
                        hausdorff=hd,represented=np.count_nonzero(counts),representative_indices=row.representative_indices)
            if row.Index in traces:
                steps=list(trace_labels(traces[row.Index],labels,train))
                np.testing.assert_array_equal([step["center"] for step in steps],ids[:row.native_k])
                final=set(labels[ids])
                alpha, backward=VARIANTS[row.algorithm]
                values.update(offset=alpha,backward=backward,cross_rate=np.mean([s["cross_population"] for s in steps]),
                              fallback_rate=np.mean([s["fallback"] for s in steps]),
                              native_erasures=sum(len(s["erased"]) for s in steps),
                              unrescued_erasures=sum(len(set(s["erased"])-final) for s in steps),
                              erasure_steps=sum(bool(s["erased"]) for s in steps))
            rows.append(values)
            for row_type in geometry[geometry.split.eq(row.split) & geometry.celltype.isin(types[counts==0])].to_dict("records"):
                omissions.append(dict(row_type,**{key:values[key] for key in ("budget","d","algorithm")}))
    pd.DataFrame(omissions).to_csv(out/"omitted_populations.csv",index=False)
    results=pd.DataFrame(rows)
    results.to_csv(out/"runs.csv",index=False)
    return results


def focus_plot(inputs,traces,d,out, *, write_tables=True):
    data=json.loads((inputs/"macparland_umap.json").read_text())
    pts=np.array(data["coordinates"])
    labels=np.array(data["types"])[data["labels"]]
    train=np.array(data["train_indices"][0])
    variants={name:list(trace_labels(traces[name],labels,train)) for name in REFERENCES}
    exclusive=set(s["population_center"] for s in variants["alpha_4"])-set(
        s["population_center"] for s in variants["alpha_6_backward"])
    events=[]
    geo=variants["alpha_6_backward"]
    bio=variants["alpha_4"]
    first=next(i for i,(a,b) in enumerate(zip(geo,bio)) if a["center"]!=b["center"])
    events.append((first,first,"First different choice"))
    for j,s in enumerate(geo):
        for pop in sorted(exclusive & set(s["erased"])):
            i=next(i for i,t in enumerate(bio) if t["population_center"]==pop)
            events.append((j,i,pop))
    if write_tables:
        records=[]
        for name in ("alpha_4","alpha_4_backward","alpha_6","alpha_6_backward"):
            for i,step in enumerate(trace_labels(traces[name],labels,train)):
                records.append(dict(variant=name,iteration=i+1,**step))
        (out/"macparland_trace.json").write_text(json.dumps(records,indent=2)+"\n")
        comparisons=[]
        for name, steps in variants.items():
            live = train[np.lexsort((np.arange(len(train)),pts[train,1],pts[train,0]))]
            for i,s in enumerate(steps,1):
                assert live[0]==s["p"]
                for offset in (2/3,1):
                    q=pts[live[0]]+[offset*d,0]
                    candidates=live[np.sum((pts[live]-q)**2,axis=1)<=s["delta"]**2]
                    if len(candidates):
                        distances=cdist(pts[candidates],pts[live],"sqeuclidean")
                        winner=candidates[(distances<=d*d).sum(axis=1).argmax()]
                    for backward in (False,True):
                        selected=live[0]
                        if len(candidates):
                            selected=winner
                        elif backward:
                            eligible=live[1:][(pts[live[1:],0]<=q[0]) &
                                              (np.sum((pts[live[1:]]-pts[live[0]])**2,axis=1)<=d*d)]
                            if len(eligible):
                                selected=eligible[-1]
                        if (offset,backward)==VARIANTS[name]:
                            assert selected==s["center"]
                            np.testing.assert_array_equal(candidates,s["candidates"])
                        covered=live[np.sum((pts[live]-pts[selected])**2,axis=1)<=d*d]
                        picked={labels[t["center"]] for t in steps[:i-1]} | {labels[selected]}
                        erased=set(labels[covered])-set(labels[live[~np.isin(live,covered)]])-picked
                        comparisons.append(dict(state_of=REFERENCES[name],iteration=i,anchor=s["population_p"],
                                                offset=offset,backward=backward,candidates=len(candidates),
                                                same_type_candidates=np.count_nonzero(labels[candidates]==s["population_p"]),
                                                selected_index=selected,selected_type=labels[selected],
                                                erased="|".join(sorted(erased))))
                live=live[~np.isin(live,s["covered"])]
        pd.DataFrame(comparisons).to_csv(out/"macparland_same_state_choices.csv",index=False)
    cell_colors=dict(zip(data["types"],plt.cm.tab20(np.arange(len(data["types"])))))
    fig,axes=plt.subplots(len(events),2,figsize=(7.6,2.65*len(events)),squeeze=False,layout="constrained")
    for row,(j,i,title) in zip(axes,events):
        for ax,index,steps,method in zip(row,(j,i),(geo,bio),(AM,AM_BIO)):
            s=steps[index]
            covered={p for earlier in steps[:index] for p in earlier["covered"]}
            live=[p for p in train if p not in covered]
            ax.scatter(*pts[live].T,c=[cell_colors[x] for x in labels[live]],s=2,alpha=.42,lw=0)
            ax.scatter(*pts[s["candidates"]].T,facecolors="none",edgecolors="black",s=21,lw=.5)
            p,q,center=pts[s["p"]],s["q"],pts[s["center"]]
            ax.add_patch(Circle(q,s["delta"],fill=False,ls="--",color=".3"))
            ax.add_patch(Circle(center,d,fill=False,color=color(method)))
            for xy,m,label,shade in ((p,"o","p",".25"),(q,"+","q",".25"),
                                      (center,marker(method),"center",color(method))):
                ax.scatter(*xy,marker=m,s=35,color=shade,label=label,zorder=5)
            lower=np.minimum.reduce([p,np.asarray(q)-s["delta"],center-d])-.01
            upper=np.maximum.reduce([p,np.asarray(q)+s["delta"],center+d])+.01
            ax.set(xlim=(lower[0],upper[0]),ylim=(lower[1],upper[1]),aspect="equal")
            ax.set_title(f"{method} · iteration {index+1}\n{title.replace('_',' ')}",fontsize=8)
            ax.axis("off")
    fig.legend(*axes[0,0].get_legend_handles_labels(),loc="outside lower center",ncol=3,frameon=False)
    save(fig,out,"macparland_trace")


def plot_ablation(runs,out,fixed):
    metrics={"macro_recall":"Macro recall","hausdorff":"Hausdorff distance",
             "represented":"Populations represented","native_k":"Native representatives",
             "cross_rate":"Cross-label selection fraction","native_erasures":"Native omission events"}
    if fixed:
        metrics={"k":"Centers",**metrics}
        del metrics["native_k"]
    else:
        metrics["unrescued_erasures"]="Omissions after top-up"
    frame=runs[runs.offset.notna()]
    if fixed:
        frame=frame[frame.budget.eq(0)]
    else:
        frame=frame[frame.budget.eq(frame.dataset.map({name:b[1] for name,b in BUDGETS.items()}))]
    fig,axes=plt.subplots(2,4,figsize=(12,5.5),layout="constrained")
    for ax,(metric,title) in zip(axes.flat,metrics.items()):
        for dataset,g in frame.groupby("dataset"):
            means=g.groupby(["offset","backward"])[metric].mean().unstack()
            line,=ax.plot(means.index,means[False],marker="o",ms=3,label=COHORTS[dataset])
            backward=means[True].dropna()
            ax.plot(backward.index,backward,marker="s",ls="--",color=line.get_color(),ms=4)
        ax.set(title=title,xlabel="Offset fraction α")
        ax.grid(alpha=.2)
    for ax in axes.flat[len(metrics):]:
        ax.axis("off")
    axes.flat[-1].legend(*axes.flat[0].get_legend_handles_labels(),loc="center",frameon=False)
    title="Fixed radius $d=0.06$" if fixed else "Matched $k=16,8,32$ by dataset"
    fig.suptitle(f"{title}   |   Circles · pivot fallback   |   Squares · backward scan")
    save(fig,out,"offset_fixed_radius" if fixed else "offset_ablation")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs",type=Path)
    parser.add_argument("labeled",type=Path,nargs="?")
    parser.add_argument("--work",type=Path)
    parser.add_argument("--plots-only",action="store_true")
    parser.add_argument("--out",type=Path,default=ROOT/"results/am_offsets")
    args=parser.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    plt.rcParams.update({"font.size":8.5,"pdf.fonttype":42,"axes.titleweight":"normal"})
    if args.plots_only:
        focus_jobs = {"alpha_4", "alpha_4_backward", "alpha_6", "alpha_6_backward"}
        with gzip.open(args.out / "traces.jsonl.gz", "rt") as source:
            traces = {task["job"]: task["steps"] for line in source
                      if (task := json.loads(line))["job"] in focus_jobs}
        requests = json.loads((args.out / "trace_requests.json").read_text())
        d = next(job["radius"] for job in requests if job["id"] == "alpha_4")
        results = pd.read_csv(args.out / "runs.csv")
    else:
        if args.work is None or args.labeled is None:
            parser.error("labeled and --work are required when running the experiment")
        runs,traces,d=collect(args.work.resolve(),args.labeled.resolve(),args.inputs.resolve(),args.out.resolve())
        results=score(runs,traces,args.inputs,args.out)
    focus_plot(args.inputs,traces,d,args.out,write_tables=not args.plots_only)
    plot_ablation(results,args.out,False)
    plot_ablation(results,args.out,True)


if __name__=="__main__":
    main()
