"""Evaluate saved panel sketches and scValue using identical split membership."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from plot_labels import read_csv
from scipy.spatial.distance import cdist

from plot_bio_panel import AM, AM_BIO, compare, figure, nondominated, pareto

PANEL = Path("results/bio_panel")
KEYS = ["dataset", "split", "budget"]
SCORES = ["hausdorff_distance", "macro_recall", "gini", "median_ms"]


def evaluate(points, labels, train, selected):
    if len(set(selected)) != len(selected) or not np.isin(selected, train).all():
        raise ValueError("Sketch indices must be distinct training points")
    counts = np.bincount(labels[selected], minlength=labels.max()+1)
    proportions = np.sort(counts / len(selected) + 1e-7)
    c = len(counts)
    gini = np.dot(2*np.arange(1,c+1)-c-1, proportions) / (c*proportions.sum())
    test = np.setdiff1d(np.arange(len(points)), train)
    distance = cdist(points, points[selected], "sqeuclidean")
    prediction = labels[selected[distance[test].argmin(axis=1)]]
    tested = np.bincount(labels[test], minlength=c)
    correct = np.bincount(labels[test][prediction == labels[test]], minlength=c)
    active = tested > 0
    return np.sqrt(distance.min(axis=1).max()), (correct[active]/tested[active]).mean(), (
        correct.sum()/tested.sum()), gini, counts, tested, correct


def summarize(data, output):
    matched = data.query("regime == 'matched-k'")
    keys = ["protocol", "budget", "dataset"]
    avg = matched.groupby(keys+["algorithm"], as_index=False)[SCORES+["accuracy", "rare_preservation"]].mean()
    for _, group in avg.groupby(keys):
        i = group.index
        avg.loc[i, "coverage_recall_runtime_frontier"] = nondominated(
            group[["hausdorff_distance","macro_recall","median_ms"]].to_numpy()*[1,-1,1])
        avg.loc[i, "hausdorff_runtime_frontier"] = nondominated(group[["hausdorff_distance","median_ms"]].to_numpy())
        avg.loc[i, "gini_runtime_frontier"] = nondominated(group[["gini","median_ms"]].to_numpy())
    avg.to_csv(output/"per_embedding.csv",index=False)
    frontiers = [column for column in avg if column.endswith("_frontier")]
    avg.groupby(["protocol","budget","algorithm"])[frontiers].sum().to_csv(output/"frontier_counts.csv")
    main = avg[avg.budget.isin([32,64,128])]
    rankings = []
    for budget, subsection in [("overall",main), *avg.groupby("budget")]:
        table = subsection.groupby(["protocol","algorithm"],as_index=False)[SCORES+["rare_preservation"]].mean()
        table["budget"] = budget
        for metric in SCORES:
            table[f"{metric}_rank"] = table.groupby("protocol")[metric].rank(
                method="min",ascending=metric!="macro_recall").astype(int)
        rankings.append(table)
    pd.concat(rankings).to_csv(output/"rankings.csv",index=False)

    pair_keys=["protocol",*KEYS]
    values=SCORES + ["accuracy","rare_preservation"]
    sc = matched[matched.algorithm=="scValue"][pair_keys+values]
    paired = matched[matched.algorithm!="scValue"].merge(sc,on=pair_keys,suffixes=("_baseline","_scvalue"))
    for metric in values:
        paired[f"{metric}_delta"] = paired[f"{metric}_scvalue"] - paired[f"{metric}_baseline"]
    paired.to_csv(output/"paired_splits.csv",index=False)
    paired.groupby(["protocol","dataset","budget","algorithm"])[
        [f"{m}_delta" for m in values]].agg(["mean","std"]).to_csv(output/"paired_summary.csv")
    pair_avg=avg[avg.algorithm!="scValue"].merge(avg[avg.algorithm=="scValue"][keys+SCORES],
                                        on=keys,suffixes=("_baseline","_scvalue"))
    for axis, signs in [("coverage_recall_runtime",[1,-1,1]), ("hausdorff_runtime",[1,1]), ("gini_runtime",[1,1])]:
        cols={"coverage_recall_runtime":["hausdorff_distance","macro_recall","median_ms"],
              "hausdorff_runtime":["hausdorff_distance","median_ms"],"gini_runtime":["gini","median_ms"]}[axis]
        delta=(pair_avg[[f"{m}_scvalue" for m in cols]].to_numpy()-
               pair_avg[[f"{m}_baseline" for m in cols]].to_numpy())*signs
        pair_avg[axis+"_scValue_dominates"]=(delta<=0).all(axis=1)&(delta<0).any(axis=1)
        pair_avg[axis+"_baseline_dominates"]=(delta>=0).all(axis=1)&(delta>0).any(axis=1)
    flags=[c for c in pair_avg if "_dominates" in c]
    pair_avg.groupby(["protocol","budget","algorithm"])[flags].sum().to_csv(output/"dominance_counts.csv")
    return avg


def plot_panel(frame, panel, output, stem, ylabel, metric, budget=None, fixed_counts=False,
               reference=None, formats=("pdf",)):
    percentage_axis = metric == "rare_preservation"
    if percentage_axis:
        frame = frame.assign(rare_preservation=100 * frame.rare_preservation)
        ylabel = "Mean rare-type preservation (%)"
    if fixed_counts:
        x, xlabel = "k", "Mean centers (fixed-radius methods) or budget k (scValue)"
        title = "Fixed-radius sketches and separate scValue budgets"
    elif budget is not None:
        x, xlabel = "median_ms", "Mean construction time (ms)"
    else:
        x, xlabel = "budget", "Matched sketch budget k"
    if not fixed_counts:
        protocol = stem.split("_", 1)[0].replace("-", " ")
        title = f"{protocol.title()} protocol · planar scValue"
    if budget is not None:
        title += f" · k = {budget}"
    figure(frame.sort_values(x), panel, output, stem, x, metric, xlabel, ylabel, title,
           frontier=budget is not None, reference=reference,
           shared_labels=True, formats=formats, percentage_axis=percentage_axis)


def plot_saved_rare_preservation(panel, output):
    methods = [*panel["algorithms"], "scValue"]
    raw = read_csv(output / "evaluated_runs.csv", float_precision="round_trip")
    matched = raw[raw.regime.eq("matched-k") & raw.budget.isin(panel["budgets"])]
    matched = matched[matched.protocol.isin(["coarse", "scValue"])]
    keys = ["dataset", "algorithm", "budget", "split"]
    expected = pd.MultiIndex.from_product(
        [panel["datasets"], methods, panel["budgets"], range(panel["splits"])], names=keys)
    if not expected.sort_values().equals(pd.MultiIndex.from_frame(matched[keys]).sort_values()):
        raise ValueError("Incomplete or duplicate rare-type preservation measurements")
    if not matched.rare_preservation.between(0, 1).all():
        raise ValueError("Expected rare-type preservation fractions between 0 and 1")
    means = matched.groupby(keys[:-1], as_index=False).rare_preservation.mean()
    plot_panel(means, {**panel, "algorithms": methods}, output, "coarse_rare_preservation_vs_k",
               "Mean rare-type preservation (%)", "rare_preservation", formats=("png", "pdf"))


def verify_rerun(protocol, fresh, saved):
    keys = ["dataset", "algorithm", "split", "regime", "d", "budget"]
    columns = ["k", "native_k", "chosen_d", "representative_indices",
               "hausdorff_distance", "macro_recall", "accuracy"]
    if "stage" in fresh.columns:
        keys.append("stage")
    if protocol == "scValue":
        keys.remove("d")
        columns = ["k", "status", "representative_indices"]
    fresh = fresh.set_index(keys).sort_index()
    saved = saved.set_index(keys).sort_index()
    if not fresh.index.is_unique or not saved.index.is_unique:
        raise ValueError(f"Duplicate benchmark rows in {protocol}")
    pd.testing.assert_frame_equal(fresh[columns], saved[columns], check_exact=True)
    ratios = fresh.median_ms / saved.median_ms
    return dict(protocol=protocol, reproduced_rows=len(fresh),
                median_runtime_ratio_new_to_saved=ratios.median())


def historical_claims(panel_results):
    wrapper = read_csv(panel_results/"wrapper/wrapper_runs.csv").query("stage in ['optimized','native']")
    quality_metrics = ["hausdorff_distance", "macro_recall", "accuracy", "median_ms"]
    mean = wrapper.groupby(["dataset", "budget", "algorithm"], as_index=False)[quality_metrics].mean()
    frontier = pd.concat([pareto(rows, "hausdorff_distance")
                          for _, rows in mean.groupby(["dataset", "budget"])])
    claims = {}
    for method in ["CLUSTERFUCKS-L", AM_BIO]:
        pairs = compare(mean, ["dataset", "budget"], algorithm=method, baselines=["hopper"])
        claims[f"{method} mean Hausdorff improvement vs Hopper (%)"] = pairs.hausdorff_improvement_pct.mean()
        claims[f"{method} mean speedup vs Hopper"] = pairs.speedup.mean()
        claims[f"{method} dominates Hopper (of 24)"] = pairs.dominates.sum()
        claims[f"{method} on Hausdorff–runtime frontier (of 24)"] = (frontier.algorithm==method).sum()
    coarse = read_csv(panel_results/"am_comparison_runs.csv")
    matched = coarse.query("regime == 'matched-k'").groupby(["budget", "algorithm"])[quality_metrics].mean()
    for budget, rows in matched.groupby(level="budget"):
        matched_budget = rows.droplevel("budget")
        claims[f"Coarse best macro recall k={budget}"] = matched_budget.macro_recall.idxmax()
        claims[f"Coarse best Hausdorff distance k={budget}"] = matched_budget.hausdorff_distance.idxmin()
    for method in [AM_BIO, "treehopper"]:
        claims[f"{method} mean coarse macro recall (%)"] = 100*matched.xs(method,level="algorithm").macro_recall.mean()
    fixed = coarse.query("regime == 'radius' and d == 0.06").groupby(["dataset","algorithm"])[
        ["k","median_ms","macro_recall"]].mean().unstack("algorithm")
    for method in ["CLUSTERFUCKS-L", "centroid", "treehopper"]:
        claims[f"{method} fixed d=0.06 mean center reduction vs Hopper (%)"] = 100*(1-fixed.k[method]/fixed.k.hopper).mean()
        claims[f"{method} fixed d=0.06 mean speedup vs Hopper"] = (fixed.median_ms.hopper/fixed.median_ms[method]).mean()
    return pd.Series(claims)


def render_panel(all_runs, panel, output, *, png=False, existing_only=False):
    comparison=[]
    sc_eval=all_runs.query("protocol=='scValue'")
    for protocol, geometric in all_runs.query("protocol!='scValue'").groupby("protocol"):
        budgets=geometric.query("regime=='matched-k'").budget.unique()
        comparison.extend([geometric,sc_eval[sc_eval.budget.isin(budgets)].assign(protocol=protocol)])
    avg = (read_csv(output / "per_embedding.csv") if existing_only
           else summarize(pd.concat(comparison, ignore_index=True), output))
    plot_config = {**panel, "algorithms": [*panel["algorithms"], "scValue"]}
    reference_path = PANEL/"bio_metrics.csv"
    reference = None
    if reference_path.exists():
        saved_metrics = read_csv(reference_path)
        reference = saved_metrics.query("algorithm == 'all-train-1nn'").groupby("dataset").macro_recall.mean()
    def render(frame, config, stem, label, metric, budget=None, *, formats=("pdf",), **kwargs):
        if existing_only:
            formats = tuple(ext for ext in ("pdf", "png") if (output / f"{stem}.{ext}").exists())
        if formats:
            plot_panel(frame, config, output, stem, label, metric, budget, formats=formats, **kwargs)

    main_formats = ("pdf", "png") if png else ("pdf",)
    for protocol in ["coarse","adaptive","optimized"]:
        view=avg[avg.protocol==protocol]
        if view.empty:
            continue
        for metric,label in [("macro_recall","Mean held-out macro recall"),
                             ("hausdorff_distance","Mean full-input Hausdorff distance"),
                             ("gini","Mean sketch Gini"),("rare_preservation","Mean fraction of two rarest types represented")]:
            render(view,plot_config,f"{protocol}_{metric}_vs_k",label,metric,
                       reference=reference if metric=="macro_recall" else None,
                       formats=main_formats if protocol=="coarse" else ("pdf",))
        for k in [32,64,128]:
            for metric,label in [("hausdorff_distance","Mean full-input Hausdorff distance"),
                                 ("gini","Mean sketch Gini")]:
                render(view[view.budget==k],plot_config,f"{protocol}_{metric}_runtime_k{k}",label,metric,k,
                           formats=main_formats if protocol=="optimized" else ("pdf",))
    small = avg[avg.protocol=="small-coarse"]
    if not small.empty:
        for metric,label in [("macro_recall","Mean held-out macro recall"),
                             ("rare_preservation","Mean fraction of two rarest types represented")]:
            render(small,{**plot_config, "budgets": sorted(small.budget.unique())},f"small-coarse_{metric}_vs_k",label,metric)
    fixed=all_runs.query("regime=='radius' and protocol=='coarse'")
    # Match actual fixed-radius counts per split; never assign an input radius to scValue.
    observed=fixed.merge(sc_eval,left_on=["dataset","split","k"],right_on=["dataset","split","budget"],
                         suffixes=("_radius_method","_scvalue"))
    if not existing_only:
        observed.to_csv(output/"fixed_radius_exact_size_matches.csv",index=False)
    # Plot fixed-radius methods at achieved center counts; scValue uses only k.
    curves = fixed.groupby(["dataset","algorithm","d"],as_index=False).agg(
        k=("k","mean"), **{m:(m,"mean") for m in SCORES})
    sc_curve = sc_eval.groupby(["dataset","algorithm","budget"],as_index=False)[SCORES].mean()
    sc_curve = sc_curve.rename(columns={"budget": "k"})
    for metric,label in [("macro_recall","Mean held-out macro recall"),
                         ("hausdorff_distance","Mean full-input Hausdorff distance")]:
        render(pd.concat([curves,sc_curve]),plot_config,
                   f"fixed_radius_and_scvalue_{metric}",label,metric, fixed_counts=True,
                   reference=reference if metric=="macro_recall" else None, formats=main_formats)

    if existing_only:
        fixed_means = fixed.groupby(["dataset", "algorithm", "d"], as_index=False)[["k", *SCORES]].mean()
        relative = fixed_means[fixed_means.d.eq(0.06)].copy()
        relative["relative_centers"] = relative.k / relative.groupby("dataset").k.transform("min")
        for frame, stem, x, y, xlabel, ylabel, title, frontier in (
            (fixed_means, "centers_vs_input_radius", "d", "k", "Input radius d", "Mean center count",
             "Center count across input radii", False),
            (relative, "quality_runtime_pareto", "median_ms", "relative_centers", "Mean construction time (ms)",
             "Mean centers / best observed", "Fixed-radius center count and runtime · d = 0.06", True),
        ):
            formats = tuple(ext for ext in ("pdf", "png") if (output / f"{stem}.{ext}").exists())
            if formats:
                figure(frame.sort_values(x), panel, output, stem, x, y, xlabel, ylabel, title,
                       frontier=frontier, formats=formats)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs",type=Path,nargs="?")
    parser.add_argument("--out",type=Path,default=PANEL/"scvalue")
    parser.add_argument("--panel-results",type=Path,default=PANEL,
                        help="directory containing the coarse, adaptive, and wrapper CSVs")
    parser.add_argument("--verify-against",type=Path,
                        help="saved panel results to compare before generating plots")
    parser.add_argument("--png",action="store_true",help="also render PNGs of the main figures")
    parser.add_argument("--rare-preservation-only", action="store_true",
                        help="plot coarse rare-type preservation from the saved evaluated CSV")
    parser.add_argument("--saved-plots", action="store_true",
                        help="Render existing plots from saved runs and embedding means")
    args=parser.parse_args()
    panel=json.loads(Path("config.json").read_text())["suite"]["bio_panel"]
    if args.rare_preservation_only:
        plot_saved_rare_preservation(panel, args.out)
        return
    if args.saved_plots:
        render_panel(read_csv(args.out / "evaluated_runs.csv", float_precision="round_trip"),
                     panel, args.out, existing_only=True)
        return
    if args.inputs is None:
        parser.error("inputs are required unless --rare-preservation-only is used")
    datasets=panel["datasets"]
    sc=pd.concat([read_csv(args.out/f"{name}_sketches.csv") for name in datasets],ignore_index=True)
    main_budgets = panel["budgets"]
    expected = pd.MultiIndex.from_product([datasets, range(panel["splits"]), main_budgets], names=KEYS)
    actual = pd.MultiIndex.from_frame(sc[sc.budget.isin(main_budgets)][KEYS])
    if not expected.sort_values().equals(actual.sort_values()):
        raise ValueError("Missing or duplicate main-panel scValue measurements")
    sc[sc.status!="ok"].to_csv(args.out/"unsupported_budgets.csv",index=False)
    sources = [("coarse", read_csv(args.panel_results/"am_comparison_runs.csv"))]
    adaptive = args.panel_results/"adaptive/am_comparison_runs.csv"
    if adaptive.exists():
        sources.append(("adaptive", read_csv(adaptive).query("regime == 'matched-k'")))
    wrapper = args.panel_results/"wrapper/wrapper_runs.csv"
    if wrapper.exists():
        sources.append(("optimized", read_csv(wrapper).query("stage in ['optimized','native']")))
    small_path=args.out/"small_geometric_runs.csv"
    if small_path.exists():
        sources.append(("small-coarse",read_csv(small_path).query("regime == 'matched-k'")))
    if args.verify_against:
        saved = args.verify_against
        saved_sc = saved/"scvalue"
        checks = [("coarse", args.panel_results/"am_comparison_runs.csv", saved/"am_comparison_runs.csv"),
                  ("adaptive", adaptive, saved/"adaptive/am_comparison_runs.csv"),
                  ("wrapper", wrapper, saved/"wrapper/wrapper_runs.csv"),
                  ("small-coarse", small_path, saved_sc/"small_geometric_runs.csv")]
        verification = [verify_rerun(protocol, read_csv(fresh), read_csv(prior))
                        for protocol, fresh, prior in checks]
        prior_sc = pd.concat([read_csv(saved_sc/f"{name}_sketches.csv") for name in datasets])
        verification.append(verify_rerun("scValue", sc, prior_sc))
        pd.DataFrame(verification).to_csv(args.out/"rerun_verification.csv",index=False)
        claims = pd.concat([historical_claims(saved).rename("saved"),
                            historical_claims(args.panel_results).rename("rerun")],axis=1)
        claims.to_csv(args.out/"rerun_historical_claims.csv",index_label="measurement")
    records,per_type=[],[]
    for name in datasets:
        data=json.loads((args.inputs/f"{name}.json").read_text())
        coordinates, labels=np.asarray(data["coordinates"]),np.asarray(data["labels"])
        rare=np.argsort(np.bincount(labels),kind="stable")[:2]
        candidates=[(protocol, rows[rows.dataset==name]) for protocol,rows in sources]
        candidates.append(("scValue",sc[(sc.dataset==name)&(sc.status=="ok")]))
        # Identical sketches recur across protocols; evaluate each just once.
        cache={}
        for protocol,rows in candidates:
            for r in rows.itertuples():
                key=(r.split,r.representative_indices)
                if key not in cache:
                    indices=np.fromstring(r.representative_indices,sep="|",dtype=int)
                    if len(indices) != r.k or (r.regime=="matched-k" and r.k!=r.budget):
                        raise ValueError(f"Incorrect sketch size for {name} {r.algorithm}")
                    cache[key]=evaluate(coordinates,labels,data["train_indices"][r.split],indices)
                hd,recall,acc,gini,counts,tested,correct=cache[key]
                if protocol!="scValue":
                    np.testing.assert_allclose([hd,recall,acc],[r.hausdorff_distance,r.macro_recall,r.accuracy],atol=2e-12)
                row=dict(protocol=protocol,dataset=name,split=r.split,algorithm=r.algorithm,regime=r.regime,
                         d=getattr(r,"d",0) if protocol!="scValue" else 0,budget=r.budget,k=r.k,
                         hausdorff_distance=hd,macro_recall=recall,accuracy=acc,gini=gini,
                         median_ms=r.median_ms,rare_preservation=(counts[rare]>0).mean())
                records.append(row)
                per_type.extend(dict(protocol=protocol,dataset=name,split=r.split,algorithm=r.algorithm,
                                     regime=r.regime,d=row["d"],budget=r.budget,celltype=typ,
                                     selected=counts[i],tested=tested[i],correct=correct[i],
                                     recall=correct[i]/tested[i] if tested[i] else np.nan, rare=i in rare)
                                for i,typ in enumerate(data["types"]))
    all_runs=pd.DataFrame(records)
    all_runs.to_csv(args.out/"evaluated_runs.csv",index=False)
    pd.DataFrame(per_type).to_csv(args.out/"per_type.csv",index=False)
    render_panel(all_runs, panel, args.out, png=args.png)


if __name__=="__main__":
    main()
