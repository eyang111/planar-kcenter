import argparse
import pandas as pd
import numpy as np
from pathlib import Path
from plot_labels import algorithm_legend, scatter_algorithm
from plot_labels import algorithm_order, display_name
from report_bio_multiobjective import DIRECTIONS, OBJECTIVES, costs, nondominated
from report_bio_cf_rates import FAMILY

root=Path('results/zero_am')
out=Path('results/bio_main')
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plots-only", action="store_true")
    if parser.parse_args().plots_only:
        m = pd.read_csv(out / "evidence_settings.csv")
        fc = pd.read_csv(out / "frontier_counts.csv")
    else:
        keys=['dataset','budget','algorithm','split']
        r=pd.read_csv(root/'runs.csv',float_precision='round_trip')
        p=pd.read_csv(root/'per_population.csv.gz',float_precision='round_trip')
        p['correct']=np.rint(p.recall.fillna(0)*p.tested)
        def composition(g):
            x=np.sort(g.selected.to_numpy()/g.name[1]+1e-7)
            n=len(x)
            return pd.Series({'accuracy':g.correct.sum()/g.tested.sum(),
                              'gini': np.dot(2*np.arange(1,n+1)-n-1,x)/(n*x.sum())})
        r=r.merge(p.groupby(keys).apply(composition,include_groups=False).reset_index(),on=keys,validate='one_to_one')
        r=r.rename(columns={'two_rarest_representation':'rare_preservation'})
        original=pd.read_csv('results/bio_panel/scvalue/rerun/evaluated_runs.csv',float_precision='round_trip')
        original=original.query("budget in [32,64,128] and regime=='matched-k'")
        selected=r[r.dataset.isin(pd.read_csv(out/'panel.csv').embedding)]
        shared=set(original.algorithm)&set(selected.algorithm)
        old_adaptive=original.query("protocol in ['adaptive','scValue'] and algorithm in @shared")
        full=r.query("algorithm!='maxcov'")
        main=selected.query("algorithm!='maxcov'")
        scopes={'selected8':main,'selected7_maxcov':selected[~selected.dataset.str.startswith('zheng68k')],
                'complete16':full,'original8_adaptive_shared':old_adaptive,
                'selected8_adaptive_shared':main[main.algorithm.isin(shared)]}
        means=[]; fronts=[]; wins=[]; severities=[]; trade=[]
        for panel,runs in scopes.items():
            avg=runs.groupby(keys[:-1],as_index=False)[list(DIRECTIONS)].mean()
            means.append(avg.assign(panel=panel))
            for (dataset,budget), group in avg.groupby(keys[:2]):
                meta=dict(panel=panel,dataset=dataset,budget=budget)
                assert len(group)==runs.algorithm.nunique()
                a=group.set_index('algorithm')
                family=a[a.index.str.startswith('CLUSTERFUCKS-')]
                for objective,metrics in OBJECTIVES.items():
                    v=costs(a,metrics)
                    fronts.extend(dict(**meta,algorithm=method,objective=objective,frontier=val)
                                  for method,val in zip(a.index,nondominated(v)))
                    for baseline in ['hopper','treehopper','scValue','centroid']:
                        b=costs(a.loc[[baseline]],metrics)[0]
                        flags=(v<=b).all(axis=1)&(v<b).any(axis=1)
                        for method,val in zip(a.index,flags):
                            wins.append(dict(**meta,algorithm=method,baseline=baseline,objective=objective,dominates=val))
                        wins.append(dict(**meta,algorithm=FAMILY,baseline=baseline,objective=objective,
                                         dominates=flags[a.index.isin(family.index)].any()))
                for baseline in ['hopper','treehopper','scValue','centroid']:
                    b=a.loc[baseline]
                    for method,row in a.iterrows():
                        trade.append(dict(**meta,algorithm=method,baseline=baseline,
                            hd_reduction=100*(1-row.hausdorff_distance/b.hausdorff_distance),
                            paired_speedup=b.median_ms/row.median_ms,recall_gap=100*(row.macro_recall-b.macro_recall),
                            preservation_gap=100*(row.rare_preservation-b.rare_preservation)))
                    for metric,sign in DIRECTIONS.items():
                        val=np.log2(b[metric]/a[metric]) if metric in ['median_ms','hausdorff_distance'] else 100*sign*(b[metric]-a[metric])
                        val.loc[FAMILY]=val.loc[family.index].max()
                        severities.extend(dict(**meta,algorithm=m,baseline=baseline,metric=metric,severity=x) for m,x in val.items())
        m=pd.concat(means); f=pd.DataFrame(fronts); w=pd.DataFrame(wins); s=pd.DataFrame(severities); t=pd.DataFrame(trade)
        fc=f.groupby(['panel','algorithm','objective']).frontier.agg(['sum','size']).reset_index()
        wc=w.groupby(['panel','algorithm','baseline','objective']).dominates.agg(['sum','size']).reset_index()
        ss=s.groupby(['panel','algorithm','baseline','metric']).severity.agg(
            settings='size',wins=lambda x:(x>0).sum(),ties=lambda x:(x==0).sum(),mean='mean',
            conditional_mean=lambda x:x[x>0].mean()).reset_index()
        ss['improvement_factor']=np.exp2(ss['mean'].where(ss.metric.isin(['hausdorff_distance','median_ms'])))
        for name,frame in [('evidence_settings',m),('frontier_counts',fc),('dominance_counts',wc),('severity_summary',ss),
                           ('severity_settings',s),('paired_tradeoffs',t)]:
            frame.to_csv(out/f'{name}.csv',index=False)


    # Show the per-setting frontier counts for the selected 12-method roster.
    import matplotlib.pyplot as plt
    from report_bio_multiobjective import SHORT_LABELS

    matrix = fc.query("panel == 'selected8'").pivot(index="algorithm", columns="objective", values="sum")
    matrix = matrix[list(OBJECTIVES)]
    fig, ax = plt.subplots(figsize=(9, 5.1), layout="constrained")
    ax.imshow(matrix, cmap="Blues", vmin=0, vmax=24, aspect="auto")
    ax.set_xticks(range(len(OBJECTIVES)), SHORT_LABELS)
    ax.set_yticks(range(len(matrix)), [display_name(method) for method in matrix.index])
    ax.set_title("Selected eight · frontier membership across 24 settings")
    for (i, j), count in np.ndenumerate(matrix.to_numpy()):
        ax.text(j, i, f"{count}/24", ha="center", va="center", color="white" if count > 15 else "black", fontsize=8)
    for suffix in ["png", "pdf"]:
        fig.savefig(out/f"selected_frontier_membership.{suffix}", dpi=190)
    plt.close(fig)

    from report_bio_main import COHORTS, METHODS, PANEL, curves
    from report_bio_main import save as save_panel

    saved = m.query("panel == 'selected8'")
    fig, axes = plt.subplots(2, 4, figsize=(12, 5.1), sharey=True, layout="constrained")
    plot_data = saved.rename(columns={"rare_preservation": "two_rarest_representation"})
    curves(fig, axes.flat, [(COHORTS[d], plot_data[plot_data.dataset.eq(d)]) for d in PANEL],
           "two_rarest_representation", "Two-rarest-type preservation (%)", "matched", (-2, 102))
    save_panel(fig, "selected_rare_preservation")

    for budget in [32, 64, 128]:
        fig, axes = plt.subplots(2, 4, figsize=(12, 5.1), layout="constrained")
        handles = {}
        for dataset, ax in zip(PANEL, axes.flat):
            rows = saved.query("dataset == @dataset and budget == @budget").set_index("algorithm")
            front = rows.loc[nondominated(costs(rows, OBJECTIVES["hausdorff_runtime"]))].sort_values("median_ms")
            ax.plot(front.median_ms, front.hausdorff_distance, color=".6", lw=1)
            for method in METHODS:
                if method not in rows.index:
                    continue
                row = rows.loc[method]
                artist = scatter_algorithm(ax, row.median_ms, row.hausdorff_distance, method, label=display_name(method))
                handles.setdefault(method, artist)
            ax.set(title=COHORTS[dataset], xscale="log")
            if ax.get_subplotspec().is_last_row():
                ax.set_xlabel("Construction runtime (ms)")
        fig.supylabel("Hausdorff distance")
        fig.suptitle(f"Selected adaptive panel · $k={budget}$")
        algorithm_legend(fig, handles=[handles[m] for m in sorted(handles, key=algorithm_order)], loc="outside lower center",
                   ncol=4, fontsize=8, frameon=False)
        save_panel(fig, f"selected_hausdorff_runtime_k{budget}")


if __name__ == "__main__":
    main()
