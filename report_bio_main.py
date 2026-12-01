"""Build the paper's eight-embedding panel from the saved biological runs."""
import argparse
from pathlib import Path
import shutil

import numpy as np
import pandas as pd

from plot_bio_panel import plt
from plot_labels import algorithm_legend, plot_algorithm
from plot_labels import HOPPER_GONZALEZ, algorithm_order, display_name
from plot_bio_representatives import placements
from report_bio_geometry import COHORTS

ROOT = Path("results")
OUT = ROOT / "bio_main"
PANEL = [
    "cellbench5_umap", "scatlashcl_umap", "muraro_umap", "macparland_umap",
    "pbmc3k_umap_paired", "pbmc3k_tsne_paired", "zheng68k_tsne_paired", "marrow_umap",
]
EXAMPLES = {
    "scatlashcl_umap": (32, 41, 42), "muraro_umap": (10, 32), "macparland_umap": (16,),
    "pbmc3k_umap_paired": (32,), "pbmc3k_tsne_paired": (32,),
}
ZERO = "CLUSTERFUCKS-AM (zero offset)"
METHODS = ["CLUSTERFUCKS-L", "CLUSTERFUCKS-AM", "CLUSTERFUCKS-AM-bio", ZERO, "CLUSTERFUCKS-W",
           "centroid", "hopper", "farthest", "treehopper", "GeoSketch", "scValue", "uniform-sample", "maxcov"]
MATCHED = {
    "macro_recall": "Macro recall (%)", "two_rarest_recall": "Two-rarest-type recall (%)",
    "under_1pct_recall": "Recall below 1% training abundance (%)",
    "hausdorff_distance": "Hausdorff distance", "median_ms": "Construction runtime (ms)",
}
PERCENT = {"macro_recall", "two_rarest_recall", "under_1pct_recall", "two_rarest_representation",
           "under_1pct_representation"}


def cohort(embedding):
    return "PBMC3k" if embedding.startswith("pbmc3k_") else embedding


def save(fig, stem):
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"{stem}.{ext}", dpi=220, bbox_inches="tight")
    plt.close(fig)


def tables(runs, setting, metrics, stem):
    keys = ["dataset", setting, "algorithm"]
    assert not runs.duplicated(keys + ["split"]).any()
    assert runs.groupby(keys).split.agg(set).map(lambda group: group == set(range(5))).all()
    means = runs.groupby(keys, as_index=False)[metrics].mean()
    means.to_csv(OUT / f"{stem}_embedding_means.csv", index=False)
    aggregate, paired = [], []
    for metric in metrics:
        matrix = means.pivot(index=["dataset", setting], columns="algorithm", values=metric)
        for value in [*sorted(means[setting].unique()), "overall"]:
            frame = matrix.groupby(level="dataset").mean() if value == "overall" else matrix.xs(value, level=setting)
            eligible = frame.dropna(how="all")
            common = eligible.dropna()
            for scope, subset in (("available", eligible), ("all_methods_common", common)):
                for unit in ("embedding", "biological_dataset"):
                    for method, series in subset.items():
                        series = series.dropna()
                        if series.empty:
                            continue
                        raw = series
                        if unit == "biological_dataset":
                            series = series.groupby(series.index.map(cohort)).mean()
                        widths = means[means.dataset.isin(raw.index) & means.algorithm.eq(method)]
                        if value != "overall":
                            widths = widths[widths[setting].eq(value)]
                        x_count = widths.groupby("dataset").k.mean() if "k" in widths else pd.Series(dtype=float)
                        if unit == "biological_dataset":
                            x_count = x_count.groupby(x_count.index.map(cohort)).mean()
                        aggregate.append(dict(metric=metric, setting=value, algorithm=method, scope=scope, unit=unit,
                                              mean=series.mean(), median=series.median(), mean_centers=x_count.mean(),
                                              units=len(series), embeddings="|".join(raw.index)))
                    for baseline in ("hopper", "scValue", "farthest"):
                        if baseline not in subset:
                            continue
                        for method in subset:
                            delta = (subset[method] - subset[baseline]).dropna()
                            if delta.empty:
                                continue
                            names = "|".join(delta.index)
                            if unit == "biological_dataset":
                                delta = delta.groupby(delta.index.map(cohort)).mean()
                            direction = -1 if metric in {"hausdorff_distance", "median_ms", "k"} else 1
                            delta *= direction * (100 if metric in PERCENT else 1)
                            paired.append(dict(metric=metric, setting=value, algorithm=method, baseline=baseline,
                                               scope=scope, unit=unit, mean_difference=delta.mean(),
                                               median_difference=delta.median(), wins=(delta > 1e-12).sum(),
                                               ties=(delta.abs() <= 1e-12).sum(), losses=(delta < -1e-12).sum(),
                                               embeddings=names))
    aggregate = pd.DataFrame(aggregate)
    aggregate.to_csv(OUT / f"{stem}_aggregates.csv", index=False)
    pd.DataFrame(paired).to_csv(OUT / f"{stem}_paired.csv", index=False)
    return means, aggregate


def curves(fig, axes, panels, metric, ylabel, regime, ylimits=None):
    setting = "budget" if regime == "matched" else "d"
    xcol = "mean_centers" if regime == "radius" and metric == "macro_recall" else setting
    # A shared legend is valid only if the two series coincide in every panel.
    combined = metric != "median_ms"
    shared_points = 0
    if combined:
        for _, data in panels:
            rows = data.loc[data[metric].notna()]
            hopper = rows.loc[rows.algorithm.eq("hopper"), [xcol, metric]].sort_values(xcol)
            gonzalez = rows.loc[rows.algorithm.eq("farthest"), [xcol, metric]].sort_values(xcol)
            if not hopper.reset_index(drop=True).equals(gonzalez.reset_index(drop=True)):
                combined = False
                break
            shared_points += len(hopper)
        combined = combined and shared_points > 0
    handles = {}
    for ax, (title, data) in zip(axes, panels):
        for algorithm in METHODS:
            if combined and algorithm == "farthest":
                continue
            rows = data[data.algorithm.eq(algorithm) & data[metric].notna()].sort_values(setting)
            if rows.empty:
                continue
            label = HOPPER_GONZALEZ if combined and algorithm == "hopper" else display_name(algorithm)
            line = plot_algorithm(ax, rows[xcol], rows[metric] * (100 if metric in PERCENT else 1), algorithm,
                            label=label, lw=1.15)
            handles.setdefault(algorithm, line)
        if not ax.lines:
            ax.text(.5, .5, "No eligible rare types", ha="center", va="center", transform=ax.transAxes)
        ax.set_title(title, fontsize=9)
        if ylimits:
            ax.set_ylim(*ylimits)
        if metric == "median_ms":
            ax.set_yscale("log")
        if xcol == "mean_centers":
            ax.set_xscale("log")
        else:
            ax.set_xticks([32, 64, 128] if regime == "matched" else [.03, .06, .12])
        ax.grid(axis="y", color=".92", lw=.55)
    xlabel = {"budget": "Sketch budget $k$", "d": "Input radius $d$",
              "mean_centers": "Mean actual center count"}[xcol]
    for ax in fig.axes:
        if ax.get_subplotspec().is_last_row():
            ax.set_xlabel(xlabel)
    fig.supylabel(ylabel, fontsize=10)
    algorithm_legend(fig, handles=[handles[m] for m in sorted(handles, key=algorithm_order)], loc="outside lower center",
               ncol=4, frameon=False, fontsize=8)


def figures(means, aggregate, regime, metrics):
    setting = "budget" if regime == "matched" else "d"
    for metric, title in metrics.items():
        limits = (-2, 102) if metric in PERCENT else None
        plot_data = means.rename(columns={"k": "mean_centers"}) if metric != "k" else means
        fig, axes = plt.subplots(2, 4, figsize=(12, 5.1), sharey=True, layout="constrained")
        panels = [(COHORTS[d], plot_data[plot_data.dataset.eq(d)]) for d in PANEL]
        curves(fig, axes.flat, panels, metric, title, regime, limits)
        save(fig, f"{regime}_{metric}")
        # Max Coverage has no Zheng68k result. Give the matched comparison its own support.
        groups = aggregate.query("metric == @metric and setting != 'overall'").copy()
        groups = groups.rename(columns={"mean": metric, "setting": setting})
        groups[setting] = pd.to_numeric(groups[setting])
        scopes = ["available", "all_methods_common"] if regime == "matched" else ["available"]
        fig, axes = plt.subplots(len(scopes), 2, figsize=(8.6, 2.35*len(scopes)+1.1),
                                 sharey=True, squeeze=False, layout="constrained")
        panels = []
        for scope in scopes:
            for unit, label in [("embedding", "Equal embeddings"), ("biological_dataset", "Equal biological datasets")]:
                data = groups[groups.scope.eq(scope) & groups.unit.eq(unit)]
                if scope == "available":
                    data = data[data.algorithm.ne("maxcov")]
                support = data.units.unique()
                assert len(support) == 1 and data.embeddings.nunique() == 1
                panels.append((f"{label} · {support[0]} {'views' if unit == 'embedding' else 'cohorts'}", data))
        if metric == "macro_recall":
            values = pd.concat([data[metric] for _, data in panels]).dropna() * 100
            limits = (max(0, 5 * np.floor(values.min() / 5) - 2), min(102, 5 * np.ceil(values.max() / 5) + 2))
        curves(fig, axes.flat, panels, metric, title, regime, limits)
        save(fig, f"{regime}_{metric}_aggregate")


def ranking_comparison(aggregate):
    historical = pd.read_csv(ROOT / "zero_am/ranking_robustness/performance.csv")
    historical = historical[historical.protocol.isin(["embedding_mean", "biological_mean"])]
    historical = historical.rename(columns={"budget": "setting", "score": "mean"})
    historical["unit"] = historical.protocol.map({"embedding_mean": "embedding",
                                                   "biological_mean": "biological_dataset"})
    panels = {"available": ("selected8", "full16"), "all_methods_common": ("selected7", "common14")}
    comparisons = []
    for support, (selected_panel, full_panel) in panels.items():
        selected = aggregate[aggregate.scope.eq(support)].copy()
        if support == "available":
            selected = selected[selected.algorithm.ne("maxcov")]
        selected = selected[selected.metric.isin(historical.metric)].copy()
        selected["rank"] = selected.groupby(["unit", "metric", "setting"], sort=False)["mean"].transform(
            lambda scores: scores.round(12).rank(method="min", ascending=scores.name[1] == "hausdorff_distance"))
        selected["setting"] = selected.setting.astype(str)
        keys = ["algorithm", "metric", "setting", "unit"]
        full = historical[historical.panel.eq(full_panel)][keys + ["mean", "rank", "units"]]
        merged = selected.merge(full, on=keys, suffixes=("_selected", "_complete"), validate="one_to_one")
        comparisons.append(merged.assign(selected_panel=selected_panel, complete_panel=full_panel))
    pd.concat(comparisons).to_csv(OUT / "panel_ranking_comparison.csv", index=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, help="Saved normalized input JSONs for the placement figures")
    parser.add_argument("--plots-only", action="store_true")
    args = parser.parse_args()
    OUT.mkdir(exist_ok=True)
    plt.rcParams.update({"font.size": 8, "pdf.fonttype": 42, "axes.spines.top": False, "axes.spines.right": False})
    if args.plots_only:
        for stem, regime, metrics in (
            ("matched", "matched", MATCHED),
            ("fixed", "radius", {"k": "Number of centers", "macro_recall": "Macro recall (%)"}),
        ):
            figures(pd.read_csv(OUT / f"{stem}_embedding_means.csv"),
                    pd.read_csv(OUT / f"{stem}_aggregates.csv"), regime, metrics)
        inputs = args.inputs or Path("saved_inputs/bio")
        placements(pd.read_csv(OUT / "placement_runs.csv"), inputs, OUT, EXAMPLES,
                   compact=True, write_key=False)
        for suffix in ("png", "pdf"):
            name = f"macparland_trace.{suffix}"
            shutil.copyfile(ROOT / "am_offsets" / name, OUT / name)
        return
    pd.DataFrame({"embedding": PANEL, "title": [COHORTS[d] for d in PANEL],
                  "biological_dataset": [cohort(d) for d in PANEL]}).to_csv(OUT / "panel.csv", index=False)
    matched = pd.read_csv(ROOT / "zero_am/runs.csv").query("dataset in @PANEL")
    assert len(matched.query("algorithm == 'hopper'").merge(matched.query("algorithm == 'farthest'"),
               on=["dataset", "split", "budget", "representative_indices"])) == 120
    saved = pd.read_csv(ROOT / "bio_geometry/benchmark_runs.csv")
    fixed = saved.query("dataset in @PANEL and regime == 'radius'")
    for frame, stem in [(matched, "matched"), (fixed, "fixed")]:
        frame.drop(columns=["representative_indices"]).to_csv(OUT / f"{stem}_runs.csv", index=False)
    means, aggregate = tables(matched, "budget", [*MATCHED, "two_rarest_representation", "under_1pct_representation"], "matched")
    ranking_comparison(aggregate)
    figures(means, aggregate, "matched", MATCHED)
    means, aggregate = tables(fixed, "d", ["k", "macro_recall", "hausdorff_distance", "median_ms"], "fixed")
    figures(means, aggregate, "radius", {"k": "Number of centers", "macro_recall": "Macro recall (%)"})
    examples = saved.query("regime == 'matched-k' and split == 0")
    examples = pd.concat([examples.query("dataset == @dataset and budget in @budgets")
                          for dataset, budgets in EXAMPLES.items()])
    examples.to_csv(OUT / "placement_runs.csv", index=False)
    if args.inputs:
        placements(examples, args.inputs, OUT, EXAMPLES, compact=True)
    for filename in ("macparland_trace.png", "macparland_trace.pdf", "macparland_trace.json", "macparland_same_state_choices.csv"):
        shutil.copyfile(ROOT / "am_offsets" / filename, OUT / filename)


if __name__ == "__main__":
    main()
