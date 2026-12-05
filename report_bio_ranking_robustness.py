"""Summarize ranking sensitivity from saved planar biological results."""
import argparse
from plot_labels import is_beetle, scatter_algorithm
from plot_labels import color, display_name, scatter_style
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

source = Path("results/zero_am")
out = source / "ranking_robustness"
out.mkdir(exist_ok=True)
# These are alternate views of the same cells. The other entries are distinct cohorts.
views = {
    "pbmc3k_umap_paired": "PBMC3k", "pbmc3k_tsne_paired": "PBMC3k",
    "zheng68k_umap_paired": "Zheng68k", "zheng68k_tsne_paired": "Zheng68k",
}
metrics = {
    "macro_recall": "Macro recall",
    "two_rarest_recall": "Two-rarest recall",
    "under_1pct_recall": "Recall below 1%",
    "two_rarest_representation": "Two-rarest representation",
    "under_1pct_representation": "Representation below 1%",
    "hausdorff_distance": "Hausdorff distance",
}
recalls = list(metrics)[:3]
budgets = [32, 64, 128, "overall"]
baselines = ["hopper", "scValue"]
zero = "CLUSTERFUCKS-AM (zero offset)"
tol = 1e-12


def ranks(values, metric):
    return values.round(12).rank(method="min", ascending=metric == "hausdorff_distance")


def biological(frame):
    return frame.groupby(frame.index.map(lambda name: views.get(name, name))).mean()


def scores(frame):
    grouped = biological(frame)
    return {
        "embedding_mean": frame.mean(),
        "biological_mean": grouped.mean(),
        "biological_median": grouped.median(),
    }


def tidy(table, **metadata):
    return table.rename_axis("algorithm").reset_index().assign(**metadata)


def labels(names):
    return [display_name(name) for name in names]


def save(fig, name):
    for extension in ("png", "pdf"):
        fig.savefig(out / f"{name}.{extension}", dpi=220, bbox_inches="tight")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plots-only", action="store_true")
    if parser.parse_args().plots_only:
        performance = pd.read_csv(out / "performance.csv")
        differences = pd.read_csv(out / "paired_differences.csv")
        ranges = pd.read_csv(out / "rank_ranges.csv")
        abundance = pd.read_csv(out / "abundance_differences.csv")
        panels = ("common14", "full16")
    else:
        runs = pd.read_csv(source / "runs.csv")
        common = runs.loc[runs.algorithm.eq("maxcov"), "dataset"].unique()
        panels = {"common14": runs[runs.dataset.isin(common)], "full16": runs[runs.algorithm.ne("maxcov")]}
        assert len(common) == 14 and runs.dataset.nunique() == 16
        assert runs.groupby(["dataset", "budget", "algorithm"]).split.agg(set).map(lambda splits: splits == set(range(5))).all()
        assert not runs.duplicated(["dataset", "budget", "algorithm", "split"]).any()
        performance, pairs, differences, sensitivity, counts, support = [], [], [], [], [], []
        for panel, data in panels.items():
            for metric in metrics:
                settings = data.groupby(["dataset", "budget", "algorithm"])[metric].mean().unstack()
                # All methods must have the metric on a setting or all must lack it.
                assert (settings.notna().all(axis=1) | settings.isna().all(axis=1)).all()
                for dataset, budget in settings.index:
                    support.append(dict(panel=panel, metric=metric, embedding=dataset, budget=budget,
                                        biological_dataset=views.get(dataset, dataset),
                                        defined=bool(settings.loc[(dataset, budget)].notna().all())))
                settings = settings.dropna()
                direction = -1 if metric == "hausdorff_distance" else 100
                for budget in budgets:
                    frame = settings.groupby(level="dataset").mean() if budget == "overall" else settings.xs(budget, level="budget")
                    groups = biological(frame)
                    meta = dict(panel=panel, metric=metric, budget=budget)
                    for protocol, score in scores(frame).items():
                        units = frame if protocol == "embedding_mean" else groups
                        unit_ranks = units.apply(ranks, axis=1, metric=metric)
                        performance.append(tidy(pd.DataFrame({
                            "score": score, "rank": ranks(score, metric), "mean": units.mean(),
                            "median": units.median(), "mean_unit_rank": unit_ranks.mean(),
                            "median_unit_rank": unit_ranks.median(), "units": len(units),
                        }), protocol=protocol, **meta))
                    for unit, matrix in [("embedding", frame), ("biological_dataset", groups)]:
                        for omitted in matrix.index:
                            remaining = frame.drop(index=omitted) if unit == "embedding" else frame[
                                frame.index.map(lambda name: views.get(name, name) != omitted)]
                            for protocol, score in scores(remaining).items():
                                reference = ranks(scores(frame)[protocol], metric)
                                rank = ranks(score, metric)
                                sensitivity.append(tidy(pd.DataFrame({"score": score, "rank": rank,
                                    "original_rank": reference, "rank_change": rank-reference}),
                                    protocol=protocol, omitted_unit=unit, omitted=omitted, **meta))
                    for baseline in baselines:
                        for unit, matrix in [("embedding", frame), ("biological_dataset", groups)]:
                            delta = direction * matrix.subtract(matrix[baseline], axis=0)
                            pairs.append(tidy(pd.DataFrame({
                                "mean": delta.mean(), "median": delta.median(), "q25": delta.quantile(.25),
                                "q75": delta.quantile(.75), "iqr": delta.quantile(.75) - delta.quantile(.25),
                                "wins": delta.gt(tol).sum(), "ties": delta.abs().le(tol).sum(),
                                "losses": delta.lt(-tol).sum(), "units": len(delta),
                            }), baseline=baseline, unit=unit, **meta))
                            differences.append(delta.rename_axis("name").stack().rename("difference").reset_index()
                                               .assign(baseline=baseline, unit=unit, **meta))
                for baseline in baselines:
                    delta = direction * settings.subtract(settings[baseline], axis=0)
                    counts.append(tidy(pd.DataFrame({"wins": delta.gt(tol).sum(),
                        "ties": delta.abs().le(tol).sum(), "losses": delta.lt(-tol).sum(), "settings": len(delta)}),
                        baseline=baseline, panel=panel, metric=metric))

        pd.DataFrame(support).to_csv(out / "metric_support.csv", index=False)
        performance, pairs, differences, sensitivity, counts = map(pd.concat, (performance, pairs, differences, sensitivity, counts))
        ranges = sensitivity.groupby(["panel", "metric", "budget", "protocol", "omitted_unit", "algorithm"], sort=False).agg(
            min_rank=("rank", "min"), max_rank=("rank", "max"), unchanged=("rank_change", lambda x: x.eq(0).sum()),
            omissions=("rank_change", "size")).reset_index()
        for name, table in [("performance", performance), ("paired_summary", pairs), ("paired_differences", differences),
                            ("leave_one_out", sensitivity), ("rank_ranges", ranges), ("embedding_budget_counts", counts)]:
            table.to_csv(out / f"{name}.csv", index=False)

        abundance = pd.read_csv(source / "abundance_recall.csv")
        abundance_rows = []
        for panel, data in panels.items():
            subset = abundance[abundance.dataset.isin(data.dataset) & abundance.algorithm.isin(data.algorithm)]
            for bracket, bracket_data in subset.groupby("abundance"):
                settings = bracket_data.pivot(index=["dataset", "budget"], columns="algorithm", values="recall")
                assert (settings.notna().all(axis=1) | settings.isna().all(axis=1)).all()
                settings = settings.dropna()
                for budget in budgets:
                    frame = settings.groupby(level="dataset").mean() if budget == "overall" else settings.xs(budget, level="budget")
                    for baseline in baselines:
                        delta = 100 * frame.subtract(frame[baseline], axis=0)
                        for unit, matrix in [("embedding", delta), ("biological_dataset", biological(delta))]:
                            abundance_rows.append(tidy(pd.DataFrame({"mean_pp": matrix.mean(), "median_pp": matrix.median(),
                                "q25_pp": matrix.quantile(.25), "q75_pp": matrix.quantile(.75), "units": len(matrix)}),
                                panel=panel, abundance=bracket, budget=budget, baseline=baseline, unit=unit))
        abundance = pd.concat(abundance_rows)
        abundance.to_csv(out / "abundance_differences.csv", index=False)


    plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                         "pdf.fonttype": 42, "figure.dpi": 110})
    methods = performance.query("panel == 'full16' and budget == 'overall' and metric == 'two_rarest_recall' and protocol == 'biological_mean'")
    order = methods.sort_values("rank").algorithm.tolist()
    y = np.arange(len(order))
    fig, axes = plt.subplots(1, 3, figsize=(11, 4.5), sharey=True, layout="constrained")
    for ax, metric in zip(axes, recalls):
        data = differences.query("panel == 'full16' and budget == 'overall' and unit == 'biological_dataset' and baseline == 'hopper' and metric == @metric")
        values = [data.loc[data.algorithm.eq(method), "difference"].to_numpy() for method in order]
        ax.boxplot(values, positions=y, orientation="horizontal", showfliers=False, widths=.48,
                   medianprops={"color": "#174e78"}, boxprops={"color": "#6591ad"})
        for row, (method, val) in enumerate(zip(order, values, strict=True)):
            coords = np.full(len(val), row)
            if is_beetle(method):
                scatter_algorithm(ax, val, coords, method, alpha=.65, label="_nolegend_")
            else:
                style = scatter_style(method)
                style["s"] *= .38
                ax.scatter(val, coords, alpha=.65, **style)
        ax.axvline(0, color=".65", lw=.8, zorder=0)
        ax.set(title=metrics[metric], xlabel="Difference vs. Hopper (pp)")
    axes[0].set_yticks(y, labels(order))
    axes[0].invert_yaxis()
    fig.suptitle("Paired recall differences by biological dataset · budgets averaged first")
    save(fig, "paired_recall")

    fig, axes = plt.subplots(1, 2, figsize=(10, 4.9), layout="constrained")
    for ax, panel in zip(axes, panels):
        data = performance.query("panel == @panel and budget == 'overall' and protocol != 'embedding_mean'")
        names = order + (["maxcov"] if panel == "common14" else [])
        columns = [(metric, protocol) for metric in metrics for protocol in ("biological_mean", "biological_median")]
        matrix = data.pivot(index="algorithm", columns=["metric", "protocol"], values="rank").reindex(index=names, columns=pd.MultiIndex.from_tuples(columns))
        ax.imshow(matrix, cmap="Blues_r", vmin=1, vmax=13, aspect="auto")
        for (i, j), val in np.ndenumerate(matrix.to_numpy()):
            ax.text(j, i, f"{val:.0f}", ha="center", va="center", fontsize=7, color="white" if val < 5 else "#172c3c")
        ax.set_yticks(range(len(names)), labels(names))
        ax.set_xticks(np.arange(len(metrics))*2+.5, ["Macro R", "Two rarest R", "<1% R", "Two rarest rep.", "<1% rep.", "Hausdorff"], rotation=55, ha="right")
        ax.set_title("13 methods · 14 embeddings" if panel == "common14" else "12 methods · 16 embeddings")
    fig.suptitle("Rank by biological dataset mean (left) and median (right)")
    save(fig, "mean_median_ranks")

    fig, axes = plt.subplots(1, 3, figsize=(10, 4.7), sharey=True, layout="constrained")
    for ax, metric in zip(axes, recalls):
        data = ranges.query("panel == 'full16' and budget == 'overall' and protocol == 'biological_mean' and omitted_unit == 'biological_dataset' and metric == @metric").set_index("algorithm").loc[order]
        reference = performance.query("panel == 'full16' and budget == 'overall' and protocol == 'biological_mean' and metric == @metric").set_index("algorithm").loc[order]
        ax.hlines(y, data.min_rank, data.max_rank, color=[color(method) for method in order], lw=3)
        for row, method in enumerate(order):
            scatter_algorithm(ax, reference.at[method, "rank"], row, method, label="_nolegend_", zorder=2)
        ax.set(title=metrics[metric], xlabel="Rank", xlim=(.5, 12.5), xticks=[1, 3, 6, 9, 12])
    axes[0].set_yticks(y, labels(order))
    axes[0].invert_yaxis()
    fig.suptitle("Leave-one-biological-dataset-out ranks · dots show full-panel ranks")
    save(fig, "leave_one_dataset_out")

    fig, axes = plt.subplots(1, 2, figsize=(9, 4.5), sharey=True, layout="constrained")
    brackets = ["<1%", "1–5%", "5–15%", "≥15%"]
    for ax, baseline in zip(axes, baselines):
        data = abundance.query("panel == 'full16' and budget == 'overall' and unit == 'biological_dataset' and baseline == @baseline")
        matrix = data.pivot(index="algorithm", columns="abundance", values="mean_pp").reindex(index=order, columns=brackets)
        scale = abundance.query("panel == 'full16' and budget == 'overall' and unit == 'biological_dataset'").mean_pp.abs().max()
        ax.imshow(matrix, cmap="RdBu", vmin=-scale, vmax=scale, aspect="auto")
        for (i, j), val in np.ndenumerate(matrix.to_numpy()):
            ax.text(j, i, f"{val:+.1f}", ha="center", va="center", fontsize=8, color="white" if abs(val) > .55*scale else "#172c3c")
        ax.set_xticks(range(4), brackets)
        ax.set(title=f"vs. {labels([baseline])[0]}", xlabel="Training abundance")
    axes[0].set_yticks(y, labels(order))
    fig.suptitle("Mean paired recall differences by training abundance (pp)")
    save(fig, "abundance_recall_differences")


if __name__ == "__main__":
    main()
