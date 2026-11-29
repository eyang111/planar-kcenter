import argparse
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import pandas as pd

from plot_labels import AM_COLORS, AM_MARKERS


CONDITION = ["distribution", "n", "d"]
INSTANCE = CONDITION + ["trial"]
DISTRIBUTIONS = {"uniform": "Uniform", "disks": "Random disks", "gaussian": "Gaussian"}
BASELINES = ["Random", "Max Coverage", "Sampled 20", "Farthest First"]


def read_trials(path):
    trials = pd.read_csv(path)
    if trials.empty or trials.duplicated(INSTANCE + ["algorithm"]).any():
        raise ValueError("Expected one record per algorithm and instance")
    if (trials["clusters"] <= 0).any():
        raise ValueError("Center counts must be positive")

    best = trials.groupby(INSTANCE)["clusters"].transform("min")
    return trials.assign(ratio=trials["clusters"] / best, best_hit=trials["clusters"] == best)


def matched_trials(trials, keys):
    algorithms = trials["algorithm"].nunique()
    present = trials.groupby(keys)["algorithm"].transform("nunique")
    return trials[present == algorithms]


def summarize(trials, keys):
    return trials.groupby(keys, as_index=False).agg(
        mean_clusters=("clusters", "mean"),
        median_ms=("ms", "median"),
        ratio=("ratio", "mean"),
        best_hits=("best_hit", "sum"),
        trials=("trial", "size"),
    )


def algorithm_order(name):
    family = name.split(" (")[0]
    targets = re.search(r"K=(\d+)", name)
    baseline = BASELINES.index(name) if name in BASELINES else len(BASELINES)
    return family.startswith("CLUSTERFUCKS-"), baseline, family, int(targets[1]) if targets else 0, name


def short_label(name):
    if name.startswith(("CLUSTERFUCKS-L (", "CLUSTERFUCKS-M (")):
        return name.split(" (")[0]
    return re.sub(r"(λ=\d+)\.0+\)", r"\1)", name)


def algorithm_colors(names):
    families = BASELINES + ["CLUSTERFUCKS-L", "CLUSTERFUCKS-M", "CLUSTERFUCKS-AM"]
    palette = plt.get_cmap("tab20").colors
    colors = {family: palette[2 * i] for i, family in enumerate(families)}
    extra_colors = [palette[i] for i in range(len(palette)) if i not in range(0, 14, 2)]
    styles = {}
    for name in names:
        family = name.split(" (")[0]
        if name in AM_COLORS:
            styles[name] = AM_COLORS[name]
        else:
            styles[name] = colors[family] if family in colors else extra_colors.pop(0) if extra_colors else palette[len(styles) % len(palette)]
    return styles


def distribution_axes(data):
    shapes = list(dict.fromkeys(data["distribution"]))
    shapes.sort(key=lambda shape: (shape not in DISTRIBUTIONS, list(DISTRIBUTIONS).index(shape)
                                  if shape in DISTRIBUTIONS else shape))
    cols = min(3, len(shapes))
    rows = (len(shapes) + cols - 1) // cols
    fig, axes = plt.subplots(rows, cols, figsize=(4.8 * cols, 3.6 * rows + 0.8),
                             squeeze=False, layout="constrained")
    for ax in axes.flat[len(shapes):]:
        ax.set_visible(False)
    for shape, ax in zip(shapes, axes.flat):
        ax.set_title(DISTRIBUTIONS.get(shape, shape))
        ax.grid(alpha=0.2)
    return fig, zip(shapes, axes.flat)


def save_plot(fig, path):
    fig.savefig(path, dpi=180, bbox_inches="tight")
    plt.close(fig)


def add_legend(fig, names, colors, pareto=False):
    handles = [Line2D([], [], color=colors[name], marker=AM_MARKERS.get(name, "o"), linestyle="none",
                      label=short_label(name)) for name in names]
    if pareto:
        handles.append(Line2D([], [], color="black", marker="o", markerfacecolor="none",
                              linestyle="none", label="Pareto-optimal"))
    fig.legend(handles=handles, loc="outside lower center", ncol=min(4, len(handles)),
               fontsize=8)


def scaling_plot(data, metric, ylabel, path, names, colors):
    fig, panels = distribution_axes(data)
    for shape, ax in panels:
        subset = data[data["distribution"] == shape]
        for name in names:
            line = subset[subset["algorithm"] == name].sort_values("n")
            ax.plot(line["n"], line[metric], "-", marker=AM_MARKERS.get(name, "o"), color=colors[name], markersize=4)
        ax.set_xscale("log")
        sizes = sorted(subset["n"].unique())
        ax.set_xticks(sizes, [f"{n:,}" for n in sizes])
        ax.set_xlabel("n")
        ax.set_ylabel(ylabel)
        if metric == "median_ms":
            ax.set_yscale("log")
    fig.suptitle(f"{ylabel} (d={data['d'].iloc[0]:g})")
    add_legend(fig, names, colors)
    save_plot(fig, path)


def pareto_plot(data, path, names, colors):
    fig, panels = distribution_axes(data)
    for shape, ax in panels:
        subset = data[data["distribution"] == shape]
        for row in subset.itertuples():
            faster = subset["median_ms"] < row.median_ms
            smaller = subset["ratio"] < row.ratio
            dominates = ((subset["median_ms"] <= row.median_ms) &
                         (subset["ratio"] <= row.ratio) & (faster | smaller))
            if not dominates.any():
                ax.scatter(row.median_ms, row.ratio, s=105, facecolors="none", edgecolors="black")
            ax.scatter(row.median_ms, row.ratio, color=colors[row.algorithm],
                       marker=AM_MARKERS.get(row.algorithm, "o"), s=35)
        ax.set_xscale("log")
        ax.set_xlabel("Median runtime (ms)")
        ax.set_ylabel("Mean centers / best observed")
    fig.suptitle(f"Quality vs. runtime (n={data['n'].iloc[0]:,}, d={data['d'].iloc[0]:g})")
    add_legend(fig, names, colors, pareto=True)
    save_plot(fig, path)


def quality_heatmap(data, path, names):
    excess = data.assign(excess=100 * (data["ratio"] - 1))
    heat = excess.pivot(index="algorithm", columns=["distribution", "d"], values="excess")
    columns = sorted(heat.columns, key=lambda key: (key[0] not in DISTRIBUTIONS,
                     list(DISTRIBUTIONS).index(key[0]) if key[0] in DISTRIBUTIONS else key[0], key[1]))
    heat = heat.reindex(index=names, columns=columns)

    fig, ax = plt.subplots(figsize=(max(9, len(columns) * 0.8), len(names) * 0.35 + 3),
                           layout="constrained")
    cmap = plt.get_cmap("Blues").with_extremes(bad="lightgray")
    image = ax.imshow(heat, aspect="auto", cmap=cmap, vmin=0)
    ax.set_xticks(range(len(columns)), [f"{DISTRIBUTIONS.get(s, s)}\nd={d:g}" for s, d in columns],
                  rotation=40, ha="right")
    ax.set_yticks(range(len(names)), [short_label(name) for name in names])
    for i, values in enumerate(heat.itertuples(index=False, name=None)):
        for j, value in enumerate(values):
            if pd.notna(value):
                color = "white" if image.norm(value) > 0.65 else "black"
                ax.text(j, i, f"{value:.1f}", ha="center", va="center", color=color, fontsize=8)
    fig.colorbar(image, ax=ax, label="Mean % above best observed")
    ax.set_title(f"Solution quality (n={data['n'].iloc[0]:,})")
    save_plot(fig, path)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--results-dir", type=Path, default=Path("results"))
    results = parser.parse_args().results_dir
    plots = results / "plots" / "hard"
    trials = read_trials(results / "hard_trials.csv")

    # The max-coverage cutoff changes participation across sizes. Pair the
    # algorithms present in each condition before computing its summaries.
    paired = pd.concat([matched_trials(group, INSTANCE)
                        for _, group in trials.groupby(CONDITION, sort=False)])
    if paired.empty or len(paired.groupby(CONDITION)) != len(trials.groupby(CONDITION)):
        raise ValueError("At least one condition has no trials shared by its algorithms")
    summary = summarize(paired, CONDITION + ["algorithm"])
    summary.to_csv(results / "hard_summary.csv", index=False)

    # Every row in the overall comparison uses the same instance keys.
    overall = summarize(matched_trials(trials, INSTANCE), ["algorithm"])
    overall.sort_values("ratio").to_csv(results / "hard_overall.csv", index=False)

    plots.mkdir(parents=True, exist_ok=True)
    names = sorted(summary["algorithm"].unique(), key=algorithm_order)
    colors = algorithm_colors(names)
    for d, data in summary.groupby("d"):
        active = [name for name in names if name in set(data["algorithm"])]
        scaling_plot(data, "mean_clusters", "Mean centers", plots / f"quality_d{d:g}.png",
                     active, colors)
        scaling_plot(data, "median_ms", "Median runtime (ms)", plots / f"runtime_d{d:g}.png",
                     active, colors)
        largest = data[data["n"] == data["n"].max()]
        active = [name for name in active if name in set(largest["algorithm"])]
        pareto_plot(largest, plots / f"pareto_d{d:g}.png", active, colors)

    largest = summary[summary["n"] == summary["n"].max()]
    quality_heatmap(largest, plots / "quality_heatmap.png", names)
    print(f"Saved summaries to {results} and plots to {plots}")


if __name__ == "__main__":
    main()
