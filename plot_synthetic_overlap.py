"""Plot the saved synthetic spacing sweep and inspect its 1-NN label transfer."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.colors import to_rgb
from scipy.spatial.distance import cdist

from benchmark_synthetic_bio import LEVELS, POPULATIONS, RADII, RADIUS, SEEDS
from plot_bio_panel import AM_BIO, plt
from plot_labels import algorithm_legend, errorbar_algorithm, is_beetle, scatter_algorithm
from plot_labels import PLANAR_COMPARISON_METHODS as METHODS, read_csv
from report_scatlashcl_sweep import save
from report_synthetic_bio import W, method_label
from plot_labels import color, marker

EXAMPLES = {0: "Well-separated", 3: "Intermediate radius overlap", 4: "Strong overlap"}
DISPLAY_METHODS = (AM_BIO, W, "hopper")
TYPE_COLORS = plt.cm.tab10(np.arange(POPULATIONS))
SPACING = LEVELS["spacing"]


def score_saved_sketches(runs, inputs, output=None):
    recall, attribution, examples = [], [], {}
    runs = runs[runs.factor.isin(("reference", "spacing")) & runs.budget.eq(POPULATIONS)
                & runs.algorithm.isin(DISPLAY_METHODS)]
    for dataset, group in runs.groupby("dataset"):
        data = json.loads((inputs / f"{dataset}.json").read_text())
        points = np.asarray(data["coordinates"])
        names = np.asarray(data["types"])
        labels = np.array([int(name[1:]) - 1 for name in names[np.asarray(data["labels"])]])
        for split, sketches in group.groupby("split"):
            seed, level = sketches[["seed", "level"]].iloc[0]
            train = data["train_indices"][split]
            test = np.setdiff1d(np.arange(len(points)), train)
            truth = labels[test]
            correct, represented, nearest, details = {}, {}, {}, {}
            for row in sketches.itertuples():
                reps = np.fromstring(row.representative_indices, sep="|", dtype=int)
                if len(set(reps)) != POPULATIONS or not np.isin(reps, train).all():
                    raise ValueError(f"Invalid saved representatives for {dataset}, split {split}")
                distance = cdist(points, points[reps], "sqeuclidean")
                predicted = labels[reps[distance[test].argmin(axis=1)]]
                method = row.algorithm
                correct[method] = predicted == truth
                nearest[method] = distance[test].min(axis=1)
                counts = np.bincount(labels[reps], minlength=POPULATIONS)
                represented[method] = counts[truth] > 0
                hits = np.bincount(truth[correct[method]], minlength=POPULATIONS)
                totals = np.bincount(truth, minlength=POPULATIONS)
                scores = hits / totals
                hd = np.sqrt(distance.min(axis=1).max())
                np.testing.assert_allclose([scores.mean(), hd], [row.macro_recall, row.hausdorff_distance],
                                           rtol=0, atol=2e-12)
                for i in range(POPULATIONS):
                    recall.append(dict(dataset=dataset, seed=seed, split=split, spacing_over_R=SPACING[level],
                                       algorithm=method, population=f"P{i+1}", representatives=counts[i],
                                       held_out=totals[i], correct=hits[i], recall=scores[i]))
                details[method] = (reps, scores, counts, correct[method], hd)
            if seed == SEEDS[0] and split == 0 and level in EXAMPLES:
                examples[level] = (points, labels, test, details)

            w_present, hopper_present = represented[W], represented["hopper"]
            w_correct, hopper_correct = correct[W], correct["hopper"]
            w_closer_hopper_correct = (nearest[W] < nearest["hopper"]) & ~w_correct & hopper_correct
            groups = {
                "both represented": w_present & hopper_present,
                "only Hopper represented": ~w_present & hopper_present,
                "only CLUSTERFUCKS-W represented": w_present & ~hopper_present,
                "neither represented": ~w_present & ~hopper_present,
            }
            for category, mask in groups.items():
                attribution.append(dict(dataset=dataset, seed=seed, split=split,
                                        spacing_over_R=SPACING[level], category=category,
                                        cells=mask.sum(), w_correct=(mask & w_correct).sum(),
                                        hopper_correct=(mask & hopper_correct).sum(),
                                        w_closer_wrong_hopper_correct=(mask & w_closer_hopper_correct).sum()))
    if output is not None:
        pd.DataFrame(recall).to_csv(output / "overlap_population_recall.csv", index=False)
        pd.DataFrame(attribution).to_csv(output / "overlap_error_attribution.csv", index=False)
    return examples


def bounds(points):
    pad = 0.23 * RADIUS
    return points.min(axis=0) - pad, points.max(axis=0) + pad


def draw_centers(ax, points, reps, method, size=33):
    if is_beetle(method):
        scatter_algorithm(ax, *points[reps].T, method, clip_on=False, zorder=4, label="_nolegend_")
    else:
        ax.scatter(*points[reps].T, marker=marker(method), s=size, facecolors="white",
                   edgecolors=color(method), linewidths=1.45, clip_on=False, zorder=4)


def set_view(ax, lower, upper):
    ax.set(xlim=(lower[0], upper[0]), ylim=(lower[1], upper[1]), aspect="equal")
    ax.axis("off")


def plot_overlap(means, examples, output):
    fig, axes = plt.subplots(4, 3, figsize=(10.3, 6.65), height_ratios=(2.3, 1, 1, 1),
                             layout="constrained")
    data = means[means.factor.isin(("reference", "spacing"))]
    panels = (
        (data[np.isclose(data.d, RADII[1])], "k", 1/POPULATIONS, "Fixed radius · $d=1.5R$", "Centers / populations"),
        (data[data.budget.eq(POPULATIONS)], "macro_recall", 100, "Matched budget · $k=m$", "Held-out macro recall (%)"),
        (data[data.budget.eq(POPULATIONS)], "hausdorff_distance", 1/RADIUS, "Matched budget · $k=m$", "Hausdorff distance / $R$"),
    )
    for ax, (frame, metric, scale, title, label) in zip(axes[0], panels):
        for method in METHODS:
            values = frame[frame.algorithm.eq(method)].sort_values("level")
            x = np.asarray(SPACING)[values.level.to_numpy()]
            errorbar_algorithm(ax, x, scale*values[f"{metric}_mean"], method, yerr=scale*values[f"{metric}_std"],
                        ecolor=(*to_rgb(color(method)), 0.30),
                        elinewidth=0.7, capsize=1.6, lw=1.1,
                        label=method_label(method))
        ax.set(xlim=(6.28, 1.24), xticks=SPACING, xticklabels=[f"{x:g}" for x in SPACING],
               xlabel="Population spacing / $R$", ylabel=label, title=title)
        ax.grid(axis="y", alpha=0.2)
    axes[0, 0].plot([6.19, 3.51], [1, 1], color="0.35", lw=0.9, ls=":", zorder=0)
    axes[0, 0].annotate("Separated optimum", (4.8, 1), xytext=(4.8, 0.76),
                        ha="center", va="center", fontsize=7, color="0.32")
    for column, (level, title) in enumerate(EXAMPLES.items()):
        points, labels, _, sketches = examples[level]
        lower, upper = bounds(points)
        for row, method in enumerate(DISPLAY_METHODS, start=1):
            ax = axes[row, column]
            reps, recall, _, _, hd = sketches[method]
            ax.scatter(*points.T, c=TYPE_COLORS[labels], s=1.8, lw=0, alpha=0.44)
            draw_centers(ax, points, reps, method)
            set_view(ax, lower, upper)
            ax.text(0.5, -0.10, f"Recall {100*recall.mean():.1f}%  ·  HD {hd/RADIUS:.2f}$R$",
                    transform=ax.transAxes, ha="center", va="top", fontsize=7.5, color="0.22")
            if row == 1:
                ax.set_title(f"{title} · {SPACING[level]:g}$R$", fontsize=8.5, pad=5)
    algorithm_legend(fig, *axes[0, 0].get_legend_handles_labels(), loc="outside lower center",
               ncol=3, frameon=False, fontsize=8)
    fig.suptitle("Error bars show ±1 SD across six cloud means", fontsize=8, color="0.3")
    save(fig, output, "overlap_covering_and_recall")


def voronoi_region(site, sites, lower, upper):
    """Clip the plot rectangle to the half-planes defining one nearest-site cell."""
    x0, y0 = lower
    x1, y1 = upper
    polygon = np.array([[x0, y0], [x1, y0], [x1, y1], [x0, y1]])
    for other in sites:
        direction = other - site
        if np.all(direction == 0):
            continue
        signed = (polygon - (site + other) / 2) @ direction
        clipped = []
        for i, (start, end) in enumerate(zip(polygon, np.roll(polygon, -1, axis=0))):
            first, last = signed[i], signed[(i + 1) % len(polygon)]
            if first <= 0:
                clipped.append(start)
            if (first <= 0) != (last <= 0):
                clipped.append(start + (end - start) * first / (first - last))
        polygon = np.asarray(clipped)
        if not len(polygon):
            break
    return polygon


def plot_regions(example, output):
    points, labels, test, sketches = example
    lower, upper = bounds(points)
    fig, axes = plt.subplots(2, 3, figsize=(9.5, 3.3), height_ratios=(2.1, 0.65), layout="constrained")
    for method, ax, cells in zip(DISPLAY_METHODS, *axes):
        reps, recall, counts, correct, _ = sketches[method]
        for index in reps:
            polygon = voronoi_region(points[index], points[reps], lower, upper)
            ax.fill(*polygon.T, facecolor=(*TYPE_COLORS[labels[index], :3], 0.17),
                    edgecolor="0.52", linewidth=0.45)
        ax.scatter(*points[test].T, c=TYPE_COLORS[labels[test]], s=4, lw=0, alpha=0.68)
        ax.scatter(*points[test[~correct]].T, s=9, facecolors="none", edgecolors="0.25",
                   linewidths=0.30, alpha=0.66)
        draw_centers(ax, points, reps, method)
        set_view(ax, lower, upper)
        ax.set_title(method_label(method), color=color(method), fontsize=9)
        for i, (score, count) in enumerate(zip(recall, counts)):
            cells.add_patch(plt.Rectangle((i, 0), 1, 1, color=TYPE_COLORS[i], alpha=0.22))
            cells.text(i + 0.5, 0.58, f"{100*score:.0f}%" if count else "—", ha="center", va="center", fontsize=8)
        cells.set(xlim=(0, POPULATIONS), ylim=(0, 1), yticks=[],
                  xticks=np.arange(POPULATIONS)+0.5, xticklabels=[f"P{i+1}" for i in range(POPULATIONS)])
        cells.tick_params(length=0, labelsize=7)
        cells.spines[["left", "bottom"]].set_visible(False)
    fig.suptitle(f"Strong overlap · $k=m={POPULATIONS}$ · seed {SEEDS[0]}, split 0", fontsize=10)
    save(fig, output, "overlap_classification_regions")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path, help="saved synthetic inputs exported by suite")
    parser.add_argument("--out", type=Path, default=Path("results/bio_synthetic"))
    parser.add_argument("--plots-only", action="store_true")
    args = parser.parse_args()
    plt.rcParams.update({"font.size": 8.5, "pdf.fonttype": 42, "axes.spines.top": False,
                         "axes.spines.right": False, "axes.titleweight": "normal"})
    examples = score_saved_sketches(read_csv(args.out / "runs.csv", float_precision="round_trip"), args.inputs, None if args.plots_only else args.out)
    plot_overlap(read_csv(args.out / "setting_means.csv"), examples, args.out)
    plot_regions(examples[max(EXAMPLES)], args.out)


if __name__ == "__main__":
    main()
