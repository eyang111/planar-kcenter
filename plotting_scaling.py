import argparse
import csv
from plot_labels import AM_COLORS, AM_MARKERS
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

parser = argparse.ArgumentParser()
parser.add_argument("--mode", choices=["n", "k"], default="n")
args = parser.parse_args()

RESULTS_DIR = Path("results")
PLOTS_DIR = RESULTS_DIR / "plots"
PLOTS_DIR.mkdir(parents=True, exist_ok=True)

PARETO_SIZE = 500 if args.mode == "n" else 10

with (RESULTS_DIR / f"{args.mode}_scaling.csv").open(newline="") as f:
    data = list(csv.DictReader(f))

if not data:
    raise ValueError("No scaling results found")

# Automatically discover algorithms from CSV columns.
names = [
    col.removesuffix("_mean_clusters")
    for col in data[0]
    if col.endswith("_mean_clusters")
]

x_key = "n" if args.mode == "n" else "k"
data.sort(key=lambda row: int(row[x_key]))

x = [int(row[x_key]) for row in data]
k = [int(row["k"]) for row in data]
R, d, delta = (float(data[0][key]) for key in ("R", "d", "delta"))

plots = [
    ("mean_clusters", "Mean number of clusters" if args.mode == "n" else "Mean clusters / k",
     "Clustering quality"),
    ("ms", "Average runtime (ms)", "Runtime"),
    ("success_rate", "Trials using exactly k centers (%)",
     "Target-solution success rate"),
]

fig, axes = plt.subplots(2, 2, figsize=(11, 9))
axes = axes.flatten()

# Consistent colors across all four plots.
colors = plt.rcParams["axes.prop_cycle"].by_key()["color"]
algorithm_colors = {
    name: AM_COLORS.get(name, colors[i % len(colors)])
    for i, name in enumerate(names)
}

# First three plots.
for ax, (suffix, ylabel, title) in zip(axes[:3], plots):
    for name in names:
        values = [float(row[f"{name}_{suffix}"]) for row in data]

        if suffix == "success_rate":
            values = [100 * v for v in values]

        if suffix == "mean_clusters" and args.mode == "k":
            values = [v / count for v, count in zip(values, k)]

        ax.plot(
            x,
            values,
            marker=AM_MARKERS.get(name, "o"),
            markersize=5,
            linewidth=1.8,
            alpha=0.65,
            color=algorithm_colors[name],
            label=name,
        )

    if suffix == "mean_clusters":
        ax.plot(
            x,
            k if args.mode == "n" else [1] * len(x),
            linestyle="--",
            color="gray",
            alpha=0.5,
            label=f"Optimal = {k[0]}" if args.mode == "n" else "Target ratio = 1",
        )

    if suffix == "success_rate":
        ax.set_ylim(-3, 103)

    if suffix == "ms":
        ax.set_yscale("log")

    if args.mode == "n":
        ax.set_xscale("log")

    ax.set_xticks(x)
    ax.set_xticklabels([f"{v:,}" for v in x])
    ax.set_xlabel(
        "Number of points n" if args.mode == "n"
        else "Number of generating disks k"
    )
    ax.set_ylabel(ylabel)
    ax.set_title(title)
    ax.grid(True, alpha=0.3)

# Fourth plot: quality versus runtime at one sample size.
ax = axes[3]

pareto_size = PARETO_SIZE if PARETO_SIZE in x else x[-1]
row = next(row for row in data if int(row[x_key]) == pareto_size)

points = []
for name in names:
    runtime = float(row[f"{name}_ms"])
    clusters = float(row[f"{name}_mean_clusters"])

    if args.mode == "k":
        clusters /= int(row["k"])

    points.append((name, runtime, clusters))

# Identify Pareto-optimal algorithms.
for name, runtime, clusters in points:
    dominated = any(
        (other_runtime <= runtime and other_clusters <= clusters)
        and (other_runtime < runtime or other_clusters < clusters)
        for other_name, other_runtime, other_clusters in points
        if other_name != name
    )

    if not dominated:
        # Draw a white ring with a thick black outline.
        ax.scatter(
            runtime,
            clusters,
            s=140,
            facecolors="white",
            edgecolors="black",
            linewidths=1.3,
            zorder=3,
        )

    # Draw the smaller colored algorithm dot.
    ax.scatter(
        runtime,
        clusters,
        s=55,
        color=algorithm_colors[name],
        marker=AM_MARKERS.get(name, "o"),
        alpha=0.9,
        zorder=4,
    )

ax.set_xscale("log")
ax.set_xlabel("Average runtime (ms)")
ax.set_ylabel(
    "Mean number of clusters" if args.mode == "n"
    else "Mean clusters / k"
)
ax.set_title(f"Quality vs. runtime ({x_key}={pareto_size:,})")
ax.grid(True, alpha=0.3)

fig.suptitle(
    f"Uniform disks: scaling experiments (R={R:g}, d={d:g}, δ={delta:g})",
    fontsize=14,
    y=0.97,
)

# Shared legend, including the Pareto-optimal marker.
handles, labels = axes[0].get_legend_handles_labels()

handles.append(
    Line2D(
        [0], [0],
        marker="o",
        linestyle="None",
        markerfacecolor="white",
        markeredgecolor="black",
        markeredgewidth=1.3,
        markersize=9,
        label="Pareto-optimal",
    )
)
labels.append("Pareto-optimal")

fig.legend(
    handles,
    labels,
    loc="lower center",
    bbox_to_anchor=(0.5, 0.01),
    ncol=4,
    fontsize=9,
)

fig.tight_layout(rect=[0, 0.1, 1, 0.98])

out = PLOTS_DIR / f"{args.mode}_scaling_results.png"
fig.savefig(out, dpi=200)
plt.close(fig)

print(f"Saved {out}")
