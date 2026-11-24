
import argparse
import csv
from pathlib import Path
import matplotlib.pyplot as plt

parser = argparse.ArgumentParser()
parser.add_argument("--mode", choices=["n", "k"], default="n")
args = parser.parse_args()

RESULTS_DIR = Path("results")
PLOTS_DIR = RESULTS_DIR / "plots"
PLOTS_DIR.mkdir(parents=True, exist_ok=True)

with (RESULTS_DIR / f"{args.mode}_scaling.csv").open(newline="") as f:
    data = list(csv.DictReader(f))
if not data:
    raise ValueError("No scaling results found")

names = ["Random", "Max Coverage", "Sampled 20", "CLUSTERFUCKS-L", "CLUSTERFUCKS-M"]

styles = {
    "Random":         ("o", "-",  -0.020),
    "Max Coverage":   ("s", "-",  -0.010),
    "Sampled 20":     ("^", "--",  0.000),
    "CLUSTERFUCKS-L": ("D", "-.",  0.010),
    "CLUSTERFUCKS-M": ("X", ":",   0.020),
}

x_key = "n" if args.mode == "n" else "k"
data.sort(key=lambda row: int(row[x_key]))
x = [int(row[x_key]) for row in data]
k = [int(row["k"]) for row in data]
R, d, delta = (float(data[0][key]) for key in ("R", "d", "delta"))

plots = [
    ("mean_clusters", "Mean number of clusters" if args.mode == "n" else "Mean clusters / k",
     "Clustering quality", "clusters"),
    ("success_rate", "Trials using exactly k centers (%)",
     "Target-solution success rate", "success"),
    ("ms", "Average runtime (ms)", "Runtime scaling", "runtime"),
]

for suffix, ylabel, title, filename in plots:
    plt.figure(figsize=(9, 5.5))

    for name in names:
        values = [float(row[f"{name}_{suffix}"]) for row in data]

        if suffix == "success_rate":
            values = [100 * v for v in values]

        if suffix == "mean_clusters" and args.mode == "k":
            values = [v / cluster_count for v, cluster_count in zip(values, k)]

        marker, linestyle, offset = styles[name]

        # Slightly separate overlapping markers on quality/success plots.
        if suffix == "ms":
            shifted_x = x
        else:
            shifted_x = [v * (1 + offset) for v in x]

        plt.plot(
            shifted_x,
            values,
            marker=marker,
            linestyle=linestyle,
            markersize=7,
            linewidth=1.8,
            alpha=0.85,
            label=name,
        )

    if suffix == "mean_clusters":
        plt.plot(
            x,
            k if args.mode == "n" else [1] * len(x),
            linestyle="--",
            color="gray",
            linewidth=1.5,
            alpha=0.5,
            zorder=0,
            label=f"Optimal = {k[0]}" if args.mode == "n" else "Target ratio = 1",
        )

    if suffix == "success_rate":
        plt.ylim(-3, 103)

    if suffix == "ms":
        plt.yscale("log")

    if args.mode == "n":
        plt.xscale("log")

    plt.xticks(x, [f"{v:,}" for v in x])
    plt.xlabel("Number of points n" if args.mode == "n" else "Number of generating disks k")
    plt.ylabel(ylabel)
    plt.title(f"Uniform disks: {title} (R={R:g}, d={d:g}, δ={delta:g})")
    plt.legend()
    plt.grid(True, alpha=0.3)
    plt.tight_layout()

    out = PLOTS_DIR / f"{args.mode}_scaling_{filename}.png"
    plt.savefig(out, dpi=200)
    plt.close()
    print(f"Saved {out}")
