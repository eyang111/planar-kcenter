import csv
from pathlib import Path
import matplotlib.pyplot as plt

RESULTS_DIR = Path("results")
PLOTS_DIR = RESULTS_DIR / "plots"
PLOTS_DIR.mkdir(parents=True, exist_ok=True)
INPUT_CSV = Path("results/clusterfucks_delta_sweep.csv")

with (INPUT_CSV).open(newline="") as f:
    data = list(csv.DictReader(f))
if not data:
    raise ValueError("No delta experiment results found")

sizes = sorted({int(r["n"]) for r in data})
algorithms = ["CLUSTERFUCKS-L", "CLUSTERFUCKS-M"]
styles = {"CLUSTERFUCKS-L": ("o", "-"), "CLUSTERFUCKS-M": ("s", "--")}
k = int(data[0]["k"])
R = float(data[0]["R"])
d = float(data[0]["d"])

for metric, ylabel, suffix in [
    ("mean_clusters", "Mean number of centers / k", "clusters"),
    ("success_rate", "Trials using exactly k centers (%)", "success"),
    ("mean_ms", "Average runtime (ms)", "runtime"),
]:
    fig, axes = plt.subplots(1, len(sizes), figsize=(4.4 * len(sizes), 4.2), sharey=True)
    if len(sizes) == 1:
        axes = [axes]
    for ax, n in zip(axes, sizes):
        for name in algorithms:
            rows = sorted((r for r in data if int(r["n"]) == n and r["algorithm"] == name),
                          key=lambda r: float(r["alpha"]))
            x = [float(r["alpha"]) for r in rows]
            y = [float(r[metric]) for r in rows]
            if metric == "mean_clusters":
                y = [v/k for v in y]
            if metric == "success_rate":
                y = [100*v for v in y]
            marker, line = styles[name]
            ax.plot(x, y, marker=marker, linestyle=line, label=name)
        if metric == "mean_clusters":
            ax.axhline(1, color="gray", linestyle=":", alpha=0.6, label="Target ratio = 1")
        if metric == "success_rate":
            ax.set_ylim(-3, 103)
        if metric == "mean_ms":
            ax.set_yscale("log")
        if R < d < 2*R:
            ax.axvline((d-R)/d, color="gray", linestyle="--", alpha=0.5,
                       label="delta = d-R (oracle)")
            ax.axvline(2*(d-R)/d, color="gray", linestyle=":", alpha=0.45,
                       label="Sufficient-bound threshold")
        ax.set_xlabel("Candidate radius ratio δ/d")
        ax.set_title(f"n = {n:,} ({n/k:g} points/disk)")
        ax.grid(alpha=0.25)
    axes[0].set_ylabel(ylabel)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=min(4, len(labels)), frameon=False)
    fig.suptitle(f"CLUSTERFUCKS delta sweep | k={k}, R={R:g}, d={d:g}")
    fig.tight_layout(rect=[0, 0.12, 1, 0.94])
    out = PLOTS_DIR / f"{INPUT_CSV.stem}_{suffix}.png"
    fig.savefig(out, dpi=180)
    plt.close(fig)
    print(f"Saved {out}")
