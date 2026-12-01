"""Plot the 4 standout hard-input families from results/paper/karger_bakeoff.csv."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from plot_labels import AM, algorithm_legend, color, display_name, plot_algorithm

PLOTS = Path("results/plots")
PLOTS.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "font.size": 9.2,
    "axes.titlesize": 10.2,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.2,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.edgecolor": "#334155",
    "axes.linewidth": 0.9,
    "grid.color": "#cbd5e1",
    "grid.linestyle": "--",
    "grid.linewidth": 0.65,
    "grid.alpha": 0.55,
    "savefig.facecolor": "white",
})

SERIES = [
    ("CLUSTERFUCKS-L", 1.4),
    (AM, 1.5),
    ("CLUSTERFUCKS-W", 1.7),
    ("CLUSTERFUCKS-W+LS", 2.1),
    ("centroid", 1.7),
    ("centroid+LS", 1.7),
    ("hopper", 1.4),
    ("maxcov", 1.5),
    ("greedySC", 1.4),
    ("greedySC+LS", 1.7),
]


def main():
    df = pd.read_csv("results/paper/karger_bakeoff.csv")
    df["ratio_to_opt"] = pd.to_numeric(df["ratio_to_opt"], errors="coerce")
    df = df[df["ratio_to_opt"].notna()].copy()

    fig, axes = plt.subplots(2, 2, figsize=(11.6, 8.0), layout="constrained")

    # Panel A: F1 Overlapping Planted Cover (beta=0, s: 2.2 -> 1.2, plus s=1.6 + 20% ambient clutter)
    ax = axes[0, 0]
    f1_order = [
        ("s=2.2_b=0_rim=0", "s=2.2\n(disjoint)"),
        ("s=1.9_b=0_rim=0", "s=1.9\n(overlap)"),
        ("s=1.6_b=0_rim=0", "s=1.6\n(overlap)"),
        ("s=1.4_b=0_rim=0", "s=1.4\n(heavy)"),
        ("s=1.2_b=0_rim=0", "s=1.2\n(dense)"),
        ("s=1.6_b=0.2_rim=0", "s=1.6\n+20% bg"),
    ]
    sub = df[df.family == "F1_overlap"]
    xs = np.arange(len(f1_order))
    ax.axhline(1.0, color="#0f172a", ls=":", lw=0.9, alpha=0.6)
    ax.axvline(0.5, color="#64748b", ls=":", lw=0.8, alpha=0.6)
    for alg, lw in SERIES:
        means, cis = [], []
        for key, _ in f1_order:
            vals = sub[(sub.setting == key) & (sub.algorithm == alg)]["ratio_to_opt"]
            means.append(vals.mean())
            cis.append(1.96 * vals.std() / np.sqrt(len(vals)))
        means, cis = np.array(means), np.array(cis)
        plot_algorithm(ax, xs, means, alg, linewidth=lw)
        ax.fill_between(xs, means - cis, means + cis, color=color(alg), alpha=0.09)
    ax.set_xticks(xs, [lbl for _, lbl in f1_order], fontsize=8.3)
    ax.set_ylabel("Centers / Certified OPT")
    ax.set_ylim(0.92, 2.75)
    ax.set_title("A. Overlapping planted cover + ambient clutter (F1)", loc="left")
    ax.grid(True)

    # Panel B: F5A Double-Star Separation Barrier (i(G) = 2.5 * OPT, solver-certified)
    ax = axes[0, 1]
    sub = df[(df.family == "F5_trap") & (df.setting == "5A_hl=0.5_bg=0.0")]
    bar_algs = ["hopper", "centroid", "CLUSTERFUCKS-L", AM, "maxcov", "CLUSTERFUCKS-W",
                "greedySC", "maxcov+LS", "greedySC+LS", "centroid+LS", "CLUSTERFUCKS-W+LS"]
    bar_labels = [display_name(a) for a in bar_algs]
    vals = [sub[sub.algorithm == a]["ratio_to_opt"].mean() for a in bar_algs]
    colors = [color(a) for a in bar_algs]
    bx = np.arange(len(bar_algs))
    ax.axhline(2.5, color=color("Hopper+LS"), ls="--", lw=1.1, alpha=0.85)
    ax.text(10.35, 2.55, "MIS barrier i(G)/OPT = 2.5", ha="right", va="bottom",
            fontsize=8.2, color=color("Hopper+LS"), fontweight="bold")
    ax.axhline(1.0, color="#0f172a", ls=":", lw=0.9, alpha=0.6)
    bars = ax.bar(bx, vals, color=colors, width=0.66, alpha=0.92, edgecolor="#252525", linewidth=0.45)
    for b, v in zip(bars, vals):
        ax.text(b.get_x() + b.get_width() / 2, v + 0.05, f"{v:.2f}", ha="center", va="bottom", fontsize=7.4)
    ax.set_xticks(bx, bar_labels, rotation=30, ha="right", fontsize=7.8)
    ax.set_ylim(0, 3.35)
    ax.set_ylabel("Centers / Exact OPT (OPT = 60)")
    ax.set_title("B. Double-star MIS separation trap (F5A, solver i(G) = 150)", loc="left")
    ax.grid(axis="y")

    # Panel C: F4 Curved Filaments, Roads, & 1D Renyi Parking Line
    ax = axes[1, 0]
    f4_order = [
        ("renyi_dens=5", "1D line\n5/d"),
        ("renyi_dens=20", "1D line\n20/d"),
        ("renyi_dens=80", "1D line\n80/d"),
        ("spiral_w=0.05_deg=0", "Spiral\nw=0.05"),
        ("spiral_w=0.7_deg=0", "Spiral\nw=0.7"),
        ("roads_w=0.05_deg=0", "Roads\nw=0.05"),
        ("roads_w=0.7_deg=0", "Roads\nw=0.7"),
    ]
    sub = df[df.family == "F4_filament"]
    xs = np.arange(len(f4_order))
    ax.axhline(1.0, color="#0f172a", ls=":", lw=0.9, alpha=0.6)
    ax.axhline(2 * 0.7476, color="#78716c", ls=":", lw=0.9, alpha=0.75)
    ax.text(5.95, 1.515, "Rényi 1D parking ≈ 1.50", ha="right", fontsize=7.6, color="#57534e")
    for alg, lw in SERIES:
        means = [sub[(sub.setting == k) & (sub.algorithm == alg)]["ratio_to_opt"].mean() for k, _ in f4_order]
        plot_algorithm(ax, xs, means, alg, linewidth=lw)
    ax.set_xticks(xs, [lbl for _, lbl in f4_order], fontsize=8.0)
    ax.set_ylabel("Centers / Exact ILP OPT")
    ax.set_ylim(0.95, 1.98)
    ax.set_title("C. Filaments, MST roads, & 1D Rényi parking (F4)", loc="left")
    ax.grid(True)

    # Panel D: F6 Monotone Adversary + F7 Rotated 20x20 Grid Lattice
    ax = axes[1, 1]
    d_order = [
        ("F6_monotone", "base", "Monotone\nbase"),
        ("F6_monotone", "A1_right", "Right\nbait"),
        ("F6_monotone", "A1_left", "Left\nbait"),
        ("F6_monotone", "A1_rand", "Rand\nbait"),
        ("F7_lattice", "grid_deg=0.0_jit=0.05", "Grid\n0°"),
        ("F7_lattice", "grid_deg=30.0_jit=0.05", "Grid\n30°"),
        ("F7_lattice", "grid_deg=45.0_jit=0.05", "Grid\n45°"),
    ]
    xs = np.arange(len(d_order))
    ax.axhline(1.0, color="#0f172a", ls=":", lw=0.9, alpha=0.6)
    ax.axvline(3.5, color="#64748b", ls=":", lw=0.9, alpha=0.7)
    for alg, lw in SERIES:
        means = [df[(df.family == f) & (df.setting == s) & (df.algorithm == alg)]["ratio_to_opt"].mean()
                 for f, s, _ in d_order]
        plot_algorithm(ax, xs, means, alg, linewidth=lw)
    ax.set_xticks(xs, [lbl for _, _, lbl in d_order], fontsize=8.0)
    ax.set_ylabel("Centers / Exact OPT")
    ax.set_ylim(0.92, 2.85)
    ax.set_title("D. Monotone adversary (F6) & rotated 20×20 grid (F7)", loc="left")
    ax.grid(True)

    handles, labels = axes[0, 0].get_legend_handles_labels()
    algorithm_legend(fig, handles, labels, loc="outside lower center", ncols=4, fontsize=8.0, frameon=True)
    for ext in ("png", "pdf"):
        fig.savefig(PLOTS / f"karger_hard_inputs_bakeoff.{ext}", dpi=240 if ext == "png" else None)
    plt.close(fig)
    print("Wrote results/plots/karger_hard_inputs_bakeoff.{png,pdf}")


if __name__ == "__main__":
    main()
