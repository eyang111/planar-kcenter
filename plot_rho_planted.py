"""Publication figure: 2x2 Matched-regime (skew_blob) Rho-Slack x Clutter Phase Diagram
comparing centroid, greedySC+LS, and CLUSTERFUCKS-W+LS
+ n=250k Certified Exact-OPT Scale Panel.
Writes results/plots/rho_planted_phase.{png,pdf}.
"""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
import numpy as np
import pandas as pd
from plot_labels import algorithm_legend, color, plot_algorithm

plt.rcParams.update({
    "font.size": 8.6,
    "axes.titlesize": 9.3,
    "axes.labelsize": 8.4,
    "xtick.labelsize": 7.8,
    "ytick.labelsize": 7.8,
    "legend.fontsize": 7.1,
    "axes.spines.top": False,
    "axes.spines.right": False,
})


def plot_phase_heatmap(ax, sub: pd.DataFrame, alg: str, title: str,
                       gamma: float = 0.75, draw_boundary: bool = False,
                       vmax: float = 2.1, show_ylabel: bool = True,
                       show_xlabel: bool = True):
    piv = sub[sub["algorithm"] == alg].pivot_table(
        index="alpha", columns="rho", values="ratio_to_opt", aggfunc="mean"
    )
    rhos = piv.columns.to_numpy(dtype=float)
    alphas = piv.index.to_numpy(dtype=float)
    mat = piv.to_numpy(dtype=float)

    im = ax.imshow(mat, origin="lower", aspect="auto", cmap="YlOrRd", vmin=1.0, vmax=vmax)

    if draw_boundary:
        # Isolated-disk population mean exits guaranteed core B(c, rho*d) (drawn from left edge of rho=0.20 cell)
        x_grid = np.linspace(2.55, len(rhos) - 1, 160)
        rho_interp = np.interp(x_grid, np.arange(len(rhos)), rhos)
        a_star = np.minimum(1.0, rho_interp / (gamma * (1.0 - rho_interp)))
        y_interp = np.interp(a_star, alphas, np.arange(len(alphas)))
        mask = a_star <= alphas.max() + 0.02
        ax.plot(x_grid[mask], y_interp[mask], color=color("centroid"), ls="--", lw=1.65,
                alpha=0.80, zorder=3)

    for i in range(len(alphas)):
        for j in range(len(rhos)):
            v = mat[i, j]
            col = "white" if v > (1.0 + 0.62 * (vmax - 1.0)) else "#111827"
            ax.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=7.5, color=col,
                    fontweight="bold" if v >= 1.25 else "normal", zorder=4,
                    bbox=(dict(boxstyle="round,pad=0.025", fc=im.cmap(im.norm(v)), ec="none", alpha=0.86)
                          if draw_boundary else None))

    ax.axvline(1.5, color="#334155", ls=":", lw=1.05, alpha=0.85, zorder=3)
    ax.text(0.5, len(alphas) - 0.44, "needle", ha="center", va="bottom",
            fontsize=7.0, color="#334155", fontweight="bold", clip_on=False)

    ax.set_xticks(np.arange(len(rhos)))
    ax.set_xticklabels([f"{r:.2f}" for r in rhos])
    ax.set_yticks(np.arange(len(alphas)))
    if show_ylabel:
        ax.set_yticklabels([f"{a:.2f}" for a in alphas])
        ax.set_ylabel(r"Clutter fraction $\alpha$")
    else:
        ax.set_yticklabels([])
    if show_xlabel:
        ax.set_xlabel(r"Geometric slack $\rho = 1 - R/d$")
    ax.set_title(title, fontweight="bold", pad=13)
    return im


def main():
    ph = pd.read_csv("results/paper/rho_planted_phase.csv")
    sc = pd.read_csv("results/paper/rho_planted_scale.csv")

    fig = plt.figure(figsize=(8.4, 4.15))
    gs = GridSpec(2, 3, figure=fig, width_ratios=[1.0, 1.0, 0.052],
                  height_ratios=[1.0, 1.0], wspace=0.23, hspace=0.42)
    ax0 = fig.add_subplot(gs[0, 0])
    ax1 = fig.add_subplot(gs[0, 1])
    cax = fig.add_subplot(gs[0, 2])
    ax2 = fig.add_subplot(gs[1, 0])
    ax3 = fig.add_subplot(gs[1, 1:])

    skew = ph[ph["regime"] == "skew_blob"]

    im0 = plot_phase_heatmap(
        ax0, skew, "centroid",
        r"A. centroid (0.6 ms; dashed: mean-exit, $\rho \geq 0.20$)",
        gamma=0.75, draw_boundary=True, vmax=2.1, show_ylabel=True, show_xlabel=False
    )
    plot_phase_heatmap(
        ax1, skew, "greedySC+LS", "B. greedySC+LS (255 ms)",
        draw_boundary=False, vmax=2.1, show_ylabel=False, show_xlabel=False
    )
    plot_phase_heatmap(
        ax2, skew, "CLUSTERFUCKS-W+LS", "C. CLUSTERFUCKS-W+LS (2.4 ms)",
        draw_boundary=False, vmax=2.1, show_ylabel=True, show_xlabel=True
    )

    cbar = fig.colorbar(im0, cax=cax)
    cbar.set_label(r"Centers / certified OPT ($k^* = 25$)", fontsize=8.0)

    # ---------------- Panel D: n=250k Certified Exact-OPT Scale ----------------
    sc250 = sc[(sc["regime"] == "skew_blob") & (sc["n"] == 250000)]
    algs_d = [
        "CLUSTERFUCKS-L", "CLUSTERFUCKS-AM",
        "CLUSTERFUCKS-W", "CLUSTERFUCKS-W+LS",
        "centroid", "centroid+LS", "hopper",
    ]
    rhos_s = sorted(sc250["rho"].unique())
    for alg in algs_d:
        g = sc250[sc250["algorithm"] == alg].groupby("rho")["ratio_to_opt"].mean()
        lw = 2.2 if alg == "CLUSTERFUCKS-W+LS" else 1.5
        plot_algorithm(ax3, rhos_s, [g[r] for r in rhos_s], alg, linewidth=lw)

    ax3.axhline(1.0, color="#374151", ls=":", lw=1.0, alpha=0.8)
    ax3.set_xticks(rhos_s)
    ax3.set_xlim(0.11, 0.31)
    ax3.set_ylim(0.92, 4.45)
    ax3.set_xlabel(r"Slack $\rho$ ($\alpha = 0.50$, skew_blob, no seeded core points)")
    ax3.set_ylabel(r"Centers / certified OPT ($k^* = 250$)")
    ax3.set_title(r"D. Certified Exact-OPT Scale ($n = 250{,}000$)", fontweight="bold", pad=8)
    ax3.grid(alpha=0.25)
    # Place 2-column legend cleanly in the top band above all trajectories (max curve <= 2.65)
    algorithm_legend(ax3, loc="upper center", frameon=True, framealpha=0.95,
                     fontsize=6.9, ncol=2, handletextpad=0.35, columnspacing=0.8)

    out_dir = Path("results/plots")
    out_dir.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(out_dir / f"rho_planted_phase.{ext}", dpi=240 if ext == "png" else None,
                    bbox_inches="tight")
    plt.close(fig)
    print("Saved 2x2 results/plots/rho_planted_phase.{png,pdf}")


if __name__ == "__main__":
    main()
