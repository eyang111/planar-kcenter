"""Publication figure: Rho-Slack x Clutter Phase Diagram with Analytical Threshold
alpha*(rho) = rho / (0.75 * (1 - rho)) + n=250k Robust-OPT Scale Certification.
Writes results/plots/rho_planted_phase.{png,pdf}.
"""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
import numpy as np
import pandas as pd

plt.rcParams.update({
    "font.size": 8.8,
    "axes.titlesize": 9.8,
    "axes.labelsize": 8.8,
    "xtick.labelsize": 8.0,
    "ytick.labelsize": 8.0,
    "legend.fontsize": 7.4,
    "axes.spines.top": False,
    "axes.spines.right": False,
})


def plot_phase_heatmap(ax, sub: pd.DataFrame, alg: str, title: str,
                       gamma: float = 0.75, draw_boundary: bool = True,
                       boundary_color: str = "#0284c7", vmax: float = 2.1,
                       show_ylabel: bool = True):
    piv = sub[sub["algorithm"] == alg].pivot_table(
        index="alpha", columns="rho", values="ratio_to_opt", aggfunc="mean"
    )
    rhos = piv.columns.to_numpy(dtype=float)
    alphas = piv.index.to_numpy(dtype=float)
    mat = piv.to_numpy(dtype=float)

    im = ax.imshow(mat, origin="lower", aspect="auto", cmap="YlOrRd", vmin=1.0, vmax=vmax)
    for i in range(len(alphas)):
        for j in range(len(rhos)):
            v = mat[i, j]
            col = "white" if v > (1.0 + 0.62 * (vmax - 1.0)) else "#111827"
            ax.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=7.1, color=col,
                    fontweight="bold" if v >= 1.25 else "normal")

    if draw_boundary:
        x_grid = np.linspace(0, len(rhos) - 1, 200)
        rho_interp = np.interp(x_grid, np.arange(len(rhos)), rhos)
        a_star = np.minimum(1.0, rho_interp / (gamma * (1.0 - rho_interp)))
        y_interp = np.interp(a_star, alphas, np.arange(len(alphas)))
        mask = a_star <= alphas.max() + 0.02
        ax.plot(x_grid[mask], y_interp[mask], color=boundary_color, ls="--", lw=2.1,
                label=r"$\alpha^*(\rho)=\frac{\rho}{0.75(1-\rho)}$")

    ax.set_xticks(np.arange(len(rhos)))
    ax.set_xticklabels([f"{r:.2f}" for r in rhos])
    ax.set_yticks(np.arange(len(alphas)))
    if show_ylabel:
        ax.set_yticklabels([f"{a:.2f}" for a in alphas])
        ax.set_ylabel(r"Clutter fraction $\alpha$")
    else:
        ax.set_yticklabels([])
    ax.set_xlabel(r"Geometric slack $\rho = 1 - R/d$")
    ax.set_title(title, fontweight="bold")
    return im


def main():
    ph = pd.read_csv("results/paper/rho_planted_phase.csv")
    sc = pd.read_csv("results/paper/rho_planted_scale.csv")

    fig = plt.figure(figsize=(17.0, 4.45))
    gs = GridSpec(1, 5, figure=fig, width_ratios=[1.0, 1.0, 1.0, 0.055, 1.38], wspace=0.14)
    ax0 = fig.add_subplot(gs[0, 0])
    ax1 = fig.add_subplot(gs[0, 1])
    ax2 = fig.add_subplot(gs[0, 2])
    cax = fig.add_subplot(gs[0, 3])
    ax3 = fig.add_subplot(gs[0, 4])

    # Extra breathing room between colorbar and Panel D
    pos3 = ax3.get_position()
    ax3.set_position([pos3.x0 + 0.045, pos3.y0, pos3.width - 0.035, pos3.height])

    skew = ph[ph["regime"] == "skew_blob"]
    br = ph[ph["regime"] == "bridge_rim"]

    im0 = plot_phase_heatmap(ax0, skew, "centroid", "A. centroid (skew_blob, n=10k)",
                             gamma=0.75, draw_boundary=True, boundary_color="#0284c7",
                             vmax=2.1, show_ylabel=True)
    ax0.legend(loc="lower right", frameon=True, framealpha=0.94, fontsize=7.6)

    plot_phase_heatmap(ax1, br, "maxcov", "B. maxcov (bridge_rim, n=10k)",
                       draw_boundary=False, vmax=2.1, show_ylabel=False)

    plot_phase_heatmap(ax2, skew, "CLUSTERFUCKS-W+LS", "C. CLUSTERFUCKS-W+LS (skew_blob)",
                       gamma=0.75, draw_boundary=True, boundary_color="#475569",
                       vmax=2.1, show_ylabel=False)

    cbar = fig.colorbar(im0, cax=cax)
    cbar.set_label("Centers / certified OPT (k* = 25)", fontsize=8.4)

    # ---------------- Panel D: Large-Scale Robust-OPT (n=250k, ZERO planted centers!) ----------------
    sc250 = sc[(sc["regime"] == "skew_blob") & (sc["n"] == 250000)]
    algs_d = [
        "hopper", "CLUSTERFUCKS-L", "CLUSTERFUCKS-AM",
        "centroid", "centroid+LS", "CLUSTERFUCKS-W", "CLUSTERFUCKS-W+LS",
    ]
    colors = {
        "hopper": "#6b7280",
        "CLUSTERFUCKS-L": "#8b5cf6",
        "CLUSTERFUCKS-AM": "#f59e0b",
        "centroid": "#0284c7",
        "centroid+LS": "#0369a1",
        "CLUSTERFUCKS-W": "#10b981",
        "CLUSTERFUCKS-W+LS": "#047857",
    }
    markers = {
        "hopper": "v",
        "CLUSTERFUCKS-L": "^",
        "CLUSTERFUCKS-AM": "D",
        "centroid": "s",
        "centroid+LS": "s",
        "CLUSTERFUCKS-W": "o",
        "CLUSTERFUCKS-W+LS": "o",
    }
    rhos_s = sorted(sc250["rho"].unique())
    for alg in algs_d:
        g = sc250[sc250["algorithm"] == alg].groupby("rho")["ratio_to_opt"].mean()
        ls = "-" if ("+LS" in alg or alg in ("hopper", "CLUSTERFUCKS-AM")) else "--"
        lw = 2.3 if alg == "CLUSTERFUCKS-W+LS" else 1.5
        ax3.plot(rhos_s, [g[r] for r in rhos_s], marker=markers[alg], ls=ls, lw=lw,
                 color=colors[alg], label=alg, markersize=5.5)

    t_wls = sc250[sc250["algorithm"] == "CLUSTERFUCKS-W+LS"]["ms"].median()
    t_hop = sc250[sc250["algorithm"] == "hopper"]["ms"].median()
    ax3.axhline(1.0, color="#374151", ls=":", lw=1.0, alpha=0.8)
    ax3.annotate(
        f"W+LS: 1.003x in {t_wls:.0f} ms\nHopper: 2.65x in {t_hop:.0f} ms",
        xy=(0.12, 1.006), xytext=(0.142, 1.12),
        fontsize=6.8, color="#065f46", fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.22", fc="#ecfdf5", ec="#10b981", lw=0.8),
        arrowprops=dict(arrowstyle="->", color="#047857", lw=1.0),
    )
    ax3.set_xticks(rhos_s)
    ax3.set_ylim(0.93, 2.80)
    ax3.set_xlabel(r"Slack $\rho$ ($\alpha = 0.50$, zero planted centers)")
    ax3.set_ylabel("Centers / certified exact OPT (k* = 250)")
    ax3.set_title("D. Certified Robust-OPT Scale (n = 250,000)", fontweight="bold")
    ax3.grid(alpha=0.25)
    ax3.legend(loc="upper right", frameon=True, framealpha=0.95, fontsize=6.9, ncol=1)

    out_dir = Path("results/plots")
    out_dir.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(out_dir / f"rho_planted_phase.{ext}", dpi=220, bbox_inches="tight")
    plt.close(fig)
    print("Saved results/plots/rho_planted_phase.{png,pdf}")


if __name__ == "__main__":
    main()
