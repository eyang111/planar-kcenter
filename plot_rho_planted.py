"""Publication figure: 1x4 skew_blob rho-slack x clutter phase diagram
(centroid, W+LS, direct W+LS - greedySC+LS difference, and n=250k scale).
Writes results/plots/rho_planted_phase.{png,pdf}.
"""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.gridspec as gridspec
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numpy as np
import pandas as pd
from plot_labels import algorithm_legend, color as pl_color, plot_algorithm

C_W = pl_color("CLUSTERFUCKS-W")
C_CEN = pl_color("centroid")
C_HOP = pl_color("hopper")
C_RND = pl_color("random")
C_GSC = pl_color("greedySC")

BLK = "#000000"
DARK = "#222222"
LGRAY = "#bbbbbb"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Helvetica", "Arial"],
    "mathtext.fontset": "dejavusans",
    "pdf.fonttype": 42,
    "font.size": 7.5,
    "axes.titlesize": 7.6,
    "axes.titleweight": "normal",
    "axes.labelsize": 7.5,
    "xtick.labelsize": 6.8,
    "ytick.labelsize": 6.8,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.major.size": 2.8,
    "ytick.major.size": 2.8,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "axes.spines.top": True,
    "axes.spines.right": True,
    "axes.edgecolor": DARK,
    "axes.linewidth": 0.65,
    "xtick.color": BLK,
    "ytick.color": BLK,
    "text.color": BLK,
    "legend.frameon": True,
    "legend.edgecolor": "#888888",
    "legend.facecolor": "white",
    "legend.framealpha": 0.96,
    "legend.fancybox": False,
    "savefig.facecolor": "white",
    "figure.facecolor": "white",
})


def fmt_signed(v: float, decimals: int = 1) -> str:
    return f"{v:+.{decimals}f}".replace("-", "\u2212")


def main():
    df = pd.read_csv("results/paper/rho_planted_phase.csv")
    sc = pd.read_csv("results/paper/rho_planted_scale.csv")
    sub = df[df["regime"] == "skew_blob"]

    rhos = sorted(sub["rho"].unique())
    alphas = sorted(sub["alpha"].unique())

    def pivot_alg(alg):
        g = sub[sub["algorithm"] == alg].groupby(["alpha", "rho"])["ratio_to_opt"].mean().unstack("rho")
        return g.reindex(index=alphas, columns=rhos).values

    mat_c = pivot_alg("centroid")
    mat_w = pivot_alg("CLUSTERFUCKS-W+LS")
    mat_g = pivot_alg("greedySC+LS")
    mat_diff = mat_w - mat_g
    mat_diff_clean = np.where(np.abs(mat_diff) < 0.05, 0.0, mat_diff)

    fig = plt.figure(figsize=(7.0, 2.26), dpi=240)
    gs = gridspec.GridSpec(
        1, 5, figure=fig, width_ratios=[1.12, 1.12, 1.12, 0.16, 1.24],
        wspace=0.20, left=0.07, right=0.985, top=0.84, bottom=0.22,
    )

    cmap_seq = LinearSegmentedColormap.from_list("sci_red", ["#ffffff", "#f4a582", "#b2182b"])
    cmap_div = LinearSegmentedColormap.from_list("w_vs_gsc", [C_W, "#99d8c9", "#ffffff", "#f4a582", "#b2182b"])
    x_short = [".02", ".05", ".10", ".20", ".30", ".40"]

    for idx, (mat, title, is_diff) in enumerate([
        (mat_c, "(a) centroid (0.6 ms)", False),
        (mat_w, "(b) W+LS (2.4 ms)", False),
        (mat_diff_clean, "(c) W+LS $-$ greedySC+LS", True),
    ]):
        ax = fig.add_subplot(gs[0, idx])
        if not is_diff:
            ax.imshow(mat, origin="lower", aspect="auto", cmap=cmap_seq, vmin=1.0, vmax=2.05)
        else:
            ax.imshow(mat, origin="lower", aspect="auto", cmap=cmap_div, vmin=-0.45, vmax=0.45)

        for r in range(len(alphas)):
            for c in range(len(rhos)):
                v = mat[r, c]
                if not is_diff:
                    txt = "1.0" if v < 1.045 else f"{v:.1f}"
                    col = "white" if v > 1.72 else BLK
                else:
                    if abs(v) < 0.05:
                        txt = ""
                    else:
                        txt = fmt_signed(v, 1).replace("0.", ".")
                    col = "white" if abs(v) > 0.30 else BLK
                if txt:
                    ax.text(c, r, txt, ha="center", va="center", fontsize=5.7, color=col)

        ax.axvline(1.5, color=BLK, ls=":", lw=0.85)
        if idx == 0:
            step_x, step_y = [], []
            for j in range(3, len(rhos)):
                ac = rhos[j] / (0.75 * (1.0 - rhos[j]))
                above = [ri for ri, av in enumerate(alphas) if av > ac]
                if above:
                    y_edge = above[0] - 0.5
                    step_x.extend([j - 0.5, j + 0.5])
                    step_y.extend([y_edge, y_edge])
            if step_x:
                ax.plot(step_x, step_y, color=BLK, ls="--", lw=1.1, zorder=4)
            ax.set_yticks(range(len(alphas)))
            ax.set_yticklabels([f"{a:.2f}" for a in alphas], fontsize=6.4)
            ax.set_ylabel("Clutter fraction $\\alpha$")
        else:
            ax.set_yticks([])

        if idx == 2:
            ax.text(1.65, 4.15, "$\\leftarrow$ tiny core\n($\\rho \\leq .05$)", fontsize=5.3,
                    color=DARK, ha="left", va="center", linespacing=1.1)
            ax.text(3.78, 2.38, "red: gSC better\ngreen: W+LS better\nblank: $|\\Delta| < 0.05$",
                    fontsize=4.9, color=DARK, ha="center", va="center", linespacing=1.25)

        ax.set_xticks(range(len(rhos)))
        ax.set_xticklabels(x_short, fontsize=6.1)
        ax.set_xlabel("Geometric slack $\\rho$")
        ax.set_title(title, fontsize=7.6, pad=5)
        ax.tick_params(direction="out", length=2.2)

    # (d) Large Scale (n = 250k) with Hopper beetle marker from plot_labels.py
    ax_d = fig.add_subplot(gs[0, 4])
    sc250 = sc[(sc["n"] == 250000) & (sc["regime"] == "skew_blob")]
    ax_d.axhline(1.0, color=LGRAY, ls=":", lw=0.7, zorder=1)

    g_hop = sc250[sc250["algorithm"] == "hopper"].groupby("rho")["ratio_to_opt"].mean().sort_index()
    plot_algorithm(ax_d, g_hop.index, g_hop.values, "hopper", marker_scale=0.68, linewidth=1.25, label="Hopper (raw)", zorder=3)

    for alg, lbl, col, ls, mk, ms, z in [
        ("centroid+LS", "centroid+LS", C_CEN, "--", "s", 4.4, 4),
        ("random+LS", "random+LS", C_RND, "-.", "v", 4.3, 4.4),
        ("greedySC+LS", "greedySC+LS", C_GSC, ":", "D", 3.6, 4.7),
        ("CLUSTERFUCKS-W+LS", "W+LS", C_W, "-", "^", 4.3, 5),
    ]:
        g = sc250[sc250["algorithm"] == alg].groupby("rho")["ratio_to_opt"].mean().sort_index()
        ax_d.plot(
            g.index, g.values, color=col, ls=ls, marker=mk, ms=ms, lw=1.25,
            markeredgecolor="white" if alg == "CLUSTERFUCKS-W+LS" else DARK,
            markeredgewidth=0.45, label=lbl, zorder=z,
        )

    ax_d.set_xlim(0.10, 0.32)
    ax_d.set_ylim(0.85, 3.98)
    ax_d.set_xticks([0.12, 0.20, 0.30])
    ax_d.set_yticks([1.0, 1.5, 2.0, 2.5, 3.0, 3.5])
    ax_d.grid(True, color="#d8d8d8", ls=":", lw=0.55)
    leg = algorithm_legend(ax_d, sort=False, loc="upper right", fontsize=5.7, handlelength=1.45, borderpad=0.26, labelspacing=0.18)
    leg.get_frame().set_linewidth(0.55)
    ax_d.set_xlabel("Geometric slack $\\rho$")
    ax_d.set_ylabel("$|C| / \\mathrm{OPT}$")
    ax_d.set_title("(d) Scale ($n = 250\\mathrm{k}$)", fontsize=7.6, pad=5)

    out_dir = Path("results/plots")
    out_dir.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(out_dir / f"rho_planted_phase.{ext}", dpi=240, bbox_inches="tight")
    plt.close(fig)
    print("Wrote results/plots/rho_planted_phase.{png,pdf}")


if __name__ == "__main__":
    main()
