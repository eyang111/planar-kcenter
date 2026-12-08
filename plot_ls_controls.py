"""Publication figure: Local-search controls (202 exact + 12 held-out TSPLIB)
and quality vs. runtime across all 8 +LS methods plus hollow raw W.
Writes results/plots/ls_controls_and_3for2.{png,pdf}.
"""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.gridspec as gridspec
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from plot_labels import color as pl_color, scatter_algorithm

BLK = "#000000"
DARK = "#222222"
GRAY = "#666666"
LGRAY = "#bbbbbb"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Helvetica", "Arial"],
    "mathtext.fontset": "dejavusans",
    "pdf.fonttype": 42,
    "font.size": 7.5,
    "axes.titlesize": 7.8,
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


def main():
    lp = pd.read_csv("results/paper/ls_controls_lp.csv")
    ts = pd.read_csv("results/paper/ls_controls_tsplib.csv")
    ex = lp[lp["opt"] > 0]

    algs = [
        "CLUSTERFUCKS-W", "centroid", "greedySC", "CLUSTERFUCKS-AM",
        "maxcov", "CLUSTERFUCKS-L", "random", "hopper",
    ]
    short = {
        "CLUSTERFUCKS-W": "W", "centroid": "centroid", "greedySC": "greedySC",
        "CLUSTERFUCKS-AM": "AM", "maxcov": "maxcov", "CLUSTERFUCKS-L": "L",
        "random": "random", "hopper": "Hopper",
    }
    alg_col = {a: pl_color(a) for a in algs}
    c_w = alg_col["CLUSTERFUCKS-W"]

    hop = ts[ts["algorithm"] == "hopper"].set_index(["dataset", "d"])["centers"]
    ts["rel"] = ts.apply(lambda r: r["centers"] / hop.loc[(r["dataset"], r["d"])], axis=1)

    fig = plt.figure(figsize=(7.0, 2.48), dpi=240)
    gs = gridspec.GridSpec(
        1, 3, figure=fig, width_ratios=[1.12, 1.02, 1.40],
        wspace=0.28, left=0.10, right=0.985, top=0.78, bottom=0.19,
    )

    leg_handles = [
        Line2D([0], [0], marker="o", color="w", markerfacecolor="w",
               markeredgecolor=DARK, markeredgewidth=0.9, markersize=5.0, label="raw"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor=DARK,
               markersize=5.2, label="+LS (method color)"),
    ]
    leg = fig.legend(
        handles=leg_handles, loc="upper center", bbox_to_anchor=(0.52, 0.98),
        ncol=2, fontsize=6.8, frameon=True, handletextpad=0.35, columnspacing=1.2, borderpad=0.35,
    )
    leg.get_frame().set_linewidth(0.55)

    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1], sharey=ax_a)
    ax_c = fig.add_subplot(gs[0, 2])

    ys = np.arange(len(algs))[::-1]
    ax_a.axvline(1.0, color=GRAY, ls="--", lw=0.7, zorder=1)
    ax_b.axvline(1.0, color=GRAY, ls="--", lw=0.7, zorder=1)

    for i, a in enumerate(algs):
        y = ys[i]
        col = alg_col[a]
        raw = ex[ex["algorithm"] == a]["opt_ratio"].mean()
        ls = ex[ex["algorithm"] == a + "+LS"]["opt_ratio"].mean()
        ax_a.plot([ls, raw], [y, y], color=LGRAY, lw=1.15, zorder=2)
        ax_a.scatter([raw], [y], s=18, facecolor="white", edgecolor=DARK, lw=0.75, zorder=3)
        if a == "hopper":
            scatter_algorithm(ax_a, [ls], [y], "hopper", marker_scale=0.60, zorder=5)
        else:
            ax_a.scatter([ls], [y], s=24, color=col, edgecolor=BLK, lw=0.35, zorder=4)
        ax_a.text(0.96, y, f"{ls:.3f}", fontsize=6.3, color=BLK, ha="right", va="center")

        tr = ts[ts["algorithm"] == a]["rel"].mean()
        tl = ts[ts["algorithm"] == a + "+LS"]["rel"].mean()
        ax_b.plot([tl, tr], [y, y], color=LGRAY, lw=1.15, zorder=2)
        ax_b.scatter([tr], [y], s=18, facecolor="white", edgecolor=DARK, lw=0.75, zorder=3)
        if a == "hopper":
            scatter_algorithm(ax_b, [tl], [y], "hopper", marker_scale=0.60, zorder=5)
        else:
            ax_b.scatter([tl], [y], s=24, color=col, edgecolor=BLK, lw=0.35, zorder=4)
        ax_b.text(tl - 0.032, y, f"{tl:.3f}", fontsize=6.3, color=BLK, ha="right", va="center")

    ax_a.set_yticks(ys)
    ax_a.set_yticklabels([short[a] for a in algs], fontsize=7.1)
    ax_a.set_xlim(0.75, 1.70)
    ax_a.set_ylim(-0.6, 7.6)
    ax_a.grid(True, axis="x", color="#e0e0e0", ls=":", lw=0.55)
    ax_a.set_xlabel("Mean $|C| / \\mathrm{OPT}$ (202 exact)")
    ax_a.set_title("(a) Small suite (202 exact)", fontsize=7.8, pad=5)

    plt.setp(ax_b.get_yticklabels(), visible=False)
    ax_b.set_xlim(0.46, 1.12)
    ax_b.grid(True, axis="x", color="#e0e0e0", ls=":", lw=0.55)
    ax_b.set_xlabel("Mean $|C| / \\mathrm{Hopper}$ (12 TSPLIB)")
    ax_b.set_title("(b) Held-out TSPLIB", fontsize=7.8, pad=5)

    # (c) Quality vs. runtime across all 8 +LS methods + hollow raw W
    rw_ms = ex[ex["algorithm"] == "CLUSTERFUCKS-W"]["ms"].mean()
    rw_opt = ex[ex["algorithm"] == "CLUSTERFUCKS-W"]["opt_ratio"].mean()
    lw_ms = ex[ex["algorithm"] == "CLUSTERFUCKS-W+LS"]["ms"].mean()
    lw_opt = ex[ex["algorithm"] == "CLUSTERFUCKS-W+LS"]["opt_ratio"].mean()
    ax_c.annotate(
        "", xy=(lw_ms, lw_opt), xytext=(rw_ms, rw_opt),
        arrowprops=dict(arrowstyle="-|>,head_length=0.30,head_width=0.15",
                        color=c_w, lw=1.0, shrinkA=3, shrinkB=3),
        zorder=4,
    )
    ax_c.scatter([rw_ms], [rw_opt], s=24, facecolor="white", edgecolor=c_w, lw=1.1, zorder=6)
    ax_c.text(rw_ms * 0.88, rw_opt + 0.004, "raw W", fontsize=6.2, color=c_w, ha="right", va="bottom")

    pts_c = {}
    for a in algs:
        ms_v = ex[ex["algorithm"] == a + "+LS"]["ms"].mean()
        opt_v = ex[ex["algorithm"] == a + "+LS"]["opt_ratio"].mean()
        pts_c[a] = (ms_v, opt_v)
        if a == "hopper":
            scatter_algorithm(ax_c, [ms_v], [opt_v], "hopper", marker_scale=0.72, zorder=7)
        else:
            ax_c.scatter([ms_v], [opt_v], s=28, color=alg_col[a], edgecolor=BLK, lw=0.4, zorder=7)

    lbl_pos = {
        "CLUSTERFUCKS-W":  (pts_c["CLUSTERFUCKS-W"][0] * 1.18, pts_c["CLUSTERFUCKS-W"][1] - 0.002, "left", "center", "W+LS"),
        "centroid":        (0.062, pts_c["centroid"][1] - 0.008, "left", "top", "centroid+LS"),
        "greedySC":        (pts_c["greedySC"][0] * 0.84, pts_c["greedySC"][1] + 0.005, "right", "bottom", "greedySC+LS"),
        "CLUSTERFUCKS-AM": (pts_c["CLUSTERFUCKS-AM"][0] * 1.18, pts_c["CLUSTERFUCKS-AM"][1] - 0.002, "left", "top", "AM+LS"),
        "maxcov":          (pts_c["maxcov"][0] * 1.16, pts_c["maxcov"][1] + 0.003, "left", "bottom", "maxcov+LS"),
        "CLUSTERFUCKS-L":  (pts_c["CLUSTERFUCKS-L"][0] * 1.20, pts_c["CLUSTERFUCKS-L"][1] + 0.002, "left", "center", "L+LS"),
        "random":          (pts_c["random"][0], pts_c["random"][1] + 0.006, "center", "bottom", "random+LS"),
        "hopper":          (pts_c["hopper"][0] * 1.16, pts_c["hopper"][1] + 0.004, "left", "bottom", "Hopper+LS"),
    }
    for a, (tx, ty, ha, va, txt) in lbl_pos.items():
        ax_c.text(
            tx, ty, txt, fontsize=6.0,
            color=alg_col[a] if a in ("CLUSTERFUCKS-W", "centroid", "greedySC") else DARK,
            ha=ha, va=va,
        )

    ax_c.set_xscale("log")
    ax_c.set_xlim(0.055, 32.0)
    ax_c.set_ylim(1.052, 1.152)
    ax_c.set_xlabel("Mean runtime (ms)")
    ax_c.set_ylabel("$|C| / \\mathrm{OPT}$")
    ax_c.set_title("(c) Quality vs. runtime (202 exact)", fontsize=7.8, pad=5)
    ax_c.grid(True, color="#e0e0e0", ls=":", lw=0.55)

    out_dir = Path("results/plots")
    out_dir.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(out_dir / f"ls_controls_and_3for2.{ext}", dpi=240, bbox_inches="tight")
    plt.close(fig)
    print("Wrote results/plots/ls_controls_and_3for2.{png,pdf}")


if __name__ == "__main__":
    main()
