"""Publication figure: Causal Initialization vs. 2-for-1 Local Search Controls
+ 2D Peanut-Tripod Champion Adversary (results/plots/ls_controls_and_3for2.{png,pdf}).
"""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

plt.rcParams.update({
    "font.size": 9.0,
    "axes.titlesize": 10.0,
    "axes.labelsize": 9.0,
    "xtick.labelsize": 8.2,
    "ytick.labelsize": 8.2,
    "legend.fontsize": 7.8,
    "axes.spines.top": False,
    "axes.spines.right": False,
})

BASE_ORDER = [
    "hopper",
    "random",
    "CLUSTERFUCKS-L",
    "CLUSTERFUCKS-AM",
    "maxcov",
    "greedySC",
    "centroid",
    "CLUSTERFUCKS-W",
]

COLORS_RAW = "#9aa5b1"
COLORS_LS = "#1d4ed8"
COLORS_HARD_RAW = "#d97706"
COLORS_HARD_LS = "#b91c1c"


def main():
    lp_df = pd.read_csv("results/paper/ls_controls_lp.csv")
    tsp_df = pd.read_csv("results/paper/ls_controls_tsplib.csv")
    adv_df = pd.read_csv("results/paper/ls_3for2_adversary.csv")

    lp_df["solved"] = lp_df["opt"] > 0
    lp_df["ratio_to_lp"] = lp_df["centers"] / lp_df["lp"]
    lp_df["ratio_to_opt"] = np.where(lp_df["solved"], lp_df["centers"] / lp_df["opt"], np.nan)

    fig, axes = plt.subplots(1, 3, figsize=(15.4, 4.7), gridspec_kw={"width_ratios": [1.30, 1.05, 1.05]})

    # ---------------- Panel A: 202 Exact-OPT & 35 Hard ILP-Timeout (Initialization vs +LS) ----------------
    ax = axes[0]
    sol = lp_df[lp_df["solved"]].groupby("algorithm")["ratio_to_opt"].mean()
    hard = lp_df[~lp_df["solved"]].groupby("algorithm")["ratio_to_lp"].mean()

    y = np.arange(len(BASE_ORDER))
    off = 0.17
    for idx, base in enumerate(BASE_ORDER):
        r_sol = sol[base]
        l_sol = sol[base + "+LS"]
        r_hard = hard[base]
        l_hard = hard[base + "+LS"]

        # 202 exact-OPT dumbbell (lower)
        ax.plot([l_sol, r_sol], [idx - off, idx - off], color="#93c5fd", lw=2.3, zorder=2)
        ax.scatter([r_sol], [idx - off], color=COLORS_RAW, s=36, zorder=3,
                   label="202 Exact-OPT (raw, /OPT)" if idx == 0 else None)
        ax.scatter([l_sol], [idx - off], color=COLORS_LS, s=42, zorder=4,
                   label="202 Exact-OPT (+2-for-1 LS, /OPT)" if idx == 0 else None)
        ax.text(l_sol - 0.012, idx - off, f"{l_sol:.3f}", va="center", ha="right", fontsize=7.2, color=COLORS_LS, fontweight="bold")

        # 35 ILP-unresolved dumbbell (upper)
        ax.plot([l_hard, r_hard], [idx + off, idx + off], color="#fca5a5", lw=2.0, zorder=2)
        ax.scatter([r_hard], [idx + off], color=COLORS_HARD_RAW, marker="s", s=26, zorder=3,
                   label="35 ILP unresolved at 10 s (raw, /LP)" if idx == 0 else None)
        ax.scatter([l_hard], [idx + off], color=COLORS_HARD_LS, marker="s", s=30, zorder=4,
                   label="35 ILP unresolved at 10 s (+LS, /LP)" if idx == 0 else None)
        ax.text(l_hard - 0.012, idx + off, f"{l_hard:.3f}", va="center", ha="right", fontsize=7.0, color=COLORS_HARD_LS)

    ax.axvline(1.0, color="#374151", ls="--", lw=0.9, alpha=0.7)
    ax.axvline(sol["CLUSTERFUCKS-W"], color="#059669", ls=":", lw=1.1, alpha=0.85)
    ax.text(sol["CLUSTERFUCKS-W"] + 0.015, -0.62, "raw W (1.109)", fontsize=7.0, color="#047857", va="center")
    ax.set_yticks(y)
    ax.set_yticklabels(BASE_ORDER)
    ax.set_ylim(-0.90, 7.65)
    ax.set_xlim(0.91, 1.94)
    ax.set_xlabel("Mean center-count ratio (lower is better)")
    ax.set_title("A. Causal LS Controls: 202 Exact-OPT & 35 ILP-Unresolved", fontweight="bold")
    ax.grid(axis="x", alpha=0.22)
    ax.legend(loc="upper right", frameon=True, framealpha=0.95, fontsize=6.9)

    # ---------------- Panel B: 4 Untouched TSPLIB Maps (ratio vs Hopper) ----------------
    ax = axes[1]
    hop = tsp_df[tsp_df["algorithm"] == "hopper"][["dataset", "d", "centers"]].rename(columns={"centers": "hop_c"})
    tm = tsp_df.merge(hop, on=["dataset", "d"])
    tm["vs_hop"] = tm["centers"] / tm["hop_c"]
    tsum = tm.groupby("algorithm")["vs_hop"].mean()

    for idx, base in enumerate(BASE_ORDER):
        rv = tsum[base]
        lv = tsum[base + "+LS"]
        ax.plot([lv, rv], [idx, idx], color="#cbd5e1", lw=2.6, zorder=2)
        ax.scatter([rv], [idx], color=COLORS_RAW, s=42, zorder=3,
                   label="Raw initialization" if idx == 0 else None)
        ax.scatter([lv], [idx], color="#0f766e", s=48, zorder=4,
                   label="+ 2-for-1 LS" if idx == 0 else None)
        ax.text(lv - 0.008, idx, f"{lv:.3f}", va="center", ha="right", fontsize=7.5, color="#0f766e", fontweight="bold")
        if abs(rv - lv) > 0.04:
            ax.text(rv + 0.008, idx, f"{rv:.3f}", va="center", ha="left", fontsize=7.2, color="#475569")

    ax.axvline(1.0, color="#64748b", ls="--", lw=0.9, alpha=0.7)
    ax.set_yticks(y)
    ax.set_yticklabels(BASE_ORDER, fontsize=7.4)
    ax.set_xlim(0.60, 1.12)
    ax.set_xlabel("Mean centers / Hopper (4 untouched TSPLIB maps)")
    ax.set_title("B. Untouched TSPLIB Transfer (12 Map-Radius Cells)", fontweight="bold")
    ax.grid(axis="x", alpha=0.22)
    ax.legend(loc="upper right", frameon=True, framealpha=0.94)

    # ---------------- Panel C: 2D Peanut-Tripod 3-for-2 Local-Optimum Gadget ----------------
    ax = axes[2]
    pt = adv_df[adv_df["gadget"] == "peanut_tripod_2d"].set_index("algorithm")
    c_algs = [
        "hopper", "hopper+LS",
        "maxcov+LS", "greedySC", "greedySC+LS",
        "CLUSTERFUCKS-AM", "CLUSTERFUCKS-L", "centroid+LS", "CLUSTERFUCKS-W+LS",
    ]
    vals = [pt.loc[a, "ratio_to_opt"] for a in c_algs]
    swaps = [int(pt.loc[a, "swaps"]) for a in c_algs]
    bar_colors = []
    for a, v in zip(c_algs, vals):
        if a in ("CLUSTERFUCKS-W+LS", "centroid+LS", "maxcov+LS"):
            bar_colors.append("#dc2626")
        elif v <= 1.001:
            bar_colors.append("#059669")
        else:
            bar_colors.append("#64748b")

    yc = np.arange(len(c_algs))
    bars = ax.barh(yc, vals, color=bar_colors, height=0.64, edgecolor="#1f2937", linewidth=0.5)
    ax.axvline(1.0, color="#059669", ls="--", lw=1.0, alpha=0.8)
    ax.axvline(1.5, color="#dc2626", ls=":", lw=1.2, alpha=0.9)
    for bar, a, v, sw in zip(bars, c_algs, vals, swaps):
        is_ls = "+LS" in a
        lbl = f"{v:.2f}x ({sw} sw)" if is_ls else f"{v:.2f}x (raw)"
        ax.text(v + 0.04, bar.get_y() + bar.get_height() / 2.0, lbl,
                va="center", ha="left", fontsize=7.2,
                color="#991b1b" if (is_ls and v >= 1.49 and sw == 0) else "#1f2937",
                fontweight="bold" if (is_ls and v >= 1.49 and sw == 0) else "normal")
    ax.set_yticks(yc)
    ax.set_yticklabels(c_algs)
    ax.set_xlim(0.0, 3.15)
    ax.set_xlabel("Center count / exact OPT (OPT = 40)")
    ax.set_title("C. 2D Peanut-Tripod (MIS+LS Stuck vs. AM & greedySC+LS)", fontweight="bold")
    ax.grid(axis="x", alpha=0.22)

    fig.tight_layout()
    out_dir = Path("results/plots")
    out_dir.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(out_dir / f"ls_controls_and_3for2.{ext}", dpi=220, bbox_inches="tight")
    plt.close(fig)
    print("Saved results/plots/ls_controls_and_3for2.{png,pdf}")


if __name__ == "__main__":
    main()
