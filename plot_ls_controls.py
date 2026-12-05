"""Publication figure: Causal Initialization vs. 2-for-1 Local Search Controls
+ 2D Peanut-Tripod Champion Adversary (results/plots/ls_controls_and_3for2.{png,pdf}).
"""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from plot_labels import color

plt.rcParams.update({
    "font.size": 7.6,
    "axes.titlesize": 8.2,
    "axes.labelsize": 7.5,
    "xtick.labelsize": 7.1,
    "ytick.labelsize": 7.2,
    "legend.fontsize": 6.9,
    "axes.spines.top": False,
    "axes.spines.right": False,
})

# Sorted monotonically by exact-OPT +LS ratio (worst at bottom, best at top)
BASE_ORDER = [
    "hopper",
    "random",
    "CLUSTERFUCKS-L",
    "maxcov",
    "CLUSTERFUCKS-AM",
    "greedySC",
    "centroid",
    "CLUSTERFUCKS-W",
]

SHORT_LABEL = {
    "hopper": "Hopper",
    "hopper+LS": "Hopper+LS",
    "random": "random",
    "maxcov": "maxcov",
    "maxcov+LS": "maxcov+LS",
    "greedySC": "greedySC",
    "greedySC+LS": "greedySC+LS",
    "centroid": "centroid",
    "centroid+LS": "centroid+LS",
    "CLUSTERFUCKS-L": "L",
    "CLUSTERFUCKS-AM": "AM",
    "CLUSTERFUCKS-W": "W",
    "CLUSTERFUCKS-W+LS": "W+LS",
}

COLORS_RAW = color("Uniform")
COLORS_LS = color("centroid")
COLORS_HARD_RAW = color("CLUSTERFUCKS-W11")
COLORS_HARD_LS = color("Hopper+LS")
COLORS_TSP_LS = color("CLUSTERFUCKS-W")


def main():
    lp_df = pd.read_csv("results/paper/ls_controls_lp.csv")
    tsp_df = pd.read_csv("results/paper/ls_controls_tsplib.csv")
    adv_df = pd.read_csv("results/paper/ls_3for2_adversary.csv")

    lp_df["solved"] = lp_df["opt"] > 0
    lp_df["ratio_to_lp"] = lp_df["centers"] / lp_df["lp"]
    lp_df["ratio_to_opt"] = np.where(lp_df["solved"], lp_df["centers"] / lp_df["opt"], np.nan)

    # Drawn at exact 7.0in (= text width on 0.75in margins) with compact height and unified 3-panel row alignment
    fig = plt.figure(figsize=(7.0, 2.82), layout="constrained")
    fig.get_layout_engine().set(w_pad=0.06, h_pad=0.05, wspace=0.07)
    gs = fig.add_gridspec(1, 3, width_ratios=[1.22, 1.04, 1.18])
    ax0 = fig.add_subplot(gs[0, 0])
    ax1 = fig.add_subplot(gs[0, 1], sharey=ax0)
    ax2 = fig.add_subplot(gs[0, 2], sharey=ax0)

    # Subtle alternating row bands across all three panels so every algorithm tracks horizontally at a glance
    for idx in range(len(BASE_ORDER)):
        if idx % 2 == 1:
            for ax in (ax0, ax1, ax2):
                ax.axhspan(idx - 0.46, idx + 0.46, color="#f1f5f9", zorder=0, lw=0)

    def row_halo(idx):
        return dict(boxstyle="round,pad=0.06", fc="#f1f5f9" if idx % 2 == 1 else "white", ec="none", alpha=0.95)

    halo = dict(boxstyle="round,pad=0.05", fc="white", ec="none", alpha=0.92)

    # ---------------- Panel A: 202 Exact-OPT Instances (Raw -> +LS) ----------------
    sol = lp_df[lp_df["solved"]].groupby("algorithm")["ratio_to_opt"].mean()

    y = np.arange(len(BASE_ORDER))
    ax0.axvline(1.0, color="#475569", ls="--", lw=0.9, alpha=0.65, zorder=1)
    ax0.axvline(sol["CLUSTERFUCKS-W"], color=COLORS_TSP_LS, ls=":", lw=1.05, alpha=0.85, zorder=1)

    for idx, base in enumerate(BASE_ORDER):
        r_sol, l_sol = sol[base], sol[base + "+LS"]
        rh = row_halo(idx)
        ax0.plot([l_sol, r_sol], [idx, idx], color="#93c5fd", lw=2.3, zorder=2)
        ax0.scatter([r_sol], [idx], color=COLORS_RAW, edgecolor="#475569", linewidth=0.5, s=26, zorder=3,
                    label="Raw cover" if idx == 0 else None)
        ax0.scatter([l_sol], [idx], color=COLORS_LS, s=32, zorder=4,
                    label="After +LS (2-for-1)" if idx == 0 else None)
        ax0.text(l_sol - 0.032, idx, f"{l_sol:.3f}", va="center", ha="right",
                 fontsize=7.0, color=COLORS_LS, fontweight="bold", zorder=5, bbox=rh)
        if abs(r_sol - l_sol) > 0.06:
            ax0.text(r_sol + 0.032, idx, f"{r_sol:.2f}", va="center", ha="left",
                     fontsize=6.7, color="#475569", zorder=5, bbox=rh)

    ax0.text(sol["CLUSTERFUCKS-W"] + 0.025, -0.78, "raw W (1.109)", fontsize=6.7,
             color="#00543D", va="center", ha="left", zorder=5, bbox=halo)
    ax0.set_yticks(y)
    ax0.set_yticklabels([SHORT_LABEL[b] for b in BASE_ORDER], fontsize=7.5, fontweight="bold")
    ax0.set_ylim(-1.05, 7.60)
    ax0.set_xlim(0.75, 1.82)
    ax0.set_xticks([1.0, 1.25, 1.5, 1.75])
    ax0.set_xlabel("Mean centers / OPT")
    ax0.set_title("A. Small Suite (202 Exact)", fontweight="bold", pad=5)
    ax0.grid(axis="x", alpha=0.22, zorder=0)

    # ---------------- Panel B: 4 Held-Out TSPLIB Sets (same aligned rows) ----------------
    hop = tsp_df[tsp_df["algorithm"] == "hopper"][["dataset", "d", "centers"]].rename(columns={"centers": "hop_c"})
    tm = tsp_df.merge(hop, on=["dataset", "d"])
    tm["vs_hop"] = tm["centers"] / tm["hop_c"]
    tsum = tm.groupby("algorithm")["vs_hop"].mean()

    ax1.axvline(1.0, color="#64748b", ls="--", lw=0.9, alpha=0.65, zorder=1)
    for idx, base in enumerate(BASE_ORDER):
        rv, lv = tsum[base], tsum[base + "+LS"]
        rh = row_halo(idx)
        ax1.plot([lv, rv], [idx, idx], color="#93c5fd", lw=2.3, zorder=2)
        ax1.scatter([rv], [idx], color=COLORS_RAW, edgecolor="#475569", linewidth=0.5, s=26, zorder=3)
        ax1.scatter([lv], [idx], color=COLORS_LS, s=32, zorder=4)
        ax1.text(lv - 0.026, idx, f"{lv:.3f}", va="center", ha="right",
                 fontsize=7.0, color=COLORS_LS, fontweight="bold", zorder=5, bbox=rh)
        if abs(rv - lv) > 0.04:
            ax1.text(rv + 0.026, idx, f"{rv:.2f}", va="center", ha="left",
                     fontsize=6.7, color="#475569", zorder=5, bbox=rh)

    plt.setp(ax1.get_yticklabels(), visible=False)
    ax1.set_xlim(0.45, 1.24)
    ax1.set_xticks([0.6, 0.8, 1.0, 1.2])
    ax1.set_xlabel("Mean centers / Hopper")
    ax1.set_title("B. Held-Out TSPLIB (12 pairs)", fontweight="bold", pad=5)
    ax1.grid(axis="x", alpha=0.22, zorder=0)

    # ---------------- Panel C: 2D Peanut-Tripod (same aligned rows, Raw -> +LS) ----------------
    pt = adv_df[adv_df["gadget"] == "peanut_tripod_2d"].set_index("algorithm")

    ax2.axvline(1.0, color=COLORS_TSP_LS, ls="--", lw=0.9, alpha=0.75, zorder=1)
    ax2.axvline(1.5, color=COLORS_HARD_LS, ls=":", lw=1.05, alpha=0.80, zorder=1)
    stuck_labeled = False
    for idx, base in enumerate(BASE_ORDER):
        rh = row_halo(idx)
        if base not in pt.index or (base + "+LS") not in pt.index:
            ax2.text(1.50, idx, "not run", va="center", ha="center",
                     fontsize=6.5, color="#94a3b8", style="italic", zorder=4, bbox=rh)
            continue
        rv = float(pt.loc[base, "ratio_to_opt"])
        lv = float(pt.loc[base + "+LS", "ratio_to_opt"])
        sw = int(pt.loc[base + "+LS", "swaps"])
        stuck = lv >= 1.49 and sw == 0

        if stuck:
            ax2.scatter([lv], [idx], color=COLORS_HARD_LS, marker="D", s=34, zorder=5,
                        label="Stuck in +LS (0 swaps)" if not stuck_labeled else None)
            stuck_labeled = True
            ax2.text(lv + 0.09, idx, "1.50x (0 sw)", va="center", ha="left",
                     fontsize=6.9, color=COLORS_HARD_LS, fontweight="bold", zorder=6, bbox=rh)
        elif abs(rv - lv) < 1e-6:
            ax2.scatter([lv], [idx], color=COLORS_LS, s=32, zorder=4)
            ax2.text(lv + 0.09, idx, "1.00x (raw)", va="center", ha="left",
                     fontsize=6.8, color="#1e3a8a", zorder=6, bbox=rh)
        else:
            ax2.plot([lv, rv], [idx, idx], color="#93c5fd", lw=2.3, zorder=2)
            ax2.scatter([rv], [idx], color=COLORS_RAW, edgecolor="#475569", linewidth=0.5, s=26, zorder=3)
            ax2.scatter([lv], [idx], color=COLORS_LS, s=32, zorder=4)
            ax2.text(rv + 0.09, idx, f"{rv:.2f}→1.00 ({sw} sw)", va="center", ha="left",
                     fontsize=6.7, color="#334155", zorder=6, bbox=rh)

    plt.setp(ax2.get_yticklabels(), visible=False)
    ax2.set_xlim(0.75, 4.05)
    ax2.set_xticks([1.0, 1.5, 2.0, 2.5, 3.0])
    ax2.set_xlabel("Centers / OPT (OPT = 40)")
    ax2.set_title("C. Peanut-Tripod Trap", fontweight="bold", pad=5)
    ax2.grid(axis="x", alpha=0.22, zorder=0)

    # Single unified legend across the bottom so zero boxes block data in any panel
    h0, l0 = ax0.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    fig.legend(h0 + h2, l0 + l2, loc="outside lower center", ncol=3,
               frameon=True, framealpha=0.96, edgecolor="#cbd5e1",
               fontsize=7.0, handletextpad=0.35, columnspacing=1.2, borderpad=0.32)

    out_dir = Path("results/plots")
    out_dir.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(out_dir / f"ls_controls_and_3for2.{ext}", dpi=240 if ext == "png" else None)
    plt.close(fig)
    print("Saved results/plots/ls_controls_and_3for2.{png,pdf}")


if __name__ == "__main__":
    main()
