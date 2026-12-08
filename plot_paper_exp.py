"""Plot publication figures from saved paper experiment results."""
from pathlib import Path
import argparse
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
import numpy as np
import pandas as pd
from plot_labels import algorithm_legend, plot_algorithm, scatter_algorithm
from plot_labels import HOPPER_GONZALEZ, algorithm_order, color, display_name, line_style_kwargs, read_csv, AM, AM_BIO

PLOTS = Path("results/plots")
PLOTS.mkdir(parents=True, exist_ok=True)
PAPER = Path("results/paper")

KERSHNER = 2.0 / (3.0 * np.sqrt(3.0))  # 0.384900179...

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.edgecolor": "#334155",
    "axes.linewidth": 0.9,
    "xtick.color": "#334155",
    "ytick.color": "#334155",
    "grid.color": "#cbd5e1",
    "grid.linestyle": "--",
    "grid.linewidth": 0.65,
    "grid.alpha": 0.55,
    "legend.frameon": True,
    "legend.facecolor": "white",
    "legend.edgecolor": "#cbd5e1",
    "legend.framealpha": 0.95,
    "savefig.facecolor": "white",
})

def save_fig(fig, stem):
    for ext in ("png", "pdf"):
        fig.savefig(PLOTS / f"{stem}.{ext}", dpi=200, bbox_inches="tight")
    plt.close(fig)


def plot_untouched_and_ls():
    """Hero figure: Exact OPT/LP gap closure + Untouched TSPLIB Pareto frontier."""
    fls = read_csv(PAPER / "local_search_lp.csv")
    fuv = read_csv(PAPER / "untouched_validation.csv")

    fig, axes = plt.subplots(1, 2, figsize=(14.0, 5.1), constrained_layout=True)

    # Panel A: Gap to Exact ILP OPT (202 solved) and LP lower bound (237 total)
    ax = axes[0]
    order = [
        ("hopper", color("Hopper"), False),
        ("hopper-best4", color("hopper-best4"), False),
        ("maxcov", color("Max Coverage"), False),
        ("CLUSTERFUCKS-L", color("CLUSTERFUCKS-L"), True),
        ("centroid", color("centroid"), True),
        ("CLUSTERFUCKS-W", color("CLUSTERFUCKS-W"), True),
        ("centroid+LS", color("centroid+LS"), True),
        ("CLUSTERFUCKS-W+LS", color("CLUSTERFUCKS-W+LS"), True),
        ("CLUSTERFUCKS-W-best4+LS", color("CLUSTERFUCKS-W-best4+LS"), True),
    ]
    n_lp = fls.groupby(["dataset", "n", "seed", "d"]).ngroups
    fls_opt = fls[fls["opt"].notna() & (fls["opt"] > 0)]
    n_opt = fls_opt.groupby(["dataset", "n", "seed", "d"]).ngroups
    lp_means = fls.groupby("algorithm")["lp_ratio"].mean()
    opt_means = fls_opt.groupby("algorithm")["opt_ratio"].mean()
    ms_means = fls.groupby("algorithm")["ms"].mean()

    y = np.arange(len(order))
    opt_vals = [opt_means[a] for a, _, _ in order]
    lp_vals = [lp_means[a] for a, _, _ in order]
    colors = [c for _, c, _ in order]

    ax.axhspan(2.5, len(order) - 0.45, color="#f0fdfa", alpha=0.55, zorder=0)
    ax.axhline(2.5, color="#94a3b8", linestyle="--", linewidth=0.9, zorder=1)
    ax.text(2.04, 2.38, "Baselines ↑", ha="right", va="bottom", fontsize=7.6, color="#64748b", style="italic")
    ax.text(2.04, 2.64, "Our methods ↓", ha="right", va="top", fontsize=7.8, color="#0f766e", fontweight="bold")

    ax.barh(y, [v - 1.0 for v in opt_vals], left=1.0, height=0.58,
            color=colors, alpha=0.90, edgecolor="none", zorder=3,
            label=f"Mean centers / Exact ILP OPT ({n_opt} instances)")
    ax.scatter(lp_vals, y, marker="D", s=34, color="#0f172a", zorder=5,
               edgecolor="white", linewidth=0.6,
               label=f"Mean centers / Fractional LP ({n_lp} instances)")
    ax.axvline(1.0, color="#0f172a", linewidth=1.2, zorder=4)

    for i, (alg, _, is_ours) in enumerate(order):
        o = opt_vals[i]
        l = lp_vals[i]
        t = ms_means[alg]
        tag = f"{o:.3f}× OPT ({l:.3f}× LP, {t:.2f} ms)"
        ax.text(max(o, l) + 0.014, i, tag, va="center", fontsize=7.4,
                color="#0f172a" if is_ours else "#475569",
                fontweight="bold" if "+LS" in alg else "normal")

    ax.set_yticks(y, [display_name(a) for a, _, _ in order], fontsize=8.3)
    for tick, (_, _, is_ours) in zip(ax.get_yticklabels(), order):
        tick.set_color("#0f172a" if is_ours else "#64748b")
        if is_ours:
            tick.set_fontweight("bold")
    ax.invert_yaxis()
    ax.set_xlim(0.99, 2.06)
    ax.set_xlabel("Approximation ratio (1.00 = exact OPT, lower is better)")
    ax.set_title("(a) OPT / LP gap closure")
    ax.grid(axis="x")
    algorithm_legend(ax, *ax.get_legend_handles_labels(), fontsize=7.4, loc="lower right")

    # Panel B: Untouched TSPLIB Pareto frontier (winning quadrant clearly shaded)
    ax = axes[1]
    hop = fuv[fuv.algorithm == "hopper"].set_index(["dataset", "d"])["centers"]
    fuv = fuv.copy()
    fuv["ratio_hopper"] = fuv.apply(lambda r: r["centers"] / hop.loc[(r["dataset"], r["d"])], axis=1)
    agg = fuv.groupby("algorithm").agg(
        ratio=("ratio_hopper", "mean"),
        ms=("median_ms", "mean"),
    )

    ordered = agg.sort_values("ms")
    frontier_algs = []
    best_r = float("inf")
    for alg, row in ordered.iterrows():
        if row["ratio"] < best_r - 1e-12:
            frontier_algs.append(alg)
            best_r = row["ratio"]

    hop_ms = agg.loc["hopper", "ms"]
    c_spd = hop_ms / agg.loc["centroid", "ms"]
    c_red = 100.0 * (1.0 - agg.loc["centroid", "ratio"])
    cls_spd = hop_ms / agg.loc["centroid+LS", "ms"]
    cls_red = 100.0 * (1.0 - agg.loc["centroid+LS", "ratio"])
    wls_red = 100.0 * (1.0 - agg.loc["CLUSTERFUCKS-W+LS", "ratio"])

    ax.fill_between([0.14, hop_ms], 0.625, 1.0, color="#f0fdfa", alpha=0.80, zorder=0)
    ax.axvline(hop_ms, color="#94a3b8", linestyle=":", linewidth=1.1, zorder=1)
    ax.axhline(1.0, color="#94a3b8", linestyle=":", linewidth=1.1, zorder=1)
    ax.text(0.16, 0.965, "Faster & fewer centers\nthan Hopper (ours dominate)",
            fontsize=7.7, color="#0f766e", fontweight="bold", va="top")

    specs = [
        # Baselines (gray)
        ("random", "Random (baseline)", (6, 4), False),
        ("hopper", "Hopper (baseline, 1.00×)", (-8, 8), False),
        ("hopper-best4", "Hopper-best4 (baseline)", (6, 4), False),
        ("maxcov", "Max Coverage (baseline)", (-98, -14), False),
        # Ours (bold colors)
        ("CLUSTERFUCKS-L", "CLUSTERFUCKS-L (ours, BLMS-style)", (8, -3), True),
        ("centroid", f"centroid (ours)\n{c_spd:.1f}× faster, −{c_red:.1f}%", (-34, -32), True),
        ("centroid+LS", f"centroid + LS (ours)\n{cls_spd:.1f}× faster, −{cls_red:.1f}%", (-88, -26), True),
        ("centroid-best4", "centroid-best4 (ours)", (7, 4), True),
        ("CLUSTERFUCKS-W", "CLUSTERFUCKS-W (ours)", (-38, 8), True),
        ("CLUSTERFUCKS-W+LS", f"CLUSTERFUCKS-W + LS (ours, −{wls_red:.1f}%)", (9, -4), True),
        ("CLUSTERFUCKS-W-best4", "CLUSTERFUCKS-W-best4 (ours)", (8, -3), True),
    ]

    fx = [agg.loc[a, "ms"] for a in frontier_algs]
    fy = [agg.loc[a, "ratio"] for a in frontier_algs]
    ax.plot(fx, fy, color="#0f766e", linestyle="--", linewidth=1.7, alpha=0.72, zorder=2,
            label="Pareto frontier (lower-left is better)")

    for alg, lbl, (dx, dy), is_ours in specs:
        if alg not in agg.index:
            continue
        xval, yval = agg.loc[alg, "ms"], agg.loc[alg, "ratio"]
        scatter_algorithm(ax, xval, yval, alg, label="_nolegend_", zorder=5 if is_ours else 3)
        weight = "bold" if alg in ("centroid", "centroid+LS", "CLUSTERFUCKS-W+LS") else "normal"
        ax.annotate(lbl, (xval, yval), xytext=(dx, dy), textcoords="offset points",
                    fontsize=7.4, color="#0f172a" if is_ours else "#64748b",
                    fontweight=weight)

    ax.set_xscale("log")
    ax.set_xlim(0.14, 240)
    ax.set_ylim(0.625, 1.07)
    ax.set_xlabel("Mean median runtime (ms, log scale)")
    ax.set_ylabel("Mean centers / Hopper (lower is better)")
    ax.set_title("(b) Untouched TSPLIB (4 datasets)")
    ax.grid(True, which="major")
    algorithm_legend(ax, *ax.get_legend_handles_labels(), fontsize=7.6, loc="lower right")

    save_fig(fig, "untouched_and_ls")


def plot_kershner_and_packing():
    df = read_csv(PAPER / "kershner_packing.csv")
    fig, axes = plt.subplots(1, 3, figsize=(14.8, 4.6), constrained_layout=True)

    # Panel A: Finite-sample covering density vs n (d = 0.03) + uniform CLUSTERFUCKS-W / centroid density crossover
    ax = axes[0]
    sub = df[np.isclose(df.d, 0.03)]
    order = [
        ("random", 1.5),
        ("hopper", 1.8),
        ("maxcov", 1.7),
        ("CLUSTERFUCKS-L", 2.0),
        ("CLUSTERFUCKS-W", 2.2),
        ("centroid", 2.3),
        ("centroid+LS", 2.0),
        ("CLUSTERFUCKS-W+LS", 2.0),
    ]
    for alg, lw in order:
        g = sub[sub.algorithm == alg].groupby("n")["kd2"].mean()
        if g.empty:
            continue
        plot_algorithm(ax, g.index, g.values, alg, linewidth=lw, label=display_name(alg))
    ax.axhline(KERSHNER, color="#0f172a", linestyle="--", linewidth=1.3,
               label=f"Continuum Kershner = {KERSHNER:.3f}")
    ax.axhspan(0.35, KERSHNER, color="#e2e8f0", alpha=0.55)
    ax.text(11200, 0.363, "Continuum Kershner reference (finite-sample density rises with n)",
            fontsize=6.6, color="#475569", style="italic")

    h300_k = sub[(sub.algorithm == "hopper") & (sub.n == 300000)]["kd2"].mean()
    c300_k = sub[(sub.algorithm == "centroid") & (sub.n == 300000)]["kd2"].mean()
    pct_tighter = 100.0 * (1.0 - c300_k / h300_k)
    ax.annotate("", xy=(296000, c300_k + 0.002), xytext=(296000, h300_k - 0.002),
                arrowprops=dict(arrowstyle="<->", color="#0f766e", lw=1.4))
    ax.text(274000, 0.556, f"centroid:\n−{pct_tighter:.0f}% vs Hopper",
            ha="right", va="center", fontsize=7.2, color="#0f766e", fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.22", facecolor="#f0fdfa", edgecolor="#99f6e4"))

    ax.annotate("Uniform density flip:\nCLUSTERFUCKS-W wins at 10k;\ncentroid wins at 300k",
                xy=(100000, 0.481), xytext=(45000, 0.405),
                arrowprops=dict(arrowstyle="->", color=color("CLUSTERFUCKS-W"), lw=1.1),
                fontsize=6.6, color="#7c2d12",
                bbox=dict(boxstyle="round,pad=0.22", facecolor="#fff7ed", edgecolor="#fed7aa"))

    ax.set_xscale("log")
    ax.set_xticks([10000, 30000, 100000, 300000], ["10k", "30k", "100k", "300k"])
    ax.minorticks_off()
    ax.set_xlabel("Uniform points n (d = 0.03)")
    ax.set_ylabel("Finite-sample covering density k · d²")
    ax.set_title("(a) Covering density")
    ax.set_ylim(0.355, 0.88)
    ax.grid(True)
    algorithm_legend(ax, *ax.get_legend_handles_labels(), fontsize=6.1, ncol=2, loc="upper left")

    # Panel B: Theorem 2 distinct triggering centers per occupied cell vs density n*d^2
    ax = axes[1]
    dfv = df[df["max_cell_visits"].notna()].copy()
    dfv["nd2"] = dfv.n * dfv.d * dfv.d
    for alg in ("centroid", "CLUSTERFUCKS-W", "CLUSTERFUCKS-L"):
        g_max = dfv[dfv.algorithm == alg].groupby("nd2")["max_cell_visits"].max()
        g_mean = dfv[dfv.algorithm == alg].groupby("nd2")["mean_cell_visits"].mean()
        plot_algorithm(ax, g_max.index, g_max.values, alg, linewidth=2.1, label=f"{display_name(alg)} (max)")
        if alg != "CLUSTERFUCKS-L":
            style = line_style_kwargs(alg)
            style["linestyle"] = "--"  # Mean versus maximum.
            ax.plot(g_mean.index, g_mean.values, linewidth=1.3, alpha=0.75,
                    label=f"{display_name(alg)} (mean)", **style)
    ax.axhline(196, color="#0f172a", linestyle=":", linewidth=1.6,
               label="Theorem 2: centroid/W ≤ 196")
    ax.axhline(100, color=color("CLUSTERFUCKS-L"), linestyle=":", linewidth=1.5,
               label="Theorem 2: CLUSTERFUCKS-L ≤ 100")
    obs_max = int(dfv[dfv.algorithm.isin(["centroid", "CLUSTERFUCKS-W"])]["max_cell_visits"].max())
    dens_ratio = dfv["nd2"].max() / dfv["nd2"].min()
    ax.annotate(f"O(1) triggering centers per cell:\ncentroid/W max ≤ {obs_max} ({196.0 / obs_max:.1f}× below 196)\nL max ≤ 11 (9.1× below 100, {dens_ratio:.0f}× density)",
                xy=(90, obs_max + 2), xytext=(2.2, 60),
                arrowprops=dict(arrowstyle="->", color="#0f766e", lw=1.2),
                fontsize=6.8, color="#0f172a",
                bbox=dict(boxstyle="round,pad=0.28", facecolor="#f0fdfa", edgecolor="#99f6e4"))
    ax.set_xscale("log")
    ax.set_xlabel("Expected points per cell (n · d²)")
    ax.set_ylabel("Distinct triggering centers per occupied cell")
    ax.set_title("(b) Cell visits vs density")
    ax.set_ylim(0, 215)
    ax.grid(True)
    algorithm_legend(ax, *ax.get_legend_handles_labels(), fontsize=6.0, loc="upper right", bbox_to_anchor=(0.99, 0.90))

    # Panel C: Runtime vs k at fixed n = 300k (direct test of Theorem 2 k-independence + Hash vs TreeGrid)
    ax = axes[2]
    s300 = df[df.n == 300000].copy()
    for alg in ("hopper", "CLUSTERFUCKS-W-tree", "CLUSTERFUCKS-W", "centroid-tree", "centroid", "CLUSTERFUCKS-L"):
        g = s300[s300.algorithm == alg].sort_values("centers")
        if g.empty:
            continue
        plot_algorithm(ax, g["centers"], g["median_ms"], alg, linewidth=2.0, label=display_name(alg))
    c_hi = s300[(s300.algorithm == "centroid") & np.isclose(s300.d, 0.015)].iloc[0]
    h_hi = s300[(s300.algorithm == "hopper") & np.isclose(s300.d, 0.015)].iloc[0]
    ax.annotate(f"Flat in k (Theorem 2):\n{h_hi.median_ms / c_hi.median_ms:.1f}× faster than Hopper\nat d = 0.015",
                xy=(c_hi.centers, c_hi.median_ms), xytext=(170, 42.0),
                arrowprops=dict(arrowstyle="->", color="#0f766e", lw=1.2),
                fontsize=7.3, color="#0f766e", fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.28", facecolor="#f0fdfa", edgecolor="#99f6e4"))
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xticks([200, 500, 1000, 2000], ["200", "500", "1,000", "2,000"])
    ax.set_yticks([20, 30, 50, 100, 200], ["20", "30", "50", "100", "200"])
    ax.minorticks_off()
    ax.set_xlim(130, 3400)
    ax.set_ylim(16, 360)
    ax.set_xlabel("Centers k at fixed n = 300k (d = 0.06 → 0.015)")
    ax.set_ylabel("Median runtime (ms, log scale)")
    ax.set_title("(c) k-independence & TreeGrid (n = 300k)")
    ax.grid(True, which="major")
    algorithm_legend(ax, *ax.get_legend_handles_labels(), fontsize=6.5, ncol=2, loc="upper left")

    save_fig(fig, "kershner_packing")


def plot_phase_and_hopper():
    fp = read_csv(PAPER / "phase_breakdown.csv")
    fh = read_csv(PAPER / "hopper_overhead.csv")

    fig, axes = plt.subplots(1, 3, figsize=(15.4, 4.7), constrained_layout=True)

    # Panel A: Mutually exclusive phase breakdown (our sweep family)
    ax = axes[0]
    sub = fp[(fp.dataset == "uniform100k") & np.isclose(fp.d, 0.06)].copy()
    algs = ["CLUSTERFUCKS-L-grid", "centroid-hash", "centroid-tree", "centroid-strip",
            "CLUSTERFUCKS-W-hash", "CLUSTERFUCKS-W-tree"]
    labels = [display_name(a) for a in algs]
    sub = sub.set_index("algorithm").loc[algs]
    y_pos = np.arange(len(algs))
    phases = [
        ("sort_ms", "#475569", "Sort (O(n log n))"),
        ("grid_build_ms", "#0284c7", "Grid build"),
        ("enum_ms", "#0f766e", "Enumerate / gather"),
        ("score_ms", "#ea580c", "Candidate scoring"),
        ("mark_ms", "#be123c", "Mark covered"),
    ]
    left = np.zeros(len(algs))
    for col, shade, lbl in phases:
        vals = sub[col].to_numpy()
        ax.barh(y_pos, vals, left=left, color=shade, label=lbl, height=0.60, edgecolor="white", linewidth=0.5)
        left += vals
    for i, alg in enumerate(algs):
        psum = sub.loc[alg, "phase_sum_ms"]
        clean = sub.loc[alg, "clean_ms"]
        dpt = sub.loc[alg, "dists_per_pt"]
        ax.text(left[i] + 0.32, i, f"{psum:.1f} ms ({dpt:.1f} e/pt)",
                va="center", fontsize=7.2, color="#1e293b",
                fontweight="bold" if alg == "centroid-hash" else "normal")
    c_sort_pct = 100.0 * sub.loc["centroid-hash", "sort_ms"] / sub.loc["centroid-hash", "phase_sum_ms"]
    ax.text(left.max() * 1.40, 2.55, f"centroid sort = {c_sort_pct:.0f}% at d=0.06\n(44–54% at d=0.015)",
            ha="right", va="center", fontsize=7.2, color="#0f766e", fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.26", facecolor="#f0fdfa", edgecolor="#99f6e4"))
    ax.set_yticks(y_pos, labels, fontsize=7.9)
    ax.invert_yaxis()
    ax.set_xlabel("Phase sum (ms, uniform 100k, d = 0.06)")
    ax.set_title("(a) Sweep phase breakdown")
    ax.set_xlim(0, left.max() * 1.44)
    ax.grid(axis="x")
    algorithm_legend(ax, *ax.get_legend_handles_labels(), fontsize=7.0, loc="upper right")

    # Shared helper for Panels B (d = 0.06) and C (d = 0.015)
    datasets = ["uniform100k", "pla85900", "pbmc68k_tsne", "zheng68k_tsne"]
    short_ds = ["unif100k", "pla85900", "pbmc68k", "zheng68k"]
    x = np.arange(len(datasets))
    w = 0.25

    # Panel B: d = 0.06 (moderate k ~ 120-189)
    ax = axes[1]
    subh = fh[np.isclose(fh.d, 0.06)].copy()
    for idx, alg in enumerate(("farthest-scan", "farthest-grid", "hopper")):
        rows = subh[subh.algorithm == alg].set_index("dataset").loc[datasets]
        bars = ax.bar(x + (idx - 1) * w, rows["clean_ms"].to_numpy(), width=w, color=color(alg),
                      label=display_name(alg), edgecolor="white", linewidth=0.5)
        for b, dpt, mv in zip(bars, rows["dists_per_pt"], rows["heap_pops_per_pt"]):
            note = f"{dpt:.0f}e" if alg == "farthest-scan" else f"{dpt:.0f}e\n{mv:.1f}p"
            ax.text(b.get_x() + b.get_width() / 2, b.get_height() + 0.55, note,
                    ha="center", va="bottom", fontsize=6.4, color="#1e293b")
    subc = fp[(fp.algorithm == "centroid-hash") & np.isclose(fp.d, 0.06)].set_index("dataset").loc[datasets]
    plot_algorithm(ax, x, subc["clean_ms"].to_numpy(), "centroid-hash", linewidth=2.2, zorder=6, label=display_name("centroid-hash"))
    for xi, val in zip(x, subc["clean_ms"].to_numpy()):
        ax.text(xi, val - 1.5 if val > 5 else val + 1.1, f"{val:.1f}", ha="center",
                va="top" if val > 5 else "bottom", fontsize=7.0, color="#0f766e", fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.14", facecolor="white", edgecolor="#99f6e4", alpha=0.92))
    ax.set_xticks(x, short_ds, fontsize=8.3)
    ax.set_xlabel("e = dist evals/pt, p = heap pops/pt")
    ax.set_ylabel("Median runtime (ms, d = 0.06)")
    ax.set_title("(b) Moderate k (d = 0.06)")
    ax.set_ylim(0, subh["clean_ms"].max() * 1.42)
    ax.grid(axis="y")
    algorithm_legend(ax, *ax.get_legend_handles_labels(), fontsize=6.7, loc="upper right")

    # Panel C: d = 0.015 (large k ~ 1,388-2,750, log scale)
    ax = axes[2]
    subh2 = fh[np.isclose(fh.d, 0.015)].copy()
    for idx, alg in enumerate(("farthest-scan", "farthest-grid", "hopper")):
        rows = subh2[subh2.algorithm == alg].set_index("dataset").loc[datasets]
        bars = ax.bar(x + (idx - 1) * w, rows["clean_ms"].to_numpy(), width=w, color=color(alg),
                      label=display_name(alg), edgecolor="white", linewidth=0.5)
        for b, dpt in zip(bars, rows["dists_per_pt"]):
            lbl_d = f"{dpt/1000:.1f}ke" if dpt >= 1000 else f"{dpt:.0f}e"
            ax.text(b.get_x() + b.get_width() / 2, b.get_height() * 1.08, lbl_d,
                    ha="center", va="bottom", fontsize=6.4, color="#1e293b")
    subc2 = fp[(fp.algorithm == "centroid-hash") & np.isclose(fp.d, 0.015)].set_index("dataset").loc[datasets]
    plot_algorithm(ax, x, subc2["clean_ms"].to_numpy(), "centroid-hash", linewidth=2.2, zorder=6, label=display_name("centroid-hash"))
    for xi, val in zip(x, subc2["clean_ms"].to_numpy()):
        ax.text(xi, val * 0.72, f"{val:.1f}", ha="center", va="top",
                fontsize=7.0, color="#0f766e", fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.14", facecolor="white", edgecolor="#99f6e4", alpha=0.92))
    ax.text(3.38, 620, "centroid: 4.6–9.2× faster\nthan Hopper across all\n8 (dataset, d) settings",
            ha="right", va="top", fontsize=7.0, color="#0f766e", fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.25", facecolor="#f0fdfa", edgecolor="#99f6e4"))
    ax.set_yscale("log")
    ax.set_yticks([2, 5, 10, 20, 50, 100, 300], ["2", "5", "10", "20", "50", "100", "300"])
    ax.yaxis.set_minor_formatter(plt.NullFormatter())
    ax.set_ylim(1.5, 800)
    ax.set_xticks(x, short_ds, fontsize=8.3)
    ax.set_xlabel("Hopper beats scan at large k, trails grid & centroid")
    ax.set_ylabel("Median runtime (ms, log scale, d = 0.015)")
    ax.set_title("(c) Large k (d = 0.015)")
    ax.grid(axis="y", which="major")

    save_fig(fig, "phase_and_hopper")


def plot_crossover_and_selector():
    fc = read_csv(PAPER / "strip_grid_crossover.csv")
    fv = read_csv(PAPER / "vertical_adversary.csv")
    fs = read_csv(PAPER / "selector_eval.csv")

    fig, axes = plt.subplots(1, 3, figsize=(14.8, 4.5), constrained_layout=True)

    # Panel A: Output-preserving strip vs grid rotation crossover + auto selector
    ax = axes[0]
    diff = (fc.strip_ms - fc.grid_ms).to_numpy()
    angles = fc.angle_deg.to_numpy()
    cross_deg = None
    for i in range(len(diff) - 1):
        if diff[i] <= 0 < diff[i + 1]:
            t = -diff[i] / (diff[i + 1] - diff[i])
            cross_deg = angles[i] + t * (angles[i + 1] - angles[i])
            break
    y_bot = min(fc.strip_ms.min(), fc.grid_ms.min(), fc.auto_ms.min()) * 0.84
    if cross_deg is not None:
        ax.axvspan(0, cross_deg, color="#fffbeb", alpha=0.75)
        ax.axvspan(cross_deg, 90, color="#f0fdfa", alpha=0.75)
        ax.axvline(cross_deg, color="#64748b", linestyle=":", linewidth=1.1)
        ax.text(cross_deg * 0.30, y_bot * 1.07, "Strip faster", fontsize=7.6, color="#92400e", fontweight="bold")
        ax.text(min(cross_deg + 4, 68), y_bot * 1.07, "Grid faster", fontsize=7.6, color="#0f766e", fontweight="bold")
    for column, method in (("strip_ms", "centroid-strip"), ("grid_ms", "centroid-grid"),
                           ("auto_ms", "centroid-auto")):
        plot_algorithm(ax, fc.angle_deg, fc[column], method, linewidth=2, label=display_name(method))
    ax.set_yscale("log")
    ax.set_yticks([1.5, 2, 3, 5, 7], ["1.5", "2", "3", "5", "7"])
    ax.yaxis.set_minor_formatter(plt.NullFormatter())
    ax.set_ylim(y_bot, fc.strip_ms.max() * 1.22)
    ax.set_xlabel("Rotation angle of 30:1 cloud (0° = horizontal, 90° = vertical)")
    ax.set_ylabel("Median runtime (ms, identical centers)")
    ax.set_title("(a) Strip vs grid crossover")
    ax.grid(True, which="major")
    algorithm_legend(ax, *ax.get_legend_handles_labels(), fontsize=7.3, loc="upper left")

    # Panel B: Vertical-line Theta(nk) adversary vs Grid O(n log n) fix — varying k at fixed n = 20k
    ax = axes[1]
    for centers, column, method in (
        ("centers_C", "C_strip_ms", "centroid-strip"),
        ("centers_L", "L_strip_ms", "CLUSTERFUCKS-L-strip"),
        ("centers_C", "C_grid_ms", "centroid-grid"),
        ("centers_L", "L_grid_ms", "CLUSTERFUCKS-L-grid"),
    ):
        plot_algorithm(ax, fv[centers], fv[column], method, linewidth=2, label=display_name(method))
    vhi = fv.iloc[-1]
    # Placed cleanly in the open wedge below FS-L strip (5.5-20 ms) and above FS-C grid (1.1-1.4 ms)
    ax.annotate(f"Grid fix: {vhi.C_strip_ms / vhi.C_grid_ms:.0f}× faster\nat k = {int(vhi.centers_C):,} (identical centers)",
                xy=(vhi.centers_C, vhi.C_grid_ms), xytext=(155, 2.35),
                arrowprops=dict(arrowstyle="->", color="#0f766e", lw=1.2),
                fontsize=7.3, color="#0f172a", fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.28", facecolor="#f0fdfa", edgecolor="#99f6e4"))
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xticks([15, 50, 150, 500, 1000], ["15", "50", "150", "500", "1,000"])
    ax.set_yticks([1, 2, 5, 10, 20, 50], ["1", "2", "5", "10", "20", "50"])
    ax.minorticks_off()
    ax.set_xlim(10, 1400)
    ax.set_ylim(0.6, 110)
    ax.set_xlabel("Centers k on vertical line (fixed n = 20k)")
    ax.set_ylabel("Median runtime (ms)")
    ax.set_title("(b) Vertical-line Θ(nk) blowup")
    ax.grid(True, which="major")
    algorithm_legend(ax, *ax.get_legend_handles_labels(), fontsize=6.7, loc="upper left")

    # Panel C: Heuristic selector evaluation across 14 geometries (counterbalanced timings)
    ax = axes[2]
    fs_s = fs.sort_values("strip_ms")
    y = np.arange(len(fs_s))
    ratio_strip = fs_s.strip_ms / fs_s.oracle_ms
    ratio_grid = fs_s.grid_ms / fs_s.oracle_ms
    ratio_auto = fs_s.auto_ms / fs_s.oracle_ms
    max_s = (ratio_strip.max() - 1.0) * 100.0
    max_g = (ratio_grid.max() - 1.0) * 100.0
    max_a = (ratio_auto.max() - 1.0) * 100.0
    ax.axvline(1.0, color="#475569", linestyle=":", linewidth=1.2)
    scatter_algorithm(ax, ratio_strip, y, "centroid-strip",
               label=f"Always strip (max +{max_s:.0f}%)", zorder=3)
    scatter_algorithm(ax, ratio_grid, y, "centroid-grid",
               label=f"Always grid (max +{max_g:.0f}%)", zorder=3)
    scatter_algorithm(ax, ratio_auto, y, "centroid-auto",
               label=f"Heuristic auto (ours, max +{max_a:.1f}%)", zorder=4)
    ax.set_xscale("log")
    ax.set_xlim(0.78, max(9.2, ratio_strip.max() * 1.25))
    ax.set_xticks([1, 2, 3, 5, 7], ["1×", "2×", "3×", "5×", "7×"])
    ax.xaxis.set_minor_formatter(plt.NullFormatter())
    ax.set_yticks(y, fs_s.instance, fontsize=7.8)
    ax.set_xlabel("Runtime / hindsight oracle (1.0 = optimal)")
    ax.set_title("(c) Backend selector (14 geometries)")
    ax.grid(axis="x", which="major")
    algorithm_legend(ax, *ax.get_legend_handles_labels(), fontsize=6.9, loc="upper right")

    save_fig(fig, "crossover_and_selector")


def plot_adversaries_and_attribution():
    fd = read_csv(PAPER / "adversary_decoy.csv")
    fw = read_csv(PAPER / "adversary_w.csv")
    ft = read_csv(PAPER / "topup_attribution.csv")
    fr = read_csv(PAPER / "rare_threshold.csv")

    fig, axes = plt.subplots(2, 2, figsize=(13.0, 8.7), constrained_layout=True)

    # Panel A: Sampled decoy sweep — Hopper gray dashed, Ours bold solid
    ax = axes[0, 0]
    for method in ("hopper", "centroid", "CLUSTERFUCKS-W", "CLUSTERFUCKS-L"):
        plot_algorithm(ax, fd.rho, fd[method] / fd["maxcov"], method, linewidth=2,
                label=display_name(method))
    ax.axhline(1.0, color="#475569", linestyle=":", linewidth=1.2)
    r_at_1 = float((fd[np.isclose(fd.rho, 1.0)]["centroid"] / fd[np.isclose(fd.rho, 1.0)]["maxcov"]).iloc[0])
    r_max = float((fd["centroid"] / fd["maxcov"]).max())
    ax.annotate(f"Sampled reversal at ρ ≥ 1.0:\ncentroid jumps to {r_at_1:.2f}×–{r_max:.1f}× OPT\nwhile CLUSTERFUCKS-W & L stay at 1.0×",
                xy=(1.0, r_at_1), xytext=(1.65, 1.55),
                arrowprops=dict(arrowstyle="->", color=color("centroid"), lw=1.2),
                fontsize=7.5, color="#0f172a",
                bbox=dict(boxstyle="round,pad=0.3", facecolor="#f0fdfa", edgecolor="#99f6e4"))
    ax.set_xlabel("Decoy lobe mass ratio ρ (fixed n = 9,000, d = 0.08)")
    ax.set_ylabel("Centers / OPT (MaxCov attains OPT)")
    ax.set_title("(a) Decoy sweep")
    ax.grid(True)
    algorithm_legend(ax, *ax.get_legend_handles_labels(), fontsize=7.3, loc="center right")

    # Panel B: Targeted adversary breaking CLUSTERFUCKS-W (all 5 curves visually legible)
    ax = axes[0, 1]
    xcol = fw["actual_ratio"] if "actual_ratio" in fw.columns else fw["bait_ratio"]
    controls = (
        ("W_K63_L8", "CLUSTERFUCKS-W", "CLUSTERFUCKS-W (K=63, λ=8)", "-", True),
        ("W_oracle_L8", "CLUSTERFUCKS-W", "All-cands oracle (λ=8)", "--", False),
        ("W_K63_L0", "CLUSTERFUCKS-W", "CLUSTERFUCKS-W (K=63, λ=0)", ":", False),
        ("W_oracle_L0", "CLUSTERFUCKS-W", "All-cands oracle (λ=0)", "-.", False),
        ("W_plus_LS", "CLUSTERFUCKS-W+LS", "CLUSTERFUCKS-W+LS", "--", True),
    )
    for column, method, label, linestyle, filled in controls:
        style = line_style_kwargs(method)
        style["linestyle"] = linestyle
        if not filled:
            style["markerfacecolor"] = "none"
        ax.plot(xcol, fw[column] / fw.maxcov, linewidth=1.7, label=label, **style)
    ax.axhline(1.0, color="#475569", linestyle=":", linewidth=1.0)
    first_fail = fw[fw.W_K63_L8 > fw.maxcov].iloc[0]
    fx0 = first_fail["actual_ratio"] if "actual_ratio" in fw.columns else first_fail["bait_ratio"]
    mb0 = int(first_fail["m_bait"]) if "m_bait" in fw.columns else 5
    ax.annotate(f"λ=8 left-weight triggers 2.0× failure\nat m_bait={mb0}/30 ({fx0:.3f}); λ=0 or LS restores 1.0×\n(centroid hits 2.0× at 1/30 only, 1.0× above)",
                xy=(fx0, first_fail.W_K63_L8 / first_fail.maxcov), xytext=(fx0 * 0.85, 1.28),
                arrowprops=dict(arrowstyle="->", color=color("CLUSTERFUCKS-W"), lw=1.2),
                fontsize=7.2, color="#0f172a",
                bbox=dict(boxstyle="round,pad=0.3", facecolor="#fff7ed", edgecolor="#fed7aa"))
    ax.set_xscale("log")
    ax.set_xticks([0.03, 0.06, 0.10, 0.20, 0.40, 0.70], ["0.03", "0.06", "0.10", "0.20", "0.40", "0.70"])
    ax.xaxis.set_minor_formatter(plt.NullFormatter())
    ax.set_ylim(0.92, 2.15)
    ax.set_xlabel("Actual left-bait / right-lobe mass ratio m_bait / 30 (d = 0.05)")
    ax.set_ylabel("Centers / OPT (MaxCov attains OPT)")
    ax.set_title("(b) Left-weight trap (CLUSTERFUCKS-W)")
    ax.grid(True)
    algorithm_legend(ax, *ax.get_legend_handles_labels(), fontsize=6.6, loc="upper left")

    # Panel C: Paired fixed-k top-up attribution across BOTH zheng68k_tsne AND pbmc3k_umap
    ax = axes[1, 0]
    ks = [32, 64, 128]
    positions = np.array([0.0, 1.0, 2.0, 3.45, 4.45, 5.45])
    xlabels = ["k=32", "k=64", "k=128", "k=32", "k=64", "k=128"]
    ours_vals, ours_nks, ctrl_vals, ctrl_nks = [], [], [], []
    for ds in ["zheng68k_tsne", "pbmc3k_umap"]:
        sub = ft[ft.dataset == ds]
        hop = sub[(sub.protocol == "native") & (sub.algorithm == "hopper")].groupby("budget")["radius_after_topup"].mean()
        g_o = sub[(sub.protocol == "adaptive") & (sub.algorithm == "centroid")].groupby("budget")[["radius_after_topup", "native_k"]].mean()
        g_c = sub[(sub.protocol == "adaptive-rand-ctrl") & (sub.algorithm == "centroid-rand-seed")].groupby("budget")[["radius_after_topup", "native_k"]].mean()
        for k in ks:
            ours_vals.append(float(100.0 * (1.0 - g_o.loc[k, "radius_after_topup"] / hop.loc[k])))
            ours_nks.append(float(g_o.loc[k, "native_k"]))
            ctrl_vals.append(float(100.0 * (1.0 - g_c.loc[k, "radius_after_topup"] / hop.loc[k])))
            ctrl_nks.append(float(g_c.loc[k, "native_k"]))
    w = 0.34
    b1 = ax.bar(positions - w / 2, ours_vals, width=w, color=color("centroid"),
                edgecolor="white", linewidth=0.5, label="Adaptive centroid + top-up (ours)")
    b2 = ax.bar(positions + w / 2, ctrl_vals, width=w, color="#64748b",
                edgecolor="white", linewidth=0.5, label="Matched random-prefix control")
    for bars, nks in [(b1, ours_nks), (b2, ctrl_nks)]:
        for b, nk in zip(bars, nks):
            yval = b.get_height()
            va = "bottom" if yval >= 0 else "top"
            off = 1.6 if yval >= 0 else -1.8
            ax.text(b.get_x() + b.get_width() / 2, yval + off, f"{nk:.0f}", ha="center", va=va,
                    fontsize=6.8, color="#1e293b")
    ymin_c = min(min(ours_vals), min(ctrl_vals))
    ymax_c = max(max(ours_vals), max(ctrl_vals))
    ax.axhspan(0, ymax_c + 16.0, color="#f0fdfa", alpha=0.55, zorder=0)
    ax.axhline(0.0, color="#0f172a", linewidth=1.0)
    ax.axvline(2.725, color="#94a3b8", linestyle="--", linewidth=1.0)
    ax.text(1.0, ymax_c + 13.0, "zheng68k_tsne (n=32k)", ha="center", va="top",
            fontsize=8.0, color="#0f172a", fontweight="bold")
    ax.text(4.45, ymax_c + 13.0, "pbmc3k_umap (n=2.1k)", ha="center", va="top",
            fontsize=8.0, color="#0f172a", fontweight="bold")
    ax.text(5.85, 2.5, "Better than Hopper ↑", ha="right", va="bottom",
            fontsize=7.2, color="#0f766e", fontweight="bold")
    ax.set_xticks(positions, xlabels, fontsize=8.3)
    ax.set_xlabel("Budget k (bar labels = native_k sweep prefix size)")
    ax.set_ylabel("Hausdorff improvement over Hopper (%)")
    ax.set_title("(c) Paired top-up attribution (both datasets)")
    ax.set_ylim(ymin_c - 18.0, ymax_c + 16.0)
    ax.grid(axis="y")
    algorithm_legend(ax, *ax.get_legend_handles_labels(), fontsize=7.3, loc="lower left")

    # Panel D: Theorem 3 margin sufficient-condition check — honest framing across all valid covers
    ax = axes[1, 1]
    safe_c = fr[(fr.algorithm == "centroid") & (fr.d_over_rT < 1.0)]
    n_safe = len(safe_c)
    n_safe_hit = int((safe_c.preservation_rate >= 1.0 - 1e-12).sum())
    ax.axvspan(0.20, 1.0, color="#f0fdfa", alpha=0.85)
    ax.text(0.23, 0.45, f"Theorem 3 (d < r_T):\nall valid covers hit 100%\n({n_safe_hit}/{n_safe} cells)",
            fontsize=7.5, color="#0f766e", fontweight="bold")
    bins = [0.0, 0.5, 0.85, 1.0, 1.5, 2.5, 5.0, 20.0]
    for alg, lw in [
        ("centroid", 2.3),
        ("CLUSTERFUCKS-W", 2.2),
        ("hopper", 1.8),
        ("uniform-sample", 1.7),
    ]:
        s = fr[fr.algorithm == alg]
        centers, means = [], []
        for lo, hi in zip(bins[:-1], bins[1:]):
            b = s[(s.d_over_rT >= lo) & (s.d_over_rT < hi)]
            if len(b) > 0:
                centers.append(np.sqrt(max(lo, 0.15) * hi))
                means.append(b.preservation_rate.mean())
        plot_algorithm(ax, centers, means, alg, linewidth=lw, label=display_name(alg))
    su = fr[fr.algorithm == "uniform-sample"]
    h_centers, h_means = [], []
    for lo, hi in zip(bins[:-1], bins[1:]):
        b = su[(su.d_over_rT >= lo) & (su.d_over_rT < hi)]
        if len(b) > 0:
            h_centers.append(np.sqrt(max(lo, 0.15) * hi))
            h_means.append(b.hypergeom_pred.mean())
    ax.plot(h_centers, h_means, linestyle=":", color="#0f172a", linewidth=2.0,
            label="Hypergeometric pred (matched bins)")
    ax.axvline(1.0, color=color("CLUSTERFUCKS-W+LS"), linestyle="--", linewidth=1.4, label="Theorem 3 bound (d = r_T)")
    ax.set_xscale("log")
    ax.set_xlim(0.22, 12.0)
    ax.set_xlabel("Covering radius / exact deepest type margin (d / r_T)")
    ax.set_ylabel("Cell-type preservation rate")
    ax.set_title("(d) Rare-type margin bound")
    ax.set_ylim(-0.04, 1.08)
    ax.grid(True)
    algorithm_legend(ax, *ax.get_legend_handles_labels(), fontsize=7.0, loc="lower left")

    save_fig(fig, "adversaries_and_attribution")


EXPONENTIAL_METHODS = (AM, AM_BIO, "CLUSTERFUCKS-W", "centroid", "Hopper", "Gonzalez")
COMPACT_BEETLE_SCALE = 0.89


def plot_exponential_disk_example():
    example = read_csv(PAPER / "exponential_disks_example.csv")
    example_ratio = example.d.iloc[0] / example.R.iloc[0]
    example_per_disk = example.groupby("disk").size().iloc[0]
    background = example.groupby("disk", sort=False).sample(n=500, random_state=2026)
    fig = plt.figure(figsize=(11, 4.6), layout="constrained")
    grid = fig.add_gridspec(2, 5, height_ratios=[1, 2])
    overview = fig.add_subplot(grid[0, :])
    overview.scatter(background.x, background.y, s=2, color="#64748b", alpha=0.3, rasterized=True)
    overview.set_aspect("equal", adjustable="datalim")
    overview.set_title(f"Exponential-disk input · {example_per_disk:,} points per disk · d/R = {example_ratio:.2f}",
                       fontweight="normal")
    overview.set_xlabel("x (input coordinates)")
    overview.set_yticks([])
    overview.spines["left"].set_visible(False)
    for i, (disk, points) in enumerate(example.groupby("disk")):
        ax = fig.add_subplot(grid[1, i])
        disk_x, radius = points[["disk_x", "R"]].iloc[0]
        sample = background[background.disk.eq(disk)]
        ax.scatter(sample.x - disk_x, sample.y, s=7, color="#94a3b8", alpha=0.40, rasterized=True)
        ax.add_patch(Circle((0, 0), radius, fill=False, edgecolor="#64748b", linewidth=0.7))
        for order, method in (("gonzalez_order", "Hopper"), ("am_order", AM), ("am_bio_order", AM_BIO)):
            centers = points[points[order].gt(0)]
            scatter_algorithm(ax, centers.x - disk_x, centers.y, method,
                              marker_scale=COMPACT_BEETLE_SCALE if method == "Hopper" else 1,
                              label=HOPPER_GONZALEZ if method == "Hopper" else display_name(method))
        ax.set(xlim=(-1.15 * radius, 1.15 * radius), ylim=(-1.15 * radius, 1.15 * radius),
               aspect="equal", title=f"Disk {disk + 1} · x = {disk_x:g}")
        ax.title.set_fontweight("normal")
        ax.set_xticks([])
        ax.set_yticks([])
        ax.spines[["left", "bottom"]].set_visible(False)
    handles, labels = ax.get_legend_handles_labels()
    algorithm_legend(fig, handles, labels, loc="outside lower center", ncols=3, frameon=False)
    save_fig(fig, "exponential_disks_example")


def plot_exponential_series(ax, panel, key, combined, *, marker_scale=1, beetle_scale=1):
    for method in EXPONENTIAL_METHODS:
        if combined and method == "Gonzalez":
            continue
        series = panel[panel.algorithm.eq(method)].sort_values(key)
        label = HOPPER_GONZALEZ if combined and method == "Hopper" else display_name(method)
        plot_algorithm(ax, series[key], series.mean_centers_per_disk, method,
                       label=label, marker_scale=beetle_scale if method == "Hopper" else marker_scale)
    ax.axhline(1, color="0.65", linewidth=0.7)
    ax.grid(axis="y")


def exponential_bound(ax, panel, m, *, sample_size=False):
    threshold = np.sqrt(2)
    style = dict(color=color("Gonzalez"), linestyle="--", linewidth=0.9,
                 label="Asymptotic lower bound")
    if sample_size:
        ax.axhline(panel.proposed_bound.iloc[0] / m, **style)
        return
    ax.axvline(threshold, color="0.65", linewidth=0.8, linestyle=":")
    left, right = panel.d_ratio.min(), panel.d_ratio.max()
    ax.hlines([(4 * m - 3) / m, (2 * m - 1) / m], [left, threshold],
              [threshold, right], **style)


def exponential_methods_coincide(summary):
    keys = ["m", "R", "d_ratio", "points_per_disk"]
    hopper = summary.loc[summary.algorithm.eq("Hopper")].set_index(keys).mean_centers_per_disk
    gonzalez = summary.loc[summary.algorithm.eq("Gonzalez")].set_index(keys).mean_centers_per_disk
    return not hopper.empty and hopper.sort_index().equals(gonzalez.sort_index())


def plot_exponential_disks(*, counts_only=False, write_summary=True, sample_size_ratio=1.20):
    runs = read_csv(PAPER / "exponential_disks.csv")
    runs["centers_per_disk"] = runs.centers / runs.m
    runs["hit_opt"] = runs.centers.eq(runs.m).where(runs.opt_certified.eq(1))
    summary = (runs.groupby(["m", "R", "d_ratio", "points_per_disk", "algorithm"], as_index=False)
               .agg(trials=("trial", "size"), certified_trials=("opt_certified", "sum"),
                    mean_centers=("centers", "mean"), mean_centers_per_disk=("centers_per_disk", "mean"),
                    mean_ratio_to_opt=("ratio_to_opt", "mean"), median_ms=("ms", "median"),
                    optimum_fraction_certified=("hit_opt", "mean"),
                    proposed_bound=("proposed_bound", "first"), bound_fraction=("meets_bound", "mean")))
    summary["optimum_fraction_all_trials"] = (
        summary.optimum_fraction_certified.fillna(0) * summary.certified_trials / summary.trials)
    if not np.isclose(summary.d_ratio, sample_size_ratio).any():
        raise ValueError(f"No saved runs at d/R = {sample_size_ratio:g}")
    if write_summary:
        summary.to_csv(PAPER / "exponential_disks_summary.csv", index=False)

    combined = exponential_methods_coincide(summary)

    sample_sizes = sorted(summary.points_per_disk.unique())
    radius_sweep_size = sample_sizes[-1]
    fig, axes = plt.subplots(2, 3, figsize=(11, 6.3), layout="constrained", sharey="row")
    for column, m in enumerate(sorted(summary.m.unique())):
        by_disk_count = summary[summary.m.eq(m)]
        for row, (key, mask) in enumerate((
            ("points_per_disk", np.isclose(by_disk_count.d_ratio, sample_size_ratio)),
            ("d_ratio", by_disk_count.points_per_disk.eq(radius_sweep_size)),
        )):
            ax = axes[row, column]
            panel = by_disk_count[mask]
            plot_exponential_series(ax, panel, key, combined)
            setting = f"d/R = {sample_size_ratio:.2f}" if row == 0 else f"{radius_sweep_size:,} points per disk"
            ax.set_title(f"m = {m} · {setting}",
                         fontweight="normal")
            if row == 0:
                exponential_bound(ax, panel, m, sample_size=True)
                ax.set_xscale("log")
                ax.set_xticks(sample_sizes, [f"{size:,}" for size in sample_sizes])
                ax.set_xlabel("Points per disk")
            else:
                exponential_bound(ax, panel, m)
                ax.set_xlabel("d/R")
    axes[0, 0].set_ylabel("Mean center count / m")
    axes[1, 0].set_ylabel("Mean center count / m")
    handles, labels = axes[1, 0].get_legend_handles_labels()
    algorithm_legend(fig, handles, labels, loc="outside upper center", ncols=3, fontsize=8, frameon=False)
    save_fig(fig, "exponential_disks_counts")
    if counts_only:
        return

    fig, axes = plt.subplots(1, 3, figsize=(11, 3.2), layout="constrained", sharey=True)
    for ax, m in zip(axes, sorted(summary.m.unique()), strict=True):
        frame = summary[summary.m.eq(m) & summary.algorithm.eq("Gonzalez")].copy()
        frame["below"] = np.rint(frame.trials * (1 - frame.bound_fraction)).astype(int)
        counts = frame.pivot(index="points_per_disk", columns="d_ratio", values="below")
        trials = frame.pivot(index="points_per_disk", columns="d_ratio", values="trials")
        fractions = counts / trials
        ax.imshow(fractions, aspect="auto", cmap="Oranges", vmin=0, vmax=1)
        for (i, j), count in np.ndenumerate(counts.to_numpy()):
            ax.text(j, i, str(count), ha="center", va="center", fontsize=8,
                    color="white" if fractions.iat[i, j] > 0.6 else "#334155")
        boundary = np.searchsorted(counts.columns, np.sqrt(2)) - 0.5
        ax.axvline(boundary, color="#334155", linewidth=0.8, linestyle=":")
        ax.set_xticks(range(len(counts.columns)), [f"{d:g}" for d in counts.columns], rotation=40)
        ax.set_yticks(range(len(counts.index)), [f"{n:,}" for n in counts.index])
        ax.set_title(f"m = {m}", fontweight="normal")
        ax.set_xlabel("d/R")
    axes[0].set_ylabel("Points per disk")
    fig.suptitle("Trials below the proposed Gonzalez bound · split at √2", fontsize=11)
    save_fig(fig, "exponential_disks_bound_violations")


def plot_exponential_construction(ax, example, m, zoom_disk=2):
    disks = example.groupby("disk")[["disk_x", "R"]].first()
    disk_x, radius = disks.loc[zoom_disk]
    ax.set_axis_off()
    overview = ax.inset_axes([0, 0.82, 1, 0.15])
    # The first four disk centers are identical across the saved constructions.
    shown = disks.head(min(m, 4))
    for disk, (x, r) in shown.iterrows():
        overview.add_patch(Circle((x, 0), r, linewidth=0.8,
                                  facecolor="#334155" if disk == zoom_disk else "#cbd5e1",
                                  edgecolor="#334155"))
    right = shown.disk_x.iloc[-1]
    if m > len(shown):
        overview.text(right + 4 * radius, 0, "⋯", ha="center", va="center", color="#334155")
        right += 6 * radius
    overview.set(xlim=(-2 * radius, right + 2 * radius),
                 ylim=(-1.6 * radius, 1.6 * radius), aspect="equal")
    overview.set_axis_off()

    points = example[example.disk.eq(zoom_disk)]
    zoom = ax.inset_axes([0, -0.005, 1, 0.705])
    zoom.set_title(f"Disk {zoom_disk + 1} detail",
                   fontsize=8, fontweight="normal", pad=2)
    zoom.scatter(points.x - disk_x, points.y, s=1, color="#94a3b8", alpha=0.18,
                 linewidths=0, rasterized=True)
    zoom.add_patch(Circle((0, 0), radius, fill=False, edgecolor="#64748b", linewidth=0.7))
    # Match the shared Hopper / Gonzalez legend glyph in the sweep panels.
    for order, method in (("gonzalez_order", "Hopper"), ("am_order", AM), ("am_bio_order", AM_BIO)):
        representatives = points[points[order].gt(0)]
        scatter_algorithm(zoom, representatives.x - disk_x, representatives.y, method,
                          marker_scale=COMPACT_BEETLE_SCALE if method == "Hopper" else 0.85, zorder=3)
    # Also plot the exact CLUSTERFUCKS-W center on this disk (K=63, lambda=8).
    pts_xy = points[["x", "y"]].to_numpy()
    d_val = float(points["d"].iloc[0])
    pool = np.array([(i / 40.0, j / 40.0) for i in range(41) for j in range(-40, 41) if i * i + j * j <= 1600])
    targets = [np.array([0.6, 0.0])]
    near = np.sum((pool - targets[0]) ** 2, axis=1)
    while len(targets) < 63:
        far = int(np.argmax(near))
        targets.append(pool[far])
        near = np.minimum(near, np.sum((pool - targets[-1]) ** 2, axis=1))
    p0 = pts_xy[np.lexsort((pts_xy[:, 1], pts_xy[:, 0]))[0]]
    in_bd = np.where(np.sum((pts_xy - p0) ** 2, axis=1) <= d_val * d_val)[0]
    cands = sorted({int(in_bd[np.argmin(np.sum((pts_xy[in_bd] - (p0 + d_val * t)) ** 2, axis=1))]) for t in targets})
    w_u = 1.0 + 8.0 * np.maximum(0.0, 1.0 - (pts_xy[:, 0] - p0[0]) / d_val)
    best_c = max(cands, key=lambda idx: float(w_u[np.sum((pts_xy - pts_xy[idx]) ** 2, axis=1) <= d_val * d_val].sum()))
    scatter_algorithm(zoom, [pts_xy[best_c, 0] - disk_x], [pts_xy[best_c, 1]], "CLUSTERFUCKS-W",
                      marker_scale=0.85, zorder=4)
    limit = 1.13 * radius
    zoom.set(xlim=(-limit, limit), ylim=(-limit, limit), aspect="equal")
    zoom.set_axis_off()


def plot_exponential_disks_compact(*, m=10, sample_size_ratios=(1.20, 1.30), radius_sweep_size=20_000):
    summary = read_csv(PAPER / "exponential_disks_summary.csv")
    example = read_csv(PAPER / "exponential_disks_example.csv")
    combined = exponential_methods_coincide(summary)
    by_disk_count = summary[summary.m.eq(m)]
    radius = by_disk_count[by_disk_count.points_per_disk.eq(radius_sweep_size)]
    if radius.empty:
        raise ValueError(f"No saved radius sweep for m = {m} at {radius_sweep_size:,} points per disk")
    samples = []
    for ratio in sample_size_ratios:
        sample = by_disk_count[np.isclose(by_disk_count.d_ratio, ratio)]
        if sample.empty:
            raise ValueError(f"No saved sample-size sweep for m = {m} at d/R = {ratio:g}")
        samples.append((sample.d_ratio.iloc[0], sample))

    # Use the same vertical scale across layouts and selected sample-size ratios.
    largest = max(by_disk_count.mean_centers_per_disk.max(), by_disk_count.proposed_bound.max() / m)
    for ratio, sample in samples:
        for columns in (2, 3):
            fig, axes = plt.subplots(1, columns, figsize=(6.5 if columns == 2 else 8.2, 2.75),
                                     layout="constrained",
                                     gridspec_kw={"width_ratios": [1, 1] if columns == 2 else [0.76, 1, 1]})
            sample_ax, radius_ax = axes[-2:]
            if columns == 3:
                axes[0].set_title(f"(a) Construction ($m={m}$)")
                plot_exponential_construction(axes[0], example, m)

            plot_exponential_series(sample_ax, sample, "points_per_disk", combined,
                                    marker_scale=0.73, beetle_scale=COMPACT_BEETLE_SCALE)
            exponential_bound(sample_ax, sample, m, sample_size=True)
            sample_ax.set_xscale("log")
            sizes = sorted(sample.points_per_disk.unique())
            sample_ax.set_xticks(sizes, [f"{size:,}" for size in sizes])
            sample_letter, radius_letter = ("a", "b") if columns == 2 else ("b", "c")
            sample_ax.set(title=f"({sample_letter}) $d/R = {ratio:.2f}$ ($m={m}$)",
                          xlabel="Points per disk", ylabel="Mean centers per disk")

            radius_ax.sharey(sample_ax)
            plot_exponential_series(radius_ax, radius, "d_ratio", combined,
                                    marker_scale=0.73, beetle_scale=COMPACT_BEETLE_SCALE)
            exponential_bound(radius_ax, radius, m)
            radius_ax.set(title=f"({radius_letter}) {radius_sweep_size:,} points per disk ($m={m}$)",
                          xlabel="$d/R$")
            radius_ax.tick_params(labelleft=False)
            sample_ax.set_ylim(0.88, largest + 0.15)
            for ax in (sample_ax, radius_ax):
                ax.tick_params(labelsize=8)
            handles, labels = sample_ax.get_legend_handles_labels()
            labels = [lbl.replace("CLUSTERFUCKS-", "") for lbl in labels]
            algorithm_legend(fig, handles, labels, loc="outside upper center",
                             ncols=3, fontsize=8, frameon=False, columnspacing=1.4)
            save_fig(fig, f"exponential_disks_m{m}_dr{ratio:.2f}_1x{columns}")


def plot_planted_clutter():
    df = read_csv(PAPER / "planted_clutter.csv")
    ex_pts = pd.read_csv(PAPER / "planted_clutter_example_pts.csv")
    ex_c = read_csv(PAPER / "planted_clutter_example_centers.csv")

    fig, axes = plt.subplots(2, 2, figsize=(11.2, 7.6), layout="constrained")
    d_val = float(df["d"].iloc[0])
    panels_top = [
        (axes[0, 0], "rim_bridge", 0.0, "A. Clean planted disks ($\\alpha = 0$, certified OPT = 25)"),
        (axes[0, 1], "rim_bridge", 0.8, "B. Hidden by rim + bridge clutter ($\\alpha = 0.8$, same OPT = 25)"),
    ]
    for ax, regime, alpha, title in panels_top:
        pts_sub = ex_pts[(ex_pts.regime == regime) & (ex_pts.alpha == alpha)]
        sig = pts_sub[pts_sub.kind == 1]
        clut = pts_sub[pts_sub.kind == 2]
        opt_c = ex_c[(ex_c.regime == regime) & (ex_c.alpha == alpha) & (ex_c.algorithm == "OPT")]
        wls_c = ex_c[(ex_c.regime == regime) & (ex_c.alpha == alpha) & (ex_c.algorithm == "CLUSTERFUCKS-W+LS")]
        if len(clut) > 0:
            ax.scatter(clut.x, clut.y, s=2.2, color="#94a3b8", alpha=0.45, rasterized=True, label="Clutter points")
        if len(sig) > 0:
            ax.scatter(sig.x, sig.y, s=2.2, color="#3b82f6", alpha=0.35, rasterized=True, label="Core signal points")
        for _, row in opt_c.iterrows():
            ax.add_patch(Circle((row.x, row.y), d_val, fill=False, edgecolor="#0f172a",
                                linewidth=0.75, linestyle="--", alpha=0.45))
        ax.scatter(opt_c.x, opt_c.y, s=18, marker="x", color="#0f172a", linewidths=1.1, zorder=5,
                   label="Planted OPT centers (25)")
        ax.scatter(wls_c.x, wls_c.y, s=22, marker="o", facecolors="none", edgecolors=color("CLUSTERFUCKS-W+LS"),
                   linewidths=1.15, zorder=6, label=f"CLUSTERFUCKS-W+LS ({len(wls_c)})")
        ax.set_aspect("equal")
        x_lo, x_hi = pts_sub.x.min() - d_val * 1.15, pts_sub.x.max() + d_val * 1.15
        y_lo, y_hi = pts_sub.y.min() - d_val * 1.15, pts_sub.y.max() + d_val * 1.15
        ax.set_xlim(x_lo, x_hi)
        ax.set_ylim(y_lo - 0.14 * (y_hi - y_lo), y_hi)
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_title(title, loc="left")
        ax.legend(loc="lower center", ncols=2, fontsize=7.6, markerscale=1.05, handlelength=1.3, columnspacing=1.0)

    series = [
        "hopper", "maxcov", "CLUSTERFUCKS-L", AM, AM_BIO,
        "centroid", "centroid+LS", "CLUSTERFUCKS-W", "CLUSTERFUCKS-W+LS",
    ]
    panels_bot = [
        (axes[1, 0], "rim_bridge", "C. Rim + inter-disk bridge clutter (mean ± 95% CI, 20 trials)"),
        (axes[1, 1], "skew_decoy", "D. Off-center clutter blobs + rim dust (mean ± 95% CI, 20 trials)"),
    ]
    for ax, regime, title in panels_bot:
        sub = df[df.regime == regime]
        ax.axhline(1.0, color="#0f172a", linestyle=":", linewidth=0.9, alpha=0.65)
        for alg in series:
            g = sub[sub.algorithm == alg].groupby("alpha")["ratio_to_opt"].agg(["mean", "std", "count"]).reset_index()
            if g.empty:
                continue
            ci = 1.96 * g["std"] / np.sqrt(g["count"])
            plot_algorithm(ax, g["alpha"], g["mean"], alg, linewidth=1.8)
            ax.fill_between(g["alpha"], g["mean"] - ci, g["mean"] + ci, color=color(alg), alpha=0.10)
        ax.set_title(title, loc="left")
        ax.set_xlabel("Clutter fraction $\\alpha$")
        ax.set_xlim(-0.02, 0.98)
        ax.set_ylim(0.92, 3.18)
        ax.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8, 0.95])
        ax.grid(True)
    axes[1, 0].set_ylabel("Centers / Certified OPT ($k^* = 25$)")
    algorithm_legend(fig, *axes[1, 0].get_legend_handles_labels(), loc="outside lower center",
                     ncols=3, fontsize=8.3, frameon=True)
    save_fig(fig, "planted_clutter")
    print("Wrote results/plots/planted_clutter.{png,pdf}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("experiment", nargs="?",
                        choices=["exponential-disks", "exponential-disks-example", "exponential-disks-compact", "planted-clutter"])
    parser.add_argument("--plots-only", action="store_true")
    parser.add_argument("--sample-size-ratio", type=float, action="append",
                        help="Fixed d/R for the sample-size sweep. Repeat for compact figures.")
    parser.add_argument("--disk-count", type=int, default=10, help="Disk count for the compact sweep panels.")
    parser.add_argument("--radius-sweep-size", type=int, default=20_000,
                        help="Points per disk for the compact radius sweep.")
    args = parser.parse_args()
    experiment = args.experiment
    if experiment == "exponential-disks-example":
        plot_exponential_disk_example()
        return
    if experiment == "exponential-disks":
        ratios = args.sample_size_ratio or [1.20]
        if len(ratios) != 1:
            parser.error("exponential-disks accepts one --sample-size-ratio")
        plot_exponential_disks(write_summary=not args.plots_only, sample_size_ratio=ratios[0])
        return
    if experiment == "exponential-disks-compact":
        plot_exponential_disks_compact(m=args.disk_count, sample_size_ratios=args.sample_size_ratio or (1.20, 1.30),
                                       radius_sweep_size=args.radius_sweep_size)
        return
    if experiment == "planted-clutter":
        plot_planted_clutter()
        return
    plot_untouched_and_ls()
    plot_kershner_and_packing()
    plot_phase_and_hopper()
    plot_crossover_and_selector()
    plot_adversaries_and_attribution()
    print("Wrote 5 publication figures (PNG + PDF) to results/plots/")


if __name__ == "__main__":
    main()
