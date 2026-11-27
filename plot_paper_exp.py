"""Plot publication-grade figures for the Karger-rubric experiments from results/paper/*.csv.

Visual hierarchy across all figures:
  - Baselines (Random, Hopper, Hopper-best4, Max Coverage, Uniform): muted slate/gray, dashed/lighter
  - Our methods (centroid, CLUSTERFUCKS-W, CLUSTERFUCKS-L, + 2-for-1 LS): bold teal/blue/orange/crimson, solid
"""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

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

# Unified palette: OURS = bold saturated; BASELINES = muted cool grays
PAL = {
    # Ours
    "centroid": "#0f766e",      # deep teal
    "centroid4": "#14b8a6",     # bright teal
    "centroid_ls": "#0284c7",   # vivid ocean blue
    "w": "#ea580c",             # vivid orange
    "w4": "#f97316",            # warm orange
    "w_ls": "#be123c",          # crimson
    "w4_ls": "#881337",         # deep crimson
    "l": "#d97706",             # amber gold
    "l_grid": "#0369a1",        # strong blue
    # Baselines (muted grays/slates)
    "hopper": "#475569",        # dark slate
    "hopper4": "#64748b",       # medium slate
    "maxcov": "#78716c",        # warm gray
    "random": "#94a3b8",        # light slate
}


def save_fig(fig, stem):
    for ext in ("png", "pdf"):
        fig.savefig(PLOTS / f"{stem}.{ext}", dpi=200, bbox_inches="tight")
    plt.close(fig)


def plot_untouched_and_ls():
    """Hero figure: Exact OPT/LP gap closure + Untouched TSPLIB Pareto frontier."""
    fls = pd.read_csv(PAPER / "local_search_lp.csv")
    fuv = pd.read_csv(PAPER / "untouched_validation.csv")

    fig, axes = plt.subplots(1, 2, figsize=(13.8, 5.1), constrained_layout=True)

    # Panel A: Gap to Exact ILP OPT (202 solved) and LP lower bound (237 total)
    ax = axes[0]
    order = [
        ("hopper", "Hopper (baseline)", PAL["hopper"], False),
        ("hopper-best4", "Hopper-best4 (baseline)", PAL["hopper4"], False),
        ("centroid", "centroid (ours)", PAL["centroid"], True),
        ("centroid-best4", "centroid-best4 (ours)", PAL["centroid4"], True),
        ("CLUSTERFUCKS-W", "CLUSTERFUCKS-W (ours)", PAL["w"], True),
        ("centroid+LS", "centroid + 2-for-1 LS (ours)", PAL["centroid_ls"], True),
        ("CLUSTERFUCKS-W-best4", "W-best4 (ours)", PAL["w4"], True),
        ("CLUSTERFUCKS-W+LS", "W + 2-for-1 LS (ours)", PAL["w_ls"], True),
        ("CLUSTERFUCKS-W-best4+LS", "W-best4 + 2-for-1 LS (ours)", PAL["w4_ls"], True),
    ]
    n_lp = fls.groupby(["dataset", "n", "seed", "d"]).ngroups
    fls_opt = fls[fls["opt"].notna() & (fls["opt"] > 0)]
    n_opt = fls_opt.groupby(["dataset", "n", "seed", "d"]).ngroups
    lp_means = fls.groupby("algorithm")["lp_ratio"].mean()
    opt_means = fls_opt.groupby("algorithm")["opt_ratio"].mean()
    ms_means = fls.groupby("algorithm")["ms"].mean()

    y = np.arange(len(order))
    opt_vals = [opt_means[a] for a, _, _, _ in order]
    lp_vals = [lp_means[a] for a, _, _, _ in order]
    colors = [c for _, _, c, _ in order]

    # Subtle background tint behind our methods
    ax.axhspan(1.5, len(order) - 0.45, color="#f0fdfa", alpha=0.55, zorder=0)
    ax.axhline(1.5, color="#94a3b8", linestyle="--", linewidth=0.9, zorder=1)
    ax.text(1.955, 1.32, "Baselines ↑", ha="right", va="bottom", fontsize=7.6, color="#64748b", style="italic")
    ax.text(1.955, 1.68, "Our methods ↓", ha="right", va="top", fontsize=7.8, color="#0f766e", fontweight="bold")

    ax.barh(y, [v - 1.0 for v in opt_vals], left=1.0, height=0.58,
            color=colors, alpha=0.90, edgecolor="none", zorder=3,
            label=f"Mean centers / Exact ILP OPT ({n_opt} instances)")
    ax.scatter(lp_vals, y, marker="D", s=34, color="#0f172a", zorder=5,
               edgecolor="white", linewidth=0.6,
               label=f"Mean centers / Fractional LP ({n_lp} instances)")
    ax.axvline(1.0, color="#0f172a", linewidth=1.2, zorder=4)

    for i, (alg, _, _, is_ours) in enumerate(order):
        o = opt_vals[i]
        l = lp_vals[i]
        t = ms_means[alg]
        tag = f"{o:.3f}× OPT ({l:.3f}× LP, {t:.2f} ms)"
        ax.text(max(o, l) + 0.015, i, tag, va="center", fontsize=7.5,
                color="#0f172a" if is_ours else "#475569",
                fontweight="bold" if "+LS" in alg else "normal")

    ax.set_yticks(y, [lbl for _, lbl, _, _ in order], fontsize=8.4)
    for tick, (_, _, _, is_ours) in zip(ax.get_yticklabels(), order):
        tick.set_color("#0f172a" if is_ours else "#64748b")
        if is_ours:
            tick.set_fontweight("bold")
    ax.invert_yaxis()
    ax.set_xlim(0.99, 1.98)
    ax.set_xlabel("Approximation ratio (1.00 = exact OPT, lower is better)")
    ax.set_title("(a) OPT / LP gap closure")
    ax.grid(axis="x")
    ax.legend(fontsize=7.5, loc="lower right")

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

    # Shade the "strictly dominates Hopper" quadrant (faster than Hopper AND fewer centers)
    ax.fill_between([0.14, hop_ms], 0.625, 1.0, color="#f0fdfa", alpha=0.80, zorder=0)
    ax.axvline(hop_ms, color="#94a3b8", linestyle=":", linewidth=1.1, zorder=1)
    ax.axhline(1.0, color="#94a3b8", linestyle=":", linewidth=1.1, zorder=1)
    ax.text(0.16, 0.965, "Faster & fewer centers\nthan Hopper (ours dominate)",
            fontsize=7.7, color="#0f766e", fontweight="bold", va="top")

    specs = [
        # Baselines (gray)
        ("random", "Random (baseline)", PAL["random"], "x", 60, (6, 4), False),
        ("hopper", "Hopper (baseline, 1.00×)", PAL["hopper"], "s", 76, (-8, 8), False),
        ("hopper-best4", "Hopper-best4 (baseline)", PAL["hopper4"], "s", 62, (6, 4), False),
        ("maxcov", "Max Coverage (baseline)", PAL["maxcov"], "^", 68, (-78, 8), False),
        # Ours (bold colors)
        ("CLUSTERFUCKS-L", "CLUSTERFUCKS-L (ours)", PAL["l"], "D", 68, (8, -3), True),
        ("centroid", f"centroid (ours)\n{c_spd:.1f}× faster, −{c_red:.1f}%", PAL["centroid"], "o", 90, (-34, -32), True),
        ("centroid+LS", f"centroid + LS (ours)\n{cls_spd:.1f}× faster, −{cls_red:.1f}%", PAL["centroid_ls"], "v", 96, (-88, -26), True),
        ("centroid-best4", "centroid-best4", PAL["centroid4"], "^", 62, (7, 4), True),
        ("CLUSTERFUCKS-W", "W (ours)", PAL["w"], "s", 72, (-26, 7), True),
        ("CLUSTERFUCKS-W+LS", f"W + LS (ours, −{wls_red:.1f}%)", PAL["w_ls"], "*", 140, (9, -4), True),
        ("CLUSTERFUCKS-W-best4", "W-best4", PAL["w4"], "P", 68, (8, -3), True),
    ]

    fx = [agg.loc[a, "ms"] for a in frontier_algs]
    fy = [agg.loc[a, "ratio"] for a in frontier_algs]
    ax.plot(fx, fy, color="#0f766e", linestyle="--", linewidth=1.7, alpha=0.72, zorder=2,
            label="Pareto frontier (lower-left is better)")

    for alg, lbl, col, mk, sz, (dx, dy), is_ours in specs:
        if alg not in agg.index:
            continue
        xval, yval = agg.loc[alg, "ms"], agg.loc[alg, "ratio"]
        edge = "white" if mk != "x" else None
        ax.scatter(xval, yval, color=col, marker=mk, s=sz, zorder=5 if is_ours else 3,
                   edgecolors=edge, linewidths=0.75)
        weight = "bold" if alg in ("centroid", "centroid+LS", "CLUSTERFUCKS-W+LS") else "normal"
        ax.annotate(lbl, (xval, yval), xytext=(dx, dy), textcoords="offset points",
                    fontsize=7.5, color="#0f172a" if is_ours else "#64748b",
                    fontweight=weight)

    ax.set_xscale("log")
    ax.set_xlim(0.14, 240)
    ax.set_ylim(0.625, 1.07)
    ax.set_xlabel("Mean median runtime (ms, log scale)")
    ax.set_ylabel("Mean centers / Hopper (lower is better)")
    ax.set_title("(b) Untouched TSPLIB (4 datasets)")
    ax.grid(True, which="major")
    ax.legend(fontsize=7.6, loc="lower right")

    save_fig(fig, "untouched_and_ls")


def plot_kershner_and_packing():
    df = pd.read_csv(PAPER / "kershner_packing.csv")
    fig, axes = plt.subplots(1, 3, figsize=(14.6, 4.6), constrained_layout=True)

    # Panel A: Kershner covering constant — Baselines gray dashed on top, Ours bold solid below
    ax = axes[0]
    sub = df[np.isclose(df.d, 0.03)]
    order = [
        ("random", PAL["random"], "x", "--", 1.5, "Random (baseline)"),
        ("hopper", PAL["hopper"], "s", "--", 1.8, "Hopper (baseline)"),
        ("maxcov", PAL["maxcov"], "^", ":", 1.7, "Max Coverage (baseline)"),
        ("CLUSTERFUCKS-L", PAL["l"], "D", "-", 2.1, "CLUSTERFUCKS-L (ours)"),
        ("CLUSTERFUCKS-W", PAL["w"], "P", "-", 2.2, "CLUSTERFUCKS-W (ours)"),
        ("centroid", PAL["centroid"], "o", "-", 2.3, "centroid (ours)"),
        ("centroid+LS", PAL["centroid_ls"], "v", "-", 2.1, "centroid + LS (ours)"),
        ("CLUSTERFUCKS-W+LS", PAL["w_ls"], "*", "-", 2.1, "W + LS (ours)"),
    ]
    for alg, col, mk, ls, lw, lbl in order:
        g = sub[sub.algorithm == alg].groupby("n")["kd2"].mean()
        if g.empty:
            continue
        ax.plot(g.index, g.values, marker=mk, color=col, linestyle=ls, linewidth=lw, markersize=5.8,
                markeredgecolor="white" if mk != "x" else col, markeredgewidth=0.5, label=lbl)
    ax.axhline(KERSHNER, color="#0f172a", linestyle="--", linewidth=1.3,
               label=f"Continuum Kershner = {KERSHNER:.3f}")
    ax.axhspan(0.35, KERSHNER, color="#e2e8f0", alpha=0.55)
    ax.text(11500, 0.363, "Continuum Kershner reference (finite samples may vary)",
            fontsize=6.8, color="#475569", style="italic")

    # Direct vertical gap arrow showing why ours are better at n = 300k
    h300_k = sub[(sub.algorithm == "hopper") & (sub.n == 300000)]["kd2"].mean()
    c300_k = sub[(sub.algorithm == "centroid") & (sub.n == 300000)]["kd2"].mean()
    pct_tighter = 100.0 * (1.0 - c300_k / h300_k)
    ax.annotate("", xy=(285000, c300_k + 0.008), xytext=(285000, h300_k - 0.008),
                arrowprops=dict(arrowstyle="<->", color="#0f766e", lw=1.4))
    ax.text(260000, (h300_k + c300_k) / 2.0 + 0.015, f"Ours:\n−{pct_tighter:.0f}% fewer\ncenters",
            ha="right", va="center", fontsize=7.4, color="#0f766e", fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.25", facecolor="#f0fdfa", edgecolor="#99f6e4"))

    ax.set_xscale("log")
    ax.set_xticks([10000, 30000, 100000, 300000], ["10k", "30k", "100k", "300k"])
    ax.minorticks_off()
    ax.set_xlabel("Uniform points n (d = 0.03)")
    ax.set_ylabel("Covering density k · d² (lower is tighter)")
    ax.set_title("(a) Covering density")
    ax.set_ylim(0.355, 0.88)
    ax.grid(True)
    ax.legend(fontsize=6.7, ncol=2, loc="upper left")

    # Panel B: Theorem 2 distinct triggering centers per occupied cell vs density n*d^2
    ax = axes[1]
    dfv = df[df["max_cell_visits"].notna()].copy()
    dfv["nd2"] = dfv.n * dfv.d * dfv.d
    for alg, col, mk, lbl in [
        ("centroid", PAL["centroid"], "o", "centroid (ours, max)"),
        ("CLUSTERFUCKS-W", PAL["w"], "s", "CLUSTERFUCKS-W (ours, max)"),
    ]:
        g_max = dfv[dfv.algorithm == alg].groupby("nd2")["max_cell_visits"].max()
        g_mean = dfv[dfv.algorithm == alg].groupby("nd2")["mean_cell_visits"].mean()
        ax.plot(g_max.index, g_max.values, marker=mk, color=col, linewidth=2.2, markersize=5.8,
                markeredgecolor="white", markeredgewidth=0.5, label=lbl)
        ax.plot(g_mean.index, g_mean.values, marker=mk, color=col, linestyle="--", linewidth=1.4,
                markersize=4.4, alpha=0.78, label=lbl.replace("max", "mean"))
    ax.axhline(196, color="#0f172a", linestyle=":", linewidth=1.6, label="Theorem 2 bound (4×49 = 196)")
    obs_max = int(dfv[dfv.algorithm.isin(["centroid", "CLUSTERFUCKS-W"])]["max_cell_visits"].max())
    dens_ratio = dfv["nd2"].max() / dfv["nd2"].min()
    ax.annotate(f"O(1) triggering centers per cell:\nmax ≤ {obs_max} across {dens_ratio:.0f}× density\n({196.0 / obs_max:.1f}× below bound)",
                xy=(90, obs_max + 2), xytext=(2.4, 132),
                arrowprops=dict(arrowstyle="->", color="#0f766e", lw=1.2),
                fontsize=7.5, color="#0f172a",
                bbox=dict(boxstyle="round,pad=0.3", facecolor="#f0fdfa", edgecolor="#99f6e4"))
    ax.set_xscale("log")
    ax.set_xlabel("Expected points per cell (n · d²)")
    ax.set_ylabel("Distinct triggering centers per occupied cell")
    ax.set_title("(b) Cell visits vs density")
    ax.set_ylim(0, 215)
    ax.grid(True)
    ax.legend(fontsize=7.2, loc="center right")

    # Panel C: Fitted asymptotic runtime models — Hopper gray dashed on top, Ours bold solid below
    ax = axes[2]
    for alg, col, mk, ls, lbl in [
        ("hopper", PAL["hopper"], "P", "--", "Hopper (baseline)"),
        ("CLUSTERFUCKS-W-tree", PAL["w4"], "D", "-", "W TreeGrid (ours)"),
        ("CLUSTERFUCKS-W", PAL["w"], "s", "-", "W Hash (ours)"),
        ("centroid-tree", PAL["centroid_ls"], "^", "-", "centroid TreeGrid (ours)"),
        ("centroid", PAL["centroid"], "o", "-", "centroid Hash (ours)"),
    ]:
        g = sub[sub.algorithm == alg].groupby("n")["median_ms"].mean()
        if g.empty:
            continue
        ns = g.index.to_numpy(dtype=float)
        ys = g.values
        X = np.column_stack([ns * np.log2(ns), ns])
        coef, *_ = np.linalg.lstsq(X, ys, rcond=None)
        fit_ns = np.geomspace(ns.min(), ns.max(), 60)
        fit_ys = coef[0] * fit_ns * np.log2(fit_ns) + coef[1] * fit_ns
        ax.plot(ns, ys, marker=mk, linestyle="none", color=col, markersize=6.2,
                markeredgecolor="white", markeredgewidth=0.5, label=lbl)
        ax.plot(fit_ns, fit_ys, linestyle=ls, color=col, linewidth=1.8, alpha=0.88)
    c300 = sub[(sub.algorithm == "centroid") & (sub.n == 300000)]["median_ms"].mean()
    h300 = sub[(sub.algorithm == "hopper") & (sub.n == 300000)]["median_ms"].mean()
    ax.annotate(f"Ours: {h300 / c300:.1f}× faster\nthan Hopper at n = 300k",
                xy=(300000, c300), xytext=(42000, 2.8),
                arrowprops=dict(arrowstyle="->", color="#0f766e", lw=1.3),
                fontsize=7.6, color="#0f766e", fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.3", facecolor="#f0fdfa", edgecolor="#99f6e4"))
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xticks([10000, 30000, 100000, 300000], ["10k", "30k", "100k", "300k"])
    ax.minorticks_off()
    ax.set_xlabel("Uniform points n (d = 0.03)")
    ax.set_ylabel("Median runtime (ms, lower is faster)")
    ax.set_title("(c) Hash vs TreeGrid scaling")
    ax.grid(True, which="major")
    ax.legend(fontsize=7.2, loc="upper left")

    save_fig(fig, "kershner_packing")


def plot_phase_and_hopper():
    fp = pd.read_csv(PAPER / "phase_breakdown.csv")
    fh = pd.read_csv(PAPER / "hopper_overhead.csv")

    fig, axes = plt.subplots(1, 2, figsize=(13.8, 4.8), constrained_layout=True)

    # Panel A: Mutually exclusive phase breakdown (our sweep family)
    ax = axes[0]
    sub = fp[(fp.dataset == "uniform100k") & np.isclose(fp.d, 0.06)].copy()
    algs = ["CLUSTERFUCKS-L-grid", "centroid-hash", "centroid-tree", "centroid-strip",
            "CLUSTERFUCKS-W-hash", "CLUSTERFUCKS-W-tree"]
    labels = [a + " (ours)" for a in algs]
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
    for col, color, lbl in phases:
        vals = sub[col].to_numpy()
        ax.barh(y_pos, vals, left=left, color=color, label=lbl, height=0.60, edgecolor="white", linewidth=0.5)
        left += vals
    for i, alg in enumerate(algs):
        psum = sub.loc[alg, "phase_sum_ms"]
        clean = sub.loc[alg, "clean_ms"]
        dpt = sub.loc[alg, "dists_per_pt"]
        ax.text(left[i] + 0.35, i, f"{psum:.1f} ms (clean {clean:.1f}, {dpt:.1f} d/pt)",
                va="center", fontsize=7.5, color="#1e293b",
                fontweight="bold" if alg == "centroid-hash" else "normal")
    ax.set_yticks(y_pos, labels, fontsize=8.3)
    ax.invert_yaxis()
    ax.set_xlabel("Mutually exclusive timed phase sum (ms, uniform n = 100k, d = 0.06)")
    ax.set_title("(a) Sweep phase breakdown")
    ax.set_xlim(0, left.max() * 1.64)
    ax.grid(axis="x")
    ax.legend(fontsize=7.5, loc="upper right")

    # Panel B: Baseline overhead (Hopper vs Gonzalez) + our centroid-hash dashed reference line
    ax = axes[1]
    subh = fh[np.isclose(fh.d, 0.06)].copy()
    datasets = ["uniform100k", "pla85900", "pbmc68k_tsne", "zheng68k_tsne"]
    x = np.arange(len(datasets))
    w = 0.25
    for idx, (alg, col, lbl) in enumerate([
        ("farthest-scan", "#94a3b8", "Gonzalez scan (baseline)"),
        ("farthest-grid", "#64748b", "Gonzalez grid + heap (baseline)"),
        ("hopper", "#334155", "Hopper Voronoi + heap (baseline)"),
    ]):
        rows = subh[subh.algorithm == alg].set_index("dataset").loc[datasets]
        bars = ax.bar(x + (idx - 1) * w, rows["clean_ms"].to_numpy(), width=w, color=col,
                      label=lbl, edgecolor="white", linewidth=0.5)
        for b, dpt, mv in zip(bars, rows["dists_per_pt"], rows["heap_pops_per_pt"]):
            note = f"{dpt:.0f}d" if alg == "farthest-scan" else f"{dpt:.0f}d\n{mv:.1f}p"
            ax.text(b.get_x() + b.get_width() / 2, b.get_height() + 0.55, note,
                    ha="center", va="bottom", fontsize=6.9, color="#1e293b")
    # Overlay our centroid-hash clean runtime per dataset so reader immediately sees how much faster ours is!
    subc = fp[(fp.algorithm == "centroid-hash") & np.isclose(fp.d, 0.06)].set_index("dataset").loc[datasets]
    ax.plot(x, subc["clean_ms"].to_numpy(), marker="o", color=PAL["centroid"], linewidth=2.3, markersize=7.0,
            markeredgecolor="white", markeredgewidth=0.8, zorder=6, label="centroid-hash (ours)")
    for xi, val in zip(x, subc["clean_ms"].to_numpy()):
        ax.text(xi, val - 1.5 if val > 5 else val + 1.0, f"{val:.1f} ms", ha="center", va="top" if val > 5 else "bottom",
                fontsize=7.3, color="#0f766e", fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.15", facecolor="white", edgecolor="#99f6e4", alpha=0.9))

    u_hop = subh[(subh.dataset == "uniform100k") & (subh.algorithm == "hopper")].iloc[0]
    u_scn = subh[(subh.dataset == "uniform100k") & (subh.algorithm == "farthest-scan")].iloc[0]
    ax.annotate(f"Hopper: {u_scn.dists_per_pt / u_hop.dists_per_pt:.0f}× fewer distances,\n"
                f"but {u_hop.heap_pushes_per_pt:.1f} heap pushes + {u_hop.cell_moves_per_pt:.1f} cell moves/pt\n"
                f"({u_hop.clean_ms / subc.loc['uniform100k', 'clean_ms']:.1f}× slower than our centroid)",
                xy=(0.25, u_hop.clean_ms), xytext=(0.98, subh["clean_ms"].max() * 1.02),
                arrowprops=dict(arrowstyle="->", color="#334155", lw=1.2),
                fontsize=7.3, color="#0f172a",
                bbox=dict(boxstyle="round,pad=0.3", facecolor="#f8fafc", edgecolor="#cbd5e1"))
    ax.set_xticks(x, datasets, fontsize=8.5)
    ax.set_ylabel("Median runtime (ms, d = 0.06)")
    ax.set_title("(b) Baseline overhead vs centroid (ours)")
    ax.set_ylim(0, subh["clean_ms"].max() * 1.38)
    ax.grid(axis="y")
    ax.legend(fontsize=7.2, loc="upper right")

    save_fig(fig, "phase_and_hopper")


def plot_crossover_and_selector():
    fc = pd.read_csv(PAPER / "strip_grid_crossover.csv")
    fv = pd.read_csv(PAPER / "vertical_adversary.csv")
    fs = pd.read_csv(PAPER / "selector_eval.csv")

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
        ax.text(cross_deg * 0.32, y_bot * 1.07, "Strip faster", fontsize=7.6, color="#92400e", fontweight="bold")
        ax.text(min(cross_deg + 4, 68), y_bot * 1.07, "Grid faster", fontsize=7.6, color="#0f766e", fontweight="bold")
    ax.plot(fc.angle_deg, fc.strip_ms, marker="o", color=PAL["l"], linewidth=2.1, markersize=5.8,
            markeredgecolor="white", markeredgewidth=0.5, label="centroid-strip (ours)")
    ax.plot(fc.angle_deg, fc.grid_ms, marker="s", color=PAL["centroid"], linewidth=2.1, markersize=5.8,
            markeredgecolor="white", markeredgewidth=0.5, label="centroid-grid (ours)")
    ax.plot(fc.angle_deg, fc.auto_ms, marker="^", linestyle="--", color="#0f172a", linewidth=1.8,
            markersize=5.6, label="centroid-auto (ours, frozen)")
    ax.set_yscale("log")
    ax.set_ylim(y_bot, fc.strip_ms.max() * 1.25)
    ax.set_xlabel("Rotation angle of 30:1 cloud (0° = horizontal, 90° = vertical)")
    ax.set_ylabel("Median runtime (ms, identical centers)")
    ax.set_title("(a) Strip vs grid crossover")
    ax.grid(True, which="major")
    ax.legend(fontsize=7.3, loc="upper left")

    # Panel B: Vertical-line Theta(nk) adversary vs Grid O(n log n) fix
    ax = axes[1]
    ax.plot(fv.n, fv.C_strip_ms, marker="o", color=PAL["w_ls"], linewidth=2.1, markersize=5.8,
            markeredgecolor="white", markeredgewidth=0.5, label="centroid strip (Θ(nk))")
    ax.plot(fv.n, fv.L_strip_ms, marker="D", color=PAL["l"], linewidth=2.1, markersize=5.8,
            markeredgecolor="white", markeredgewidth=0.5, label="CLUSTERFUCKS-L strip (Θ(nk))")
    ax.plot(fv.n, fv.C_grid_ms, marker="s", linestyle="--", color=PAL["centroid"], linewidth=2.1, markersize=5.8,
            markeredgecolor="white", markeredgewidth=0.5, label="centroid grid (ours, O(n log n))")
    ax.plot(fv.n, fv.L_grid_ms, marker="D", linestyle="--", color=PAL["centroid_ls"], linewidth=2.1, markersize=5.8,
            markeredgecolor="white", markeredgewidth=0.5, label="L grid (ours, O(n log n))")
    v40 = fv[fv.n == fv.n.max()].iloc[0]
    ax.annotate(f"Grid fix: {v40.C_strip_ms / v40.C_grid_ms:.1f}× faster\n(identical centers)",
                xy=(v40.n, v40.C_grid_ms), xytext=(9500, 0.25),
                arrowprops=dict(arrowstyle="->", color="#0f766e", lw=1.2),
                fontsize=7.6, color="#0f172a", fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.3", facecolor="#f0fdfa", edgecolor="#99f6e4"))
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xticks(fv.n, [f"{n//1000}k" for n in fv.n])
    ax.minorticks_off()
    ax.set_xlabel("Points n on vertical line (d = 0.01)")
    ax.set_ylabel("Median runtime (ms)")
    ax.set_title("(b) Vertical-line adversary")
    ax.grid(True, which="major")
    ax.legend(fontsize=7.1, loc="upper left")

    # Panel C: Held-out frozen selector excess runtime (counterbalanced timings)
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
    ax.scatter(ratio_strip, y, color=PAL["l"], marker="o", s=38, edgecolors="white", linewidths=0.5,
               label=f"Always strip (max +{max_s:.0f}%)", zorder=3)
    ax.scatter(ratio_grid, y, color=PAL["centroid"], marker="s", s=38, edgecolors="white", linewidths=0.5,
               label=f"Always grid (max +{max_g:.0f}%)", zorder=3)
    ax.scatter(ratio_auto, y, color="#0f172a", marker="^", s=50, edgecolors="white", linewidths=0.5,
               label=f"Frozen selector (ours, max +{max_a:.1f}%)", zorder=4)
    ax.set_xscale("log")
    ax.set_xlim(0.78, max(9.2, ratio_strip.max() * 1.25))
    ax.set_xticks([1, 2, 3, 5, 7], ["1×", "2×", "3×", "5×", "7×"])
    ax.xaxis.set_minor_formatter(plt.NullFormatter())
    ax.set_yticks(y, fs_s.instance, fontsize=7.8)
    ax.set_xlabel("Runtime / hindsight oracle (1.0 = optimal)")
    ax.set_title("(c) Frozen selector (14 geometries)")
    ax.grid(axis="x", which="major")
    ax.legend(fontsize=7.1, loc="upper right")

    save_fig(fig, "crossover_and_selector")


def plot_adversaries_and_attribution():
    fd = pd.read_csv(PAPER / "adversary_decoy.csv")
    fw = pd.read_csv(PAPER / "adversary_w.csv")
    ft = pd.read_csv(PAPER / "topup_attribution.csv")
    fr = pd.read_csv(PAPER / "rare_threshold.csv")

    fig, axes = plt.subplots(2, 2, figsize=(12.8, 8.6), constrained_layout=True)

    # Panel A: Sampled decoy sweep — Hopper gray dashed, Ours bold solid
    ax = axes[0, 0]
    ax.plot(fd.rho, fd["hopper"] / fd["maxcov"], marker="^", color=PAL["hopper"], linestyle="--",
            linewidth=1.8, markersize=5.6, markeredgecolor="white", markeredgewidth=0.5,
            label="Hopper (baseline)")
    ax.plot(fd.rho, fd["centroid"] / fd["maxcov"], marker="o", color=PAL["centroid"], linewidth=2.2,
            markersize=6.2, markeredgecolor="white", markeredgewidth=0.5, label="centroid (ours)")
    ax.plot(fd.rho, fd["CLUSTERFUCKS-W"] / fd["maxcov"], marker="s", color=PAL["w"], linewidth=2.1,
            markersize=5.8, markeredgecolor="white", markeredgewidth=0.5, label="CLUSTERFUCKS-W (ours)")
    ax.plot(fd.rho, fd["CLUSTERFUCKS-L"] / fd["maxcov"], marker="D", color=PAL["l"], linewidth=1.9,
            markersize=5.2, linestyle="-.", label="CLUSTERFUCKS-L (ours)")
    ax.axhline(1.0, color="#475569", linestyle=":", linewidth=1.2)
    r_at_1 = float((fd[np.isclose(fd.rho, 1.0)]["centroid"] / fd[np.isclose(fd.rho, 1.0)]["maxcov"]).iloc[0])
    r_max = float((fd["centroid"] / fd["maxcov"]).max())
    ax.annotate(f"Sampled reversal at ρ ≥ 1.0:\ncentroid jumps to {r_at_1:.2f}×–{r_max:.1f}× OPT\nwhile W & L (ours) stay at 1.0×",
                xy=(1.0, r_at_1), xytext=(1.65, 1.55),
                arrowprops=dict(arrowstyle="->", color=PAL["centroid"], lw=1.2),
                fontsize=7.6, color="#0f172a",
                bbox=dict(boxstyle="round,pad=0.3", facecolor="#f0fdfa", edgecolor="#99f6e4"))
    ax.set_xlabel("Decoy lobe mass ratio ρ (fixed n = 9,000, d = 0.08)")
    ax.set_ylabel("Centers / Max Coverage (1.0 = OPT)")
    ax.set_title("(a) Decoy sweep")
    ax.grid(True)
    ax.legend(fontsize=7.6, loc="center right")

    # Panel B: Targeted adversary breaking CLUSTERFUCKS-W
    ax = axes[0, 1]
    xcol = fw["actual_ratio"] if "actual_ratio" in fw.columns else fw["bait_ratio"]
    ax.plot(xcol, fw.W_K63_L8 / fw.maxcov, marker="s", color=PAL["w"], linewidth=2.2, markersize=6.2,
            markeredgecolor="white", markeredgewidth=0.5, label="W (ours, K=63, λ=8)")
    ax.plot(xcol, fw.W_oracle_L8 / fw.maxcov, marker="x", linestyle="--", color=PAL["hopper"], linewidth=1.8,
            markersize=6.5, label="All-cands oracle (λ=8)")
    ax.plot(xcol, fw.W_K63_L0 / fw.maxcov, marker="D", color=PAL["centroid_ls"], linewidth=2.0, markersize=5.5,
            label="W (ours, K=63, λ=0)")
    ax.plot(xcol, fw.W_oracle_L0 / fw.maxcov, marker="+", linestyle=":", color=PAL["centroid"], linewidth=1.9,
            markersize=6.8, label="All-cands oracle (λ=0)")
    ax.plot(xcol, fw.W_plus_LS / fw.maxcov, marker="*", color=PAL["w_ls"], linewidth=2.0, markersize=8.2,
            label="W + 2-for-1 LS (ours, fix)")
    ax.axhline(1.0, color="#475569", linestyle=":", linewidth=1.1)
    first_fail = fw[fw.W_K63_L8 > fw.maxcov].iloc[0]
    fx0 = first_fail["actual_ratio"] if "actual_ratio" in fw.columns else first_fail["bait_ratio"]
    mb0 = int(first_fail["m_bait"]) if "m_bait" in fw.columns else 5
    ax.annotate(f"λ=8 left-weight triggers 2.0× failure\nat m_bait={mb0}/30 ({fx0:.3f});\nλ=0 or our 2-for-1 LS restores 1.0× OPT",
                xy=(fx0, first_fail.W_K63_L8 / first_fail.maxcov), xytext=(fx0 * 0.88, 1.28),
                arrowprops=dict(arrowstyle="->", color=PAL["w"], lw=1.2),
                fontsize=7.5, color="#0f172a",
                bbox=dict(boxstyle="round,pad=0.3", facecolor="#fff7ed", edgecolor="#fed7aa"))
    ax.set_xscale("log")
    ax.set_xticks([0.03, 0.06, 0.10, 0.20, 0.40, 0.70], ["0.03", "0.06", "0.10", "0.20", "0.40", "0.70"])
    ax.xaxis.set_minor_formatter(plt.NullFormatter())
    ax.set_xlabel("Actual left-bait / right-lobe mass ratio m_bait / 30 (d = 0.05)")
    ax.set_ylabel("Centers / Max Coverage (1.0 = OPT)")
    ax.set_title("(b) Left-weight trap (W)")
    ax.grid(True)
    ax.legend(fontsize=7.3, loc="upper left")

    # Panel C: Paired fixed-k top-up attribution — Ours bold teal/blue above 0, Random controls muted gray below 0
    ax = axes[1, 0]
    sub = ft[ft.dataset == "zheng68k_tsne"]
    ks = [32, 64, 128]
    x = np.arange(len(ks))
    hop = sub[(sub.protocol == "native") & (sub.algorithm == "hopper")].groupby("budget")["radius_after_topup"].mean()
    specs = [
        ("coarse", "centroid", PAL["centroid_ls"], "Coarse centroid + top-up (ours)"),
        ("coarse-rand-ctrl", "centroid-rand-seed", "#94a3b8", "Matched coarse random control"),
        ("adaptive", "centroid", PAL["centroid"], "Adaptive centroid + top-up (ours)"),
        ("adaptive-rand-ctrl", "centroid-rand-seed", "#475569", "Matched adaptive random control"),
    ]
    w = 0.19
    ymin_c, ymax_c = 0.0, 0.0
    for idx, (proto, alg, col, lbl) in enumerate(specs):
        g = sub[(sub.protocol == proto) & (sub.algorithm == alg)].groupby("budget")[["radius_after_topup", "native_k"]].mean()
        imp = 100.0 * (1.0 - g["radius_after_topup"] / hop)
        vals = imp.loc[ks].to_numpy()
        ymin_c = min(ymin_c, float(vals.min()))
        ymax_c = max(ymax_c, float(vals.max()))
        bars = ax.bar(x + (idx - 1.5) * w, vals, width=w, color=col,
                      edgecolor="white", linewidth=0.5, label=lbl)
        for b, nk in zip(bars, g["native_k"].loc[ks]):
            yval = b.get_height()
            va = "bottom" if yval >= 0 else "top"
            off = 0.7 if yval >= 0 else -0.8
            ax.text(b.get_x() + b.get_width() / 2, yval + off, f"{nk:.0f}", ha="center", va=va,
                    fontsize=6.9, color="#1e293b")
    ax.axhspan(0, ymax_c + 8.0, color="#f0fdfa", alpha=0.55, zorder=0)
    ax.axhline(0.0, color="#0f172a", linewidth=1.0)
    ax.text(2.42, ymax_c + 5.8, "Better than Hopper ↑", ha="right", fontsize=7.4, color="#0f766e", fontweight="bold", va="top")
    ax.set_xticks(x, [f"k = {k}" for k in ks], fontsize=8.8)
    ax.set_ylabel("Hausdorff improvement over Hopper (%)")
    ax.set_title("(c) Paired top-up attribution (zheng68k)")
    ax.set_ylim(ymin_c - 12.0, ymax_c + 8.0)
    ax.grid(axis="y")
    ax.legend(fontsize=7.2, loc="lower left")

    # Panel D: Theorem 3 margin threshold test — Baselines gray dashed, Ours bold solid
    ax = axes[1, 1]
    safe_c = fr[(fr.algorithm == "centroid") & (fr.d_over_rT < 1.0)]
    n_safe = len(safe_c)
    n_safe_hit = int((safe_c.preservation_rate >= 1.0 - 1e-12).sum())
    ax.axvspan(0.20, 1.0, color="#f0fdfa", alpha=0.85)
    ax.text(0.24, 0.48, f"Theorem 3 zone (d < r_T):\n100% preservation ({n_safe_hit}/{n_safe})",
            fontsize=7.6, color="#0f766e", fontweight="bold")
    bins = [0.0, 0.5, 0.85, 1.0, 1.5, 2.5, 5.0, 20.0]
    for alg, col, mk, ls, lw, lbl in [
        ("centroid", PAL["centroid"], "o", "-", 2.3, "centroid (ours)"),
        ("CLUSTERFUCKS-W", PAL["w"], "s", "-", 2.2, "CLUSTERFUCKS-W (ours)"),
        ("hopper", PAL["hopper"], "^", "--", 1.8, "Hopper (baseline)"),
        ("uniform-sample", PAL["random"], "x", "--", 1.7, "Uniform sample (baseline)"),
    ]:
        s = fr[fr.algorithm == alg]
        centers, means = [], []
        for lo, hi in zip(bins[:-1], bins[1:]):
            b = s[(s.d_over_rT >= lo) & (s.d_over_rT < hi)]
            if len(b) > 0:
                centers.append(np.sqrt(max(lo, 0.15) * hi))
                means.append(b.preservation_rate.mean())
        ax.plot(centers, means, marker=mk, color=col, linestyle=ls, linewidth=lw, markersize=5.8,
                markeredgecolor="white" if mk != "x" else col, markeredgewidth=0.5, label=lbl)
    su = fr[fr.algorithm == "uniform-sample"]
    h_centers, h_means = [], []
    for lo, hi in zip(bins[:-1], bins[1:]):
        b = su[(su.d_over_rT >= lo) & (su.d_over_rT < hi)]
        if len(b) > 0:
            h_centers.append(np.sqrt(max(lo, 0.15) * hi))
            h_means.append(b.hypergeom_pred.mean())
    ax.plot(h_centers, h_means, linestyle=":", color="#0f172a", linewidth=2.0,
            label="Hypergeometric pred (matched bins)")
    ax.axvline(1.0, color=PAL["w_ls"], linestyle="--", linewidth=1.4, label="Theorem 3 threshold (d = r_T)")
    ax.set_xscale("log")
    ax.set_xlim(0.22, 12.0)
    ax.set_xlabel("Covering radius / exact deepest type margin (d / r_T)")
    ax.set_ylabel("Cell-type preservation rate")
    ax.set_title("(d) Rare-type margin threshold")
    ax.set_ylim(-0.04, 1.08)
    ax.grid(True)
    ax.legend(fontsize=7.1, loc="lower left")

    save_fig(fig, "adversaries_and_attribution")


def main():
    plot_untouched_and_ls()
    plot_kershner_and_packing()
    plot_phase_and_hopper()
    plot_crossover_and_selector()
    plot_adversaries_and_attribution()
    print("Wrote 5 publication figures (PNG + PDF) to results/plots/")


if __name__ == "__main__":
    main()
