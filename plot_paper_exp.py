"""Plot publication-grade figures for the Karger-rubric experiments from results/paper/*.csv."""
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
    "grid.alpha": 0.6,
    "legend.frameon": True,
    "legend.facecolor": "white",
    "legend.edgecolor": "#cbd5e1",
    "legend.framealpha": 0.94,
    "savefig.facecolor": "white",
})

PAL = {
    "centroid": "#0f766e",
    "centroid_ls": "#0891b2",
    "w": "#c2410c",
    "w_ls": "#7e22ce",
    "l": "#d97706",
    "l_grid": "#0284c7",
    "hopper": "#334155",
    "hopper4": "#64748b",
    "maxcov": "#9333ea",
    "random": "#94a3b8",
    "accent": "#be123c",
}


def save_fig(fig, stem):
    for ext in ("png", "pdf"):
        fig.savefig(PLOTS / f"{stem}.{ext}", dpi=200, bbox_inches="tight")
    plt.close(fig)


def plot_untouched_and_ls():
    """Hero figure: Exact OPT/LP gap closure via 2-for-1 LS + Untouched TSPLIB Pareto frontier."""
    fls = pd.read_csv(PAPER / "local_search_lp.csv")
    fuv = pd.read_csv(PAPER / "untouched_validation.csv")

    fig, axes = plt.subplots(1, 2, figsize=(13.6, 5.0), constrained_layout=True)

    # Panel A: Gap to Exact ILP OPT (202 solved) and LP lower bound (237 total)
    ax = axes[0]
    order = [
        ("hopper", "Hopper (1-start)", PAL["hopper"]),
        ("hopper-best4", "Hopper-best4 (4-start)", PAL["hopper4"]),
        ("centroid", "centroid", PAL["centroid"]),
        ("centroid-best4", "centroid-best4", "#14b8a6"),
        ("CLUSTERFUCKS-W", "CLUSTERFUCKS-W", PAL["w"]),
        ("centroid+LS", "centroid + 2-for-1 LS", PAL["centroid_ls"]),
        ("CLUSTERFUCKS-W-best4", "W-best4", "#ea580c"),
        ("CLUSTERFUCKS-W+LS", "W + 2-for-1 LS", PAL["w_ls"]),
        ("CLUSTERFUCKS-W-best4+LS", "W-best4 + 2-for-1 LS", "#581c87"),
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
    colors = [c for _, _, c in order]

    ax.barh(y, [v - 1.0 for v in opt_vals], left=1.0, height=0.58,
            color=colors, alpha=0.88, edgecolor="none",
            label=f"Mean centers / Exact ILP OPT ({n_opt} instances)")
    ax.scatter(lp_vals, y, marker="D", s=34, color="#0f172a", zorder=5,
               edgecolor="white", linewidth=0.6,
               label=f"Mean centers / Fractional LP ({n_lp} instances)")
    ax.axvline(1.0, color="#0f172a", linewidth=1.2)
    ax.axvspan(0.98, 1.0, color="#f1f5f9", alpha=0.8)

    for i, (alg, _, _) in enumerate(order):
        o = opt_vals[i]
        l = lp_vals[i]
        t = ms_means[alg]
        tag = f"{o:.3f}× OPT  ({l:.3f}× LP, {t:.2f} ms)"
        ax.text(max(o, l) + 0.015, i, tag, va="center", fontsize=7.6, color="#1e293b",
                fontweight="bold" if "+LS" in alg else "normal")

    ax.set_yticks(y, [lbl for _, lbl, _ in order], fontsize=8.5)
    ax.invert_yaxis()
    ax.set_xlim(0.99, 1.98)
    ax.set_xlabel("Approximation ratio (1.00 = exact optimum)")
    ax.set_title("A. Closing the gap to exact OPT via 2-for-1 local search")
    ax.grid(axis="x")
    ax.legend(fontsize=7.6, loc="lower right")

    # Panel B: Untouched TSPLIB Pareto frontier (derived dynamically from CSV)
    ax = axes[1]
    hop = fuv[fuv.algorithm == "hopper"].set_index(["dataset", "d"])["centers"]
    fuv = fuv.copy()
    fuv["ratio_hopper"] = fuv.apply(lambda r: r["centers"] / hop.loc[(r["dataset"], r["d"])], axis=1)
    agg = fuv.groupby("algorithm").agg(
        ratio=("ratio_hopper", "mean"),
        ms=("median_ms", "mean"),
    )

    # Compute true Pareto frontier (lower ms and lower ratio) dynamically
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

    specs = [
        ("random", "Random", PAL["random"], "x", 60, (6, 4)),
        ("CLUSTERFUCKS-L", "CLUSTERFUCKS-L", PAL["l"], "D", 64, (8, -3)),
        ("centroid", f"centroid\n({c_spd:.1f}× faster, −{c_red:.1f}%)", PAL["centroid"], "o", 82, (-34, -32)),
        ("centroid+LS", f"centroid + LS\n({cls_spd:.1f}× faster, −{cls_red:.1f}%)", PAL["centroid_ls"], "v", 92, (-88, -26)),
        ("centroid-best4", "centroid-best4", "#14b8a6", "^", 62, (7, 4)),
        ("CLUSTERFUCKS-W", "W", PAL["w"], "s", 68, (-16, 7)),
        ("CLUSTERFUCKS-W+LS", f"W + LS (−{wls_red:.1f}%)", PAL["w_ls"], "*", 130, (9, -4)),
        ("CLUSTERFUCKS-W-best4", "W-best4", "#ea580c", "P", 68, (8, -3)),
        ("hopper", "Hopper (1.00×)", PAL["hopper"], "s", 76, (-8, 8)),
        ("hopper-best4", "Hopper-best4", PAL["hopper4"], "s", 62, (6, 4)),
        ("maxcov", "Max Coverage", PAL["maxcov"], "^", 68, (-64, 7)),
    ]

    fx = [agg.loc[a, "ms"] for a in frontier_algs]
    fy = [agg.loc[a, "ratio"] for a in frontier_algs]
    ax.plot(fx, fy, color="#0f766e", linestyle="--", linewidth=1.6, alpha=0.65, zorder=2,
            label="Pareto frontier (faster & fewer centers)")

    for alg, lbl, col, mk, sz, (dx, dy) in specs:
        if alg not in agg.index:
            continue
        xval, yval = agg.loc[alg, "ms"], agg.loc[alg, "ratio"]
        edge = "white" if mk != "x" else None
        ax.scatter(xval, yval, color=col, marker=mk, s=sz, zorder=4,
                   edgecolors=edge, linewidths=0.7)
        weight = "bold" if alg in ("centroid", "centroid+LS", "CLUSTERFUCKS-W+LS") else "normal"
        ax.annotate(lbl, (xval, yval), xytext=(dx, dy), textcoords="offset points",
                    fontsize=7.6, color="#0f172a" if weight == "bold" else "#334155",
                    fontweight=weight)

    ax.axhline(1.0, color="#64748b", linestyle=":", linewidth=1.1)
    ax.set_xscale("log")
    ax.set_xlim(0.14, 240)
    ax.set_ylim(0.625, 1.07)
    ax.set_xlabel("Mean median runtime (ms, log scale)")
    ax.set_ylabel("Mean centers / Hopper (lower is better)")
    ax.set_title("B. Untouched TSPLIB validation (brd14051, d15112, d18512, rl11849)")
    ax.grid(True, which="major")
    ax.legend(fontsize=7.8, loc="lower right")

    save_fig(fig, "untouched_and_ls")


def plot_kershner_and_packing():
    df = pd.read_csv(PAPER / "kershner_packing.csv")
    fig, axes = plt.subplots(1, 3, figsize=(14.6, 4.5), constrained_layout=True)

    # Panel A: Kershner covering constant k * d^2 on uniform [0,1]^2 (d = 0.03)
    ax = axes[0]
    sub = df[np.isclose(df.d, 0.03)]
    order = [
        ("random", PAL["random"], "x", "Random greedy"),
        ("hopper", PAL["hopper"], "s", "Hopper (Gonzalez)"),
        ("maxcov", PAL["maxcov"], "^", "Max Coverage"),
        ("CLUSTERFUCKS-L", PAL["l"], "D", "CLUSTERFUCKS-L"),
        ("CLUSTERFUCKS-W", PAL["w"], "P", "CLUSTERFUCKS-W"),
        ("centroid", PAL["centroid"], "o", "centroid"),
        ("centroid+LS", PAL["centroid_ls"], "v", "centroid + 2-for-1 LS"),
        ("CLUSTERFUCKS-W+LS", PAL["w_ls"], "*", "W + 2-for-1 LS"),
    ]
    for alg, col, mk, lbl in order:
        g = sub[sub.algorithm == alg].groupby("n")["kd2"].mean()
        if g.empty:
            continue
        ax.plot(g.index, g.values, marker=mk, color=col, linewidth=2.0, markersize=6.0,
                markeredgecolor="white" if mk != "x" else col, markeredgewidth=0.5, label=lbl)
    ax.axhline(KERSHNER, color="#0f172a", linestyle="--", linewidth=1.4,
               label=f"Continuum Kershner 2/(3√3) = {KERSHNER:.3f}")
    ax.axhspan(0.35, KERSHNER, color="#e2e8f0", alpha=0.55)
    ax.text(11500, 0.363, "Continuum Kershner reference (finite samples may vary)",
            fontsize=6.9, color="#475569", style="italic")

    ax.set_xscale("log")
    ax.set_xticks([10000, 30000, 100000, 300000], ["10k", "30k", "100k", "300k"])
    ax.minorticks_off()
    ax.set_xlabel("Uniform points n (d = 0.03)")
    ax.set_ylabel("Covering density k · d²")
    ax.set_title("A. Asymptotic Kershner constant (uniform [0,1]²)")
    ax.set_ylim(0.355, 0.86)
    ax.grid(True)
    ax.legend(fontsize=6.9, ncol=2, loc="upper left")

    # Panel B: Theorem 2 distinct triggering centers per occupied cell vs density n*d^2
    ax = axes[1]
    dfv = df[df["max_cell_visits"].notna()].copy()
    dfv["nd2"] = dfv.n * dfv.d * dfv.d
    for alg, col, mk, lbl in [
        ("centroid", PAL["centroid"], "o", "centroid (max cell visits)"),
        ("CLUSTERFUCKS-W", PAL["w"], "s", "CLUSTERFUCKS-W (max cell visits)"),
    ]:
        g_max = dfv[dfv.algorithm == alg].groupby("nd2")["max_cell_visits"].max()
        g_mean = dfv[dfv.algorithm == alg].groupby("nd2")["mean_cell_visits"].mean()
        ax.plot(g_max.index, g_max.values, marker=mk, color=col, linewidth=2.1, markersize=5.8,
                markeredgecolor="white", markeredgewidth=0.5, label=lbl)
        ax.plot(g_mean.index, g_mean.values, marker=mk, color=col, linestyle="--", linewidth=1.4,
                markersize=4.4, alpha=0.78, label=lbl.replace("max", "mean"))
    ax.axhline(196, color="#0f172a", linestyle=":", linewidth=1.6, label="Theorem 2 bound (4×49 = 196)")
    obs_max = int(dfv[dfv.algorithm.isin(["centroid", "CLUSTERFUCKS-W"])]["max_cell_visits"].max())
    dens_ratio = dfv["nd2"].max() / dfv["nd2"].min()
    ax.annotate(f"Observed max ≤ {obs_max} across {dens_ratio:.0f}× density\n({196.0 / obs_max:.1f}× below worst-case bound)",
                xy=(90, obs_max + 2), xytext=(2.4, 140),
                arrowprops=dict(arrowstyle="->", color="#0f766e", lw=1.2),
                fontsize=7.6, color="#0f172a",
                bbox=dict(boxstyle="round,pad=0.3", facecolor="#f0fdfa", edgecolor="#99f6e4"))
    ax.set_xscale("log")
    ax.set_xlabel("Expected points per cell (n · d²)")
    ax.set_ylabel("Distinct triggering centers per occupied cell")
    ax.set_title("B. Theorem 2 verification: O(1) cell visits vs density")
    ax.set_ylim(0, 215)
    ax.grid(True)
    ax.legend(fontsize=7.2, loc="center right")

    # Panel C: Fitted asymptotic runtime models T = a n log2 n + b n (d = 0.03)
    ax = axes[2]
    for alg, col, mk, lbl in [
        ("hopper", PAL["hopper"], "P", "Hopper"),
        ("CLUSTERFUCKS-W-tree", "#ea580c", "D", "W (TreeGrid, deterministic)"),
        ("CLUSTERFUCKS-W", PAL["w"], "s", "W (Hash)"),
        ("centroid-tree", PAL["centroid_ls"], "^", "centroid (TreeGrid)"),
        ("centroid", PAL["centroid"], "o", "centroid (Hash)"),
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
        ax.plot(fit_ns, fit_ys, linestyle="-", color=col, linewidth=1.6, alpha=0.82)
    c300 = sub[(sub.algorithm == "centroid") & (sub.n == 300000)]["median_ms"].mean()
    h300 = sub[(sub.algorithm == "hopper") & (sub.n == 300000)]["median_ms"].mean()
    ax.annotate(f"{h300 / c300:.1f}× faster than Hopper\nat n = 300k",
                xy=(300000, c300), xytext=(55000, 3.2),
                arrowprops=dict(arrowstyle="->", color="#0f766e", lw=1.2),
                fontsize=7.6, color="#0f172a", fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.3", facecolor="#f0fdfa", edgecolor="#99f6e4"))
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xticks([10000, 30000, 100000, 300000], ["10k", "30k", "100k", "300k"])
    ax.minorticks_off()
    ax.set_xlabel("Uniform points n (d = 0.03)")
    ax.set_ylabel("Median runtime (ms)")
    ax.set_title("C. Fitted T(n) = a·n log₂n + b·n (Hash vs TreeGrid)")
    ax.grid(True, which="major")
    ax.legend(fontsize=7.2, loc="upper left")

    save_fig(fig, "kershner_packing")


def plot_phase_and_hopper():
    fp = pd.read_csv(PAPER / "phase_breakdown.csv")
    fh = pd.read_csv(PAPER / "hopper_overhead.csv")

    fig, axes = plt.subplots(1, 2, figsize=(13.8, 4.8), constrained_layout=True)

    # Panel A: Mutually exclusive phase breakdown (compacting traversal) on uniform100k d=0.06
    ax = axes[0]
    sub = fp[(fp.dataset == "uniform100k") & np.isclose(fp.d, 0.06)].copy()
    algs = ["CLUSTERFUCKS-L-grid", "centroid-hash", "centroid-tree", "centroid-strip",
            "CLUSTERFUCKS-W-hash", "CLUSTERFUCKS-W-tree"]
    sub = sub.set_index("algorithm").loc[algs]
    y_pos = np.arange(len(algs))
    phases = [
        ("sort_ms", "#475569", "Sort (O(n log n))"),
        ("grid_build_ms", "#0284c7", "Grid build"),
        ("enum_ms", "#0f766e", "Enumerate / gather"),
        ("score_ms", "#d97706", "Candidate scoring"),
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
    ax.set_yticks(y_pos, algs, fontsize=8.5)
    ax.invert_yaxis()
    ax.set_xlabel("Mutually exclusive timed phase sum (ms, uniform n = 100k, d = 0.06)")
    ax.set_title("A. Where time goes: core sweep phase breakdown")
    ax.set_xlim(0, left.max() * 1.62)
    ax.grid(axis="x")
    ax.legend(fontsize=7.5, loc="upper right")

    # Panel B: Hopper vs grid-farthest vs scan-farthest overhead inversion (d = 0.06)
    ax = axes[1]
    subh = fh[np.isclose(fh.d, 0.06)].copy()
    datasets = ["uniform100k", "pla85900", "pbmc68k_tsne", "zheng68k_tsne"]
    x = np.arange(len(datasets))
    w = 0.25
    for idx, (alg, col, lbl) in enumerate([
        ("farthest-scan", "#64748b", "Gonzalez scan (no heap)"),
        ("farthest-grid", "#0284c7", "Gonzalez grid + heap"),
        ("hopper", PAL["w"], "Hopper (Voronoi + heap)"),
    ]):
        rows = subh[subh.algorithm == alg].set_index("dataset").loc[datasets]
        bars = ax.bar(x + (idx - 1) * w, rows["clean_ms"].to_numpy(), width=w, color=col,
                      label=lbl, edgecolor="white", linewidth=0.5)
        for b, dpt, mv in zip(bars, rows["dists_per_pt"], rows["heap_pops_per_pt"]):
            note = f"{dpt:.0f}d" if alg == "farthest-scan" else f"{dpt:.0f}d\n{mv:.1f}p"
            ax.text(b.get_x() + b.get_width() / 2, b.get_height() + 0.55, note,
                    ha="center", va="bottom", fontsize=6.9, color="#1e293b")
    u_hop = subh[(subh.dataset == "uniform100k") & (subh.algorithm == "hopper")].iloc[0]
    u_scn = subh[(subh.dataset == "uniform100k") & (subh.algorithm == "farthest-scan")].iloc[0]
    ax.annotate(f"{u_scn.dists_per_pt / u_hop.dists_per_pt:.0f}× fewer distances than scan,\n"
                f"with {u_hop.heap_pushes_per_pt:.1f} heap pushes + {u_hop.cell_moves_per_pt:.1f} Voronoi\n"
                f"cell moves/pt (slower in 2D)",
                xy=(0.25, u_hop.clean_ms), xytext=(1.08, subh["clean_ms"].max() * 1.04),
                arrowprops=dict(arrowstyle="->", color=PAL["w"], lw=1.2),
                fontsize=7.3, color="#0f172a",
                bbox=dict(boxstyle="round,pad=0.3", facecolor="#fff7ed", edgecolor="#fed7aa"))
    ax.set_xticks(x, datasets, fontsize=8.6)
    ax.set_ylabel("Median runtime (ms, d = 0.06)")
    ax.set_title("B. Hopper vs Gonzalez overhead (d=evals/pt, p=heap pops/pt)", fontsize=10.2)
    ax.set_ylim(0, subh["clean_ms"].max() * 1.36)
    ax.grid(axis="y")
    ax.legend(fontsize=7.5, loc="upper right")

    save_fig(fig, "phase_and_hopper")


def plot_crossover_and_selector():
    fc = pd.read_csv(PAPER / "strip_grid_crossover.csv")
    fv = pd.read_csv(PAPER / "vertical_adversary.csv")
    fs = pd.read_csv(PAPER / "selector_eval.csv")

    fig, axes = plt.subplots(1, 3, figsize=(14.8, 4.5), constrained_layout=True)

    # Panel A: Output-preserving strip vs grid rotation crossover + auto selector
    ax = axes[0]
    # Compute exact interpolated crossover angle where strip_ms crosses grid_ms
    diff = (fc.strip_ms - fc.grid_ms).to_numpy()
    angles = fc.angle_deg.to_numpy()
    cross_deg = 60.0
    for i in range(len(diff) - 1):
        if diff[i] <= 0 < diff[i + 1]:
            t = -diff[i] / (diff[i + 1] - diff[i])
            cross_deg = angles[i] + t * (angles[i + 1] - angles[i])
            break
    ax.axvspan(0, cross_deg, color="#fffbeb", alpha=0.75)
    ax.axvspan(cross_deg, 90, color="#f0fdfa", alpha=0.75)
    ax.axvline(cross_deg, color="#64748b", linestyle=":", linewidth=1.1)
    y_bot = min(fc.strip_ms.min(), fc.grid_ms.min(), fc.auto_ms.min()) * 0.84
    ax.text(cross_deg * 0.32, y_bot * 1.07, "Strip faster", fontsize=7.6, color="#92400e", fontweight="bold")
    ax.text(min(cross_deg + 4, 68), y_bot * 1.07, "Grid faster", fontsize=7.6, color="#0f766e", fontweight="bold")
    ax.plot(fc.angle_deg, fc.strip_ms, marker="o", color=PAL["l"], linewidth=2.1, markersize=5.8,
            markeredgecolor="white", markeredgewidth=0.5, label="centroid-strip")
    ax.plot(fc.angle_deg, fc.grid_ms, marker="s", color=PAL["centroid"], linewidth=2.1, markersize=5.8,
            markeredgecolor="white", markeredgewidth=0.5, label="centroid-grid (Hash)")
    ax.plot(fc.angle_deg, fc.auto_ms, marker="^", linestyle="--", color="#0f172a", linewidth=1.8,
            markersize=5.6, label="centroid-auto (frozen)")
    ax.set_yscale("log")
    ax.set_ylim(y_bot, fc.strip_ms.max() * 1.25)
    ax.set_xlabel("Rotation angle of 30:1 cloud (0° = horizontal, 90° = vertical)")
    ax.set_ylabel("Median runtime (ms, identical centers)")
    ax.set_title("A. Output-preserving strip vs grid crossover (n = 40k)")
    ax.grid(True, which="major")
    ax.legend(fontsize=7.5, loc="upper left")

    # Panel B: Vertical-line Theta(nk) adversary vs Grid O(n log n) fix
    ax = axes[1]
    ax.plot(fv.n, fv.C_strip_ms, marker="o", color=PAL["accent"], linewidth=2.1, markersize=5.8,
            markeredgecolor="white", markeredgewidth=0.5, label="centroid (strip, Θ(nk))")
    ax.plot(fv.n, fv.L_strip_ms, marker="D", color=PAL["l"], linewidth=2.1, markersize=5.8,
            markeredgecolor="white", markeredgewidth=0.5, label="CLUSTERFUCKS-L (strip, Θ(nk))")
    ax.plot(fv.n, fv.C_grid_ms, marker="s", linestyle="--", color=PAL["centroid"], linewidth=2.1, markersize=5.8,
            markeredgecolor="white", markeredgewidth=0.5, label="centroid (grid, O(n log n))")
    ax.plot(fv.n, fv.L_grid_ms, marker="D", linestyle="--", color=PAL["l_grid"], linewidth=2.1, markersize=5.8,
            markeredgecolor="white", markeredgewidth=0.5, label="CLUSTERFUCKS-L (grid, O(n log n))")
    v40 = fv[fv.n == fv.n.max()].iloc[0]
    ax.annotate(f"{v40.C_strip_ms / v40.C_grid_ms:.1f}× faster\n(identical centers)",
                xy=(v40.n, v40.C_grid_ms), xytext=(11000, 0.25),
                arrowprops=dict(arrowstyle="->", color="#0f766e", lw=1.2),
                fontsize=7.6, color="#0f172a", fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.3", facecolor="#f0fdfa", edgecolor="#99f6e4"))
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xticks(fv.n, [f"{n//1000}k" for n in fv.n])
    ax.minorticks_off()
    ax.set_xlabel("Points n on vertical line (d = 0.01)")
    ax.set_ylabel("Median runtime (ms)")
    ax.set_title("B. Vertical-line runtime adversary & grid fix")
    ax.grid(True, which="major")
    ax.legend(fontsize=7.2, loc="upper left")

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
               label=f"Frozen selector (max +{max_a:.1f}%)", zorder=4)
    ax.set_xscale("log")
    ax.set_xlim(0.78, max(9.2, ratio_strip.max() * 1.25))
    ax.set_yticks(y, fs_s.instance, fontsize=7.8)
    ax.set_xlabel("Runtime / hindsight oracle (1.0 = optimal)")
    ax.set_title("C. Frozen selector across 14 held-out geometries")
    ax.grid(axis="x", which="major")
    ax.legend(fontsize=7.3, loc="upper right")

    save_fig(fig, "crossover_and_selector")


def plot_adversaries_and_attribution():
    fd = pd.read_csv(PAPER / "adversary_decoy.csv")
    fw = pd.read_csv(PAPER / "adversary_w.csv")
    ft = pd.read_csv(PAPER / "topup_attribution.csv")
    fr = pd.read_csv(PAPER / "rare_threshold.csv")

    fig, axes = plt.subplots(2, 2, figsize=(12.8, 8.6), constrained_layout=True)

    # Panel A: Continuous decoy4 sweep
    ax = axes[0, 0]
    ax.plot(fd.rho, fd["hopper"] / fd["maxcov"], marker="^", color=PAL["hopper"], linewidth=1.9, markersize=5.8,
            markeredgecolor="white", markeredgewidth=0.5, label="Hopper / maxcov")
    ax.plot(fd.rho, fd["centroid"] / fd["maxcov"], marker="o", color=PAL["centroid"], linewidth=2.2, markersize=6.2,
            markeredgecolor="white", markeredgewidth=0.5, label="centroid / maxcov")
    ax.plot(fd.rho, fd["CLUSTERFUCKS-W"] / fd["maxcov"], marker="s", color=PAL["w"], linewidth=2.1, markersize=5.8,
            markeredgecolor="white", markeredgewidth=0.5, label="CLUSTERFUCKS-W / maxcov")
    ax.plot(fd.rho, fd["CLUSTERFUCKS-L"] / fd["maxcov"], marker="D", color=PAL["l"], linewidth=1.8, markersize=5.2,
            linestyle="--", label="CLUSTERFUCKS-L / maxcov")
    ax.axhline(1.0, color="#475569", linestyle=":", linewidth=1.2)
    r_at_1 = float((fd[np.isclose(fd.rho, 1.0)]["centroid"] / fd[np.isclose(fd.rho, 1.0)]["maxcov"]).iloc[0])
    r_max = float((fd["centroid"] / fd["maxcov"]).max())
    ax.annotate(f"Sampled reversal at ρ ≥ 1.0:\ncentroid jumps to {r_at_1:.2f}×–{r_max:.1f}× OPT\nwhile W & L stay at 1.0×",
                xy=(1.0, r_at_1), xytext=(1.65, 1.55),
                arrowprops=dict(arrowstyle="->", color=PAL["centroid"], lw=1.2),
                fontsize=7.6, color="#0f172a",
                bbox=dict(boxstyle="round,pad=0.3", facecolor="#f0fdfa", edgecolor="#99f6e4"))
    ax.set_xlabel("Decoy lobe mass ratio ρ (fixed n = 9,000, d = 0.08)")
    ax.set_ylabel("Centers / Max Coverage")
    ax.set_title("A. Sampled decoy sweep: centroid reversal vs W and L")
    ax.grid(True)
    ax.legend(fontsize=7.7, loc="center right")

    # Panel B: Targeted adversary breaking CLUSTERFUCKS-W (isolating lambda=8 vs K=63 shortlist)
    ax = axes[0, 1]
    xcol = fw["actual_ratio"] if "actual_ratio" in fw.columns else fw["bait_ratio"]
    ax.plot(xcol, fw.W_K63_L8 / fw.maxcov, marker="s", color=PAL["w"], linewidth=2.2, markersize=6.2,
            markeredgecolor="white", markeredgewidth=0.5, label="W (K=63, λ=8)")
    ax.plot(xcol, fw.W_oracle_L8 / fw.maxcov, marker="x", linestyle="--", color=PAL["w_ls"], linewidth=1.9,
            markersize=6.5, label="All-cands oracle (λ=8)")
    ax.plot(xcol, fw.W_K63_L0 / fw.maxcov, marker="D", color=PAL["l_grid"], linewidth=2.0, markersize=5.5,
            label="W (K=63, λ=0)")
    ax.plot(xcol, fw.W_oracle_L0 / fw.maxcov, marker="+", linestyle=":", color=PAL["centroid"], linewidth=1.9,
            markersize=6.8, label="All-cands oracle (λ=0)")
    ax.plot(xcol, fw.W_plus_LS / fw.maxcov, marker="*", color="#0f172a", linewidth=1.9, markersize=7.8,
            label="W (λ=8) + 2-for-1 LS")
    ax.axhline(1.0, color="#475569", linestyle=":", linewidth=1.1)
    first_fail = fw[fw.W_K63_L8 > fw.maxcov].iloc[0]
    fx0 = first_fail["actual_ratio"] if "actual_ratio" in fw.columns else first_fail["bait_ratio"]
    mb0 = int(first_fail["m_bait"]) if "m_bait" in fw.columns else 5
    ax.annotate(f"λ=8 left-weight triggers 2.0× failure\nstarting at m_bait={mb0}/30 ({fx0:.3f});\nλ=0 or 2-for-1 LS restores 1.0× OPT",
                xy=(fx0, first_fail.W_K63_L8 / first_fail.maxcov), xytext=(fx0 * 0.92, 1.28),
                arrowprops=dict(arrowstyle="->", color=PAL["w"], lw=1.2),
                fontsize=7.5, color="#0f172a",
                bbox=dict(boxstyle="round,pad=0.3", facecolor="#fff7ed", edgecolor="#fed7aa"))
    ax.set_xscale("log")
    ax.set_xlabel("Actual left-bait / right-lobe mass ratio m_bait / 30 (d = 0.05)")
    ax.set_ylabel("Centers / Max Coverage")
    ax.set_title("B. Breaking W: λ=8 left-weight trap (shortlist vs score oracle)")
    ax.grid(True)
    ax.legend(fontsize=7.4, loc="upper left")

    # Panel C: Paired fixed-k top-up attribution on zheng68k_tsne (both coarse & adaptive matched controls)
    ax = axes[1, 0]
    sub = ft[ft.dataset == "zheng68k_tsne"]
    ks = [32, 64, 128]
    x = np.arange(len(ks))
    hop = sub[(sub.protocol == "native") & (sub.algorithm == "hopper")].groupby("budget")["radius_after_topup"].mean()
    specs = [
        ("coarse", "centroid", "#64748b", "Coarse centroid + top-up"),
        ("coarse-rand-ctrl", "centroid-rand-seed", "#f59e0b", "Matched coarse random + top-up"),
        ("adaptive", "centroid", PAL["centroid"], "Adaptive centroid + top-up"),
        ("adaptive-rand-ctrl", "centroid-rand-seed", "#dc2626", "Matched adaptive random + top-up"),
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
            off = 0.6 if yval >= 0 else -0.7
            ax.text(b.get_x() + b.get_width() / 2, yval + off, f"{nk:.0f}", ha="center", va=va,
                    fontsize=6.9, color="#1e293b")
    ax.axhline(0.0, color="#0f172a", linewidth=1.0)
    ax.set_xticks(x, [f"k = {k}" for k in ks], fontsize=8.8)
    ax.set_ylabel("Hausdorff improvement over native Hopper (%)")
    ax.set_title("C. Paired top-up attribution on zheng68k_tsne (labels = native_k)")
    ax.set_ylim(ymin_c - 12.0, ymax_c + 7.0)
    ax.grid(axis="y")
    ax.legend(fontsize=7.2, loc="lower left")

    # Panel D: Theorem 3 margin threshold test with MATCHED pooled hypergeometric prediction
    ax = axes[1, 1]
    safe_c = fr[(fr.algorithm == "centroid") & (fr.d_over_rT < 1.0)]
    n_safe = len(safe_c)
    n_safe_hit = int((safe_c.preservation_rate >= 1.0 - 1e-12).sum())
    ax.axvspan(0.20, 1.0, color="#f0fdfa", alpha=0.85)
    ax.text(0.24, 0.50, f"Theorem 3 zone (d < r_T):\n100% preservation ({n_safe_hit}/{n_safe})",
            fontsize=7.6, color="#0f766e", fontweight="bold")
    bins = [0.0, 0.5, 0.85, 1.0, 1.5, 2.5, 5.0, 20.0]
    for alg, col, mk, lbl in [
        ("centroid", PAL["centroid"], "o", "centroid (exact cover)"),
        ("CLUSTERFUCKS-W", PAL["w"], "s", "CLUSTERFUCKS-W (exact cover)"),
        ("hopper", PAL["hopper"], "^", "Hopper (exact cover)"),
        ("uniform-sample", PAL["random"], "x", "Uniform sample (empirical)"),
    ]:
        s = fr[fr.algorithm == alg]
        centers, means = [], []
        for lo, hi in zip(bins[:-1], bins[1:]):
            b = s[(s.d_over_rT >= lo) & (s.d_over_rT < hi)]
            if len(b) > 0:
                centers.append(np.sqrt(max(lo, 0.15) * hi))
                means.append(b.preservation_rate.mean())
        ax.plot(centers, means, marker=mk, color=col, linewidth=2.1, markersize=5.8,
                markeredgecolor="white" if mk != "x" else col, markeredgewidth=0.5, label=lbl)
    # Matched pooled hypergeometric prediction over the exact same bins as uniform-sample
    su = fr[fr.algorithm == "uniform-sample"]
    h_centers, h_means = [], []
    for lo, hi in zip(bins[:-1], bins[1:]):
        b = su[(su.d_over_rT >= lo) & (su.d_over_rT < hi)]
        if len(b) > 0:
            h_centers.append(np.sqrt(max(lo, 0.15) * hi))
            h_means.append(b.hypergeom_pred.mean())
    ax.plot(h_centers, h_means, linestyle=":", color="#0f172a", linewidth=2.0,
            label="Hypergeometric pred (matched bins)")
    ax.axvline(1.0, color=PAL["accent"], linestyle="--", linewidth=1.5, label="Theorem 3 threshold (d = r_T)")
    ax.set_xscale("log")
    ax.set_xlim(0.22, 12.0)
    ax.set_xlabel("Covering radius / exact deepest type margin (d / r_T)")
    ax.set_ylabel("Cell-type preservation rate")
    ax.set_title("D. Theorem 3 margin threshold vs matched hypergeometric curve")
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
