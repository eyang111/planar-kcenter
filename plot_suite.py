"""Paper-ready figures and summary tables from results/*.csv written by `suite`."""
import csv, math
from collections import defaultdict
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

R = Path("results")
OUT = R / "plots"
OUT.mkdir(parents=True, exist_ok=True)

ALGS = [
    "random", "sampled20", "maxcov", "maxcov-any", "farthest",
    "CLUSTERFUCKS-L", "CLUSTERFUCKS-M", "CLUSTERFUCKS-M-p", "CLUSTERFUCKS-AM",
    "CLUSTERFUCKS-W11", "CLUSTERFUCKS-W", "CLUSTERFUCKS-W-best4",
    "centroid", "centroid-g1", "centroid-g2", "centroid-best4",
]
MAIN = [
    "random", "maxcov", "farthest", "CLUSTERFUCKS-L", "CLUSTERFUCKS-M-p",
    "centroid", "centroid-best4", "CLUSTERFUCKS-W", "CLUSTERFUCKS-W-best4",
]
COLORS = {
    "random": "#7f7f7f",
    "sampled20": "#bcbd22",
    "maxcov": "#ff7f0e",
    "maxcov-any": "#ffbb78",
    "farthest": "#2ca02c",
    "farthest-scan": "#98df8a",
    "CLUSTERFUCKS-L": "#d62728",
    "CLUSTERFUCKS-M": "#8c564b",
    "CLUSTERFUCKS-M-p": "#e377c2",
    "CLUSTERFUCKS-AM": "#c49c94",
    "CLUSTERFUCKS-W11": "#17becf",
    "CLUSTERFUCKS-W": "#9467bd",
    "CLUSTERFUCKS-W-best4": "#54278f",
    "centroid": "#1f77b4",
    "centroid-strip": "#aec7e8",
    "centroid-g1": "#6baed6",
    "centroid-g2": "#3182bd",
    "centroid-best4": "#08306b",
}

plt.rcParams.update({
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "grid.linestyle": "--",
    "font.size": 8.5,
})

read = lambda name: list(csv.DictReader(open(R / name))) if (R / name).exists() else []
summary = []

def ci(xs):
    xs = np.array(xs, float)
    return xs.mean(), (1.96 * xs.std(ddof=1) / math.sqrt(len(xs)) if len(xs) > 1 else 0.0)

def bars(ax, groups, series, values, errs=None):
    w = 0.86 / len(series)
    x0 = np.arange(len(groups))
    for k, s in enumerate(series):
        ax.bar(
            x0 + (k - (len(series) - 1) / 2) * w,
            [values.get((g, s), np.nan) for g in groups],
            w,
            label=s,
            color=COLORS.get(s),
            yerr=[errs.get((g, s), 0) for g in groups] if errs else None,
            capsize=1.2,
            error_kw={"lw": 0.7},
        )
    ax.set_xticks(x0, groups, fontsize=7.5, rotation=30, ha="right")
    ax.axhline(1, color="black", lw=0.8, alpha=0.6)

# ---------------------------------------------------------------- 1. centers vs max coverage + heatmap
suite = read("suite.csv")
largest = defaultdict(int)
for r in suite:
    largest[r["dataset"]] = max(largest[r["dataset"]], int(r["n"]))
ds = sorted(largest)
ds_radii = sorted({r["d"] for r in suite}, key=float)

heat_data = {}
for d in ds_radii:
    rel = defaultdict(list)
    raw = defaultdict(list)
    for name in ds:
        runs = [r for r in suite if r["dataset"] == name and r["d"] == d and int(r["n"]) == largest[name]]
        for seed in {r["seed"] for r in runs}:
            by = {r["algorithm"]: int(r["centers"]) for r in runs if r["seed"] == seed}
            for a in ALGS:
                if a in by:
                    raw[name, a].append(by[a])
            if "maxcov" not in by:
                continue
            base = by["maxcov"]
            for a in ALGS:
                if a in by:
                    rel[name, a].append(by[a] / base)
    val = {k: ci(v)[0] for k, v in rel.items()}
    err = {k: ci(v)[1] for k, v in rel.items()}
    heat_data[d] = raw

    if d == "0.06":
        fig, ax = plt.subplots(figsize=(14, 4.7))
        bars(ax, ds, MAIN, val, err)
        ax.set_ylabel("centers / max coverage")
        ax.set_title(f"Centers needed at d = {d}, largest n (mean, 95% CI over seeds; lower is better)", pad=42)
        ax.legend(ncol=5, fontsize=7.5, loc="upper center", bbox_to_anchor=(0.5, 1.15), frameon=False)
        fig.tight_layout()
        fig.savefig(OUT / "suite_centers.png", dpi=160, bbox_inches="tight")
        plt.close(fig)

    summary.append(f"\n## Centers / max coverage, d = {d}, largest n (mean over seeds)\n")
    summary.append("| dataset | " + " | ".join(ALGS) + " |")
    summary.append("|---" * (len(ALGS) + 1) + "|")
    for name in ds:
        if (name, "maxcov") not in val:
            summary.append(f"| {name} (n={largest[name]}) | " + " | ".join(
                f"{np.mean(raw[name, a]):.1f}" if (name, a) in raw else "-" for a in ALGS
            ) + " | *(raw centers; maxcov skipped)* |")
            continue
        summary.append(f"| {name} (n={largest[name]}) | " + " | ".join(
            f"{val.get((name, a), float('nan')):.3f}" if (name, a) in val else "-" for a in ALGS
        ) + " |")

# Quality heatmap across all three radii (centers / fewest found per dataset & d)
if heat_data:
    heat_algs = ["random", "farthest", "maxcov", "CLUSTERFUCKS-L", "CLUSTERFUCKS-AM", "CLUSTERFUCKS-M-p", "CLUSTERFUCKS-W11", "CLUSTERFUCKS-W", "CLUSTERFUCKS-W-best4", "centroid", "centroid-best4"]
    fig, axes = plt.subplots(1, len(ds_radii), figsize=(17.5, 6.4), sharey=True, constrained_layout=True)
    for ax, d in zip(np.atleast_1d(axes), ds_radii):
        raw = heat_data[d]
        mat = np.full((len(ds), len(heat_algs)), np.nan)
        for i, name in enumerate(ds):
            avail = [np.mean(raw[name, a]) for a in heat_algs if (name, a) in raw]
            best = min(avail) if avail else 1.0
            for j, a in enumerate(heat_algs):
                if (name, a) in raw:
                    mat[i, j] = np.mean(raw[name, a]) / best
        im = ax.imshow(mat, cmap="YlGnBu_r", vmin=1.0, vmax=1.55, aspect="auto")
        ax.set_xticks(range(len(heat_algs)), heat_algs, rotation=38, ha="right", fontsize=7.5)
        ax.set_yticks(range(len(ds)), [f"{n} ({largest[n]//1000}k)" if largest[n] >= 10000 else f"{n} ({largest[n]})" for n in ds], fontsize=7.5)
        ax.set_title(f"d = {d} (centers / best found)", fontsize=9.5)
        ax.grid(False)
        for i in range(len(ds)):
            for j in range(len(heat_algs)):
                v = mat[i, j]
                if not np.isnan(v):
                    txt_color = "white" if v < 1.18 else "black"
                    weight = "bold" if v <= 1.005 else "normal"
                    ax.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=6.5, color=txt_color, fontweight=weight)
    cbar = fig.colorbar(im, ax=axes.tolist(), fraction=0.015, pad=0.015)
    cbar.set_label("centers / fewest found (1.00 = best)", fontsize=8.5)
    fig.suptitle("Quality across all 17 datasets and all three radii (largest n; lower is better)", fontsize=11.5)
    fig.savefig(OUT / "suite_heatmap.png", dpi=160, bbox_inches="tight")
    plt.close(fig)

# ---------------------------------------------------------------- 2. LP gap
lp = {(r["dataset"], r["n"], r["seed"], r["d"]): r for r in read("lp.csv")}
if lp:
    gap, opt = defaultdict(list), defaultdict(list)
    solved = sum(1 for r in lp.values() if r["opt"])
    for r in suite:
        key = (r["dataset"], r["n"], r["seed"], r["d"])
        if key in lp:
            gap[r["dataset"], r["algorithm"]].append(int(r["centers"]) / float(lp[key]["lp"]))
            if lp[key]["opt"]:
                opt[r["algorithm"]].append(int(r["centers"]) / int(lp[key]["opt"]))
    names = sorted({k[0] for k in gap})
    fig, ax = plt.subplots(figsize=(14, 4.7))
    bars(ax, names, MAIN, {k: np.mean(v) for k, v in gap.items()})
    ax.set_ylabel("centers / LP lower bound")
    ax.set_ylim(0, 2.08)
    ax.set_title(f"Ratio to LP lower bound (n <= 3000, all d; {len(lp)} instances, {solved} ILP-certified)", pad=42)
    ax.legend(ncol=5, fontsize=7.5, loc="upper center", bbox_to_anchor=(0.5, 1.15), frameon=False)
    fig.tight_layout()
    fig.savefig(OUT / "suite_lp_gap.png", dpi=160, bbox_inches="tight")
    plt.close(fig)
    summary.append(f"\n## Ratio to LP bound (all {len(lp)} instances) and to exact OPT ({solved} instances the ILP solved in 10 s)\n")
    for a in ALGS:
        allg = [x for (n, b), v in gap.items() if b == a for x in v]
        if allg:
            summary.append(f"- {a}: LP {np.mean(allg):.3f}, OPT {np.mean(opt[a]):.3f}" if opt[a] else f"- {a}: LP {np.mean(allg):.3f}")

# ---------------------------------------------------------------- 3. fixed k
rad = read("radius.csv")
if rad:
    rel = defaultdict(list)
    far = {(r["dataset"], r["seed"], r["k"]): float(r["radius"]) for r in rad if r["algorithm"] == "farthest"}
    for r in rad:
        if r["algorithm"] != "farthest" and r["radius"] != "inf":
            rel[r["dataset"], r["k"], r["algorithm"]].append(float(r["radius"]) / far[r["dataset"], r["seed"], r["k"]])
    ks = sorted({r["k"] for r in rad}, key=int)
    rad_algs = [a for a in MAIN if a != "farthest"]

    fig_all, axes_all = plt.subplots(len(ks), 1, figsize=(14, 3.2 * len(ks)), sharex=True)
    for ax_a, k in zip(np.atleast_1d(axes_all), ks):
        names = sorted({key[0] for key in rel if key[1] == k})
        vals = {(n, a): np.mean(rel[n, k, a]) for n in names for a in ALGS if rel[n, k, a]}
        bars(ax_a, names, rad_algs, vals)
        ax_a.set_ylabel("radius / farthest")
        ax_a.set_title(f"Fixed k = {k} (lower is better)", fontsize=9.5)
        summary.append(f"\n## Fixed k = {k}: radius / farthest-first, mean over datasets\n")
        summary.append(", ".join(f"{a} {np.mean([x for (n, kk, b), v in rel.items() if kk == k and b == a for x in v]):.3f}"
                                 for a in ALGS if a != "farthest" and any(v for (n, kk, b), v in rel.items() if b == a and kk == k)))
        if k == "50":
            fig, ax = plt.subplots(figsize=(14, 4.7))
            bars(ax, names, rad_algs, vals)
            ax.set_ylabel("radius / farthest-first radius")
            ax.set_title(f"k-center radius, k = {k} (lower is better)", pad=42)
            ax.legend(ncol=4, fontsize=7.5, loc="upper center", bbox_to_anchor=(0.5, 1.15), frameon=False)
            fig.tight_layout()
            fig.savefig(OUT / f"suite_radius_k{k}.png", dpi=160, bbox_inches="tight")
            plt.close(fig)
    handles, labels = axes_all[0].get_legend_handles_labels()
    fig_all.legend(handles, labels, ncol=4, fontsize=7.8, loc="upper center", bbox_to_anchor=(0.5, 0.985), frameon=False)
    fig_all.suptitle("Fixed-k covering radius relative to Gonzalez farthest-first", fontsize=11, y=1.02)
    fig_all.tight_layout(rect=[0, 0, 1, 0.94])
    fig_all.savefig(OUT / "suite_radius.png", dpi=160, bbox_inches="tight")
    plt.close(fig_all)

cert = read("certified.csv")
if cert:
    cert_algs = ["farthest", "maxcov", "CLUSTERFUCKS-L", "CLUSTERFUCKS-M-p", "centroid", "centroid-best4", "CLUSTERFUCKS-W", "CLUSTERFUCKS-W-best4"]
    summary.append("\n## usa13509 fixed k vs published optimum (distances rounded down in the literature)\n")
    summary.append("| k | opt (or bounds) | " + " | ".join(cert_algs) + " |")
    summary.append("|---" * (len(cert_algs) + 2) + "|")
    ks_c = sorted({int(r["k"]) for r in cert})
    fig, ax = plt.subplots(figsize=(9.5, 4.5))
    for a in cert_algs:
        xs, y_lo, y_hi, y_mid = [], [], [], []
        for k in ks_c:
            rows = [r for r in cert if int(r["k"]) == k and r["algorithm"] == a]
            if not rows:
                continue
            r = rows[0]
            rad_v, lo, hi = float(r["radius"]), float(r["opt_lower"]), float(r["opt_upper"])
            xs.append(k)
            y_lo.append(rad_v / hi)
            y_hi.append(rad_v / lo)
            y_mid.append(0.5 * (rad_v / hi + rad_v / lo))
        ls = "--" if a in ("farthest", "maxcov", "CLUSTERFUCKS-L", "CLUSTERFUCKS-M-p") else "-"
        lw = 2.0 if "best4" in a or a in ("centroid", "CLUSTERFUCKS-W") else 1.3
        ax.plot(xs, y_mid, marker="o", ms=4.5, lw=lw, ls=ls, color=COLORS.get(a), label=a)
        if any(abs(hi - lo) > 1e-6 for lo, hi in zip(y_lo, y_hi)):
            ax.fill_between(xs, y_lo, y_hi, color=COLORS.get(a), alpha=0.10)
    for k in ks_c:
        by = {r["algorithm"]: r for r in cert if int(r["k"]) == k}
        lo, hi = float(by["farthest"]["opt_lower"]), float(by["farthest"]["opt_upper"])
        o = f"{lo:.0f}" if lo == hi else f"[{lo:.0f}, {hi:.0f}]"
        cell = lambda rv: f"{rv / hi:.3f}" if lo == hi else f"{rv / hi:.3f}-{rv / lo:.3f}"
        summary.append(f"| {k} | {o} | " + " | ".join(cell(float(by[a]["radius"])) if a in by else "-" for a in cert_algs) + " |")
    summary.append("(radius / OPT; where OPT is only bracketed, the range is radius/upper bound to radius/lower bound)")
    ax.axhline(1.0, color="black", lw=0.9, ls=":")
    ax.set_xticks(ks_c)
    ax.set_xlabel("k (number of centers)")
    ax.set_ylabel("radius / published OPT (shaded band where OPT bracketed)")
    ax.set_title("TSPLIB usa13509 (n = 13,509): fixed-k radius vs certified optima (Gaar & Sinnl / Contardo et al.)")
    ax.legend(ncol=4, fontsize=7.5, loc="upper right", frameon=True, framealpha=0.9)
    fig.tight_layout()
    fig.savefig(OUT / "certified_usa13509.png", dpi=160, bbox_inches="tight")
    plt.close(fig)

# ---------------------------------------------------------------- 4. rotation
rot = read("rotation.csv")
if rot:
    spread = defaultdict(list)
    for r in rot:
        spread[r["dataset"], r["d"], r["algorithm"]].append(int(r["centers"]))
    rot_algs = ["maxcov", "CLUSTERFUCKS-L", "CLUSTERFUCKS-M-p", "centroid", "centroid-best4", "CLUSTERFUCKS-W", "CLUSTERFUCKS-W-best4"]
    summary.append("\n## Rotation: mean centers over 12 angles (min-max), relative to max coverage's mean\n")
    for (name, d) in sorted({(k[0], k[1]) for k in spread}):
        base = np.mean(spread[name, d, "maxcov"])
        summary.append(f"- {name} d={d}: " + ", ".join(
            f"{a} {np.mean(spread[name, d, a]) / base:.3f} ({min(spread[name, d, a]) / base:.2f}-{max(spread[name, d, a]) / base:.2f})"
            for a in ["CLUSTERFUCKS-L", "CLUSTERFUCKS-M-p", "centroid", "centroid-best4", "CLUSTERFUCKS-W", "CLUSTERFUCKS-W-best4"]
            if spread[name, d, a]))
    fig, axes = plt.subplots(1, 2, figsize=(13.5, 4.5))
    offsets = np.linspace(-0.30, 0.30, len(rot_algs))
    for ax, d in zip(axes, sorted({r["d"] for r in rot}, key=float)):
        names = sorted({r["dataset"] for r in rot})
        x0 = np.arange(len(names))
        for off, a in zip(offsets, rot_algs):
            means = [np.mean(spread[n, d, a]) / np.mean(spread[n, d, "maxcov"]) for n in names]
            lows = [min(spread[n, d, a]) / np.mean(spread[n, d, "maxcov"]) for n in names]
            highs = [max(spread[n, d, a]) / np.mean(spread[n, d, "maxcov"]) for n in names]
            ax.errorbar(x0 + off, means, yerr=[np.subtract(means, lows), np.subtract(highs, means)],
                        fmt="o", ms=3.5, capsize=2.2, lw=1.1, color=COLORS.get(a), label=a)
        ax.set_xticks(x0, names, fontsize=7.5, rotation=30, ha="right")
        ax.axhline(1, color="black", lw=0.8, alpha=0.6)
        ax.set_title(f"Rotating the input by 0-165 degrees, d = {d}")
        ax.set_ylabel("centers / max coverage (min-mean-max over 12 angles)")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, ncol=4, fontsize=7.8, loc="upper center", bbox_to_anchor=(0.5, 1.07), frameon=False)
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(OUT / "rotation.png", dpi=160, bbox_inches="tight")
    plt.close(fig)

# ---------------------------------------------------------------- 5. delta sensitivity & ablations
dl = read("delta.csv")
if dl:
    curve = defaultdict(list)
    for r in dl:
        curve[r["algorithm"], r["d"], r["dataset"], float(r["ratio"])].append(int(r["centers"]))
    summary.append("\n## Delta sensitivity (d = 0.06): best ratio and its gain over ratio 0.5, per algorithm, median over datasets\n")
    for a in ["CLUSTERFUCKS-L", "CLUSTERFUCKS-M-p"]:
        gains, bests = [], []
        for name in sorted({r["dataset"] for r in dl}):
            ratios = sorted({float(r["ratio"]) for r in dl})
            ys = [np.mean(curve[a, "0.06", name, x]) for x in ratios]
            i = int(np.argmin(ys))
            bests.append(ratios[i])
            gains.append(1 - ys[i] / ys[ratios.index(0.5)])
        summary.append(f"- {a}: best ratio median {np.median(bests)}, gain over 0.5 median {np.median(gains):.3f}, max {max(gains):.3f}")

# Ablation figure: Left = centroid gather radius + W11 vs W63; Right = delta sensitivity curves
if suite and dl:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 4.3), gridspec_kw={"width_ratios": [1.45, 1.0]})
    abl_ds = ["decoy", "decoy4", "ellipses", "ring-trap", "spirals", "touching", "uniform", "pbmc68k_tsne", "usa13509"]
    abl_algs = ["centroid-g1", "centroid", "centroid-g2", "centroid-best4", "CLUSTERFUCKS-W11", "CLUSTERFUCKS-W"]
    vals_ab = {}
    for name in abl_ds:
        runs = [r for r in suite if r["dataset"] == name and r["d"] == "0.06" and int(r["n"]) == largest[name]]
        by = defaultdict(list)
        for r in runs:
            by[r["algorithm"]].append(int(r["centers"]))
        mc = np.mean(by["maxcov"])
        for a in abl_algs:
            if by[a]:
                vals_ab[name, a] = np.mean(by[a]) / mc
    bars(ax1, abl_ds, abl_algs, vals_ab)
    ax1.set_ylim(0, 1.48)
    ax1.set_ylabel("centers / max coverage (d = 0.06)")
    ax1.set_title("Ablations: Centroid gather radius (1d / 1.5d / 2d) & W targets (K=11 / 63)")
    ax1.legend(ncol=3, fontsize=7.5, loc="upper right", frameon=True, framealpha=0.92)

    ratios = sorted({float(r["ratio"]) for r in dl})
    ds_dl = sorted({r["dataset"] for r in dl})
    for a in ["CLUSTERFUCKS-L", "CLUSTERFUCKS-M-p"]:
        meds, q1s, q3s = [], [], []
        for x in ratios:
            normed = []
            for name in ds_dl:
                base = np.mean(curve[a, "0.06", name, 0.5])
                normed.append(np.mean(curve[a, "0.06", name, x]) / base)
            meds.append(np.median(normed))
            q1s.append(np.percentile(normed, 25))
            q3s.append(np.percentile(normed, 75))
        ax2.plot(ratios, meds, marker="o", ms=4, lw=1.8, color=COLORS.get(a), label=f"{a} (median & IQR)")
        ax2.fill_between(ratios, q1s, q3s, color=COLORS.get(a), alpha=0.16)
    ax2.axhline(1.0, color="black", lw=0.8, ls=":")
    ax2.axvline(0.5, color="gray", lw=0.8, ls="--")
    ax2.set_xlabel("delta / d")
    ax2.set_ylabel("centers relative to delta/d = 0.5")
    ax2.set_title("Fixed-offset shift sensitivity (d = 0.06, 14 datasets)")
    ax2.legend(fontsize=7.5, frameon=True, framealpha=0.9)
    fig.tight_layout()
    fig.savefig(OUT / "ablations.png", dpi=160, bbox_inches="tight")
    plt.close(fig)

# ---------------------------------------------------------------- 6. timing, fits, OOS, Pareto
tm = read("timing.csv")
if tm:
    time_algs = [
        "random", "sampled20", "maxcov", "farthest", "farthest-scan",
        "CLUSTERFUCKS-L", "CLUSTERFUCKS-M", "CLUSTERFUCKS-M-p", "CLUSTERFUCKS-W11", "CLUSTERFUCKS-W",
        "centroid", "centroid-strip",
    ]
    d_vals = sorted({r["d"] for r in tm}, key=float)
    fig, axes = plt.subplots(1, len(d_vals), figsize=(16, 4.3), sharey=False)
    for ax, d in zip(axes, d_vals):
        for a in time_algs:
            pts = sorted((int(r["n"]), float(r["median_ms"]), float(r["q1_ms"]), float(r["q3_ms"]))
                         for r in tm if r["dataset"] == "uniform" and r["d"] == d and r["algorithm"] == a)
            if pts:
                n, m, q1, q3 = map(np.array, zip(*pts))
                ls = "--" if a in ("farthest-scan", "centroid-strip") else "-"
                lw = 2.1 if a in ("centroid", "CLUSTERFUCKS-W", "maxcov") else 1.2
                ax.errorbar(n, m, yerr=[m - q1, q3 - m], marker="o", ms=3, lw=lw, capsize=2,
                            color=COLORS.get(a), label=a, ls=ls)
        ax.set_xscale("log"); ax.set_yscale("log")
        ax.set_title(f"uniform, d = {d}")
        ax.set_xlabel("n"); ax.set_ylabel("median ms (IQR)")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, ncol=6, fontsize=7.5, loc="upper center", bbox_to_anchor=(0.5, 1.01), frameon=False)
    fig.suptitle("Runtime scaling on uniform [0, 1]^2 (n = 10k to 300k)", fontsize=11, y=1.07)
    fig.tight_layout(rect=[0, 0, 1, 0.91])
    fig.savefig(OUT / "timing.png", dpi=160, bbox_inches="tight")
    plt.close(fig)

    summary.append("\n## Timing fits on uniform data\n")
    fits = {}
    for a in time_algs:
        rows = [r for r in tm if r["dataset"] == "uniform" and r["algorithm"] == a and int(r["n"]) >= 30000]
        if len(rows) < 4:
            continue
        ev = np.array([float(r["dist_evals"]) for r in rows]); t = np.array([float(r["median_ms"]) for r in rows])
        n = np.array([float(r["n"]) for r in rows]); d = np.array([float(r["d"]) for r in rows])
        ns_per_eval = np.median(t * 1e6 / ev)
        X = np.column_stack([np.log(n), np.log(d), np.ones(len(n))])
        (alpha, beta, c), *_ = np.linalg.lstsq(X, np.log(t), rcond=None)
        fits[a] = (alpha, beta, c)
        per_point = np.median(ev / n)
        summary.append(f"- {a}: {ns_per_eval:.2f} ns per distance evaluation, {per_point:.0f} evaluations per point (median); "
                       f"time ~ n^{alpha:.2f} d^{beta:.2f} (fit on n >= 30k)")
    def crossover(x, y, label):
        (a1, b1, c1), (a2, b2, c2) = fits[x], fits[y]
        if abs(b1 - b2) < 1e-6:
            return
        parts = []
        for n in [10000, 100000, 1000000]:
            dstar = math.exp((c2 - c1 + (a2 - a1) * math.log(n)) / (b1 - b2))
            parts.append(f"n={n}: d*={dstar:.4f}" if 0 < dstar < 1 else f"n={n}: none for d in (0, 1)")
        summary.append(f"- predicted d where {label}: " + ", ".join(parts))
    for x, y, label in [("maxcov", "centroid", "max coverage becomes slower than centroid"),
                        ("maxcov", "CLUSTERFUCKS-W", "max coverage becomes slower than CLUSTERFUCKS-W"),
                        ("farthest", "centroid", "grid farthest-first and centroid cross"),
                        ("farthest-scan", "centroid", "scan farthest-first and centroid cross")]:
        if x in fits and y in fits:
            crossover(x, y, label)

    # Out-of-sample real-data timing verification + figure
    summary.append("\n## Uniform-data fits applied to the real datasets (predicted / measured time; which of a pair is faster)\n")
    real = sorted({(r["dataset"], r["n"]) for r in tm if r["dataset"] != "uniform"})
    pred = lambda a, n, d: math.exp(fits[a][2]) * n ** fits[a][0] * d ** fits[a][1]
    oos_algs = ["maxcov", "farthest", "CLUSTERFUCKS-W", "CLUSTERFUCKS-W11", "centroid"]
    agree = total = 0
    oos_pts = []
    for name, n in real:
        for d in d_vals:
            meas = {r["algorithm"]: float(r["median_ms"]) for r in tm if (r["dataset"], r["n"], r["d"]) == (name, n, d)}
            parts = [f"{a} {pred(a, int(n), float(d)) / meas[a]:.2f}" for a in oos_algs if a in meas and a in fits]
            for a in oos_algs:
                if a in meas and a in fits:
                    oos_pts.append((name, d, a, meas[a], pred(a, int(n), float(d))))
            for x, y in [("maxcov", "centroid"), ("maxcov", "CLUSTERFUCKS-W"), ("farthest", "centroid"), ("CLUSTERFUCKS-W", "centroid")]:
                if x in meas and y in meas and x in fits and y in fits:
                    total += 1
                    agree += (pred(x, int(n), float(d)) > pred(y, int(n), float(d))) == (meas[x] > meas[y])
            summary.append(f"- {name} d={d}: " + ", ".join(parts))
    summary.append(f"- predicted winner of each pair matches the measured winner in {agree} of {total} cases")

    if oos_pts:
        fig, ax = plt.subplots(figsize=(6.4, 5.2))
        markers = {"pbmc68k_tsne": "o", "pla85900": "s"}
        for a in oos_algs:
            for ds_name, mk in markers.items():
                sub = [(m, p) for (dn, _, aa, m, p) in oos_pts if dn == ds_name and aa == a]
                if sub:
                    ms_v, pr_v = zip(*sub)
                    lbl = f"{a} ({'PBMC 68k' if 'pbmc' in ds_name else 'pla85900'})"
                    ax.scatter(ms_v, pr_v, s=36, marker=mk, color=COLORS.get(a),
                               alpha=0.9 if mk == "o" else 0.65, edgecolors="black", lw=0.4, label=lbl)
        lo = min(min(m, p) for (_, _, _, m, p) in oos_pts) * 0.6
        hi = max(max(m, p) for (_, _, _, m, p) in oos_pts) * 1.6
        xs_line = np.logspace(math.log10(lo), math.log10(hi), 100)
        ax.plot(xs_line, xs_line, "k-", lw=1.0, label="y = x (exact)")
        ax.fill_between(xs_line, xs_line / 2, xs_line * 2, color="gray", alpha=0.12, label="within 2x")
        ax.set_xscale("log"); ax.set_yscale("log")
        ax.set_xlim(lo, hi); ax.set_ylim(lo, hi)
        ax.set_xlabel("measured median runtime on real dataset (ms)")
        ax.set_ylabel("predicted runtime from uniform power-law fit (ms)")
        ax.set_title(f"Out-of-sample runtime prediction ({agree}/{total} pairwise winners match)")
        ax.legend(fontsize=6.8, ncol=2, loc="upper left", frameon=True, framealpha=0.9)
        fig.tight_layout()
        fig.savefig(OUT / "timing_oos.png", dpi=160, bbox_inches="tight")
        plt.close(fig)

    # Pareto: centers relative to the fewest any method found, against time (clean non-overlapping labels!)
    sets = sorted({(r["dataset"], r["n"], r["d"]) for r in tm if r["dataset"] != "uniform" or r["n"] == "100000"})
    sets = [s for s in sets if s[2] in ("0.03", "0.06")]
    pareto_algs = ["random", "sampled20", "maxcov", "farthest", "CLUSTERFUCKS-L", "CLUSTERFUCKS-M-p", "CLUSTERFUCKS-W11", "CLUSTERFUCKS-W", "centroid"]
    label_offsets = {
        "random": (6, 4, "left"),
        "sampled20": (6, 5, "left"),
        "CLUSTERFUCKS-L": (6, -10, "left"),
        "farthest": (6, 4, "left"),
        "CLUSTERFUCKS-M-p": (6, 4, "left"),
        "maxcov": (-6, 5, "right"),
        "CLUSTERFUCKS-W11": (0, 8, "center"),
        "centroid": (-5, -13, "center"),
        "CLUSTERFUCKS-W": (7, -2, "left"),
    }
    fig, axes = plt.subplots(2, 3, figsize=(14.0, 7.8), sharey=True)
    for ax, (name, n, d) in zip(axes.flat, sets):
        rows = [r for r in tm if (r["dataset"], r["n"], r["d"]) == (name, n, d) and r["algorithm"] in pareto_algs]
        best = min(int(r["centers"]) for r in rows)
        pts_p = []
        for r in rows:
            a = r["algorithm"]
            x, y = float(r["median_ms"]), int(r["centers"]) / best
            pts_p.append((x, y, a))
            s_sz = 65 if a in ("centroid", "CLUSTERFUCKS-W") else 34
            ax.scatter(x, y, s=s_sz, color=COLORS.get(a), edgecolors="black", lw=0.5, zorder=4)
        # Draw Pareto frontier (lower x, lower y)
        pts_sorted = sorted(pts_p, key=lambda t: t[0])
        front = []
        best_y = float("inf")
        for x, y, a in pts_sorted:
            if y < best_y - 1e-9:
                front.append((x, y))
                best_y = y
        if len(front) >= 2:
            fx, fy = zip(*front)
            ax.plot(fx, fy, color="black", ls="--", lw=1.0, alpha=0.55, zorder=2)

        for x, y, a in pts_p:
            dx, dy, ha = label_offsets.get(a, (6, 3, "left"))
            ax.annotate(a, (x, y), xytext=(dx, dy), textcoords="offset points",
                        fontsize=7.3, ha=ha, fontweight="bold" if a in ("centroid", "CLUSTERFUCKS-W") else "normal",
                        zorder=5)
        ax.set_xscale("log")
        xmin = min(t[0] for t in pts_p) * 0.55
        xmax = max(t[0] for t in pts_p) * 2.1
        ax.set_xlim(xmin, xmax)
        ax.set_ylim(0.94, 1.56)
        ax.set_title(f"{name} (n={int(n):,}, d={d})", fontsize=9)
        ax.set_xlabel("median runtime (ms, log scale)")
    for row_ax in axes[:, 0]:
        row_ax.set_ylabel("centers / fewest found (lower is better)")
    fig.suptitle("Quality-runtime Pareto frontier: Centroid and CLUSTERFUCKS-W dominate all baselines", fontsize=11.5, y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    fig.savefig(OUT / "pareto.png", dpi=160, bbox_inches="tight")
    plt.close(fig)

# ---------------------------------------------------------------- 7. placements
pl = sorted((R / "placements").glob("*_points.csv"))
if pl:
    fig, axes = plt.subplots(len(pl), 4, figsize=(14.5, 3.6 * len(pl)))
    for row, path in zip(np.atleast_2d(axes), pl):
        base = path.name[: -len("_points.csv")]
        pts = np.loadtxt(path, delimiter=",")
        d = float(base.split("_d")[1])
        order_pref = ["maxcov", "CLUSTERFUCKS-L", "centroid-g2", "centroid", "centroid-best4", "CLUSTERFUCKS-W"]
        files = sorted(
            (p for p in (R / "placements").glob(base + "_*.csv") if p != path),
            key=lambda p: order_pref.index(p.stem[len(base) + 1:]) if p.stem[len(base) + 1:] in order_pref else 99,
        )
        for ax in row:
            ax.axis("off")
        for ax, f in zip(row, files):
            cs = np.loadtxt(f, delimiter=",", ndmin=2)
            ax.scatter(pts[:, 0], pts[:, 1], s=0.2, c="#bbbbbb")
            for x, y in cs:
                ax.add_patch(plt.Circle((x, y), d, fill=False, lw=0.45, color="#222222"))
            ax.scatter(cs[:, 0], cs[:, 1], s=3, c="#d62728", zorder=4)
            ax.set_aspect("equal")
            ax.set_title(f"{base}: {f.stem[len(base) + 1:]} ({len(cs)} centers)", fontsize=8.5)
            ax.axis("on"); ax.set_xticks([]); ax.set_yticks([])
            for sp in ax.spines.values():
                sp.set_visible(True)
                sp.set_linewidth(0.7)
            ax.grid(False)
    fig.tight_layout()
    fig.savefig(OUT / "placements.png", dpi=140, bbox_inches="tight")
    plt.close(fig)

(R / "summary.md").write_text("# Results summary\n" + "\n".join(summary) + "\n")
print("wrote plots and results/summary.md")
