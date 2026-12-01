"""Paper-ready figures and summary tables from results/*.csv written by `suite`."""
import csv, math, sys
from collections import defaultdict
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
from plot_labels import canonical_name, LEGACY_AM_BIO, AM, AM_BIO, AM_COLORS, AM_MARKERS

R = Path("results")
OUT = R / "plots"
OUT.mkdir(parents=True, exist_ok=True)

ALGS = [
    "random", "sampled20", "maxcov", "maxcov-any", "farthest",
    "CLUSTERFUCKS-L", "CLUSTERFUCKS-M", "CLUSTERFUCKS-M-p", AM, AM_BIO,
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
    "hopper": "#006d2c",
    "treehopper": "#a6761d",
    "treehopper32": "#d95f02",
    "CLUSTERFUCKS-L": "#d62728",
    "CLUSTERFUCKS-M": "#8c564b",
    "CLUSTERFUCKS-M-p": "#e377c2",
    **AM_COLORS,
    "CLUSTERFUCKS-W11": "#17becf",
    "CLUSTERFUCKS-W": "#9467bd",
    "CLUSTERFUCKS-W-best4": "#54278f",
    "centroid": "#1f77b4",
    "centroid-strip": "#aec7e8",
    "centroid-g1": "#6baed6",
    "centroid-g2": "#3182bd",
    "centroid-best4": "#08306b",
    "uniform-sample": "#444444",
}

plt.rcParams.update({
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "grid.linestyle": "--",
    "font.size": 8.5,
})

def read(name):
    path = R / name
    if not path.exists():
        return []
    with path.open() as source:
        return list(csv.DictReader(line.replace(LEGACY_AM_BIO, AM_BIO) for line in source))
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
            label=canonical_name(s),
            color=COLORS.get(s),
            yerr=[errs.get((g, s), 0) for g in groups] if errs else None,
            capsize=1.2,
            error_kw={"lw": 0.7},
        )
    ax.set_xticks(x0, groups, fontsize=7.5, rotation=30, ha="right")
    ax.axhline(1, color="black", lw=0.8, alpha=0.6)

def plot_placements():
    point_files = sorted((R / "placements").glob("*_points.csv"))
    if not point_files:
        return
    order = ["maxcov", "CLUSTERFUCKS-L", "centroid-g2", "centroid", "centroid-best4", "CLUSTERFUCKS-W",
             AM, AM_BIO]

    panels = []
    for path in point_files:
        base = path.stem.removesuffix("_points")
        files = [(canonical_name(f.stem[len(base) + 1:]), f)
                 for f in (R / "placements").glob(base + "_*.csv") if f != path]
        files.sort(key=lambda item: order.index(item[0]) if item[0] in order else len(order))
        panels.append((path, base, files))
    columns = max(len(files) for _, _, files in panels)
    fig, axes = plt.subplots(len(panels), columns, figsize=(3.625 * columns, 3.6 * len(panels)),
                             squeeze=False)
    for row, (path, base, files) in zip(axes, panels, strict=True):
        points = np.loadtxt(path, delimiter=",")
        d = float(base.split("_d")[1])
        lower, upper = points.min(axis=0) - d, points.max(axis=0) + d
        for ax in row:
            ax.axis("off")
        for ax, (name, path) in zip(row, files):
            centers = np.loadtxt(path, delimiter=",", ndmin=2)
            ax.scatter(points[:, 0], points[:, 1], s=0.2, c="#bbbbbb")
            for x, y in centers:
                ax.add_patch(plt.Circle((x, y), d, fill=False, lw=0.45, color="#222222"))
            ax.scatter(centers[:, 0], centers[:, 1], s=3, c="#d62728", zorder=4)
            ax.set_aspect("equal")
            ax.set_xlim(lower[0], upper[0])
            ax.set_ylim(lower[1], upper[1])
            ax.set_title(f"{base}\n{canonical_name(name)} ({len(centers)} centers)", fontsize=8.5)
            ax.axis("on")
            ax.set_xticks([])
            ax.set_yticks([])
            for spine in ax.spines.values():
                spine.set_visible(True)
                spine.set_linewidth(0.7)
            ax.grid(False)
    fig.tight_layout()
    fig.savefig(OUT / "placements.png", dpi=140, bbox_inches="tight")
    plt.close(fig)


if "--placements-only" in sys.argv:
    plot_placements()
    raise SystemExit(0)

# ---------------------------------------------------------------- 1. centers vs max coverage + heatmap
suite = read("suite.csv")
main_centers = [*MAIN[:5], AM, AM_BIO, *MAIN[7:], *MAIN[5:7]]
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
        bars(ax, ds, main_centers, val, err)
        ax.set_ylabel("centers / max coverage")
        ax.set_title(f"Centers needed at d = {d}, largest n (mean, 95% CI over seeds; lower is better)", pad=42)
        handles, labels = ax.get_legend_handles_labels()
        ax.legend(handles, labels, ncol=6,
                  fontsize=7.5, loc="upper center", bbox_to_anchor=(0.5, 1.15), frameon=False)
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

# Paired centroid vs CLUSTERFUCKS-W per-seed summary (synthetic n=30k, 10 seeds)
summary.append("\n## Paired per-seed ratio: centroid / CLUSTERFUCKS-W on synthetic datasets (n=30000, 10 seeds; < 1 favors centroid)\n")
for d in ds_radii:
    parts = []
    for name in ds:
        runs = [r for r in suite if r["dataset"] == name and r["d"] == d and int(r["n"]) == largest[name]]
        seeds = sorted({r["seed"] for r in runs})
        if len(seeds) < 2:
            continue
        diffs = []
        for s in seeds:
            by = {r["algorithm"]: int(r["centers"]) for r in runs if r["seed"] == s}
            if "centroid" in by and "CLUSTERFUCKS-W" in by:
                diffs.append(by["centroid"] / by["CLUSTERFUCKS-W"])
        m, e = ci(diffs)
        parts.append(f"{name}: {m:.3f} +/- {e:.3f}")
    summary.append(f"- d={d}: " + "; ".join(parts))

# Quality heatmap across all three radii
if heat_data:
    heat_algs = ["random", "farthest", "maxcov", "CLUSTERFUCKS-L", AM, AM_BIO, "CLUSTERFUCKS-M-p", "CLUSTERFUCKS-W11", "CLUSTERFUCKS-W", "CLUSTERFUCKS-W-best4", "centroid", "centroid-best4"]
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
        ax.set_xticks(range(len(heat_algs)), [canonical_name(method) for method in heat_algs],
                      rotation=38, ha="right", fontsize=7.5)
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
    solved_by_ds, total_by_ds = defaultdict(int), defaultdict(int)
    for (name, _, _, _), r in lp.items():
        total_by_ds[name] += 1
        if r["opt"]:
            solved_by_ds[name] += 1
    solved = sum(solved_by_ds.values())
    for r in suite:
        key = (r["dataset"], r["n"], r["seed"], r["d"])
        if key in lp:
            gap[r["dataset"], r["algorithm"]].append(int(r["centers"]) / float(lp[key]["lp"]))
            if lp[key]["opt"]:
                opt[r["algorithm"]].append(int(r["centers"]) / int(lp[key]["opt"]))
    names = sorted({k[0] for k in gap})
    fig, ax = plt.subplots(figsize=(14, 4.7))
    bars(ax, names, main_centers, {k: np.mean(v) for k, v in gap.items()})
    ax.set_ylabel("centers / LP lower bound")
    ax.set_ylim(0, 2.08)
    ax.set_title(f"Ratio to LP lower bound (n <= 3000, all d; {len(lp)} instances, {solved} ILP-certified)", pad=42)
    handles, labels = ax.get_legend_handles_labels()
    ax.legend(handles, labels, ncol=6,
              fontsize=7.5, loc="upper center", bbox_to_anchor=(0.5, 1.15), frameon=False)
    fig.tight_layout()
    fig.savefig(OUT / "suite_lp_gap.png", dpi=160, bbox_inches="tight")
    plt.close(fig)
    summary.append(f"\n## Ratio to LP bound (all {len(lp)} instances) and to exact OPT ({solved}/{len(lp)} ILP-solved in 10 s)\n")
    summary.append("ILP solved per dataset: " + ", ".join(f"{n} {solved_by_ds[n]}/{total_by_ds[n]}" for n in names))
    for a in ALGS:
        allg = [x for (n, b), v in gap.items() if b == a for x in v]
        if allg:
            summary.append(f"- {a}: LP {np.mean(allg):.3f}, OPT {np.mean(opt[a]):.3f}" if opt[a] else f"- {a}: LP {np.mean(allg):.3f}")

if "--quality-only" in sys.argv:
    raise SystemExit(0)

# ---------------------------------------------------------------- 3. fixed k (equal weight per dataset!)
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
        # Average within each dataset first so all 15 datasets receive equal weight.
        summary.append(f"\n## Fixed k = {k}: radius / farthest-first, equal-weight mean over {len(names)} datasets\n")
        summary.append(", ".join(
            f"{a} {np.mean([vals[n, a] for n in names if (n, a) in vals]):.3f}"
            for a in ALGS if a != "farthest" and any((n, a) in vals for n in names)
        ))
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
        ax.plot(xs, y_mid, marker="o", ms=4.5, lw=lw, ls=ls, color=COLORS.get(a), label=canonical_name(a))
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

# ---------------------------------------------------------------- 4. rotation (within-seed angle spread!)
rot = read("rotation.csv")
if rot:
    by_seed = defaultdict(list)
    for r in rot:
        by_seed[r["dataset"], r["d"], r["seed"], r["algorithm"]].append(int(r["centers"]))
    rot_algs = ["maxcov", "CLUSTERFUCKS-L", "CLUSTERFUCKS-M-p", "centroid", "centroid-best4", "CLUSTERFUCKS-W", "CLUSTERFUCKS-W-best4"]
    # Compute mean, min, max over the 12 angles *within each seed* (normalized to that seed's maxcov mean), then average across seeds.
    rot_stats = {}
    for (name, d) in sorted({(k[0], k[1]) for k in by_seed}):
        seeds = sorted({k[2] for k in by_seed if k[0] == name and k[1] == d})
        for a in rot_algs:
            ms_l, lo_l, hi_l = [], [], []
            for s in seeds:
                vals = by_seed[name, d, s, a]
                base = np.mean(by_seed[name, d, s, "maxcov"])
                if vals:
                    ms_l.append(np.mean(vals) / base)
                    lo_l.append(min(vals) / base)
                    hi_l.append(max(vals) / base)
            if ms_l:
                rot_stats[name, d, a] = (float(np.mean(ms_l)), float(np.mean(lo_l)), float(np.mean(hi_l)))

    summary.append("\n## Rotation: within-seed mean (min-max) over 12 angles, averaged over seeds, relative to max coverage\n")
    for (name, d) in sorted({(k[0], k[1]) for k in rot_stats}):
        summary.append(f"- {name} d={d}: " + ", ".join(
            f"{a} {rot_stats[name, d, a][0]:.3f} ({rot_stats[name, d, a][1]:.2f}-{rot_stats[name, d, a][2]:.2f})"
            for a in ["CLUSTERFUCKS-L", "CLUSTERFUCKS-M-p", "centroid", "centroid-best4", "CLUSTERFUCKS-W", "CLUSTERFUCKS-W-best4"]
            if (name, d, a) in rot_stats))
    fig, axes = plt.subplots(1, 2, figsize=(13.5, 4.5))
    offsets = np.linspace(-0.30, 0.30, len(rot_algs))
    for ax, d in zip(axes, sorted({r["d"] for r in rot}, key=float)):
        names = sorted({r["dataset"] for r in rot})
        x0 = np.arange(len(names))
        for off, a in zip(offsets, rot_algs):
            means = [rot_stats[n, d, a][0] for n in names]
            lows = [rot_stats[n, d, a][1] for n in names]
            highs = [rot_stats[n, d, a][2] for n in names]
            ax.errorbar(x0 + off, means, yerr=[np.subtract(means, lows), np.subtract(highs, means)],
                        fmt="o", ms=3.5, capsize=2.2, lw=1.1, color=COLORS.get(a), label=canonical_name(a))
        ax.set_xticks(x0, names, fontsize=7.5, rotation=30, ha="right")
        ax.axhline(1, color="black", lw=0.8, alpha=0.6)
        ax.set_title(f"Rotating the input by 0-165 degrees, d = {d}")
        ax.set_ylabel("centers / max coverage (within-seed angle range)")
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
        "hopper", "treehopper", "treehopper32",
        "CLUSTERFUCKS-L", "CLUSTERFUCKS-M", "CLUSTERFUCKS-M-p", AM, AM_BIO, "CLUSTERFUCKS-W11", "CLUSTERFUCKS-W",
        "centroid", "centroid-strip",
    ]
    d_vals = sorted({r["d"] for r in tm}, key=float)
    fig, axes = plt.subplots(1, len(d_vals), figsize=(16, 4.5), sharey=False)
    for ax, d in zip(axes, d_vals):
        for a in time_algs:
            pts = sorted((int(r["n"]), float(r["median_ms"]), float(r["q1_ms"]), float(r["q3_ms"]))
                         for r in tm if r["dataset"] == "uniform" and r["d"] == d and r["algorithm"] == a)
            if pts:
                n, m, q1, q3 = map(np.array, zip(*pts))
                ls = "--" if a in ("farthest-scan", "centroid-strip", "hopper", "treehopper32") else "-"
                lw = 2.1 if a in ("centroid", "CLUSTERFUCKS-W", "maxcov", "treehopper") else 1.2
                ax.errorbar(n, m, yerr=[m - q1, q3 - m], marker=AM_MARKERS.get(a, "o"), ms=3, lw=lw, capsize=2,
                            color=COLORS.get(a), label=canonical_name(a), ls=ls)
        ax.set_xscale("log"); ax.set_yscale("log")
        ax.set_title(f"uniform, d = {d}")
        ax.set_xlabel("n"); ax.set_ylabel("median ms (IQR)")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, ncol=5, fontsize=7.5, loc="upper center", bbox_to_anchor=(0.5, 1.03), frameon=False)
    fig.suptitle("Runtime scaling on uniform [0, 1]^2 (n = 10k to 300k)", fontsize=11, y=1.10)
    fig.tight_layout(rect=[0, 0, 1, 0.89])
    fig.savefig(OUT / "timing.png", dpi=160, bbox_inches="tight")
    plt.close(fig)

    summary.append("\n## Timing fits on uniform data (setup vs selection + primitive counts)\n")
    fits = {}
    for a in time_algs + ["centroid-best4", "CLUSTERFUCKS-W-best4"]:
        rows = [r for r in tm if r["dataset"] == "uniform" and r["algorithm"] == a and int(r["n"]) >= 30000]
        if len(rows) < 4:
            continue
        ev = np.array([float(r["dist_evals"]) for r in rows])
        tev = np.array([float(r.get("target_evals", 0)) for r in rows])
        t = np.array([float(r["median_ms"]) for r in rows])
        st = np.array([float(r.get("setup_ms", 0)) for r in rows])
        n = np.array([float(r["n"]) for r in rows]); d = np.array([float(r["d"]) for r in rows])
        X = np.column_stack([np.log(n), np.log(d), np.ones(len(n))])
        (alpha, beta, c), *_ = np.linalg.lstsq(X, np.log(t), rcond=None)
        fits[a] = (alpha, beta, c)
        per_point = np.median(ev / n)
        t_per_point = np.median(tev / n)
        setup_frac = np.median(st / t) if np.any(st > 0) else 0.0
        extra = f", {t_per_point:.0f} target evals/pt" if t_per_point > 0 else ""
        setup_str = f", setup {100*setup_frac:.0f}% of time" if setup_frac > 0 else ""
        summary.append(f"- {a}: {per_point:.1f} point-dist evals/pt{extra}{setup_str}; time ~ n^{alpha:.2f} d^{beta:.2f} (n >= 30k)")

    # Out-of-sample real-data timing verification (including held-out zheng68k_tsne!)
    summary.append("\n## Uniform-data fits applied to real datasets (predicted / measured; pairwise winner check)\n")
    real = sorted({(r["dataset"], r["n"]) for r in tm if r["dataset"] != "uniform"})
    pred = lambda a, n, d: math.exp(fits[a][2]) * n ** fits[a][0] * d ** fits[a][1]
    oos_algs = ["maxcov", "farthest", AM, AM_BIO, "CLUSTERFUCKS-W", "CLUSTERFUCKS-W11", "centroid"]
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
            summary.append(f"- {name} (n={n}) d={d}: " + ", ".join(parts))
    summary.append(f"- predicted winner of each pair matches the measured winner in {agree} of {total} cases")

    if oos_pts:
        fig, ax = plt.subplots(figsize=(6.8, 5.4))
        markers = {"pbmc68k_tsne": ("o", "PBMC 68k"), "zheng68k_tsne": ("^", "Zheng 68k (held-out)"), "pla85900": ("s", "pla85900")}
        for a in oos_algs:
            for ds_name, (mk, short) in markers.items():
                sub = [(m, p) for (dn, _, aa, m, p) in oos_pts if dn == ds_name and aa == a]
                if sub:
                    ms_v, pr_v = zip(*sub)
                    ax.scatter(ms_v, pr_v, s=36, marker=mk, color=COLORS.get(a),
                               alpha=0.88, edgecolors="black", lw=0.4, label=f"{canonical_name(a)} ({short})")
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
        ax.legend(fontsize=6.2, ncol=2, loc="upper left", frameon=True, framealpha=0.9)
        fig.tight_layout()
        fig.savefig(OUT / "timing_oos.png", dpi=160, bbox_inches="tight")
        plt.close(fig)

    # Pareto: pbmc68k_tsne, zheng68k_tsne (held-out), pla85900, uniform 100k
    sets = [
        ("pbmc68k_tsne", "40000", "0.06"),
        ("zheng68k_tsne", "68579", "0.03"),
        ("zheng68k_tsne", "68579", "0.06"),
        ("pla85900", "85900", "0.06"),
        ("uniform", "100000", "0.03"),
        ("uniform", "100000", "0.06"),
    ]
    sets = [s for s in sets if any((r["dataset"], r["n"], r["d"]) == s for r in tm)]
    pareto_algs = ["random", "sampled20", "maxcov", "farthest", "hopper", "treehopper", "CLUSTERFUCKS-L", "CLUSTERFUCKS-M-p", AM, AM_BIO, "CLUSTERFUCKS-W11", "CLUSTERFUCKS-W", "centroid"]
    label_offsets = {
        "random": (6, 4, "left"),
        "sampled20": (6, 5, "left"),
        "CLUSTERFUCKS-L": (6, -10, "left"),
        "farthest": (6, 4, "left"),
        "hopper": (-6, -11, "right"),
        "treehopper": (6, 3, "left"),
        "CLUSTERFUCKS-M-p": (6, 4, "left"),
        "maxcov": (-6, 5, "right"),
        "CLUSTERFUCKS-W11": (0, 8, "center"),
        "centroid": (-5, -13, "center"),
        "CLUSTERFUCKS-W": (7, -2, "left"),
    }
    fig, axes = plt.subplots(2, 3, figsize=(14.2, 7.8), sharey=True)
    max_ratio = 0.0
    for ax, (name, n, d) in zip(axes.flat, sets):
        rows = [r for r in tm if (r["dataset"], r["n"], r["d"]) == (name, n, d) and r["algorithm"] in pareto_algs]
        best = min(int(r["centers"]) for r in rows)
        pts_p = []
        for r in rows:
            a = r["algorithm"]
            x, y = float(r["median_ms"]), int(r["centers"]) / best
            pts_p.append((x, y, a))
            s_sz = 65 if a in ("centroid", "CLUSTERFUCKS-W") else 34
            ax.scatter(x, y, s=s_sz, marker=AM_MARKERS.get(a, "o"), color=COLORS.get(a), edgecolors="black", lw=0.5, zorder=4)
        front, best_y = [], float("inf")
        for x, y, a in sorted(pts_p, key=lambda t: t[0]):
            if y < best_y - 1e-9:
                front.append((x, y))
                best_y = y
        if len(front) >= 2:
            fx, fy = zip(*front)
            ax.plot(fx, fy, color="black", ls="--", lw=1.0, alpha=0.55, zorder=2)
        for x, y, a in pts_p:
            if a in AM_COLORS:
                continue
            dx, dy, ha = label_offsets.get(a, (6, 3, "left"))
            if name == "zheng68k_tsne" and d == "0.06":
                if a == "centroid":
                    dx, dy, ha = -7, 4, "right"
                elif a == "CLUSTERFUCKS-W11":
                    dx, dy, ha = 6, -10, "left"
            ax.annotate(a, (x, y), xytext=(dx, dy), textcoords="offset points",
                        fontsize=7.1, ha=ha, fontweight="bold" if a in ("centroid", "CLUSTERFUCKS-W") else "normal",
                        zorder=5)
        ax.set_xscale("log")
        xmin = min(t[0] for t in pts_p) * 0.55
        xmax = max(t[0] for t in pts_p) * 2.2
        ax.set_xlim(xmin, xmax)
        max_ratio = max(max_ratio, max(y for _, y, _ in pts_p))
        tag = " (held-out)" if name == "zheng68k_tsne" else ""
        ax.set_title(f"{name}{tag} (n={int(n):,}, d={d})", fontsize=9)
        ax.set_xlabel("median runtime (ms, log scale)")
    axes.flat[0].set_ylim(0.94, max(1.85, 1.06 * max_ratio))
    for row_ax in axes[:, 0]:
        row_ax.set_ylabel("centers / fewest found (lower is better)")
    handles = [Line2D([], [], marker=AM_MARKERS[method], color=AM_COLORS[method],
                      linestyle="none", markeredgecolor="black", markeredgewidth=0.5, label=canonical_name(method))
               for method in (AM, AM_BIO)]
    fig.legend(handles=handles, ncol=2, loc="lower center", frameon=False, fontsize=8)
    fig.suptitle("Quality–runtime Pareto frontiers", fontsize=11.5, y=0.995)
    fig.tight_layout(rect=[0, 0.04, 1, 0.97])
    fig.savefig(OUT / "pareto.png", dpi=160, bbox_inches="tight")
    plt.close(fig)

plot_placements()

# ---------------------------------------------------------------- 8. single-cell biological sketching
bio = read("bio_sketch.csv")
btypes = read("bio_types.csv")
bk8 = read("bio_k8.csv")
bumap = read("bio_umap_centers.csv")
if bio:
    bio_datasets = [
        ("pbmc3k_umap", "PBMC 3k UMAP (2,638 cells, 8 cell types, 20 stratified 80/20 splits)",
         ["uniform-sample", "random", "farthest", "treehopper", "maxcov", "CLUSTERFUCKS-L", AM, AM_BIO, "CLUSTERFUCKS-W", "centroid"],
         "rarest1_hit", "Megakaryocytes (n=15, 0.57%)"),
        ("zheng68k_tsne", "Zheng 68k t-SNE (68,579 cells, 11 types, held-out, 10 splits)",
         ["uniform-sample", "random", "farthest", "treehopper", "CLUSTERFUCKS-L", AM, AM_BIO, "CLUSTERFUCKS-W", "centroid"],
         "rarest2_hit", "CD34+ (n=277, 0.40%)"),
    ]
    bio_datasets = [x for x in bio_datasets if any(r["dataset"] == x[0] for r in bio)]

    fig, axes = plt.subplots(len(bio_datasets), 3, figsize=(15.5, 4.4 * len(bio_datasets)))
    axes = np.atleast_2d(axes)
    summary.append("\n## Single-cell label transfer & rare cell-type preservation (paired 80/20 splits)\n")
    for row_idx, (ds_name, ds_title, algs_show, rare_col, rare_label) in enumerate(bio_datasets):
        ax_rec, ax_rad, ax_miss = axes[row_idx]
        sub_all = [r for r in bio if r["dataset"] == ds_name]
        ceil = np.mean([float(r["macro_recall"]) for r in sub_all if r["algorithm"] == "all-train-1nn"])

        # Summary table at d = 0.06 and matched uniform-sample
        summary.append(f"\n### {ds_title} (full-train 1-NN ceiling macro recall = {ceil:.3f})\n")
        summary.append("| method | regime | mean k | macro recall | accuracy | held-out radius | rarest1 miss | rarest2 miss |")
        summary.append("|---|---|---:|---:|---:|---:|---:|---:|")
        for d_ref in ("0.03", "0.06"):
            for a in algs_show:
                if a == "uniform-sample":
                    continue
                rr = [r for r in sub_all if r["algorithm"] == a and r["d"] == d_ref]
                if rr:
                    summary.append(
                        f"| {a} | d={d_ref} | {np.mean([int(r['k']) for r in rr]):.1f} | "
                        f"{np.mean([float(r['macro_recall']) for r in rr]):.3f} | "
                        f"{np.mean([float(r['accuracy']) for r in rr]):.3f} | "
                        f"{np.mean([float(r['heldout_radius']) for r in rr]):.4f} | "
                        f"{1 - np.mean([int(r['rarest1_hit']) for r in rr]):.2f} | "
                        f"{1 - np.mean([int(r['rarest2_hit']) for r in rr]):.2f} |"
                    )
        for uk in ("32", "40", "64", "96", "256", "384"):
            rr = [r for r in sub_all if r["algorithm"] == "uniform-sample" and r["k"] == uk]
            if rr:
                summary.append(
                    f"| uniform-sample | k={uk} | {uk} | "
                    f"{np.mean([float(r['macro_recall']) for r in rr]):.3f} | "
                    f"{np.mean([float(r['accuracy']) for r in rr]):.3f} | "
                    f"{np.mean([float(r['heldout_radius']) for r in rr]):.4f} | "
                    f"{1 - np.mean([int(r['rarest1_hit']) for r in rr]):.2f} | "
                    f"{1 - np.mean([int(r['rarest2_hit']) for r in rr]):.2f} |"
                )

        # Plot curves against achieved k (native covers, no top-up!)
        for a in algs_show:
            rows_a = [r for r in sub_all if r["algorithm"] == a]
            if not rows_a:
                continue
            groups = defaultdict(list)
            for r in rows_a:
                key = int(r["k"]) if a == "uniform-sample" else float(r["d"])
                groups[key].append(r)
            pts_k, pts_rec, pts_rec_sd, pts_rad, pts_miss, keys_sorted = [], [], [], [], [], []
            for gk in sorted(groups, reverse=(a != "uniform-sample")):
                gr = groups[gk]
                ks_v = [int(r["k"]) for r in gr]
                recs = [float(r["macro_recall"]) for r in gr]
                rads = [float(r["heldout_radius"]) for r in gr]
                misses = [1.0 - int(r[rare_col]) for r in gr]
                pts_k.append(np.mean(ks_v))
                pts_rec.append(np.mean(recs))
                pts_rec_sd.append(np.std(recs, ddof=1) if len(recs) > 1 else 0.0)
                pts_rad.append(np.mean(rads))
                pts_miss.append(np.mean(misses))
                keys_sorted.append(gk)
            pts_k, pts_rec, pts_rec_sd, pts_rad, pts_miss = map(np.array, (pts_k, pts_rec, pts_rec_sd, pts_rad, pts_miss))
            ls = "--" if a == "uniform-sample" else "-"
            lw = 2.2 if a in ("centroid", "CLUSTERFUCKS-W", "uniform-sample") else 1.2
            ax_rec.plot(pts_k, pts_rec, marker="o", ms=3.2, lw=lw, ls=ls, color=COLORS.get(a), label=canonical_name(a))
            if a == "uniform-sample":
                ax_rec.fill_between(pts_k, pts_rec - pts_rec_sd, pts_rec + pts_rec_sd, color=COLORS.get(a), alpha=0.14)
            ax_rad.plot(pts_k, pts_rad, marker="o", ms=3.2, lw=lw, ls=ls, color=COLORS.get(a), label=canonical_name(a))
            ax_miss.plot(pts_k, pts_miss, marker="o", ms=3.2, lw=lw, ls=ls, color=COLORS.get(a), label=canonical_name(a))

            # Mark d = 0.06 directly on centroid and maxcov/farthest so the leftward shift is visible.
            if a in ("centroid", "CLUSTERFUCKS-W", "maxcov", "farthest") and a != "uniform-sample":
                for d_mark in (0.06,):
                    for idx_k, gk in enumerate(keys_sorted):
                        if abs(gk - d_mark) < 1e-9:
                            ax_rec.scatter([pts_k[idx_k]], [pts_rec[idx_k]], s=75, facecolors="none",
                                           edgecolors=COLORS.get(a), lw=1.6, zorder=6)

        ax_rec.axhline(ceil, color="black", ls=":", lw=1.1, label=f"all-train 1-NN ({ceil:.3f})")
        ax_rec.set_xscale("log")
        ax_rec.set_xlabel("achieved centers k (log scale; circles = d=0.06)")
        ax_rec.set_ylabel("held-out macro recall")
        ax_rec.set_title(f"{ds_name}: label transfer vs k")

        ax_rad.set_xscale("log")
        ax_rad.set_xlabel("achieved centers k (log scale)")
        ax_rad.set_ylabel("max held-out distance to center")
        ax_rad.set_title(f"{ds_name}: covering radius vs k")

        ax_miss.set_xscale("log")
        ax_miss.set_ylim(-0.04, 1.04)
        ax_miss.set_xlabel("achieved centers k (log scale)")
        ax_miss.set_ylabel(f"miss rate: {rare_label}")
        ax_miss.set_title(f"{ds_name}: rare cell-type preservation")

    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, ncol=4, fontsize=8, loc="upper center", bbox_to_anchor=(0.5, 1.03), frameon=False)
    fig.suptitle("Single-cell geometric sketching: label transfer, covering radius, and rare population recall", fontsize=11.5, y=1.07)
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(OUT / "bio_sketching.png", dpi=160, bbox_inches="tight")
    plt.close(fig)

if bk8:
    summary.append("\n### PBMC 3k matched k = 8 (secondary cluster-partition check)\n")
    summary.append("| algorithm | native k | radius | ARI | macro recall | types covered |")
    summary.append("|---|---:|---:|---:|---:|---:|")
    for r in bk8:
        summary.append(f"| {r['algorithm']} | {r['native_k']} | {float(r['radius']):.4f} | {float(r['ari']):.3f} | {float(r['macro_recall']):.3f} | {r['types_covered']}/8 |")

if bumap and Path("data/pbmc3k_umap_labels.csv").exists():
    rows_l = list(csv.DictReader(open("data/pbmc3k_umap_labels.csv")))
    xs = np.array([float(r["x"]) for r in rows_l])
    ys = np.array([float(r["y"]) for r in rows_l])
    s = max(xs.max() - xs.min(), ys.max() - ys.min())
    xs = (xs - xs.min()) / s
    ys = (ys - ys.min()) / s
    labs = [r["celltype"] for r in rows_l]
    types_u = sorted(set(labs), key=lambda t: -labs.count(t))
    cmap = plt.get_cmap("tab10")
    tcol = {t: cmap(i) for i, t in enumerate(types_u)}

    panels = [
        ("uniform-sample", "uniform-sample (k = 38)", False),
        ("maxcov", "maxcov (d = 0.06)", True),
        ("centroid", "centroid (d = 0.06)", True),
        ("CLUSTERFUCKS-W", "CLUSTERFUCKS-W (d = 0.06)", True),
    ]
    fig, axes = plt.subplots(1, 4, figsize=(16.5, 4.5), sharex=True, sharey=True)
    for ax, (alg_k, title, draw_circ) in zip(axes, panels):
        for t in types_u:
            mask = np.array([l == t for l in labs])
            sz = 12 if t in ("Megakaryocytes", "Dendritic cells") else 3
            ax.scatter(xs[mask], ys[mask], s=sz, color=tcol[t], alpha=0.55 if sz == 3 else 0.95, label=f"{t} ({mask.sum()})")
        crows = [r for r in bumap if r["algorithm"] == alg_k]
        cx = [float(r["x"]) for r in crows]
        cy = [float(r["y"]) for r in crows]
        if draw_circ:
            for x0, y0 in zip(cx, cy):
                ax.add_patch(plt.Circle((x0, y0), 0.06, fill=False, lw=0.55, color="black", alpha=0.55))
        ax.scatter(cx, cy, s=26, c="black", marker="x", lw=1.1, zorder=6)
        hit_types = len({r["celltype"] for r in crows})
        mega_hit = any(r["celltype"] == "Megakaryocytes" for r in crows)
        ax.set_title(f"{title}\n{len(crows)} centers, {hit_types}/8 types (Mega: {'yes' if mega_hit else 'MISS'})", fontsize=8.5)
        ax.set_aspect("equal")
        ax.set_xticks([]); ax.set_yticks([])
        ax.grid(False)
        for sp in ax.spines.values():
            sp.set_visible(True); sp.set_linewidth(0.7)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, ncol=4, fontsize=7.8, loc="upper center", bbox_to_anchor=(0.5, 1.07), frameon=False, markerscale=1.4)
    fig.tight_layout(rect=[0, 0, 1, 0.91])
    fig.savefig(OUT / "bio_umap.png", dpi=160, bbox_inches="tight")
    plt.close(fig)

mem = read("memory.csv")
if mem:
    summary.append("\n## Peak RSS memory (MB, standalone process via /usr/bin/time -l)\n")
    summary.append("| dataset | n | d | algorithm | centers | peak RSS (MB) |")
    summary.append("|---|---:|---:|---|---:|---:|")
    for r in mem:
        summary.append(f"| {r['dataset']} | {r['n']} | {r['d']} | {r['algorithm']} | {r['centers']} | {r['peak_rss_mb']} |")

(R / "summary.md").write_text("# Results summary\n" + "\n".join(summary) + "\n")
print("wrote plots and results/summary.md")
