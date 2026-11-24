"""Figures and summary tables from the results/*.csv files written by `suite`."""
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
ALGS = ["random", "sampled20", "maxcov", "maxcov-any", "farthest", "sweep-L", "sweep-M", "sweep-M-p", "centroid",
        "centroid-g1", "centroid-g2", "centroid-best4"]
MAIN = ["random", "maxcov", "farthest", "sweep-L", "sweep-M-p", "centroid", "centroid-best4"]
read = lambda name: list(csv.DictReader(open(R / name))) if (R / name).exists() else []
summary = []

def ci(xs):
    xs = np.array(xs, float)
    return xs.mean(), (1.96 * xs.std(ddof=1) / math.sqrt(len(xs)) if len(xs) > 1 else 0.0)

def bars(ax, groups, series, values, errs=None):
    w = 0.9 / len(series)
    for k, s in enumerate(series):
        ax.bar(np.arange(len(groups)) + k * w, [values.get((g, s), np.nan) for g in groups], w, label=s,
               yerr=[errs.get((g, s), 0) for g in groups] if errs else None, capsize=1.5)
    ax.set_xticks(np.arange(len(groups)) + 0.45 - w / 2, groups, fontsize=7, rotation=30)
    ax.axhline(1, color="gray", lw=0.8)

# ---------------------------------------------------------------- 1. centers vs max coverage
suite = read("suite.csv")
largest = defaultdict(int)
for r in suite:
    largest[r["dataset"]] = max(largest[r["dataset"]], int(r["n"]))
ds = sorted(largest)
for d in sorted({r["d"] for r in suite}, key=float):
    rel = defaultdict(list)
    for name in ds:
        runs = [r for r in suite if r["dataset"] == name and r["d"] == d and int(r["n"]) == largest[name]]
        for seed in {r["seed"] for r in runs}:
            by = {r["algorithm"]: int(r["centers"]) for r in runs if r["seed"] == seed}
            if "maxcov" not in by:   # max coverage skipped (too much work): no ratio row
                continue
            base = by["maxcov"]
            for a in ALGS:
                if a in by:
                    rel[name, a].append(by[a] / base)
    val = {k: ci(v)[0] for k, v in rel.items()}
    err = {k: ci(v)[1] for k, v in rel.items()}
    fig, ax = plt.subplots(figsize=(13, 4))
    bars(ax, ds, MAIN, val, err)
    ax.set_ylabel("centers / max coverage")
    ax.set_title(f"Centers needed at d = {d}, largest n (mean, 95% CI over seeds; lower is better)")
    ax.legend(ncol=6, fontsize=7)
    fig.tight_layout()
    if d == "0.06":   # headline figure; the summary tables cover every d
        fig.savefig(OUT / "suite_centers.png", dpi=150)
    plt.close(fig)
    summary.append(f"\n## Centers / max coverage, d = {d}, largest n (mean over seeds)\n")
    summary.append("| dataset | " + " | ".join(ALGS) + " |")
    summary.append("|---" * (len(ALGS) + 1) + "|")
    for name in ds:
        if (name, "maxcov") not in val:
            summary.append(f"| {name} (n={largest[name]}) | max coverage skipped (too slow at this size) |")
            continue
        summary.append(f"| {name} (n={largest[name]}) | " + " | ".join(f"{val.get((name, a), float('nan')):.3f}" for a in ALGS) + " |")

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
    fig, ax = plt.subplots(figsize=(13, 4))
    bars(ax, names, MAIN, {k: np.mean(v) for k, v in gap.items()})
    ax.set_ylabel("centers / LP lower bound")
    ax.set_title("Distance from the LP lower bound (n <= 3000, all d)")
    ax.legend(ncol=6, fontsize=7)
    fig.tight_layout()
    fig.savefig(OUT / "suite_lp_gap.png", dpi=150)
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
    for k in sorted({r["k"] for r in rad}, key=int):
        names = sorted({key[0] for key in rel if key[1] == k})
        if k != "50":   # one figure is enough; the table covers every k
            summary.append(f"\n## Fixed k = {k}: radius / farthest-first, mean over datasets\n")
            summary.append(", ".join(f"{a} {np.mean([x for (n, kk, b), v in rel.items() if kk == k and b == a for x in v]):.3f}"
                                     for a in ALGS if a != "farthest" and any(v for (n, kk, b), v in rel.items() if b == a and kk == k)))
            continue
        fig, ax = plt.subplots(figsize=(13, 4))
        bars(ax, names, [a for a in MAIN if a != "farthest"], {(n, a): np.mean(rel[n, k, a]) for n in names for a in ALGS if rel[n, k, a]})
        ax.set_ylabel("radius / farthest-first radius")
        ax.set_title(f"k-center radius, k = {k} (lower is better)")
        ax.legend(ncol=5, fontsize=7)
        fig.tight_layout()
        fig.savefig(OUT / f"suite_radius_k{k}.png", dpi=150)
        summary.append(f"\n## Fixed k = {k}: radius / farthest-first, mean over datasets\n")
        summary.append(", ".join(f"{a} {np.mean([x for (n, kk, b), v in rel.items() if kk == k and b == a for x in v]):.3f}"
                                 for a in ALGS if a != "farthest" and any(v for (n, kk, b), v in rel.items() if b == a and kk == k)))

cert = read("certified.csv")
if cert:
    summary.append("\n## usa13509 fixed k vs published optimum (distances rounded down in the literature)\n")
    summary.append("| k | opt (or bounds) | farthest | maxcov | sweep-L | sweep-M-p | centroid | centroid-best4 |")
    summary.append("|---|---|---|---|---|---|---|---|")
    for k in sorted({r["k"] for r in cert}, key=int):
        by = {r["algorithm"]: r for r in cert if r["k"] == k}
        lo, hi = float(by["farthest"]["opt_lower"]), float(by["farthest"]["opt_upper"])
        o = f"{lo:.0f}" if lo == hi else f"[{lo:.0f}, {hi:.0f}]"
        cell = lambda r: f"{r / hi:.3f}" if lo == hi else f"{r / hi:.3f}-{r / lo:.3f}"
        summary.append(f"| {k} | {o} | " + " | ".join(cell(float(by[a]["radius"])) for a in
                       ["farthest", "maxcov", "sweep-L", "sweep-M-p", "centroid", "centroid-best4"]) + " |")
    summary.append("(radius / OPT; where OPT is only bracketed, the range is radius/upper bound to radius/lower bound)")

# ---------------------------------------------------------------- 4. rotation
rot = read("rotation.csv")
if rot:
    spread = defaultdict(list)
    for r in rot:
        spread[r["dataset"], r["d"], r["algorithm"]].append(int(r["centers"]))
    summary.append("\n## Rotation: mean centers over 12 angles (min-max), relative to max coverage's mean\n")
    for (name, d) in sorted({(k[0], k[1]) for k in spread}):
        base = np.mean(spread[name, d, "maxcov"])
        summary.append(f"- {name} d={d}: " + ", ".join(
            f"{a} {np.mean(spread[name, d, a]) / base:.3f} ({min(spread[name, d, a]) / base:.2f}-{max(spread[name, d, a]) / base:.2f})"
            for a in ["sweep-L", "sweep-M-p", "centroid", "centroid-best4"]))
    fig, axes = plt.subplots(1, 2, figsize=(13, 4))
    for ax, d in zip(axes, sorted({r["d"] for r in rot}, key=float)):
        names = sorted({r["dataset"] for r in rot})
        for a in ["maxcov", "sweep-L", "sweep-M-p", "centroid", "centroid-best4"]:
            means = [np.mean(spread[n, d, a]) / np.mean(spread[n, d, "maxcov"]) for n in names]
            lows = [min(spread[n, d, a]) / np.mean(spread[n, d, "maxcov"]) for n in names]
            highs = [max(spread[n, d, a]) / np.mean(spread[n, d, "maxcov"]) for n in names]
            ax.errorbar(range(len(names)), means, yerr=[np.subtract(means, lows), np.subtract(highs, means)], fmt="o", capsize=3, label=a)
        ax.set_xticks(range(len(names)), names, fontsize=7, rotation=30)
        ax.axhline(1, color="gray", lw=0.8)
        ax.set_title(f"Rotating the input by 0-165 degrees, d = {d}")
        ax.set_ylabel("centers / max coverage (range over angles)")
    axes[0].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(OUT / "rotation.png", dpi=150)

# ---------------------------------------------------------------- 5. delta sensitivity
dl = read("delta.csv")
if dl:
    curve = defaultdict(list)
    for r in dl:
        curve[r["algorithm"], r["d"], r["dataset"], float(r["ratio"])].append(int(r["centers"]))
    summary.append("\n## Delta sensitivity (d = 0.06): best ratio and its gain over ratio 0.5, per algorithm, median over datasets\n")
    for a in ["sweep-L", "sweep-M-p"]:
        gains, bests = [], []
        for name in sorted({r["dataset"] for r in dl}):
            ratios = sorted({float(r["ratio"]) for r in dl})
            ys = [np.mean(curve[a, "0.06", name, x]) for x in ratios]
            i = int(np.argmin(ys))
            bests.append(ratios[i])
            gains.append(1 - ys[i] / ys[ratios.index(0.5)])
        summary.append(f"- {a}: best ratio median {np.median(bests)}, gain over 0.5 median {np.median(gains):.3f}, max {max(gains):.3f}")

# ---------------------------------------------------------------- 6. timing, fits, Pareto
tm = read("timing.csv")
if tm:
    fig, axes = plt.subplots(1, len({r["d"] for r in tm}), figsize=(16, 4))
    for ax, d in zip(axes, sorted({r["d"] for r in tm}, key=float)):
        for a in [x for x in ALGS if "best4" not in x] + ["farthest-scan", "centroid-strip"]:
            pts = sorted((int(r["n"]), float(r["median_ms"]), float(r["q1_ms"]), float(r["q3_ms"]))
                         for r in tm if r["dataset"] == "uniform" and r["d"] == d and r["algorithm"] == a)
            if pts:
                n, m, q1, q3 = map(np.array, zip(*pts))
                ax.errorbar(n, m, yerr=[m - q1, q3 - m], marker="o", ms=3, capsize=2, label=a,
                            ls="--" if a in ("farthest-scan", "centroid-strip") else "-")
        ax.set_xscale("log"); ax.set_yscale("log")
        ax.set_title(f"uniform, d = {d}")
        ax.set_xlabel("n"); ax.set_ylabel("median ms (IQR)")
    axes[0].legend(fontsize=6)
    fig.tight_layout()
    fig.savefig(OUT / "timing.png", dpi=150)

    # Time per distance evaluation and scaling of distance evaluations on uniform data.
    summary.append("\n## Timing fits on uniform data\n")
    fits = {}
    for a in [x for x in ALGS if "best4" not in x] + ["farthest-scan", "centroid-strip"]:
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
        parts = []
        for n in [10000, 100000, 1000000]:
            dstar = math.exp((c2 - c1 + (a2 - a1) * math.log(n)) / (b1 - b2))
            parts.append(f"n={n}: d*={dstar:.4f}" if 0 < dstar < 1 else f"n={n}: none for d in (0, 1)")
        summary.append(f"- predicted d where {label}: " + ", ".join(parts))
    for x, y, label in [("maxcov", "centroid", "max coverage becomes slower than centroid"),
                        ("farthest", "centroid", "grid farthest-first and centroid cross"),
                        ("farthest-scan", "centroid", "scan farthest-first and centroid cross")]:
        if x in fits and y in fits:
            crossover(x, y, label)

    # Out-of-sample: predict real-data times from the uniform fits.
    summary.append("\n## Uniform-data fits applied to the real datasets (predicted / measured time; which of a pair is faster)\n")
    real = sorted({(r["dataset"], r["n"]) for r in tm if r["dataset"] != "uniform"})
    pred = lambda a, n, d: math.exp(fits[a][2]) * n ** fits[a][0] * d ** fits[a][1]
    agree = total = 0
    for name, n in real:
        for d in sorted({r["d"] for r in tm}, key=float):
            meas = {r["algorithm"]: float(r["median_ms"]) for r in tm if (r["dataset"], r["n"], r["d"]) == (name, n, d)}
            parts = [f"{a} {pred(a, int(n), float(d)) / meas[a]:.2f}" for a in ["maxcov", "farthest", "centroid"] if a in meas and a in fits]
            for x, y in [("maxcov", "centroid"), ("farthest", "centroid")]:
                if x in meas and y in meas:
                    total += 1
                    agree += (pred(x, int(n), float(d)) > pred(y, int(n), float(d))) == (meas[x] > meas[y])
            summary.append(f"- {name} d={d}: " + ", ".join(parts))
    summary.append(f"- predicted winner of each pair matches the measured winner in {agree} of {total} cases")

    # Pareto: centers relative to the fewest any method found, against time.
    sets = sorted({(r["dataset"], r["n"], r["d"]) for r in tm if r["dataset"] != "uniform" or r["n"] == "100000"})
    sets = [s for s in sets if s[2] in ("0.03", "0.06")]
    fig, axes = plt.subplots(1, len(sets), figsize=(3.2 * len(sets), 3.4), sharey=True)
    for ax, (name, n, d) in zip(np.atleast_1d(axes), sets):
        rows = [r for r in tm if (r["dataset"], r["n"], r["d"]) == (name, n, d)]
        best = min(int(r["centers"]) for r in rows)
        for r in rows:
            ax.scatter(float(r["median_ms"]), int(r["centers"]) / best, s=18)
            ax.annotate(r["algorithm"], (float(r["median_ms"]), int(r["centers"]) / best), fontsize=6)
        ax.set_xscale("log")
        ax.set_title(f"{name} n={n} d={d}", fontsize=8)
        ax.set_xlabel("median ms")
    np.atleast_1d(axes)[0].set_ylabel("centers / fewest found")
    fig.tight_layout()
    fig.savefig(OUT / "pareto.png", dpi=150)

# ---------------------------------------------------------------- 7. placements
pl = sorted((R / "placements").glob("*_points.csv"))
if pl:
    fig, axes = plt.subplots(len(pl), 4, figsize=(14, 3.6 * len(pl)))
    for row, path in zip(np.atleast_2d(axes), pl):
        base = path.name[: -len("_points.csv")]
        pts = np.loadtxt(path, delimiter=",")
        d = float(base.split("_d")[1])
        files = sorted(p for p in (R / "placements").glob(base + "_*.csv") if p != path)
        for ax in row:
            ax.axis("off")
        for ax, f in zip(row, files):
            cs = np.loadtxt(f, delimiter=",", ndmin=2)
            ax.scatter(pts[:, 0], pts[:, 1], s=0.2, c="lightgray")
            for x, y in cs:
                ax.add_patch(plt.Circle((x, y), d, fill=False, lw=0.4))
            ax.scatter(cs[:, 0], cs[:, 1], s=2, c="red")
            ax.set_aspect("equal")
            ax.set_title(f"{base}: {f.stem[len(base) + 1:]} ({len(cs)} centers)", fontsize=8)
            ax.axis("on"); ax.set_xticks([]); ax.set_yticks([])
    fig.tight_layout()
    fig.savefig(OUT / "placements.png", dpi=130)

(R / "summary.md").write_text("# Results summary\n" + "\n".join(summary) + "\n")
print("wrote plots and results/summary.md")
