"""Figures from results/suite.csv, results/radius.csv and results/lp.csv."""
import csv
from collections import defaultdict
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

OUT = Path("results/plots")
OUT.mkdir(parents=True, exist_ok=True)
ALGS = ["random", "sampled20", "maxcov", "farthest", "sweep-L", "sweep-M", "sweep-L-p", "sweep-M-p", "centroid"]

suite = list(csv.DictReader(open("results/suite.csv")))
mean = lambda xs: sum(xs) / len(xs)

# 1. Centers relative to max coverage, largest n per dataset, one panel per d.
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
            for a in ALGS:
                rel[name, a].append(by[a] / by["maxcov"])
    fig, ax = plt.subplots(figsize=(11, 4))
    w = 0.9 / len(ALGS)
    for k, a in enumerate(ALGS):
        ax.bar(np.arange(len(ds)) + k * w, [mean(rel[n, a]) for n in ds], w, label=a)
    ax.axhline(1, color="gray", lw=0.8)
    ax.set_xticks(np.arange(len(ds)) + 0.45, [f"{n}\n(n={largest[n]})" for n in ds], fontsize=8)
    ax.set_ylabel("centers / max coverage")
    ax.set_title(f"Centers needed at d = {d} (lower is better)")
    ax.legend(ncol=5, fontsize=7)
    fig.tight_layout()
    fig.savefig(OUT / f"suite_centers_d{d}.png", dpi=150)

# 2. Running time vs n on uniform data.
for d in sorted({r["d"] for r in suite}, key=float):
    fig, ax = plt.subplots(figsize=(6, 4))
    for a in ALGS + ["maxcov-brute"]:
        pts = defaultdict(list)
        for r in suite:
            if r["dataset"] == "uniform" and r["d"] == d and r["algorithm"] == a:
                pts[int(r["n"])].append(float(r["ms"]))
        if pts:
            ns = sorted(pts)
            ax.loglog(ns, [mean(pts[n]) for n in ns], marker="o", label=a)
    ax.set_xlabel("n")
    ax.set_ylabel("ms")
    ax.set_title(f"Time on uniform data, d = {d}")
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(OUT / f"suite_time_d{d}.png", dpi=150)

# 3. Gap to the LP lower bound (datasets with n <= dump size).
if Path("results/lp.csv").exists():
    lp = {(r["dataset"], r["n"], r["seed"], r["d"]): float(r["lp"]) for r in csv.DictReader(open("results/lp.csv"))}
    gap = defaultdict(list)
    for r in suite:
        key = (r["dataset"], r["n"], r["seed"], r["d"])
        if key in lp:
            gap[r["dataset"], r["algorithm"]].append(int(r["centers"]) / lp[key])
    names = sorted({k[0] for k in gap})
    fig, ax = plt.subplots(figsize=(11, 4))
    w = 0.9 / len(ALGS)
    for k, a in enumerate(ALGS):
        ax.bar(np.arange(len(names)) + k * w, [mean(gap[n, a]) for n in names], w, label=a)
    ax.axhline(1, color="gray", lw=0.8)
    ax.set_xticks(np.arange(len(names)) + 0.45, names, fontsize=8)
    ax.set_ylabel("centers / LP lower bound")
    ax.set_title("Distance from the LP bound (all d, n <= 3000)")
    ax.legend(ncol=5, fontsize=7)
    fig.tight_layout()
    fig.savefig(OUT / "suite_lp_gap.png", dpi=150)

# 4. Fixed k: radius relative to farthest-first.
rad = list(csv.DictReader(open("results/radius.csv")))
for k in sorted({r["k"] for r in rad}, key=int):
    rel = defaultdict(list)
    for r in rad:
        if r["k"] == k and r["radius"] != "inf":
            rel[r["dataset"], r["algorithm"]].append(float(r["radius"]) / float(r["farthest_radius"]))
    names = sorted({key[0] for key in rel})
    algs = [a for a in ALGS if a != "farthest"]
    fig, ax = plt.subplots(figsize=(11, 4))
    w = 0.9 / len(algs)
    for j, a in enumerate(algs):
        ax.bar(np.arange(len(names)) + j * w, [mean(rel[n, a]) if rel[n, a] else 0 for n in names], w, label=a)
    ax.axhline(1, color="gray", lw=0.8)
    ax.set_xticks(np.arange(len(names)) + 0.45, names, fontsize=8)
    ax.set_ylabel("radius / farthest-first radius")
    ax.set_title(f"k-center radius with k = {k} (lower is better)")
    ax.legend(ncol=4, fontsize=7)
    fig.tight_layout()
    fig.savefig(OUT / f"suite_radius_k{k}.png", dpi=150)
print("plots in", OUT)
