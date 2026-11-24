# K-center experiments

Greedy covering at a fixed radius d: repeatedly pick an uncovered point as a
center and delete everything within d. The algorithms differ only in which
uncovered point they pick, so every method's centers are more than d apart and
it uses at most OPT(d/2) centers.

## Code

- `algorithms.h/.cpp`: generators and algorithms. Each `...R` function returns
  the chosen centers and the number of distance evaluations.
- `grid.h`: uniform grid (cell = d) used for fast neighborhood queries.
- `suite.cpp`: all experiments, one mode each:
  `main` (centers at fixed d), `radius` (fixed k), `certified` (usa13509 vs
  published optima), `rotation`, `delta`, `timing` (repeated, up to n = 300k),
  `placements` (centers for the pictures).
- `kcenter.cpp`, `experiments.cpp`, `try_clusterfucks_deltas.cpp`: the earlier
  experiments, unchanged, running on the same library.

| name in results | algorithm |
|---|---|
| random | random uncovered point |
| sampled20 | best of 20 random uncovered points |
| maxcov | exact max coverage (grid + lazy heap; same centers as brute force) |
| maxcov-any | max coverage that may also pick already-covered points (plain greedy set cover) |
| farthest | Gonzalez farthest-first until everything is within d (grid + lazy heap; same centers as the scan) |
| sweep-L, sweep-M | CLUSTERFUCKS-L/M: leftmost uncovered p, candidates within delta of p + (d, 0) |
| sweep-M-p | sweep-M, but the center must cover p |
| centroid | leftmost uncovered p; center = point within d of p closest to the centroid of uncovered points within 1.5d of p |
| centroid-g1, centroid-g2 | centroid with a gather radius of d or 2d (ablation) |
| centroid-best4 | centroid run on the input turned 0/90/180/270 degrees, keep the fewest centers |
| farthest-scan, centroid-strip | the O(nk) scan and the x-strip version, timing comparison only |

Random numbers use only raw `mt19937` output, so a seed gives the same data on
macOS and Linux.

## Running

```
python3 -m venv .venv && .venv/bin/pip install numpy scipy matplotlib anndata
make data        # usa13509 (TSPLIB) and PBMC 3k UMAP into data/
make suite       # every mode -> results/*.csv (about 40 minutes)
make lp          # LP / ILP lower bounds for n <= 3000 -> results/lp.csv
make plot-suite  # results/plots/*.png and results/summary.md
```

`config.json` → `suite` sets the shapes, sizes, seeds, radii d, the sweep
offset (`delta_ratio`, delta = ratio × d) and each mode's settings. Real
datasets (PBMC 3k UMAP, PBMC 68k t-SNE, usa13509, pla85900) are rescaled so
their longer side is 1. `results/summary.md` has every table.

The earlier targets still work: `make run`, `make exp`, `make deltas`, `make plot`.
