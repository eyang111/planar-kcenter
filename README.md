# K-center experiments

Greedy covering at a fixed radius d: repeatedly pick an uncovered point as a
center and delete everything within d. The algorithms differ only in which
uncovered point they pick, so every method's centers are more than d apart and
it uses at most OPT(d/2) centers.

## Code

- `algorithms.h/.cpp`: generators and algorithms. Each `...R` function returns
  the chosen centers and the number of distance evaluations.
- `grid.h`: uniform grid (cell = d) used for fast neighborhood queries.
- `suite.cpp`: the main experiment (all algorithms × all datasets).
- `kcenter.cpp`, `experiments.cpp`, `try_clusterfucks_deltas.cpp`: the earlier
  experiments, unchanged, running on the same library.

| name in results | algorithm |
|---|---|
| random | random uncovered point |
| sampled20 | best of 20 random uncovered points |
| maxcov | exact max coverage (grid + lazy heap; same centers as `maxcov-brute`) |
| maxcov-brute | brute-force max coverage, only run for small n |
| farthest | Gonzalez farthest-first until everything is within d |
| sweep-L, sweep-M | CLUSTERFUCKS-L/M: leftmost uncovered p, candidates within delta of p + (d, 0) |
| sweep-L-p, sweep-M-p | same, but the center must cover p |
| centroid | leftmost uncovered p; center = point within d of p closest to the centroid of uncovered points within 2d of p (no tuned offset) |

Random numbers use only raw `mt19937` output, so a seed gives the same data on
macOS and Linux.

## Running

```
python3 -m venv .venv && .venv/bin/pip install numpy scipy matplotlib anndata
make data        # usa13509 (TSPLIB) and PBMC 3k UMAP into data/
make suite       # results/suite.csv, results/radius.csv
make lp          # LP / ILP lower bounds for n <= 3000 -> results/lp.csv
make plot-suite  # results/plots/suite_*.png
```

`config.json` → `suite` sets the shapes, sizes, seeds, radii d, the sweep
offset (`delta_ratio`, delta = ratio × d) and the k values for the fixed-k
radius experiment. Real datasets are rescaled so their longer side is 1.

The earlier targets still work: `make run`, `make exp`, `make deltas`, `make plot`.
