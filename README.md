# K-center experiments

Greedy covering at a fixed radius `d`: repeatedly pick an uncovered point as a
center and cover everything within `d`. Every method selects centers more than
`d` apart and therefore uses at most `OPT(d/2)` centers (except `maxcov-any`,
which allows already-covered centers).

## Code

- `algorithms.h/.cpp`: shared generators and covering algorithms. Each `...R`
  function returns the chosen centers and distance-evaluation count; legacy
  count-only wrappers (`randomGreedy`, `maxCoverage`, `farthestFirst`,
  `CLUSTERFUCKS_L/M/AM/W`) remain compatible with the earlier drivers.
- `grid.h`: uniform spatial grid (cell side `d`) for O(1)-cell neighborhood queries.
- `suite.cpp`: full 17-dataset benchmark suite (`main`, `radius`, `certified`,
  `rotation`, `delta`, `timing`, `placements`), comparing baselines,
  `CLUSTERFUCKS-L/M/M-p/AM/W/W11/W-best4`, and `centroid` (`centroid`,
  `centroid-g1`, `centroid-g2`, `centroid-best4`).
- `hard_experiments.cpp`, `hard_config.json`, `hard_large_config.json`,
  `plotting_hard.py`: Anna's hard benchmark harness for `CLUSTERFUCKS-W`.
- `kcenter.cpp`, `experiments.cpp`, `try_clusterfucks_deltas.cpp`,
  `algorithm_registry.h`: original fixed-`n`, scaling, and delta-sweep drivers.

| name in suite results | algorithm |
|---|---|
| `random` | random uncovered point |
| `sampled20` | best of 20 random uncovered points |
| `maxcov` | exact max coverage (grid + lazy heap; same centers as brute force) |
| `maxcov-any` | max coverage allowing already-covered points (plain greedy set cover) |
| `farthest` | Gonzalez farthest-first until all points are within `d` (grid + lazy heap; same traversal as Hopper started at index 0) |
| `hopper` | Hopper (DeMeo & Berger 2020): exact Gonzalez with metric triangle-inequality Voronoi pruning (timing comparison) |
| `treehopper`, `treehopper32` | Treehopper (DeMeo & Berger 2020): PC-tree median splits into `P = 8` or `32` leaves + per-leaf farthest-first (timing and bio comparison) |
| `CLUSTERFUCKS-L`, `CLUSTERFUCKS-M` | leftmost uncovered `p`, candidates within `delta` of `p + (d, 0)` (leftmost / max coverage) |
| `CLUSTERFUCKS-M-p` | `CLUSTERFUCKS-M`, requiring the chosen center to cover `p` |
| `CLUSTERFUCKS-AM` | adaptive `delta = 2d sqrt(log(n)/n)`, offset `2d/3` |
| `CLUSTERFUCKS-W`, `CLUSTERFUCKS-W11` | `K = 63` or `11` half-disk targets in `B(p, d)`, left-weighted (`lambda = 8`) coverage over `2d` ball |
| `CLUSTERFUCKS-W-best4` | `CLUSTERFUCKS-W` across 0/90/180/270-degree rotations, keeping the fewest centers |
| `centroid` | leftmost uncovered `p`; center in `B(p, d)` closest to centroid of uncovered points within `1.5d` of `p` |
| `centroid-g1`, `centroid-g2` | `centroid` with gather radius `d` or `2d` (ablation) |
| `centroid-best4` | `centroid` across 0/90/180/270-degree rotations, keeping the fewest centers |
| `farthest-scan`, `centroid-strip` | O(nk) scan and x-strip implementations (timing comparison only) |

Random numbers use only raw `mt19937` output, so a seed produces identical data on macOS and Linux.

## Running

```bash
python3 -m venv .venv && .venv/bin/pip install numpy scipy matplotlib anndata
make data        # download usa13509 (TSPLIB) and PBMC 3k UMAP into data/
make suite       # run every suite mode -> results/*.csv
make lp          # LP / ILP lower bounds for n <= 3000 -> results/lp.csv
make plot-suite  # regenerate results/plots/*.png and results/summary.md
```

Anna's hard benchmark and legacy targets also work:

```bash
make hard        # hard_config.json -> results/hard_*.csv + results/plots/hard/*.png
make hard-plot   # replot hard benchmark from existing CSVs
make run         # original fixed-n experiments
make exp         # n/k scaling experiments
make deltas      # delta sweep experiments
make plot        # regenerate legacy plots
```

See [RESULTS.md](RESULTS.md) for plots and summary numbers, and [results/summary.md](results/summary.md) for the full tables.

## Eight-embedding biological panel

The as-supplied panel expects the eight labeled CSVs named in `suite.bio_panel.datasets`
under `BIO_DATA`. Each CSV uses the `barcode,x,y,celltype` header. From this checkout,
reuse the existing labeled coordinates in the sibling checkout with:

```sh
make bio-panel BIO_DATA=../Algorithms-Project-pr1/data
make bio-panel-plots
```

The panel writes `am_comparison_runs.csv` under `results/bio_panel`. Plotting regenerates
the five as-supplied panel figures as PNG and PDF, plus the AM paired summaries.
To repeat the historical 128-center radius-search comparison for AM, Hopper, and
Treehopper, run `./build/suite bio-panel-replay ../Algorithms-Project-pr1/data`
before plotting. The saved historical measurements and the doublet-QC figures are kept.

### Exact fixed-budget wrapper benchmark

Run `make bio-wrapper BIO_DATA=../Algorithms-Project-pr1/data` for the matched-budget
comparison, then `make bio-wrapper-plots PYTHON=python` for the verification, phase summaries, and
three Pareto figures. These targets write to `results/bio_panel/wrapper` by default,
separate from the historical eight-embedding outputs. Each phase-profile row is one
radius trial from an instrumented run outside the timed samples. Construction-level
top-up time, added-center counts, and duplicate-trial counts appear on its first row.
