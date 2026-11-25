# K-center experiments

Shared clustering algorithms are in `algorithms.h` and `algorithms.cpp`.
`kcenter.cpp` runs the original fixed-n, varying-radius comparisons.
`clusterfucks_exp.cpp` runs configurable size/disk-count scaling experiments.

## Build and run

- `make` runs the original experiments and their plots.
- `make plot-scaling` runs sample-size scaling with 3 disks, 30 trials and sizes 100,200,500,1000,2000,5000.
- `make plot-scaling MODE=n K=10 TRIALS=100 SIZES=1000,2000,5000`
- `make plot-scaling MODE=k POINTS_PER_DISK=200 TRIALS=30 SIZES=3,5,10,20,30`
- Optional overrides: `R=0.08 D=0.12 DELTA=0.06 SEED=2026`.
- `make clean` removes executables.

Each trial generates a new dataset, shared by all five algorithms. In `MODE=n`, `K` is the fixed number of generating disks and `SIZES` gives total point counts. In `MODE=k`, `POINTS_PER_DISK` is fixed and `SIZES` gives disk counts. For k other than the original 3-disk setup, disk centers use a spaced grid on an expanding domain.

Data is saved to `results/clusterfucks_n_scaling.csv` or `results/clusterfucks_k_scaling.csv`, plus `_trials.csv` raw records. Plots go to `results/plots/clusterfucks_<mode>_scaling_*.png`.

The `success_rate` metric measures the fraction of runs using exactly k selected input centers. Center spacing ensures at least k covering disks are needed, but exactly k is not always attainable for a sparse finite sample, so success does not certify OPT=k for every individual instance. Large k and n can make global max-coverage experiments slow.

## Hard experiments

- `make hard` runs the quick configuration and generates plots.
- `make hard-plot` regenerates summaries and plots from the existing trial CSV.
- `make hard HARD_CONFIG=hard_large_config.json HARD_RESULTS=results/hard_large` runs the larger configuration in a separate directory. Use the same `HARD_RESULTS` value when replotting it.

The hard configurations control the sizes, radii, number of trials, timing repeats, and CLUSTERFUCKS-W parameters. The existing CLUSTERFUCKS-L, CLUSTERFUCKS-M, and CLUSTERFUCKS-AM parameters come from `config.json`. Each trial generates one set of points and shares it across algorithms and radii. Timing repeats use the same random seed and report the median runtime. Max Coverage runs only up to `maxcov_n_limit`.

`hard_trials.csv` records the center count and runtime for each algorithm on each instance. `hard_summary.csv` uses shared trials within each distribution, size, and radius. `hard_overall.csv` uses only the instances shared by every algorithm, so the Max Coverage cutoff also limits the overall comparison. Quality ratios divide each count by the smallest observed count for that instance. The plots under `plots/hard` show mean center counts, median runtimes, and normalized quality for the Pareto frontiers and heatmap.
