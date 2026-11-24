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
