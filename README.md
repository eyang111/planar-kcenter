# Frontier-Sweep Algorithms and Local Search for Fixed-Radius Planar Discrete Covering

How much can we improve a greedy covering algorithm by being a little smarter about where we place the centers?

We study the fixed-radius discrete covering problem: given a set of points $P$ and a radius $d$, select as few centers from $P$ as possible such that every point is within distance $d$ of a selected center.

We introduce **CLUSTERFUKS (Clustering via Fixed-offset Uncovered k-center Selection), pronounced "cluster-fooks"**, a family of geometric sweep algorithms, and a centroid-based sweep. Instead of repeatedly searching the entire point set for the best center, our algorithms exploit local geometric information to construct a cover.

Our algorithms were designed for [planar covering](RESULTS.md), but they also turn out to be surprisingly effective at [biological sketching](BIO_RESULTS.md), even in higher-dimensional representations of single-cell data.

## Explore the project

| Document | Contents |
|---|---|
| [RESULTS.md](RESULTS.md) | Geometric covering, runtime, local search, and adversarial inputs |
| [BIO_RESULTS.md](BIO_RESULTS.md) | Biological sketching, rare cell types, and higher-dimensional experiments |
| [PROOFS.md](PROOFS.md) | Theoretical guarantees and geometric constructions |
| [BIO_PROOFS.md](BIO_PROOFS.md) | Theoretical connections between covering and biological sketching |
| [BIO_SUPPLEMENTARY.md](BIO_SUPPLEMENTARY.md) | Additional biological experiments and analysis |
| [Full benchmark tables](results/summary.md) | Detailed numerical results |
| [REPRODUCIBILITY.md](REPRODUCIBILITY.md) | Detailed instructions for reproducing the experiments |

## Why sweep instead of searching globally?

A simple way to construct a cover is to repeatedly select an uncovered point as a center and cover everything within distance $d$. Since the selected centers are more than $d$ apart, this gives us a useful approximation guarantee: the algorithm uses at most $\mathrm{OPT}(d/2)$ centers, where $\mathrm{OPT}(r)$ is the minimum number of centers needed to cover the points at radius $r$.

However, the choice of centers can make a considerable difference in practice.

Gonzalez's farthest-first algorithm selects the point farthest from its nearest existing center. Maximum coverage selects the point that covers the most remaining points. Both are natural strategies, but neither explicitly tries to make progress along a geometric frontier.

Instead, we sweep from left to right. At each iteration, we identify the leftmost uncovered point $p$ and use its local neighborhood to decide where to place a center.

### Our algorithms

All our sweep algorithms start with the leftmost uncovered point $p$ and differ in how they select a nearby center.

| Algorithm | Center-selection strategy |
|---|---|
| `CLUSTERFUKS-L` | Select the leftmost uncovered candidate near a fixed-offset target. |
| `CLUSTERFUKS-M` | Select the candidate near the target that covers the most uncovered points. |
| `CLUSTERFUKS-M-p` | Restrict M to candidates that also cover $p$. |
| `CLUSTERFUKS-AM` | Adapt the size of the candidate neighborhood to the input size and maximize coverage within it. |
| `CLUSTERFUKS-AM-bio` | Use a shorter offset and a different fallback rule for biological sketching. |
| `CLUSTERFUKS-W` | Maximize weighted local coverage, prioritizing points near the sweep frontier. |
| `CLUSTERFUKS-W11` | Use 11 targets instead of the default 63 in W. |
| `centroid` | Select the uncovered candidate closest to the centroid of a local uncovered neighborhood. |
| `centroid-g1`, `centroid-g2` | Use centroid neighborhood radii of $d$ and $2d$, respectively, instead of the default $1.5d$. |

We also evaluate the following extensions:

| Variant | Description |
|---|---|
| `best4` | Run the algorithm in four sweep orientations and keep the cover with the fewest centers. |
| `pc` | Generalize the algorithm to higher-dimensional data using principal-component directions. |
| `+LS` | Apply 2-for-1 local search to reduce the number of centers after constructing the initial cover. |

Using spatial grids, our main sweep algorithms achieve expected $O(n\log n)$ runtime in two dimensions.

### Baselines

| Algorithm | Center-selection strategy |
|---|---|
| `random` | Select a random uncovered point. |
| `sampled20` | Select the best of 20 random uncovered points by coverage. |
| `maxcov` | Select the uncovered point that covers the most remaining points. |
| `maxcov-any` (`greedySC`) | Maximize coverage while allowing already-covered points as centers. |
| `farthest` (Gonzalez) | Select the point farthest from its nearest existing center. |
| `hopper` | Accelerate Gonzalez using triangle-inequality pruning. |
| `treehopper` | Partition the dataset and perform farthest-first selection within the partitions. |
| `uniform-sample` | Uniformly sample a fixed number of points for biological sketching. |
| `scValue` | Select representative cells using training cell-type labels. |

## How much does the choice of centers matter?

Consider a collection of well-separated disks of radius $R<d$. Ideally, we would like to cover each disk with a single center.

By spacing the disks exponentially far apart, we can construct an input on which Gonzalez asymptotically uses nearly four times as many centers as necessary for $R<d<\sqrt{2}R$, while CLUSTERFUKS-AM finds an optimal cover with high probability. [See proof](PROOFS.md#clusterfuks-am-asymptotic-separation-from-gonzalez)

![Exponential-disk construction and center-count sweeps](results/plots/exponential_disks_m10_dr1.20_1x3.png)

But does the algorithm with the nicest theoretical guarantee also perform best in practice? Not necessarily. On finite samples and more general inputs, CLUSTERFUKS-W and centroid often produce better covers while maintaining near-linear runtime. [See experimental results](RESULTS.md)

## Can local search make the sweep even better?

After constructing a cover, we can sometimes replace two centers with one without leaving any points uncovered. Does the initial choice of centers still matter if we apply the same local search to every algorithm?

It does. Across 202 instances with certified optima, CLUSTERFUKS-W improves from $1.109\times\mathrm{OPT}$ to $1.064\times\mathrm{OPT}$ with local search. W+LS also beats greedy set cover with local search on all 12 held-out TSPLIB instances. On certified planted instances with 250,000 points, W+LS achieves an average of $1.004\times\mathrm{OPT}$.

![Local-search comparisons](results/plots/ls_controls_and_3for2.png)

Of course, local search cannot fix everything. We investigate when our algorithms succeed, when they fail, and what makes certain geometric inputs particularly difficult in [RESULTS.md](RESULTS.md) and [PROOFS.md](PROOFS.md).

## What does any of this have to do with biology?

If our algorithms can cover a dataset with fewer representatives, can they also make better use of a fixed sketch budget?

Across eight planar single-cell embeddings and three sketch budgets, CLUSTERFUKS-AM-bio achieves the highest mean macro recall (average recall across cell types) and rare-type preservation among the evaluated methods, without access to cell-type labels during selection.

![Biological sketching results](results/bio_main/publication/optimized_matched_budget.png)

Interestingly, better geometric coverage does not necessarily translate into better biological prediction. Even more surprisingly, CLUSTERFUKS-AM achieves the highest mean macro recall in our 50-dimensional PBMC3k PCA benchmark, despite being designed to cover planar disks.

We explore these results and the relationship between geometric coverage and biological prediction in [BIO_RESULTS.md](BIO_RESULTS.md).

## Reproduce the results

The algorithms are implemented in C++17, with Python used for experimental analysis and visualization.

The repository includes the benchmark measurements and archived plotting inputs, so the figures can be regenerated without downloading external datasets or compiling the C++ code.

### Regenerate the figures

Using Python 3.14.7:

```sh
python3.14 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
make plots
```

To regenerate specific groups of figures:

```sh
make plots-geometric
make plots-bio
make plots-highd
```

### Run new experiments

Install a C++17 compiler and the nlohmann/json headers. On macOS:

```sh
brew install nlohmann-json
```

To run the main geometric benchmark:

```sh
make data
make suite
make lp
make plot-suite
```

Rerunning experiments can overwrite existing measurements. Use a separate checkout or output directory to preserve the committed results.

See [REPRODUCIBILITY.md](REPRODUCIBILITY.md) for dataset preparation and experiment-specific commands.

## Code overview

| File | Description |
|---|---|
| `algorithms.h`, `algorithms.cpp` | Covering algorithms and local search |
| `grid.h` | Spatial grid data structures |
| `suite.cpp` | Main benchmark suite |
| `paper_experiments.cpp` | Targeted geometric experiments |
| `karger_bench_driver.cpp` | Certified hard-input experiments |
| `highd.cpp` | Higher-dimensional algorithms and benchmarks |
| `hard_experiments.cpp` | Configurable geometric benchmark |
| `benchmark_*.py` | Biological experiment drivers |
| `plot_*.py`, `report_*.py` | Visualization and experimental analysis |

## Authors

Anna Yang, Alexander Skula, and Emma Yang

This project was developed for MIT 6.5210 / 18.415 (Advanced Algorithms), Fall 2026.
