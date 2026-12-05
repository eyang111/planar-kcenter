# Experiment Results

Full tables are in [results/summary.md](results/summary.md). The figures below use the saved benchmarks in `results/`.

For the single-cell experiments, see [BIO_RESULTS.md](BIO_RESULTS.md).

## Algorithms compared

| Name | Description |
|---|---|
| `random` | Random uncovered point (enforces separation `> d`) |
| `uniform-sample` | Uniform random sample of `k` training points (single-cell sketching control) |
| `sampled20` | Best of 20 random uncovered points |
| `maxcov` | Exact max coverage via uniform grid + lazy max-heap (same centers as brute force) |
| `maxcov-any` | Max coverage allowing already-covered centers (greedy set cover) |
| `farthest` | Gonzalez farthest-first until all points are within `d` (grid + lazy max-heap; same traversal as Hopper started at index 0) |
| `hopper` | Hopper (DeMeo & Berger 2020): exact Gonzalez with both metric triangle-inequality pruning rules over Voronoi cells (same centers as `farthest`) |
| `treehopper`, `treehopper32` | Treehopper (DeMeo & Berger 2020): PC-tree median splits into `P = 8` or `32` leaves, farthest-first inside each leaf, hopping in the largest-radius leaf (centers not separated across leaves; designed for high-D sketching, evaluated here on 2D embeddings) |
| `CLUSTERFUCKS-L`, `CLUSTERFUCKS-M` | Leftmost uncovered `p`, candidate within `delta = 0.5d` of `p + (d, 0)` (leftmost / max coverage) |
| `CLUSTERFUCKS-M-p` | `CLUSTERFUCKS-M` restricted to candidates within `d` of `p` |
| `CLUSTERFUCKS-AM` | Max coverage among uncovered candidates within $\delta=2d\sqrt{\log(n)/n}$ of $p+(d,0)$. If the circle has no uncovered candidates, scan backward from the target in $x$ order and take the first uncovered point within $d$ of $p$, falling back to $p$. |
| `CLUSTERFUCKS-AM-bio` | Same adaptive $\delta$ and candidate scoring, offset $2d/3$, and original fallback to $p$. |
| `CLUSTERFUCKS-W`, `CLUSTERFUCKS-W11` | `K = 63` or `11` half-disk targets in `B(p, d)`, left-weighted (`lambda = 8`) coverage over `B(p, 2d)` on shared `Grid` |
| `CLUSTERFUCKS-W-best4` | `CLUSTERFUCKS-W` over 0/90/180/270-degree rotations, keeping the fewest centers |
| `centroid` | Leftmost uncovered `p`; center in `B(p, d)` closest to centroid of uncovered points in `B(p, 1.5d)` |
| `centroid-g1`, `centroid-g2` | `centroid` with gather radius `1.0d` or `2.0d` |
| `centroid-best4` | `centroid` over 0/90/180/270-degree rotations, keeping the fewest centers |

## Summary numbers

| Method | LP ratio (237) | Exact OPT (202) | Dist/target evals per pt | Setup share | Scaling (`n >= 30k`) | `pbmc68k_tsne` (`d=0.06`) | `zheng68k_tsne` (`d=0.06`) | `pla85900` (`d=0.06`) |
|---|---:|---:|---:|---:|---|---:|---:|---:|
| `random` | 1.619 | 1.547 | 2.2 / 0 | - | `n^0.88 d^-0.41` | 121 (0.56 ms) | 122 (0.96 ms) | 190 (0.67 ms) |
| `sampled20` | 1.403 | 1.313 | 33.0 / 0 | - | `n^1.00 d^-0.44` | 114 (2.58 ms) | 115 (4.60 ms) | 179 (4.49 ms) |
| `maxcov` | 1.347 | 1.261 | 929.7 / 0 | - | `n^2.09 d^1.93` | 110 (614.47 ms) | 114 (2,516.41 ms) | 160 (4,181.16 ms) |
| `farthest` | 1.663 | 1.604 | 29.0 / 0 | - | `n^1.12 d^-0.39` | 120 (9.10 ms) | 123 (16.29 ms) | 177 (27.79 ms) |
| `hopper` | 1.663 | 1.604 | 13.4 / 0 | - | `n^1.09 d^-0.41` | 120 (10.73 ms) | 123 (19.09 ms) | 177 (27.43 ms) |
| `treehopper` (`P=8`) | - | - | 63.9 / 0 | 19% | `n^1.05 d^-1.32` | 153 (2.53 ms) | 166 (4.34 ms) | 221 (3.95 ms) |
| `treehopper32` (`P=32`) | - | - | 18.4 / 0 | 52% | `n^1.05 d^-0.75` | 205 (2.21 ms) | 214 (3.75 ms) | 269 (2.53 ms) |
| `CLUSTERFUCKS-L` | 1.464 | 1.409 | 10.8 / 0 | - | `n^1.06 d^-0.42` | 103 (2.92 ms) | 114 (5.31 ms) | 173 (3.68 ms) |
| `CLUSTERFUCKS-M-p` | 1.299 | 1.227 | 232.2 / 0 | - | `n^1.66 d^0.55` | 100 (31.63 ms) | 105 (78.79 ms) | 162 (92.20 ms) |
| `CLUSTERFUCKS-AM` | 1.371 | 1.296 | 14.9 / 0 | - | `n^1.09 d^-0.26` | 112 (5.59 ms) | 114 (9.48 ms) | 183 (7.21 ms) |
| `CLUSTERFUCKS-AM-bio` | 1.503 | 1.412 | 16.6 / 0 | - | `n^1.10 d^-0.28` | 125 (6.11 ms) | 134 (10.28 ms) | 184 (7.75 ms) |
| `CLUSTERFUCKS-W11` | 1.210 | 1.149 | 20.1 / 4 | 48% | `n^1.00 d^-0.16` | 92 (3.79 ms) | 95 (6.81 ms) | 143 (4.98 ms) |
| `CLUSTERFUCKS-W` | 1.168 | 1.109 | 63.6 / 21 | 28% | `n^1.04 d^0.01` | 91 (6.76 ms) | 99 (12.01 ms) | 137 (8.52 ms) |
| `CLUSTERFUCKS-W-best4` | 1.132 | 1.074 | 253.3 / 86 | 28% | `n^1.03 d^0.01` | 89 (27.23 ms) | 96 (46.61 ms) | 137 (36.50 ms) |
| `centroid` | 1.211 | 1.149 | 7.2 / 0 | 63% | `n^1.02 d^-0.17` | 89 (2.84 ms) | 99 (5.28 ms) | 138 (3.81 ms) |
| `centroid-best4` | 1.180 | 1.118 | 28.4 / 0 | 63% | `n^1.00 d^-0.16` | 87 (11.88 ms) | 91 (20.99 ms) | 134 (17.80 ms) |

Timing rows use 10 repeats for single-pass fast methods and 3 repeats for `maxcov`, `CLUSTERFUCKS-M/M-p`, and `best4`. `CLUSTERFUCKS-W` and `centroid` share the same `Grid` implementation; `centroid` vs `centroid-strip` and `hopper` vs `farthest` produce identical center counts across all timing cells. On the exact same `uniform` 100k (`d = 0.06`, seed `100000`, `147` centers) input, `centroid` reported `6.98` dist evals/pt in `results/timing.csv` (`7.2` cross-configuration median) prior to adding the candidate-to-centroid `dist2(pts[i], mu)` increment, and reports `7.34` dist evals/pt with complete instrumentation (`results/paper/phase_breakdown.csv`). Hopper and Treehopper are metric-only, anytime algorithms built for high-dimensional (~100D) sketching and are evaluated here on the same 2D embeddings; Treehopper is omitted from LP/OPT, `k = 9`, and `usa13509` (`k = 2..30`) tables where `k` is near or below `P`.

On 1,572 paired fixed-radius instances, CLUSTERFUCKS-AM averages 89.05 centers. Compared with Gonzalez, it uses **14.38% fewer centers** and is **2.17× faster**. It uses **1.80% more centers** than Max Coverage and is **16.04× faster** on the 1,571 instances with both measurements. AM uses 1.65% fewer centers than L and is 1.54× slower. Centroid uses fewer centers and is 1.47× faster than AM. M-p, W, and W-best4 also use fewer centers, with AM running **2.28×, 1.43×, and 5.75×** as fast, respectively. Across the 202 certified instances, AM averages **1.296× OPT** versus **1.604×** for Gonzalez, **1.261×** for Max Coverage, **1.149×** for centroid, and **1.109×** for W. Center-count changes average paired relative differences. Speedups are medians of paired runtime ratios across separate timing batches. [Suite trials](results/suite.csv) · [LP and ILP bounds](results/lp.csv)

### Peak RSS memory (standalone process, `/usr/bin/time -l`)

| Dataset | `n` | `d` | `random` | `CLUSTERFUCKS-L` | `treehopper` | `centroid` | `CLUSTERFUCKS-W` | `farthest` | `hopper` | `maxcov` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `uniform` | 100,000 | 0.06 | 5.25 MB | 3.77 MB | 4.42 MB | 4.88 MB | 5.16 MB | 11.73 MB | 12.66 MB | 410.62 MB |
| `uniform` | 300,000 | 0.015 | 12.55 MB | 7.81 MB | 9.81 MB | 11.42 MB | 11.80 MB | 28.02 MB | 32.28 MB | - |
| `zheng68k_tsne` | 68,579 | 0.06 | 5.52 MB | 4.84 MB | 4.84 MB | 5.55 MB | 5.73 MB | 8.28 MB | 8.52 MB | 239.77 MB |

## Figures

### Quality vs runtime (`results/plots/pareto.png`)
Median runtime vs `centers / fewest found` on `pbmc68k_tsne`, `zheng68k_tsne` (a separate t-SNE embedding of the same 10x 68k PBMC cohort), `pla85900`, and `uniform` (`n = 100,000`). Source: `results/timing.csv`.

![Pareto frontier](results/plots/pareto.png)

### Center counts across 17 datasets (`results/plots/suite_heatmap.png`, `results/plots/suite_centers.png`)
13 synthetic datasets (`n = 30,000`, 10 seeds) and 4 real datasets (`pbmc3k_umap`, `usa13509`, `pbmc68k_tsne`, `pla85900`) at `d = 0.03, 0.06, 0.12`. Source: `results/suite.csv`. Paired per-seed `centroid / CLUSTERFUCKS-W` ratios with 95% CIs are in `results/summary.md`.

![Quality heatmap](results/plots/suite_heatmap.png)

![Centers at d = 0.06](results/plots/suite_centers.png)

### Disk placements (`results/plots/placements.png`)
2D covers (`n = 10,000`) on `decoy4` (`d = 0.06`), `disks` (`d = 0.06`), `ellipses` (`d = 0.12`), `ring-trap` (`d = 0.06`), and `uniform` (`d = 0.06`). Source: `results/placements/*.csv`.

![Disk placements](results/plots/placements.png)

### LP lower bound and exact ILP optima (`results/plots/suite_lp_gap.png`)
Ratio of centers to the fractional LP lower bound across all 237 instances with `n <= 3,000` (HiGHS solved 202 of 237 ILPs in 10 s; per-dataset solve counts, including 6/18 on `uniform` and 9/18 on `touching`, are listed in `results/summary.md`). Source: `results/suite.csv`, `results/lp.csv`.

![LP lower bound gap](results/plots/suite_lp_gap.png)

### Fixed-`k` covering radius (`results/plots/certified_usa13509.png`, `results/plots/suite_radius.png`)
Binary search over `d` plus Gonzalez top-up to `k` distinct centers. Sources: `results/certified.csv`, `results/radius.csv`.

- TSPLIB `usa13509` (`k = 2..30`, vs Gaar & Sinnl 2022 / Contardo et al. 2019 published optima): single-orientation wrapped `CLUSTERFUCKS-W` averages `1.294×` the lower bound (worst case `1.61×` at `k = 2`, radius `282,334` vs `281,125` for Gonzalez without an incumbent fallback), matching wrapped `random` at `1.293×`, compared with plain Gonzalez at `1.52×` average (`1.97×` worst case). Multi-orientation `best4` wrappers reach `1.027–1.205× OPT` for `centroid-best4` and `1.009–1.224× OPT` for `CLUSTERFUCKS-W-best4` (`maxcov` `1.230–1.603× OPT`, `farthest` `1.326–1.971× OPT`).
- Equal-weight mean `radius / farthest` across all 15 datasets (averaging seeds within each dataset first):
  - `k = 9`: `centroid-best4` 0.717, `centroid` 0.749, `CLUSTERFUCKS-W-best4` 0.760, `CLUSTERFUCKS-W` 0.808, `maxcov` 0.877.
  - `k = 50`: `CLUSTERFUCKS-W-best4` 0.780, `CLUSTERFUCKS-W` 0.794, `centroid-best4` 0.815, `centroid` 0.827, `maxcov` 0.920.
  - `k = 200`: `CLUSTERFUCKS-W-best4` 0.807, `CLUSTERFUCKS-W` 0.816, `centroid-best4` 0.839, `centroid` 0.848, `maxcov` 0.896.

![Certified usa13509](results/plots/certified_usa13509.png)

![Fixed-k radius](results/plots/suite_radius.png)

### Rotation test (`results/plots/rotation.png`)
Within-seed min, mean, and max centers over 12 angles (`0` to `165` degrees in 15-degree steps), averaged across seeds and normalized to `maxcov`. Source: `results/rotation.csv`.

![Rotation test](results/plots/rotation.png)

### Ablations and `delta / d` sweep (`results/plots/ablations.png`)
Left: `centroid` gather radius (`1.0d`, `1.5d`, `2.0d`, `best4`) and `CLUSTERFUCKS-W` target count (`K = 11` vs `63`) at `d = 0.06`. Right: `CLUSTERFUCKS-L` and `CLUSTERFUCKS-M-p` centers vs `delta / d` relative to `delta / d = 0.5` across 14 datasets (`d = 0.06`). Sources: `results/suite.csv`, `results/delta.csv`.

![Ablations](results/plots/ablations.png)

### Runtime scaling and out-of-sample check (`results/plots/timing.png`, `results/plots/timing_oos.png`)
Median and IQR runtime on uniform `[0, 1]^2` (`n = 10k..300k`, `d = 0.015..0.12`). Applying the uniform power-law fits (`n >= 30k`) to `pbmc68k_tsne`, `zheng68k_tsne`, and `pla85900` preserves pairwise ordering (where no crossover occurs on these 2D sets) while absolute runtimes deviate by up to ~2.4× on structured inputs like `pla85900`; a genuine output-preserving crossover and frozen backend selector are evaluated below. Source: `results/timing.csv`.

![Timing scaling](results/plots/timing.png)

![Out-of-sample timing prediction](results/plots/timing_oos.png)

### High-dimensional generalization (`D = 2..50`, `results/plots/highd.png`)
PC1-strip generalization of `centroid` (`centroid-pc`, `centroid-pc-best4`, scanning $|z_0[i] - z_0[p]| \le 1.5d$ with an exact 4-PC lower-bound prefilter and $D$-D centroid selection) and `CLUSTERFUCKS-L-pc`, compared against exact metric `hopper`, `treehopper` (`P = 8`), and `random` on real single-cell PCA (`pbmc3k_pca` 2D–50D, `pbmc68k_pca` 40k cells 2D–10D) and synthetic $\mathbb{R}^D$ distributions (`clustered`, `manifold`, `uniform`, `n = 10,000`, 3 seeds). Sources: `results/highd_fixed_d.csv`, `results/highd_bio_pca.csv`.

| Dataset (calibrated to Hopper `target_k`) | `D` | `hopper` | `treehopper` | `CLUSTERFUCKS-L-pc` | `centroid-pc` | `centroid-pc-best4` |
|---|---:|---:|---:|---:|---:|---:|
| `pbmc3k_pca` (`n = 2,638`, `k = 50`) | 2 / 10 / 50 | 1.00 / 1.00 / 1.00 | 1.43 / 1.50 / 1.22 | 0.86 / 1.00 / 0.92 | 0.84 / 0.80 / 0.66 | 0.82 / 0.70 / 0.56 |
| `pbmc3k_pca` (`n = 2,638`, `k = 128`) | 2 / 10 / 50 | 1.00 / 1.00 / 1.00 | 1.16 / 1.35 / 1.12 | 0.90 / 0.94 / 0.88 | 0.81 / 0.77 / 0.69 | 0.78 / 0.69 / 0.69 |
| `pbmc68k_pca` (`n = 40,000`, `k = 150`) | 2 / 5 / 10 | 1.00 / 1.00 / 1.00 | 1.05 / 1.38 / 1.25 | 0.91 / 0.92 / 1.03 | 0.85 / 0.82 / 0.89 | 0.82 / 0.77 / 0.85 |
| `clustered` (`n = 10,000`, 20 Gaussians) | 2 / 10 / 50 | 1.00 / 1.00 / 1.00 | 1.27 / 1.38 / 1.23 | 0.85 / 0.67 / 0.87 | 0.77 / 0.24 / 0.21 | 0.73 / 0.22 / 0.21 |
| `manifold` (`n = 10,000`, 3D in $\mathbb{R}^D$) | 2 / 10 / 50 | 1.00 / 1.00 / 1.00 | 1.25 / 1.37 / 1.43 | 0.84 / 0.93 / 1.19 | 0.77 / 0.70 / 0.76 | 0.76 / 0.65 / 0.75 |
| `uniform` (`n = 10,000`, $[0,1]^D$) | 2 / 10 / 50 | 1.00 / 1.00 / 1.00 | 1.31 / 2.29 / 2.59 | 0.88 / 0.96 / 0.92 | 0.71 / 0.67 / 0.39 | 0.69 / 0.63 / 0.34 |

- Runtime tradeoff: without a 2D grid, 1D PC-strip scanning (`centroid-pc`) runs `1.2x–4.3x` slower than Hopper at fixed `d` in `D = 50` (`1.2x–3.3x` on `pbmc3k_pca`, e.g., `3.27` vs `0.99 ms`; `1.2x` on `uniform 10k`, `14.3` vs `11.8 ms`; `4.3x` on `clustered`, where the `79%` reduction occurs) while cutting center counts by `24%–79%`.

![High-dimensional generalization](results/plots/highd.png)

[Vector PDF](results/plots/highd.pdf)

## Deep-dive implementation & validation experiments

Generated by `make paper-exp`, `make ls-controls`, `make rho-planted`, `make karger-bench`, and the plotting scripts (`plot_hard_input_gallery.py`, `plot_ls_controls.py`, `plot_rho_planted.py`, `plot_karger_bakeoff.py`, `plot_paper_exp.py`). Source CSVs live under `results/paper/`.

### Geometric hard-input gallery (`results/plots/hard_input_gallery.png`)
Four geometric test constructions isolating distinct failure modes: **(A)** exponentially spaced disks (`CLUSTERFUCKS-AM` optimal vs Gonzalez approaching `4×`), **(B)** $\rho$-slack planted disks with off-center clutter and certified `OPT`, **(C)** the double-star independent-domination barrier (`2.5×` lower bound for uncovered-only rules, `OPT = 2`), and **(D)** the planar peanut-tripod strict `2`-for-`1` local-optimum trap (`1.5× OPT`, `OPT = 2`).

![Four geometric hard constructions](results/plots/hard_input_gallery.png)

[Vector PDF](results/plots/hard_input_gallery.pdf)

### Causal 16-method `+LS` controls, held-out TSPLIB, & peanut-tripod trap (`results/plots/ls_controls_and_3for2.png`)
Pairing the same restricted `2`-for-`1` local search (`localSearch2to1`, active pairs within `2d`) with every baseline (`random`, `hopper`, `maxcov`, `greedySC`) and sweep (`L`, `AM`, `centroid`, `W`) across all `237` small instances (`202` HiGHS exact-`OPT` + `35` LP-relaxation timeouts, rotated execution order; note `random` averages `1.531× OPT` under this rotated seed vs `1.547×` in the earlier fixed-order `results/suite.csv` batch), the `12` held-out TSPLIB pairs (`rl11849`, `brd14051`, `d15112`, `d18512` at `d ∈ {0.03, 0.06, 0.12}`), and `20` disjoint copies of the planar peanut-tripod (`OPT = 40`). Sources: [ls_controls_lp.csv](results/paper/ls_controls_lp.csv) · [ls_controls_tsplib.csv](results/paper/ls_controls_tsplib.csv) · [ls_3for2_adversary.csv](results/paper/ls_3for2_adversary.csv).

| Method | Exact `OPT` (202) | Max `OPT` (202) | Mean swaps (202) | Mean ms (202) | Held-out TSPLIB `c / Hopper` (12) | TSPLIB mean ms | Peanut-tripod (`OPT=40`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `random` / `random+LS` | `1.531` / `1.114` | `3.22` / `1.33` | `0.0` / `17.7` | `0.04` / `0.34` | `1.020` / `0.745` | `0.26` / `4.11` | --- |
| `hopper` / `hopper+LS` | `1.604` / `1.135` | `3.22` / `1.44` | `0.0` / `18.1` | `0.36` / `0.63` | `1.000` / `0.761` | `3.92` / `7.45` | `2.45×` / `1.00×` (`58` sw) |
| `CLUSTERFUCKS-L` / `L+LS` | `1.409` / `1.108` | `3.22` / `1.44` | `0.0` / `12.1` | `0.11` / `0.36` | `0.861` / `0.765` | `0.64` / `3.96` | `1.00×` / `1.00×` (`0` sw) |
| `CLUSTERFUCKS-AM` / `AM+LS` | `1.296` / `1.101` | `1.89` / `1.38` | `0.0` / `8.5` | `0.14` / `0.37` | `0.942` / `0.738` | `1.31` / `4.96` | `1.00×` / `1.00×` (`0` sw) |
| `maxcov` / `maxcov+LS` | `1.261` / `1.105` | `1.75` / `1.50` | `0.0` / `7.5` | `1.62` / `1.82` | `0.942` / `0.736` | `157.3` / `157.2` | `1.50×` / `1.50×` (`0` sw) |
| `greedySC` / `greedySC+LS` | `1.230` / `1.084` | `1.75` / `1.44` | `0.0` / `7.1` | `13.87` / `14.03` | `0.891` / `0.741` | `971.8` / `973.9` | `1.50×` / `1.00×` (`20` sw) |
| `centroid` / `centroid+LS` | `1.149` / `1.082` | `1.53` / `1.30` | `0.0` / `3.7` | `0.09` / `0.28` | `0.746` / `0.688` | `0.68` / `3.23` | `1.50×` / `1.50×` (`0` sw) |
| `CLUSTERFUCKS-W` / `W+LS` | `1.109` / **`1.064`** | `1.62` / **`1.25`** | `0.0` / `1.9` | `0.24` / `0.39` | `0.737` / **`0.681`** | `2.24` / `4.76` | `1.50×` / `1.50×` (`0` sw) |

- On the `202` exact instances, `W+LS` beats `greedySC+LS` on mean (`1.064×` vs `1.084×`) and worst case (`1.25×` vs `1.44×`), winning `85`, tying `78`, and losing `39`, while taking `0.39 ms` vs `14.0 ms`. On the `35` IP timeouts against `LP(d)`, `W+LS` leads at `1.188×`, followed by `centroid+LS` (`1.221×`), raw `W` (`1.228×`), and `greedySC+LS` (`1.247×`).
- On the `12` held-out TSPLIB pairs, raw `W` matches `greedySC+LS` (`0.737×` vs `0.741×` Hopper) at over `400×` faster speed, and `W+LS` uses `8.2%` fewer centers than `greedySC+LS` (`0.681×`), winning `12/12` pairs; `centroid+LS` finishes close behind (`0.688×`, `3` wins and `2` ties vs `W+LS`).
- On `20` copies of the planar peanut-tripod (`OPT = 40`), `W+LS`, `centroid+LS`, and `maxcov+LS` stall at `1.50× OPT` with `0` swaps, whereas `greedySC+LS` and `hopper+LS` reach `1.00× OPT` and `L`/`AM` avoid the decoy trap altogether.

![Causal LS controls, held-out TSPLIB, and peanut-tripod trap](results/plots/ls_controls_and_3for2.png)

[Vector PDF](results/plots/ls_controls_and_3for2.pdf)

### $\rho$-slack phase diagram & certified large-scale runs up to `n = 250,000` (`results/plots/rho_planted_phase.png`)
Planted disks of radius `R = (1 - ρ) d` on a jittered hexagonal lattice with clutter fraction `α` toward an off-center anchor at `0.75 R` (`skew_blob`) or `0.85 R` toward a neighbor (`bridge_rim`), certifying exact `OPT(d) = k*` directly via witness coverage (`O(n)`) and `> 2d` witness separation (`O(k*^2)`). Sources: [rho_planted_phase.csv](results/paper/rho_planted_phase.csv) · [rho_planted_scale.csv](results/paper/rho_planted_scale.csv).

- **Phase diagram (`n = 10,000`, `k* = 25`, `8` trials/cell, `skew_blob`):** For `ρ ≤ 0.10`, `centroid` averages `1.77–2.04×` even at `α = 0` because its `1.5d` window clips disks up to width `1.96d`; for `ρ ≥ 0.20`, `centroid` degrades across the analytical curve `α > ρ / (0.75 (1 - ρ))`. In the needle regime (`ρ ≤ 0.05`), global `greedySC+LS` beats `W+LS` (`1.06×` vs `1.33× OPT`) at roughly `100×` the runtime; once `ρ ≥ 0.20`, `W+LS` matches or beats `greedySC+LS` on every cell mean (`1.001×` vs `1.011×`) at `100×` faster speed.
- **Unseeded certified scaling (`n = 100,000` and `n = 250,000`):** Across `12` shared `n = 100,000` trials (`k* = 100`, `α = 0.50`), `W+LS` never trails `greedySC+LS` (`7` wins, `5` ties); on `skew_blob` (`ρ = 0.12`), `W+LS` averages `1.004× OPT` in `23 ms` median (`5` trials) vs `1.040×` in `19.4 s` (`2` trials) for `greedySC+LS` (over `800×` faster). At `n = 250,000` (`k* = 250`, where `greedySC+LS` was not run), `W+LS` pools at `1.004× OPT(d)` in `47 ms` median across both clutter regimes and all three slack values, versus `2.40×` for `Hopper`.

![rho-slack phase diagram and certified large-scale scaling](results/plots/rho_planted_phase.png)

[Vector PDF](results/plots/rho_planted_phase.pdf)

### Certified hard-input benchmark: overlapping disks & double-star trap (`results/plots/karger_hard_inputs_bakeoff.png`)
Seven certified hard-input families (`810` instances, `9,720` runs solved via HiGHS or exact analytical `OPT`), including `16` overlapping disks of radius `0.85d` (`n = 1,600`, `10` trials/setting) with ambient background/rim clutter and the double-star independent-domination trap. Source: [karger_bakeoff.csv](results/paper/karger_bakeoff.csv).

- Across all `810` instances, `W+LS` achieves the lowest overall mean at `1.040× OPT(d)` (followed by `centroid+LS` at `1.058×`, `greedySC+LS` at `1.064×`, and `maxcov+LS` at `1.069×`).
- On overlapping disks, `W+LS` leads `L`, `AM`, and `Hopper` at tight `1.2d–1.6d` spacings (`1.16–1.21× OPT`), while `centroid+LS` beats `W+LS` on clean `1.6d–1.9d` overlaps (`1.10×` vs `1.16×` at `1.6d`) and `greedySC+LS`/`maxcov+LS` slightly edge `W+LS` with `10%` background and rim clutter at `1.6d` and `2.2d`.
- On the clean double-star trap, every uncovered-only sweep stalls at `≥ 2.50× OPT` (up to `3.00×` for raw `centroid` on light hubs), while `greedySC+LS` and all local-searched sweeps recover exact `1.00× OPT`.

![Certified hard-input benchmark across 7 families](results/plots/karger_hard_inputs_bakeoff.png)

[Vector PDF](results/plots/karger_hard_inputs_bakeoff.pdf)

### Legacy 12-method LS & `best4` comparison (`results/plots/untouched_and_ls.png`)
Practical 2-for-1 local-search post-pass (`localSearch2to1`, deterministic first-fit over center pairs within `2d` using `Grid(pts, d)`; preserves a valid `d`-cover and inherited cardinality bounds while relaxing `> d` center separation) and fair 4-start `hopper-best4` evaluated with counterbalanced timings across all 12 methods on all 237 LP / 202 ILP-solved instances (`results/paper/local_search_lp.csv`, matching `results/suite.csv` on 237/237 `centroid` counts) and 4 newly fetched, untouched TSPLIB datasets (`brd14051`, `d15112`, `d18512`, `rl11849`; 12 instances at `d = 0.03, 0.06, 0.12`, `results/paper/untouched_validation.csv`).

| Method | LP ratio (237) | Exact OPT (202) | Mean ms (LP suite) | Untouched TSPLIB `c / Hopper` (12) | Untouched TSPLIB mean ms |
|---|---:|---:|---:|---:|---:|
| `hopper` | 1.663 | 1.604 | 0.40 | 1.000 | 3.94 |
| `hopper-best4` (4-start) | 1.606 | 1.547 | 1.54 | 0.962 | 15.54 |
| `maxcov` | 1.347 | 1.261 | 2.11 | 0.942 | 154.46 |
| `CLUSTERFUCKS-L` (BLMS-style) | 1.464 | 1.409 | 0.11 | 0.861 | 0.80 |
| `centroid` | 1.211 | 1.149 | 0.10 | 0.746 | 0.55 |
| `centroid-best4` | 1.180 | 1.118 | 0.43 | 0.721 | 3.19 |
| `centroid + 2-for-1 LS` | **1.143** | **1.082** | 0.32 | **0.688** | **2.85** |
| `centroid-best4 + 2-for-1 LS` | **1.134** | **1.072** | 0.60 | - | - |
| `CLUSTERFUCKS-W` | 1.168 | 1.109 | 0.25 | 0.737 | 2.17 |
| `CLUSTERFUCKS-W-best4` | 1.132 | 1.074 | 1.03 | 0.711 | 9.70 |
| `CLUSTERFUCKS-W + 2-for-1 LS` | **1.122** | **1.064** | 0.42 | **0.681** | 4.67 |
| `CLUSTERFUCKS-W-best4 + 2-for-1 LS` | **1.107** | **1.049** | 1.21 | - | - |

- Adding 2-for-1 local search cuts `centroid`'s excess over exact OPT by 45% (`1.149×` to `1.082×`) while beating `centroid-best4` (`1.118×`) in less time (`0.32` vs `0.43 ms`), and `W + LS` beats `W-best4` (`1.064×` vs `1.074×`) at `2.4×` faster speed (`0.42` vs `1.03 ms`).
- On the 4 untouched TSPLIB datasets, `centroid` uses 25.4% fewer centers than Hopper at `7.2×` faster speed (`0.55` vs `3.94 ms`, and `19×–2,317×` faster than `maxcov` per instance, median `207×`), and `centroid + LS` uses 31.2% fewer centers while remaining `1.4×` faster than Hopper (`2.85` vs `3.94 ms`).

![Exact OPT gap closure and untouched TSPLIB validation](results/plots/untouched_and_ls.png)

[Vector PDF](results/plots/untouched_and_ls.pdf)

### Finite-sample covering density, cell visits, & `k`-independence (`results/plots/kershner_packing.png`)
Uniform `[0, 1]^2` (`n = 10k..300k`, `d = 0.015..0.06`, `results/paper/kershner_packing.csv`).

- **Finite-sample covering density (`d = 0.03`, vs continuum Kershner reference `2/(3√3) = 0.3849`):** Finite-sample `k · d²` increases with `n` as the sample fills `[0, 1]^2` (at sparse `10k, d = 0.015`, `W` and both `+LS` variants drop below `0.385` because uncovered gaps need no disk, while `centroid` sits at `0.388–0.392` and `maxcov` around `0.397`). At `n = 100k` (3 seeds): `CLUSTERFUCKS-W` `0.481 ± 0.005`, `centroid` `0.486 ± 0.003` (`W` wins on average across the 3 seeds, though `centroid` wins seed 0), `CLUSTERFUCKS-L` `0.580 ± 0.003`, `maxcov` `0.647 ± 0.008`, `hopper` `0.660 ± 0.012`, `random` `0.687 ± 0.007`. At `n = 300k, d = 0.03`: `centroid` `0.4986`, `CLUSTERFUCKS-W` `0.5355`, `CLUSTERFUCKS-L` `0.6093`, `maxcov` `0.6750`, `hopper` `0.6876`, `random` `0.7056`. On uniform inputs, `W` beats `centroid` on average at every `n d² <= 90` (`10k d = 0.03`, `300k d = 0.015`, `100k d = 0.03` mean), while `centroid` beats `W` on average at every `n d² >= 108` (`+0.7%–1.2%` at `n d² = 108–120`, though `W` wins seed 2 at `n d² = 108` by `-2.0%`; `+3.9%–13.6%` for `n d² >= 270`, including `300k d = 0.06` `+3.9%`, `300k d = 0.03` `+7.4%`, `300k d = 0.04` `+8.7%`, and `100k d = 0.06` `+7.5%` on suite seed `100000` vs `+13.6%` on Kershner seed `0`).
- **Packing bound verification:** Counting distinct triggering center steps per occupied cell across `480×` density variation (`n d² ∈ [2.25, 1080]`), visits stay flat: on the uniform sweep, `centroid` hits max `19` (mean `10.5`) and `CLUSTERFUCKS-W` hits max `21` (mean `10.2`), both `>= 9.3×` below their `4 × 49 = 196` packing bound; grid-backed `CLUSTERFUCKS-L` hits max `11` (mean `5.4`), `9.1×` below its tight `4 × 25 = 100` (`5 × 5` block) bound. Across all datasets including `phase_breakdown.csv`, maxima reach `22` for `W` and `12` for `L` (both on `pla85900, d = 0.06`).
- **`k`-independence & deterministic `TreeGrid` (`n = 300k`, `d = 0.06 -> 0.015`):** As `k` grows `13.5×` (`154 -> 2,084` for `centroid`, `196 -> 2,819` for `hopper`), `centroid` Hash (`21.7 -> 24.7 ms`), `L` Hash (`20.9 -> 23.8 ms`), `W` Hash (`68.3 -> 63.3 ms`), `centroid` TreeGrid (`27.8 -> 35.7 ms`), and `W` TreeGrid (`73.3 -> 73.1 ms`) stay nearly flat while `hopper` climbs from `113.7` to `184.1 ms` (`7.4×` slower than `centroid` Hash at `d = 0.015`, and `maxcov` is `81×–441×` slower than `centroid` across `d = 0.015..0.03`). `Hash` and deterministic `TreeGrid` return bit-for-bit identical ordered center lists on all `28/28` tested uniform `(n, d, seed)` instances for both `centroid` and `W` (identical in general up to floating-point summation order).

![Covering density, packing cell visits, and k-independence](results/plots/kershner_packing.png)

[Vector PDF](results/plots/kershner_packing.pdf)

### Sweep phase breakdown & Hopper bookkeeping overhead (`results/plots/phase_and_hopper.png`)
Mutually exclusive per-phase instrumentation using the same compacting grid traversal as production (`results/paper/phase_breakdown.csv`) and heap/Voronoi operation counts across both `d = 0.06` and `d = 0.015` (`results/paper/hopper_overhead.csv`).

- **Where time goes (`uniform100k, d = 0.06`, exact suite seed `100000`, `147` centers):** On the instrumented run, `centroid-hash` phases sum to `6.76 ms` (separate clean median `6.62 ms`, `7.34` dist evals/pt), with sorting taking `4.93 ms` (`72.9%` of the timed phase sum; across all 4 datasets, sort is `71.9%–73.3%` at `d = 0.06` and drops to `43.9%–53.9%` at `d = 0.015` as `k` grows). `CLUSTERFUCKS-W-hash` phases sum to `21.06 ms` (clean `20.83 ms`, `69.5` dist evals/pt), with candidate scoring taking `11.27 ms` (`53.5%` of the phase sum).
- **Hopper vs Gonzalez vs `centroid` across all 8 `(dataset, d)` settings:** `centroid-hash` beats `hopper` by **`4.6×–9.2×`** in every tested setting (`2.3–8.8 ms` vs `11.4–58.6 ms`), and `hopper` is slower than `farthest-grid` in **7 of 8** settings (except `pla85900, d = 0.06`, where `hopper` is faster: `28.4` vs `31.2 ms`). Against `farthest-scan`, `hopper`'s tradeoff depends on `k`: at moderate `k` (`d = 0.06`, `120–189` centers), `hopper` cuts distances `12×–17×` (`9.9–12.5` vs `120–189` evals/pt) yet runs `1.4×–1.8×` slower than the scan (`34.3` vs `24.6 ms` on `uniform100k`) alongside `4.3–5.9` heap pushes/pt and `3.3–4.9` Voronoi cell moves/pt; at large `k` (`d = 0.015`, `1,388–2,750` centers), `hopper` beats the linear scan `3.8×–6.1×` (`58.6` vs `357.3 ms` on `uniform100k`), yet does *more* distance evaluations than `farthest-grid` on all 4 datasets (`30.8–54.7` vs `29.4–34.7` evals/pt) and remains slower than both `farthest-grid` and `centroid-hash`.

![Sweep phase breakdown and Hopper overhead](results/plots/phase_and_hopper.png)

[Vector PDF](results/plots/phase_and_hopper.pdf)

### Strip-vs-grid crossover, vertical-line `Θ(nk)` blowup, & backend selector (`results/plots/crossover_and_selector.png`)
Counterbalanced execution-order timings (1 shared warm-up + 9 cyclic repeats across 3 orders for crossover/selector; 8 cyclic repeats across 4 orders for the vertical adversary). Sources: `results/paper/strip_grid_crossover.csv`, `results/paper/vertical_adversary.csv`, `results/paper/selector_eval.csv`.

- **Output-preserving crossover:** Rotating a 30:1 cloud (`n = 40k, d = 0.03`) from `0°` to `90°` produces bit-for-bit identical ordered centers across `centroid-strip`, `centroid-grid`, and `centroid-auto` at all 12 angles. Strip is faster through `60°` (`1.78` vs `2.06 ms` at `0°`; `2.22` vs `2.26 ms` at `60°`), crosses over before `75°` (`2.83` vs `2.33 ms`), and rises to `7.61 ms` at `90°` while hash grid stays flat (`2.41 ms`); `centroid-auto` switches to grid at `45°` and `60°`, where strip is `3%–5%` faster than `auto` (`1.95` vs `2.05 ms` and `2.22` vs `2.29 ms`, or `2%–3%` faster than grid).
- **Vertical-line `Θ(nk)` adversary & grid fix (`n = 20k` fixed, `d = 0.06 -> 0.0007`):** Sweeping `k` across a `77×` range (`13 -> 997` for `centroid`, `14 -> 1,036` for `CLUSTERFUCKS-L`) makes `centroid-strip` grow `30×` (`2.30 -> 68.63 ms`, log-log slope `0.79` overall and `0.87` for `k >= 92`) while `centroid-grid` stays flat (`0.97 -> 1.40 ms`, slope `0.08`, **`49×` faster** at `k = 997`). Likewise `L-strip` grows `15×` (`1.39 -> 20.38 ms`, slope `0.64`) while `L-grid` stays flat (`0.89 -> 1.16 ms`, slope `0.07`, **`18×` faster** at `k = 1,036`), with bit-for-bit identical ordered centers at every `d`.
- **Heuristic `O(1)` backend selector (`sweepCentroidAutoR`):** Using a fixed 256-sample vertical-span rule (`spanY / d > 2.5`, chosen heuristically without a separate calibration split), `centroid-auto` matches the oracle backend on 13/14 synthetic and real geometries (`thin20_deg35` misses by `+2.82%`), with median runtime excess `-0.35%` and max `+2.84%` (`+0.005 ms` fixed 256-sample overhead on `0.16 ms` `usa13509`, IQR `0.006 ms`) vs `+576%` for always-strip and `+21.2%` for always-grid (so always-grid itself stays within `+21%` on all 14 instances). All three backends return identical center counts on 14/14 instances and identical ordered centers on 13/14 (`pla85900` differs at zero-based index 174 on a 1-ULP symmetric lattice summation tie while producing the same `265`-center valid cover).

![Strip-vs-grid crossover, vertical adversary, and backend selector](results/plots/crossover_and_selector.png)

[Vector PDF](results/plots/crossover_and_selector.pdf)

### Targeted adversaries, `λ`/`K` ablation, top-up attribution, & margin bound (`results/plots/adversaries_and_attribution.png`)
Sources: `results/paper/adversary_decoy.csv`, `results/paper/adversary_w.csv`, `results/paper/lambda_ablation.csv`, `results/paper/mis_packing_check.csv`, `results/paper/topup_attribution.csv`, `results/paper/rare_threshold.csv`.

- **Sampled `decoy` sweep (`n = 9,000, d = 0.08`, 9 gadgets, `OPT = 9`):** Sweeping decoy lobe mass ratio `ρ ∈ {0, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0}` keeps `centroid` at `1.0×` through `ρ = 0.75`, jumps to `25/9 = 2.78×` at `ρ = 1.0`, and reaches `27/9 = 3.0×` for `ρ ≥ 1.5`, while `CLUSTERFUCKS-W` and `CLUSTERFUCKS-L` stay at `1.0×`.
- **Breaking `CLUSTERFUCKS-W` & `λ`/`K` ablation:** On 16 disjoint left-bait gadgets (`d = 0.05`, `OPT = 32`), both `W (K = 63, λ = 8)` and an all-candidates `λ = 8` oracle jump to `64` (`2.0× OPT`) at `m_bait = 5/30` (`0.167`), while `λ = 0` (both `K = 63` and oracle), `maxcov`, and `W (λ = 8) + 2-for-1 LS` stay at `32` (`1.0× OPT`); `centroid` also hits `64` (`2.0× OPT`) at `m_bait = 1/30` only and returns `32` (`1.0× OPT`) for all `m_bait >= 2/30`. Across all 5 datasets in `lambda_ablation.csv`, `W (K = 63, λ = 8)` vs `centroid` is `-8.1%` on `uniform_10k` (`n d² = 9`), `+7.5%` on `uniform_100k` (`n d² = 360`), `+7.4%` on `uniform_300k` (`n d² = 270`), `-0.7%` on `pla85900` (`137` vs `138` centers, `n d² = 309`), and `+2.2%` on `pbmc68k_tsne` (`n d² = 144`, where `W` trails `centroid` at every `λ`, from `+12.4%` at `λ = 0` to `+2.2%` at `λ = 8` and `+4.5%` at `λ = 16`). On dense uniform data, unweighted `W (λ = 0)` degrades `+15.0%` to `+22.4%` on `uniform_100k` and `+19.5%` to `+24.4%` on `uniform_300k` across `K ∈ {11, 63, 191}` (ruling out shortlist resolution), while increasing `λ` generally lowers counts on dense inputs (`λ = 16` beats `λ = 8` on 3 of 5 datasets: `uniform_100k`, `uniform_300k`, and `pla85900`, though `pla85900` ticks up `149 -> 151` from `λ = 0` to `2`, `uniform_10k` and `pbmc68k_tsne` worsen from `λ = 8` to `16`, and higher `λ` strengthens the left-bait trap).
- **Unit-disk-graph MIS 5× packing gadget (`OPT(d) = 1`):** On `pentagon_weighted_rim`, `centroid` takes `5` centers (tight against Marathe et al. 1995's `5·OPT(d)` bound), while `CLUSTERFUCKS-W`, `CLUSTERFUCKS-L`, and `centroid + 2-for-1 LS` recover `1`.
- **Paired fixed-`k` Gonzalez top-up attribution (both `zheng68k_tsne` and `pbmc3k_umap`, 5-split mean radii):** Replacing a sweep's `native_k` prefix with a matched-size random prefix before the same Gonzalez top-up consistently degrades Hausdorff distance on **both** datasets, showing that the sweep prefix drives coverage quality rather than the top-up tail. Against native Hopper at fixed `k`:
  - `zheng68k_tsne` (`n_train = 32,000`): adaptive `centroid` beats Hopper across all budgets (`+5.6%` to `+15.6%`, vs `-102.4%` to `-46.5%` for matched random controls); coarse `centroid` improves `+0.3%` to `+9.7%` (vs `-29.0%` to `-2.2%` controls).
  - `pbmc3k_umap` (`n_train = 2,110`): adaptive `centroid` wins at `k = 32` (`+5.1%`) but loses to native Hopper at `k = 64` (`-22.0%`) and `k = 128` (`-15.6%`), and coarse `centroid` scores `+7.2%`, `-2.3%`, `-15.6%` (while matched adaptive random controls still drop to `-86.3%` to `-56.4%`, and coarse controls to `-48.4%` to `-6.9%`). On small datasets at larger `k/n`, direct farthest-first avoids sweep-radius discretization loss.

![Adversaries, top-up attribution, and margin bound](results/plots/adversaries_and_attribution.png)

[Vector PDF](results/plots/adversaries_and_attribution.pdf)

### Exponential disks: An adversary for Gonzalez

Based on our analysis of random disks, we wanted to construct an
input distribution on which Gonzalez provably does much worse than AM.
We arrange $m$ disks of radius $R$ horizontally, with exponentially
increasing center-to-center distances $5R,10R,20R,\ldots$.

Under the separated uniform-disk assumptions, Theorems 4 and 5 give
$m$ centers for CLUSTERFUCKS-AM w.h.p. as $n\to\infty$ with fixed $m$.
Gonzalez needs at least $4m-3$ centers for $R<d<\sqrt{2}R$ and at
least $2m-1$ centers for $\sqrt{2}R<d<2R$ w.h.p. The backward scan
does not change the event used in the AM proof. On that event,
the target circle already contains a candidate that covers the disk.
[Proofs](PROOFS.md#clusterfucks-am-asymptotic-separation-from-gonzalez)

![Exponential-disk geometry and selected centers for Gonzalez and both AM variants](results/plots/exponential_disks_example.png)

**A fourfold separation between Gonzalez and CLUSTERFUCKS-AM.**
The figure shows a selected instance with five disks, 20,000 points
per disk, $R=0.08$, and $d/R=1.20$. Gonzalez selects four centers
in every disk, including the disk it initializes in. AM finds
one center per disk and attains the certified optimum of five.
The figure also shows the five representatives selected by CLUSTERFUCKS-AM-bio.

The covers were verified on all 100,000 points. For readability,
we plot 500 randomly sampled background points per disk and all
selected centers. This is trial 0 with seed `2648407400`
(display seed `2026`).
[Example coordinates and center orders](results/paper/exponential_disks_example.csv)

**Experimental setup.**
We tested $m=2,5,10$, with 100, 500, 1,000, 5,000, and 20,000
points per disk and nine values of $d/R$ between 1.05 and 1.90.
We ran 30 trials per configuration with identical inputs across
algorithms. Gonzalez and Hopper both start at the first input point,
a uniform sample from the leftmost disk, and select the same centers.

The minimum gap between disks is $3R>d$, so any valid input-center
cover needs at least $m$ centers. We certified $\mathrm{OPT}=m$ in
3,839/4,050 trials, including every trial with at least 5,000 points
per disk. The plots report the number of centers divided by $m$.

![Center count divided by disk count versus sample size and radius](results/plots/exponential_disks_counts.png)

**The transition at $\sqrt{2}$.**
At $d/R=1.20$, Gonzalez approaches four centers per disk as the
sample grows, while AM approaches one. For $m=10$ and 20,000
points per disk, Gonzalez uses 29–34 centers at $d/R=1.40$
and 19–21 at $d/R=1.45$. Two opposite boundary centers suffice
to cover a disk once $d>\sqrt{2}R$.

| Points per disk | Gonzalez below $4m-3$, $d/R<\sqrt{2}$ | Gonzalez below $2m-1$, $d/R>\sqrt{2}$ | CLUSTERFUCKS-AM achieves OPT | CLUSTERFUCKS-AM-bio achieves OPT |
|---:|---:|---:|---:|---:|
| 100 | 196/450 | 66/360 | 439/810 (54.2%) | 588/810 (72.6%) |
| 500 | 106/450 | 0/360 | 519/810 (64.1%) | 597/810 (73.7%) |
| 1,000 | 86/450 | 0/360 | 543/810 (67.0%) | 605/810 (74.7%) |
| 5,000 | 68/450 | 0/360 | 615/810 (75.9%) | 613/810 (75.7%) |
| 20,000 | 61/450 | 0/360 | 669/810 (82.6%) | 619/810 (76.4%) |

The OPT columns count certified hits out of all trials. At 20,000
points per disk, AM averages **1.053 centers per disk** versus
**2.905 for Gonzalez**, across the whole radius sweep.

![Trial counts below the asymptotic Gonzalez bounds](results/plots/exponential_disks_bound_violations.png)

At 20,000 points per disk, all trials below the asymptotic lower
bounds occur at $d/R=1.40$. The count at that radius drops from
68/90 to 61/90 between 5,000 and 20,000 points per disk, but all
30 dense trials with $m=10$ still fall below 37 centers. Close to
$\sqrt{2}$, finite samples can miss the regions that would force
Gonzalez to choose another center. Above $\sqrt{2}$, no trials with
at least 500 points per disk fall below the bound.

**How often does AM find OPT?**
The default reaches OPT in 54.2% of trials at 100 points per disk
and 82.6% at 20,000. Near $d=R$, it can still miss the optimal
cover even on the densest inputs. At $d/R=1.20$ with ten disks,
it reaches OPT in only 13/30 trials. W and centroid each hit OPT in
all 90 dense trials at that radius across the three disk counts.

| $d/R$ at 20,000 points per disk | CLUSTERFUCKS-AM achieves OPT | CLUSTERFUCKS-AM-bio achieves OPT |
|---:|---:|---:|
| 1.05 | 35/90 | 0/90 |
| 1.10 | 50/90 | 0/90 |
| 1.20 | 72/90 | 79/90 |
| 1.30 | 76/90 | 90/90 |

**Runtime.**
For $m=10$, the sparse grid spans up to 2,436 columns and stores at
most 56 occupied cells. We use distance-array Gonzalez and exact
Hopper since grid-based farthest-first can end up searching empty
space. At $m=10$ and 5,000 points per disk, median runtimes across
radii and trials are 2.89 ms for Gonzalez, 7.86 ms for Hopper,
and 3.57 ms for AM. The finalized AM and the saved baselines were
timed in separate batches.

[Trial CSV with per-disk counts](results/paper/exponential_disks.csv) · [Configuration summaries](results/paper/exponential_disks_summary.csv) · [Example PDF](results/plots/exponential_disks_example.pdf) · [Counts PDF](results/plots/exponential_disks_counts.pdf) · [Bound violations PDF](results/plots/exponential_disks_bound_violations.pdf)

Run `make exponential-disks plot-exponential-disks` to fill in
missing benchmark rows and regenerate the aggregate figures.
Run `make exponential-disks-example plot-exponential-disks-example`
to reproduce the illustrative instance and its figure.

### AM offset ablation

Each cell reports **total centers over the same 26 geometric cases / mean macro recall over the 24 optimized biological settings**. Both offsets use the same adaptive $\delta$ and score candidates by coverage.

| Offset | Fallback to $p$ | Backward scan |
|---|---:|---:|
| $2d/3$ | 4,259 / 68.53% | 3,327 / 67.91% |
| $d$ | 4,577 / 66.56% | 3,369 / 67.08% |

When the target circle had no uncovered candidate, the scan found a point other than $p$ in 88.2% of geometric fallbacks at offset $d$ and 90.3% at $2d/3$. The selected point still covers $p$, but the shift can change which other uncovered points come off the sweep. On average across paired cases, scanning cuts the center count by **21.01%** at $d$ and **15.19%** at $2d/3$. At offset $d$, it uses fewer centers on all 26 cases. The median recorded runtimes at that offset are 0.772 ms and 0.782 ms for the original and scanned fallbacks, respectively, from separate timing batches.

[Complete 2×2 ablation and diagnostics](results/archive/am-offset-fallback/README.md) · [Per-case paired comparisons](results/archive/am-offset-fallback/backward-scan-two-thirds/paired_comparisons.csv)
