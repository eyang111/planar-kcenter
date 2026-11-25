# Experimental Story & Paper Integration Guide

This document organizes the merged benchmark suite (`shiftsweep-experiments` + `kcenter`) into a single narrative with ready-to-embed figures and exact numbers for the 6.5210 paper. Full tables live in [results/summary.md](results/summary.md), and every figure is reproducible via `make plot-suite` from the CSVs in `results/`.

## 1. The Core Story

Greedy geometric k-center at radius `d` repeatedly picks an uncovered point as a center and deletes every point within distance `d`, guaranteeing at most `OPT(d/2)` centers. Standard baselines make poor geometric choices:

- **Global Max Coverage (`maxcov`)** is myopic and quadratic (`O(n^2 d^2)` on dense inputs). On uniform points it grabs isolated dense pockets and creates random sequential jamming; on disks with `d < R` it grabs the dead center of each disk and strands a thin outer ring that takes 5 to 6 extra centers to patch.
- **Gonzalez Farthest-First (`farthest`)** is fast (`O(nk)` scan, or grid-accelerated), but leaves wide gaps and uses 35% to 66% more centers than the LP lower bound.
- **Early shift-sweeps (`sweep-L`, `sweep-M`, `sweep-AM`)** introduced the right idea (sweep from the leftmost uncovered point `p`), but fixed horizontal offsets fail on rotated ellipses, mixed radii, and high-density regimes unless candidates are explicitly constrained to cover `p` (`sweep-M-p`).

**Frontier-advancing local sweeps (`centroid` and Anna's `CLUSTERFUCKS-W` / `sweep-W`)** independently converged on the same five-part framework:

1. Sort points left-to-right and pick the leftmost uncovered point `p`.
2. Index points in a uniform spatial grid of cell side `d` and inspect only the `O(1)` cells around `p` (within `1.5d` or `2d`).
3. Require every candidate center to lie inside `B(p, d)` so `p` is guaranteed covered and no slivers are stranded behind the frontier.
4. Choose the center inside `B(p, d)` using local geometry rather than a fixed horizontal offset.
5. Optionally run 4 orthogonal sweep directions (`0 / 90 / 180 / 270` degrees) and keep the smallest cover (`best4`).

Inside `B(p, d)`, the two methods form a complementary **Pareto frontier**:

| Method | Selection inside `B(p, d)` | Hyperparameters | Median dist evals/pt | Scaling fit (`n >= 30k`) | Where it wins |
|---|---|---|---|---|---|
| **`centroid`** | Snap to uncovered point in `B(p, d)` closest to local centroid of `B(p, 1.5d)` | None (fixed `1.5d` gather) | **7** | `n^1.02 d^-0.15` | Fastest linear sweep (~2.5-3x faster than `sweep-W`), wins **12/17** datasets at large `n, d=0.06`, wins `k=9` fixed-`k`, dense real data (`pbmc68k_tsne`, `usa13509` at `d=0.06, 0.12`), and filaments (`spirals`, `rings`). |
| **`sweep-W`** (`CLUSTERFUCKS-W`, `K=63, λ=8`) | Pick `<= K` representatives of fixed right-half-disk targets in `B(p, d)`; maximize left-weighted coverage in `B(p, 2d)` | `K = 63`, `λ = 8` | **64** (`20` for `K=11`) | `n^1.02 d^-0.06` | Tightest overall quality on small/sparse/noisy regimes: best LP gap (**1.168** single, **1.132** `best4`), wins **11/17** datasets at fine `d=0.03`, wins fixed-`k` at `k=50, 200`, and solves the `decoy4` adversary designed to break `centroid` (**9.0** exact OPT vs `15.8` at `d=0.12`). |

---

## 2. Headline Figures & Key Findings

### Quality-Runtime Pareto Frontier (`results/plots/pareto.png`)
On large real datasets (`pbmc68k_tsne` 40k, `pla85900` 85.9k) and `uniform` 100k, `centroid` and `sweep-W` dominate every baseline in both center count and speed:
- **`pbmc68k_tsne` (`n = 40,000, d = 0.06`):** `centroid` uses **89** centers in **2.84 ms** (227x faster than `maxcov`'s 644 ms and 19% fewer centers than `maxcov`'s 110); `sweep-W` uses **91** centers in **7.62 ms** (84x faster than `maxcov`).
- **`pla85900` (`n = 85,900, d = 0.06`):** `centroid` uses **138** centers in **3.85 ms** (1,097x faster than `maxcov`'s 4,225 ms); `sweep-W` uses **137** centers in **8.95 ms** (472x faster than `maxcov`).

![Quality-runtime Pareto frontier](results/plots/pareto.png)

### Visual Mechanism: Why Frontier Sweeps Beat Max Coverage (`results/plots/placements.png`)
Side-by-side 2D disk covers directly expose the mechanism:
- **`disks` (`d = 0.06`):** `maxcov` grabs the center of each `R = 0.08` disk and strands an outer annulus (54 centers total); both `centroid` and `sweep-W` pack 4 clean disks around each cluster (36 centers, 33% fewer).
- **`uniform` (`d = 0.06`):** `maxcov` jams randomly (176 centers); `sweep-L` improves to 158; `centroid` reaches 141 and `sweep-W` reaches 131 with near-hexagonal front packing.
- **`ellipses` (`d = 0.12`):** fixed horizontal `sweep-L` misses tilted major axes (18 centers); both `centroid` and `sweep-W` recover the exact 9-center optimum.

![2D disk placement comparison](results/plots/placements.png)

### Full 17-Dataset Quality Comparison (`results/plots/suite_heatmap.png`, `results/plots/suite_centers.png`)
Across all 13 synthetic shapes (including adversaries `decoy`, `decoy4`, `ring-trap`, `rings`, `spirals`, `touching`, `ellipses`, `outliers`) and 4 real datasets (`pbmc3k_umap`, `usa13509`, `pbmc68k_tsne`, `pla85900`):
- At `d = 0.03` (fine/sparse): `sweep-W` beats `centroid` on **11 of 17** datasets.
- At `d = 0.06` (medium/dense): `centroid` beats `sweep-W` on **12 of 17** datasets.
- At `d = 0.12` (coarse): `centroid` wins **8**, ties **6**, loses **3**, while `sweep-W` cleanly handles `decoy4` (`9.0` vs `15.8`) where four dense decoy blobs pull `centroid` off the sparse disk center.

![Quality heatmap across all 17 datasets and 3 radii](results/plots/suite_heatmap.png)

![Headline bar chart at d = 0.06](results/plots/suite_centers.png)

### Distance to LP Lower Bound & Exact ILP Optima (`results/plots/suite_lp_gap.png`)
Over all **237** `n <= 3000` instances (and the **202** instances solved to exact integer optimality by HiGHS within 10 s):
- `sweep-W-best4`: **1.132x LP** (**1.074x OPT**)
- `sweep-W` (`K=63`): **1.168x LP** (**1.109x OPT**)
- `centroid-best4`: **1.180x LP** (**1.118x OPT**)
- `sweep-W11` (`K=11`): **1.210x LP** (**1.149x OPT**)
- `centroid`: **1.211x LP** (**1.149x OPT**)
- `maxcov`: **1.347x LP** (**1.261x OPT**)
- `sweep-L`: **1.464x LP** (**1.409x OPT**)
- `sweep-AM`: **1.503x LP** (**1.412x OPT**)
- `farthest`: **1.663x LP** (**1.604x OPT**)

![Ratio to LP lower bound](results/plots/suite_lp_gap.png)

### Fixed-`k` Covering Radius & Certified `usa13509` Optima (`results/plots/suite_radius.png`, `results/plots/certified_usa13509.png`)
Using binary search over `d` plus Gonzalez top-up to exactly `k` centers:
- Across all 15 datasets relative to Gonzalez farthest-first: `centroid` / `centroid-best4` lead at `k = 9` (**0.742x / 0.714x**), while `sweep-W` / `sweep-W-best4` lead at `k = 50` (**0.793x / 0.778x**) and `k = 200` (**0.814x / 0.806x**).
- On TSPLIB **`usa13509`** (`n = 13,509`) against Gaar & Sinnl (2022) and Contardo et al. (2019) published optima (`k = 2..30`), `centroid-best4` and `sweep-W-best4` land within **1.01x to 1.20x OPT** (compared to **1.33x to 1.97x OPT** for farthest-first and **1.23x to 1.60x** for `maxcov`).

![Fixed-k radius on TSPLIB usa13509 vs certified optima](results/plots/certified_usa13509.png)

![Fixed-k covering radius across k = 9, 50, 200](results/plots/suite_radius.png)

### Rotation Invariance (`results/plots/rotation.png`)
Rotating 8 datasets through 12 angles (`0` to `165` degrees in 15-degree steps) confirms the gains are not axis-alignment artifacts:
- Both `centroid` and `sweep-W` beat `maxcov` at every angle on `disks`, `touching`, `pbmc3k_umap`, `usa13509`, `ring-trap`, and `mixture`.
- Running 4 orthogonal sweeps (`centroid-best4`, `sweep-W-best4`) compresses angular spread sharply (for example, `usa13509` at `d = 0.06`: `0.76-0.80x` for `centroid-best4` and `0.75-0.82x` for `sweep-W-best4`).

![Rotation invariance across 12 angles](results/plots/rotation.png)

### Ablations & Parameter Sensitivity (`results/plots/ablations.png`)
- **Centroid gather radius:** `1.5d` dominates both `1.0d` (too local on `ellipses`, `uniform`, `disks`) and `2.0d` (leaks into neighboring clusters on `decoy`, `decoy4`, `touching`, `uniform`).
- **`CLUSTERFUCKS-W` targets:** `K = 63` beats `K = 11` noticeably on `ellipses`, `decoy`, and `decoy4` (`d = 0.12`), at ~1.7x wall-clock cost (`73.7 ms` vs `42.2 ms` at `n = 300k, d = 0.06`).
- **Fixed-offset shift sensitivity:** `sweep-L` degrades steeply if `delta / d` is mis-set (`+49%` median centers at `delta / d = 1.0`), whereas `centroid` has no `delta` parameter at all.

![Ablations and delta sensitivity](results/plots/ablations.png)

### Asymptotic Scaling & Out-of-Sample Runtime Prediction (`results/plots/timing.png`, `results/plots/timing_oos.png`)
Repeated timings (`10` reps, median + IQR, `n = 10k..300k`, `d = 0.015..0.12`) confirm a clean three-way scaling separation:
- `maxcov`: `time ~ n^2.09 d^1.94` (930 evals/pt median; blows up at large `n` and `d`).
- `farthest-scan`: `time ~ n^1.04 d^-1.90` (blows up as `d` shrinks; grid `farthest` improves to `n^1.15 d^-0.35`).
- **`centroid`**: `time ~ n^1.02 d^-0.15` (**7 evals/pt**, `26.5 ms` at `n = 300k, d = 0.06`, `30.4 ms` at `d = 0.015`).
- **`sweep-W` (`K=63`)**: `time ~ n^1.02 d^-0.06` (**64 evals/pt**, `73.7 ms` at `n = 300k, d = 0.06`, `72.1 ms` at `d = 0.015`).
- **Out-of-sample check:** Applying the uniform power-law fits directly to `pbmc68k_tsne` (40k) and `pla85900` (85.9k) matches the measured faster algorithm in **30 of 30** pairwise comparisons.

![Runtime scaling on uniform data up to n = 300k](results/plots/timing.png)

![Out-of-sample runtime prediction on real datasets](results/plots/timing_oos.png)

---

## 3. Paper Integration Map

| Paper section | Recommended figure(s) | Source CSV(s) |
|---|---|---|
| Teaser / main tradeoff | `results/plots/pareto.png` | `results/timing.csv` |
| Why local frontier sweeps beat global maxcov | `results/plots/placements.png` | `results/placements/*.csv` |
| Broad synthetic + real quality benchmark | `results/plots/suite_heatmap.png`, `results/plots/suite_centers.png` | `results/suite.csv` |
| Approximation quality vs LP / exact ILP | `results/plots/suite_lp_gap.png` | `results/suite.csv`, `results/lp.csv` |
| Fixed-`k` k-center & certified TSPLIB optima | `results/plots/certified_usa13509.png`, `results/plots/suite_radius.png` | `results/certified.csv`, `results/radius.csv` |
| Rotation invariance & adversarial stress tests | `results/plots/rotation.png`, `results/plots/suite_heatmap.png` | `results/rotation.csv`, `results/suite.csv` |
| Design ablations (`gather`, `K`, `delta/d`) | `results/plots/ablations.png` | `results/suite.csv`, `results/delta.csv` |
| Scaling exponents & out-of-sample prediction | `results/plots/timing.png`, `results/plots/timing_oos.png` | `results/timing.csv` |
| Anna's original hard benchmark (`n <= 3k`) | `results/plots/hard/*.png` | `results/hard_*.csv` |
