# Optimized fixed-budget benchmark analysis

Each setting is one embedding and budget. Quality and time are means across the same five splits, using the median repeat time per split. Hausdorff improvement and speedup are ratios of those setting means. Embeddings have equal weight. The overall figures weight all 24 settings equally. Recall and accuracy differences are in percentage points.

Each comparison value is followed by the mean within-setting sample SD of its paired split-level values. These SDs describe split variability. Frontiers and pairwise dominance use unrounded mean Hausdorff distance and runtime. Exact ties for smallest Hausdorff distance count for every tied method.

## Original versus optimized wrapper for CLUSTERFUCKS-AM

All 120 paired splits have identical ordered representatives, Hausdorff distance, macro recall, and accuracy.
Optimized AM was strictly faster on the split-mean runtime in 24 of 24 settings.

**Embedding-budget exceptions** — none.

**Individual split exceptions** — none.

## k = 32

| Method | Frontier | Smallest Hausdorff | Dominates Hopper | Dominates Treehopper |
|---|---:|---:|---:|---:|
| centroid | 3/8 | 3/8 | 6/8 | 0/8 |
| centroid-best4 | 1/8 | 1/8 | 0/8 | 0/8 |
| CLUSTERFUCKS-L | 8/8 | 4/8 | 8/8 | 0/8 |
| CLUSTERFUCKS-AM | 0/8 | 0/8 | 3/8 | 0/8 |
| CLUSTERFUCKS-AM (bio) | 0/8 | 0/8 | 7/8 | 0/8 |
| CLUSTERFUCKS-W | 0/8 | 0/8 | 0/8 | 0/8 |
| CLUSTERFUCKS-W11 | 0/8 | 0/8 | 4/8 | 0/8 |
| CLUSTERFUCKS-W-best4 | 0/8 | 0/8 | 0/8 | 0/8 |
| hopper | 0/8 | 0/8 | 0/8 | 0/8 |
| treehopper | 8/8 | 0/8 | 0/8 | 0/8 |

### Against Hopper

| Method | Hausdorff improvement (%) | Speedup (×) | Macro recall Δ (pp) | Accuracy Δ (pp) |
|---|---:|---:|---:|---:|
| centroid | 10.31 ± 3.03 | 1.31 ± 0.41 | 2.21 ± 3.84 | 2.28 ± 3.62 |
| centroid-best4 | 10.06 ± 4.19 | 0.36 ± 0.10 | 3.58 ± 4.53 | 1.77 ± 3.56 |
| CLUSTERFUCKS-L | 11.15 ± 4.16 | 2.64 ± 0.77 | 0.96 ± 4.36 | 1.03 ± 3.72 |
| CLUSTERFUCKS-AM | -0.13 ± 5.70 | 1.71 ± 0.45 | 1.36 ± 4.09 | -0.37 ± 3.81 |
| CLUSTERFUCKS-AM (bio) | 7.61 ± 4.57 | 1.53 ± 0.38 | 3.96 ± 4.00 | 1.51 ± 4.04 |
| CLUSTERFUCKS-W | 3.41 ± 4.28 | 0.54 ± 0.14 | 0.96 ± 5.12 | 0.88 ± 4.16 |
| CLUSTERFUCKS-W11 | 3.20 ± 4.84 | 1.05 ± 0.30 | -0.02 ± 4.88 | -0.14 ± 3.28 |
| CLUSTERFUCKS-W-best4 | 4.02 ± 4.10 | 0.14 ± 0.04 | 1.81 ± 4.62 | 0.03 ± 4.49 |
| hopper | 0.00 ± 0.00 | 1.00 ± 0.00 | 0.00 ± 0.00 | 0.00 ± 0.00 |
| treehopper | -23.08 ± 7.27 | 6.71 ± 1.94 | 0.68 ± 4.58 | 0.64 ± 3.20 |

### Against Treehopper

| Method | Hausdorff improvement (%) | Speedup (×) | Macro recall Δ (pp) | Accuracy Δ (pp) |
|---|---:|---:|---:|---:|
| centroid | 26.97 ± 3.70 | 0.20 ± 0.05 | 1.54 ± 4.71 | 1.64 ± 3.94 |
| centroid-best4 | 26.78 ± 3.99 | 0.06 ± 0.01 | 2.90 ± 5.70 | 1.13 ± 3.92 |
| CLUSTERFUCKS-L | 27.62 ± 4.76 | 0.41 ± 0.10 | 0.29 ± 5.03 | 0.39 ± 4.24 |
| CLUSTERFUCKS-AM | 18.30 ± 6.22 | 0.27 ± 0.07 | 0.69 ± 4.77 | -1.01 ± 4.18 |
| CLUSTERFUCKS-AM (bio) | 24.76 ± 4.85 | 0.24 ± 0.06 | 3.28 ± 5.95 | 0.87 ± 4.76 |
| CLUSTERFUCKS-W | 21.23 ± 4.01 | 0.08 ± 0.01 | 0.28 ± 4.72 | 0.25 ± 3.59 |
| CLUSTERFUCKS-W11 | 21.17 ± 5.58 | 0.16 ± 0.03 | -0.70 ± 5.56 | -0.78 ± 4.00 |
| CLUSTERFUCKS-W-best4 | 21.78 ± 4.08 | 0.02 ± 0.00 | 1.14 ± 5.80 | -0.61 ± 4.08 |
| hopper | 18.45 ± 4.75 | 0.15 ± 0.04 | -0.68 ± 4.58 | -0.64 ± 3.20 |
| treehopper | 0.00 ± 0.00 | 1.00 ± 0.00 | 0.00 ± 0.00 | 0.00 ± 0.00 |

## k = 64

| Method | Frontier | Smallest Hausdorff | Dominates Hopper | Dominates Treehopper |
|---|---:|---:|---:|---:|
| centroid | 4/8 | 1/8 | 6/8 | 0/8 |
| centroid-best4 | 0/8 | 0/8 | 0/8 | 0/8 |
| CLUSTERFUCKS-L | 8/8 | 3/8 | 7/8 | 0/8 |
| CLUSTERFUCKS-AM | 2/8 | 1/8 | 8/8 | 0/8 |
| CLUSTERFUCKS-AM (bio) | 1/8 | 0/8 | 6/8 | 0/8 |
| CLUSTERFUCKS-W | 2/8 | 2/8 | 0/8 | 0/8 |
| CLUSTERFUCKS-W11 | 1/8 | 1/8 | 4/8 | 0/8 |
| CLUSTERFUCKS-W-best4 | 0/8 | 0/8 | 0/8 | 0/8 |
| hopper | 0/8 | 0/8 | 0/8 | 0/8 |
| treehopper | 8/8 | 0/8 | 0/8 | 0/8 |

### Against Hopper

| Method | Hausdorff improvement (%) | Speedup (×) | Macro recall Δ (pp) | Accuracy Δ (pp) |
|---|---:|---:|---:|---:|
| centroid | 7.16 ± 6.99 | 1.43 ± 0.22 | -0.30 ± 3.10 | -0.28 ± 1.94 |
| centroid-best4 | 5.87 ± 7.48 | 0.39 ± 0.05 | -0.01 ± 3.62 | 0.34 ± 2.14 |
| CLUSTERFUCKS-L | 6.14 ± 6.54 | 2.19 ± 0.51 | -0.61 ± 3.39 | -0.01 ± 2.49 |
| CLUSTERFUCKS-AM | 3.63 ± 6.14 | 1.61 ± 0.23 | -0.18 ± 4.13 | 0.15 ± 1.83 |
| CLUSTERFUCKS-AM (bio) | 5.41 ± 6.46 | 1.43 ± 0.22 | 1.15 ± 4.14 | 0.43 ± 2.64 |
| CLUSTERFUCKS-W | 6.30 ± 6.08 | 0.56 ± 0.08 | 0.22 ± 4.85 | 0.20 ± 3.42 |
| CLUSTERFUCKS-W11 | 3.73 ± 7.71 | 1.04 ± 0.15 | -0.64 ± 4.13 | 0.07 ± 2.96 |
| CLUSTERFUCKS-W-best4 | 5.87 ± 7.60 | 0.14 ± 0.02 | -0.11 ± 3.84 | -0.06 ± 2.82 |
| hopper | 0.00 ± 0.00 | 1.00 ± 0.00 | 0.00 ± 0.00 | 0.00 ± 0.00 |
| treehopper | -14.62 ± 6.86 | 8.33 ± 1.81 | -1.52 ± 3.44 | -0.17 ± 2.25 |

### Against Treehopper

| Method | Hausdorff improvement (%) | Speedup (×) | Macro recall Δ (pp) | Accuracy Δ (pp) |
|---|---:|---:|---:|---:|
| centroid | 18.85 ± 5.20 | 0.19 ± 0.05 | 1.22 ± 3.20 | -0.11 ± 2.72 |
| centroid-best4 | 17.63 ± 5.25 | 0.05 ± 0.01 | 1.51 ± 3.33 | 0.51 ± 2.81 |
| CLUSTERFUCKS-L | 17.99 ± 4.49 | 0.28 ± 0.05 | 0.91 ± 3.20 | 0.16 ± 2.64 |
| CLUSTERFUCKS-AM | 15.69 ± 4.98 | 0.20 ± 0.06 | 1.34 ± 3.44 | 0.32 ± 2.44 |
| CLUSTERFUCKS-AM (bio) | 17.30 ± 4.88 | 0.18 ± 0.06 | 2.67 ± 3.87 | 0.60 ± 2.95 |
| CLUSTERFUCKS-W | 18.03 ± 4.45 | 0.07 ± 0.02 | 1.74 ± 3.95 | 0.37 ± 3.20 |
| CLUSTERFUCKS-W11 | 15.83 ± 5.83 | 0.14 ± 0.03 | 0.88 ± 3.16 | 0.24 ± 2.69 |
| CLUSTERFUCKS-W-best4 | 17.65 ± 5.53 | 0.02 ± 0.00 | 1.41 ± 3.56 | 0.11 ± 2.62 |
| hopper | 12.49 ± 5.57 | 0.13 ± 0.03 | 1.52 ± 3.44 | 0.17 ± 2.25 |
| treehopper | 0.00 ± 0.00 | 1.00 ± 0.00 | 0.00 ± 0.00 | 0.00 ± 0.00 |

## k = 128

| Method | Frontier | Smallest Hausdorff | Dominates Hopper | Dominates Treehopper |
|---|---:|---:|---:|---:|
| centroid | 3/8 | 2/8 | 2/8 | 0/8 |
| centroid-best4 | 0/8 | 0/8 | 0/8 | 0/8 |
| CLUSTERFUCKS-L | 7/8 | 2/8 | 5/8 | 0/8 |
| CLUSTERFUCKS-AM | 3/8 | 0/8 | 2/8 | 0/8 |
| CLUSTERFUCKS-AM (bio) | 2/8 | 1/8 | 6/8 | 0/8 |
| CLUSTERFUCKS-W | 0/8 | 0/8 | 0/8 | 0/8 |
| CLUSTERFUCKS-W11 | 0/8 | 0/8 | 1/8 | 0/8 |
| CLUSTERFUCKS-W-best4 | 3/8 | 3/8 | 0/8 | 0/8 |
| hopper | 2/8 | 0/8 | 0/8 | 0/8 |
| treehopper | 8/8 | 0/8 | 0/8 | 0/8 |

### Against Hopper

| Method | Hausdorff improvement (%) | Speedup (×) | Macro recall Δ (pp) | Accuracy Δ (pp) |
|---|---:|---:|---:|---:|
| centroid | -3.97 ± 11.37 | 1.39 ± 0.15 | -0.80 ± 2.69 | -0.46 ± 2.11 |
| centroid-best4 | -3.51 ± 13.26 | 0.43 ± 0.04 | -0.17 ± 2.85 | 0.01 ± 2.22 |
| CLUSTERFUCKS-L | -0.10 ± 9.73 | 2.01 ± 0.22 | -0.50 ± 4.03 | -0.56 ± 2.56 |
| CLUSTERFUCKS-AM | -1.81 ± 8.77 | 1.46 ± 0.13 | -0.43 ± 3.20 | -0.01 ± 2.14 |
| CLUSTERFUCKS-AM (bio) | 0.42 ± 9.59 | 1.29 ± 0.20 | 0.01 ± 3.28 | 0.20 ± 2.38 |
| CLUSTERFUCKS-W | -3.48 ± 8.53 | 0.60 ± 0.06 | -0.20 ± 3.10 | -0.29 ± 2.15 |
| CLUSTERFUCKS-W11 | -5.03 ± 11.83 | 1.06 ± 0.13 | -0.12 ± 3.33 | -0.52 ± 2.31 |
| CLUSTERFUCKS-W-best4 | -0.22 ± 7.60 | 0.16 ± 0.02 | -0.10 ± 2.94 | -0.10 ± 1.79 |
| hopper | 0.00 ± 0.00 | 1.00 ± 0.00 | 0.00 ± 0.00 | 0.00 ± 0.00 |
| treehopper | -12.04 ± 10.35 | 7.28 ± 1.37 | -0.28 ± 2.88 | -0.10 ± 1.91 |

### Against Treehopper

| Method | Hausdorff improvement (%) | Speedup (×) | Macro recall Δ (pp) | Accuracy Δ (pp) |
|---|---:|---:|---:|---:|
| centroid | 7.08 ± 8.52 | 0.21 ± 0.07 | -0.52 ± 2.95 | -0.36 ± 1.88 |
| centroid-best4 | 7.50 ± 8.97 | 0.07 ± 0.02 | 0.10 ± 2.84 | 0.11 ± 2.22 |
| CLUSTERFUCKS-L | 10.54 ± 7.19 | 0.31 ± 0.09 | -0.22 ± 3.51 | -0.46 ± 2.60 |
| CLUSTERFUCKS-AM | 9.11 ± 6.79 | 0.22 ± 0.07 | -0.15 ± 2.78 | 0.09 ± 2.23 |
| CLUSTERFUCKS-AM (bio) | 11.00 ± 8.81 | 0.19 ± 0.07 | 0.29 ± 3.06 | 0.30 ± 2.34 |
| CLUSTERFUCKS-W | 7.59 ± 8.31 | 0.09 ± 0.03 | 0.08 ± 2.52 | -0.19 ± 2.11 |
| CLUSTERFUCKS-W11 | 6.20 ± 9.25 | 0.16 ± 0.05 | 0.16 ± 3.39 | -0.42 ± 2.69 |
| CLUSTERFUCKS-W-best4 | 10.55 ± 6.13 | 0.02 ± 0.01 | 0.18 ± 2.66 | 0.00 ± 1.68 |
| hopper | 10.71 ± 8.15 | 0.15 ± 0.04 | 0.28 ± 2.88 | 0.10 ± 1.91 |
| treehopper | 0.00 ± 0.00 | 1.00 ± 0.00 | 0.00 ± 0.00 | 0.00 ± 0.00 |

## All 24 settings

| Method | Frontier | Smallest Hausdorff | Dominates Hopper | Dominates Treehopper |
|---|---:|---:|---:|---:|
| centroid | 10/24 | 6/24 | 14/24 | 0/24 |
| centroid-best4 | 1/24 | 1/24 | 0/24 | 0/24 |
| CLUSTERFUCKS-L | 23/24 | 9/24 | 20/24 | 0/24 |
| CLUSTERFUCKS-AM | 5/24 | 1/24 | 13/24 | 0/24 |
| CLUSTERFUCKS-AM (bio) | 3/24 | 1/24 | 19/24 | 0/24 |
| CLUSTERFUCKS-W | 2/24 | 2/24 | 0/24 | 0/24 |
| CLUSTERFUCKS-W11 | 1/24 | 1/24 | 9/24 | 0/24 |
| CLUSTERFUCKS-W-best4 | 3/24 | 3/24 | 0/24 | 0/24 |
| hopper | 2/24 | 0/24 | 0/24 | 0/24 |
| treehopper | 24/24 | 0/24 | 0/24 | 0/24 |

### Against Hopper

| Method | Hausdorff improvement (%) | Speedup (×) | Macro recall Δ (pp) | Accuracy Δ (pp) |
|---|---:|---:|---:|---:|
| centroid | 4.50 ± 7.13 | 1.38 ± 0.26 | 0.37 ± 3.21 | 0.51 ± 2.56 |
| centroid-best4 | 4.14 ± 8.31 | 0.39 ± 0.06 | 1.13 ± 3.67 | 0.71 ± 2.64 |
| CLUSTERFUCKS-L | 5.73 ± 6.81 | 2.28 ± 0.50 | -0.05 ± 3.93 | 0.15 ± 2.92 |
| CLUSTERFUCKS-AM | 0.56 ± 6.87 | 1.59 ± 0.27 | 0.25 ± 3.81 | -0.08 ± 2.59 |
| CLUSTERFUCKS-AM (bio) | 4.48 ± 6.87 | 1.42 ± 0.26 | 1.71 ± 3.81 | 0.71 ± 3.02 |
| CLUSTERFUCKS-W | 2.08 ± 6.30 | 0.57 ± 0.09 | 0.33 ± 4.36 | 0.27 ± 3.25 |
| CLUSTERFUCKS-W11 | 0.64 ± 8.13 | 1.05 ± 0.19 | -0.26 ± 4.11 | -0.20 ± 2.85 |
| CLUSTERFUCKS-W-best4 | 3.22 ± 6.43 | 0.15 ± 0.02 | 0.54 ± 3.80 | -0.04 ± 3.03 |
| hopper | 0.00 ± 0.00 | 1.00 ± 0.00 | 0.00 ± 0.00 | 0.00 ± 0.00 |
| treehopper | -16.58 ± 8.16 | 7.44 ± 1.71 | -0.37 ± 3.63 | 0.12 ± 2.45 |

### Against Treehopper

| Method | Hausdorff improvement (%) | Speedup (×) | Macro recall Δ (pp) | Accuracy Δ (pp) |
|---|---:|---:|---:|---:|
| centroid | 17.63 ± 5.81 | 0.20 ± 0.05 | 0.75 ± 3.62 | 0.39 ± 2.85 |
| centroid-best4 | 17.30 ± 6.07 | 0.06 ± 0.01 | 1.51 ± 3.95 | 0.58 ± 2.98 |
| CLUSTERFUCKS-L | 18.72 ± 5.48 | 0.33 ± 0.08 | 0.33 ± 3.92 | 0.03 ± 3.16 |
| CLUSTERFUCKS-AM | 14.37 ± 6.00 | 0.23 ± 0.07 | 0.63 ± 3.66 | -0.20 ± 2.95 |
| CLUSTERFUCKS-AM (bio) | 17.69 ± 6.18 | 0.20 ± 0.06 | 2.08 ± 4.29 | 0.59 ± 3.35 |
| CLUSTERFUCKS-W | 15.62 ± 5.59 | 0.08 ± 0.02 | 0.70 ± 3.73 | 0.14 ± 2.97 |
| CLUSTERFUCKS-W11 | 14.40 ± 6.89 | 0.15 ± 0.04 | 0.12 ± 4.04 | -0.32 ± 3.13 |
| CLUSTERFUCKS-W-best4 | 16.66 ± 5.24 | 0.02 ± 0.01 | 0.91 ± 4.01 | -0.17 ± 2.79 |
| hopper | 13.88 ± 6.16 | 0.14 ± 0.03 | 0.37 ± 3.63 | -0.12 ± 2.45 |
| treehopper | 0.00 ± 0.00 | 1.00 ± 0.00 | 0.00 ± 0.00 | 0.00 ± 0.00 |

## CLUSTERFUCKS-L head-to-head over all settings

| Opponent | L Hausdorff improvement | L speedup | L recall Δ (pp) | L accuracy Δ (pp) | L dominates | Opponent dominates |
|---|---:|---:|---:|---:|---:|---:|
| CLUSTERFUCKS-AM | +5.10% | 1.44× | -0.30 | +0.23 | 15/24 | 1/24 |
| CLUSTERFUCKS-AM (bio) | +1.32% | 1.64× | -1.75 | -0.56 | 17/24 | 0/24 |
| centroid | +1.00% | 1.74× | -0.42 | -0.36 | 13/24 | 0/24 |
