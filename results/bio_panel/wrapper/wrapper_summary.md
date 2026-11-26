# Exact fixed-budget wrapper optimizations

All five optimization stages exactly reproduced the ordered representatives, chosen radius, native count, Hausdorff distance, macro recall, and accuracy for 840 reference constructions. All 1080 matched sketches, including the native baselines, exactly matched the saved benchmark. Every sketch has exactly k distinct representatives.

Each construction had one warm-up and five timed repeats. Time is the median per split, then averaged over the five splits per panel. Dataset loading, validation, evaluation, and instrumented profiling runs are outside the timed samples.

## AM construction time (ms)

| k | Original | Sort once | Cutoff | Reuse buffers | Unique radii | Top-up | Speedup |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 32 | 9.116 | 6.739 | 5.747 | 5.254 | 5.474 | 4.826 | 1.89× |
| 64 | 9.864 | 7.621 | 6.846 | 6.850 | 6.641 | 5.782 | 1.71× |
| 128 | 11.330 | 9.207 | 8.412 | 7.921 | 7.918 | 7.472 | 1.52× |

Timings above weight the eight embeddings equally. Sorting is shared per orientation, and grid neighborhoods are still built for each distinct radius. A cover that reaches k+1 centers cannot qualify, so the wrapper stops it then. The fallback always runs to completion with its original seed. Duplicate trials are skipped in the seeded sweep schedule. There are no duplicate scheduled radii in this panel.

## AM versus native fixed-k baselines

| k | Baseline | Mean Hausdorff improvement | Mean speedup | Panels dominated |
|---:|---|---:|---:|---:|
| 32 | hopper | +7.61% | 1.53× | 7/8 |
| 32 | treehopper | +24.76% | 0.24× | 0/8 |
| 64 | hopper | +5.41% | 1.43× | 6/8 |
| 64 | treehopper | +17.30% | 0.18× | 0/8 |
| 128 | hopper | +0.42% | 1.29× | 6/8 |
| 128 | treehopper | +11.00% | 0.19× | 0/8 |

Baseline comparisons average per-panel improvement and speedup ratios. The frontiers use mean construction time and mean full-input Hausdorff distance.

## AM phase profile (mean ms per construction)

| Stage | Budget | Trials | Infeasible | Fallback | Added centers | Setup | Enumeration | Scoring | Marking | Winner | Top-up |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| optimized | 32 | 3.00 | 1.50 | 0.00 | 8.5 | 1.093 | 0.043 | 2.564 | 0.825 | 0.0001 | 0.191 |
| original | 32 | 3.00 | 1.50 | 0.00 | 8.5 | 3.371 | 0.117 | 3.075 | 1.904 | 0.0000 | 0.563 |
| optimized | 64 | 3.00 | 1.12 | 0.00 | 26.6 | 1.134 | 0.070 | 2.834 | 1.156 | 0.0001 | 0.639 |
| original | 64 | 3.00 | 1.12 | 0.00 | 26.6 | 5.026 | 0.162 | 3.841 | 3.415 | 0.0000 | 1.521 |
| optimized | 128 | 3.00 | 0.50 | 0.00 | 49.4 | 1.109 | 0.084 | 2.949 | 1.549 | 0.0001 | 1.679 |
| original | 128 | 3.00 | 0.50 | 0.00 | 49.4 | 3.529 | 0.132 | 3.424 | 2.208 | 0.0001 | 2.303 |

Profile phases omit uninstrumented work and add clock-call overhead. Individual radius trials and fallback rows are recorded in wrapper_profiles.csv. Times by method and optimization stage are in wrapper_stage_times.csv.

The 280 radius-based sketches in the earlier k=128 replay also matched exactly. That replay's Hopper and Treehopper used radius search.

## Grid investigation

A prototype used a fresh radius-sized hash grid for AM scoring and marking while preserving strip candidate order. It matched every ordered sketch in 12 cases (split 0 on four embeddings, all three budgets), and was faster in 9 cases with a median strip/grid speedup of 1.14×. The production wrapper retains the strip traversal.
