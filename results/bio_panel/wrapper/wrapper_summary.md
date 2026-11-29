# Exact fixed-budget wrapper optimizations

All five optimization stages exactly reproduced the ordered representatives, chosen radius, native count, Hausdorff distance, macro recall, and accuracy for 960 reference constructions. All 1200 matched sketches, including the native baselines, exactly matched the saved benchmark. Every sketch has exactly k distinct representatives.

Each construction had one warm-up and five timed repeats. Time is the median per split, then averaged over the five splits per panel. Dataset loading, validation, evaluation, and instrumented profiling runs are outside the timed samples. The finalized AM optimized times reuse the saved timing batch.

## AM construction time (ms)

| k | Original | Sort once | Cutoff | Reuse buffers | Unique radii | Top-up | Speedup |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 32 | 8.152 | 5.679 | 4.373 | 4.365 | 4.363 | 4.012 | 2.03× |
| 64 | 8.496 | 6.378 | 5.572 | 5.559 | 5.564 | 4.798 | 1.77× |
| 128 | 9.904 | 7.760 | 7.364 | 7.338 | 7.339 | 5.676 | 1.74× |

Timings above weight the eight embeddings equally. Sorting is shared per orientation, and grid neighborhoods are still built for each distinct radius. A cover that reaches k+1 centers cannot qualify, so the wrapper stops it then. The fallback always runs to completion with its original seed. Duplicate trials are skipped in the seeded sweep schedule. There are no duplicate scheduled radii in this panel.

## AM versus native fixed-k baselines

| k | Baseline | Mean Hausdorff improvement | Mean speedup | Panels dominated |
|---:|---|---:|---:|---:|
| 32 | hopper | -0.13% | 1.71× | 3/8 |
| 32 | treehopper | +18.30% | 0.27× | 0/8 |
| 64 | hopper | +3.63% | 1.61× | 8/8 |
| 64 | treehopper | +15.69% | 0.20× | 0/8 |
| 128 | hopper | -1.81% | 1.46× | 2/8 |
| 128 | treehopper | +9.11% | 0.22× | 0/8 |

Baseline comparisons average per-panel improvement and speedup ratios. The frontiers use mean construction time and mean full-input Hausdorff distance.

## AM phase profile (mean ms per construction)

| Stage | Budget | Trials | Infeasible | Fallback | Added centers | Setup | Enumeration | Scoring | Marking | Winner | Top-up |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| optimized | 32 | 3.10 | 1.68 | 0.10 | 11.8 | 1.067 | 0.114 | 1.656 | 0.809 | 0.0001 | 0.283 |
| original | 32 | 3.10 | 1.68 | 0.10 | 11.8 | 3.553 | 0.265 | 1.927 | 1.702 | 0.0000 | 0.724 |
| optimized | 64 | 3.00 | 1.05 | 0.00 | 23.9 | 1.078 | 0.162 | 1.790 | 1.108 | 0.0000 | 0.578 |
| original | 64 | 3.00 | 1.05 | 0.00 | 23.9 | 3.197 | 0.264 | 1.922 | 1.696 | 0.0001 | 1.428 |
| optimized | 128 | 3.00 | 0.50 | 0.00 | 57.8 | 1.063 | 0.209 | 1.864 | 1.380 | 0.0000 | 1.032 |
| original | 128 | 3.00 | 0.50 | 0.00 | 57.8 | 3.187 | 0.264 | 1.910 | 1.694 | 0.0000 | 2.808 |

Profile phases omit uninstrumented work and add clock-call overhead. Individual radius trials and fallback rows are recorded in wrapper_profiles.csv. Times by method and optimization stage are in wrapper_stage_times.csv.

The 320 radius-based sketches in the earlier k=128 replay also matched exactly. That replay's Hopper and Treehopper used radius search.

## Grid investigation

A prototype used a fresh radius-sized hash grid for AM scoring and marking for the configuration now labeled CLUSTERFUCKS-AM (bio), preserving strip candidate order. It matched every ordered sketch in 12 cases (split 0 on four embeddings, all three budgets), and was faster in 9 cases with a median strip/grid speedup of 1.14×. The production wrapper retains the strip traversal.
