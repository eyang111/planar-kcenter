# Clusterfuck rates and severity supplement

These tables use the optimized planar protocol. Each of the 24 embedding–budget settings averages five saved splits. The formal definitions and heatmaps appear in [RESULTS.md](../../../../../RESULTS.md#clusterfuck-rates-and-severity).

**Individual CF rates**

| Variant | Comparator | Hausdorff + time | Recall + time | Hausdorff + recall | Primary three |
| --- | --- | ---: | ---: | ---: | ---: |
| CLUSTERFUCKS-L | hopper | 20/24 (83.33%) | 12/24 (50.00%) | 11/24 (45.83%) | 11/24 (45.83%) |
| CLUSTERFUCKS-L | treehopper | 0/24 (0.00%) | 0/24 (0.00%) | 15/24 (62.50%) | 0/24 (0.00%) |
| CLUSTERFUCKS-L | scValue | 24/24 (100.00%) | 5/24 (20.83%) | 5/24 (20.83%) | 5/24 (20.83%) |
| CLUSTERFUCKS-AM | hopper | 19/24 (79.17%) | 16/24 (66.67%) | 18/24 (75.00%) | 15/24 (62.50%) |
| CLUSTERFUCKS-AM | treehopper | 0/24 (0.00%) | 0/24 (0.00%) | 16/24 (66.67%) | 0/24 (0.00%) |
| CLUSTERFUCKS-AM | scValue | 24/24 (100.00%) | 10/24 (41.67%) | 10/24 (41.67%) | 10/24 (41.67%) |
| CLUSTERFUCKS-W | hopper | 0/24 (0.00%) | 0/24 (0.00%) | 10/24 (41.67%) | 0/24 (0.00%) |
| CLUSTERFUCKS-W | treehopper | 0/24 (0.00%) | 0/24 (0.00%) | 13/24 (54.17%) | 0/24 (0.00%) |
| CLUSTERFUCKS-W | scValue | 24/24 (100.00%) | 7/24 (29.17%) | 7/24 (29.17%) | 7/24 (29.17%) |
| CLUSTERFUCKS-W11 | hopper | 7/24 (29.17%) | 3/24 (12.50%) | 7/24 (29.17%) | 2/24 (8.33%) |
| CLUSTERFUCKS-W11 | treehopper | 0/24 (0.00%) | 0/24 (0.00%) | 10/24 (41.67%) | 0/24 (0.00%) |
| CLUSTERFUCKS-W11 | scValue | 24/24 (100.00%) | 8/24 (33.33%) | 8/24 (33.33%) | 8/24 (33.33%) |
| CLUSTERFUCKS-W-best4 | hopper | 0/24 (0.00%) | 0/24 (0.00%) | 10/24 (41.67%) | 0/24 (0.00%) |
| CLUSTERFUCKS-W-best4 | treehopper | 0/24 (0.00%) | 0/24 (0.00%) | 10/24 (41.67%) | 0/24 (0.00%) |
| CLUSTERFUCKS-W-best4 | scValue | 24/24 (100.00%) | 7/24 (29.17%) | 7/24 (29.17%) | 7/24 (29.17%) |

**Family-wise CF rates**

| Comparator | Hausdorff + time | Recall + time | Hausdorff + recall | Primary three | Gini + time | Rare types + time | All six |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| hopper | 22/24 (91.67%) | 22/24 (91.67%) | 22/24 (91.67%) | 20/24 (83.33%) | 16/24 (66.67%) | 24/24 (100.00%) | 10/24 (41.67%) |
| treehopper | 0/24 (0.00%) | 0/24 (0.00%) | 20/24 (83.33%) | 0/24 (0.00%) | 0/24 (0.00%) | 0/24 (0.00%) | 0/24 (0.00%) |
| scValue | 24/24 (100.00%) | 12/24 (50.00%) | 12/24 (50.00%) | 12/24 (50.00%) | 9/24 (37.50%) | 24/24 (100.00%) | 6/24 (25.00%) |
| centroid | 13/24 (54.17%) | 14/24 (58.33%) | 10/24 (41.67%) | 7/24 (29.17%) | 17/24 (70.83%) | 22/24 (91.67%) | 5/24 (20.83%) |
| centroid-best4 | 18/24 (75.00%) | 18/24 (75.00%) | 13/24 (54.17%) | 12/24 (50.00%) | 24/24 (100.00%) | 24/24 (100.00%) | 6/24 (25.00%) |

**Optimized protocol · family-wise metric-specific CF**

| Comparator | Hausdorff | Runtime | Macro recall | Gini | Rare types | Accuracy |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| hopper | 24/24 (100.00%) | 24/24 (100.00%) | 21/24 (87.50%) | 19/24 (79.17%) | 12/24 (50.00%) | 19/24 (79.17%) |
| treehopper | 24/24 (100.00%) | 0/24 (0.00%) | 18/24 (75.00%) | 19/24 (79.17%) | 10/24 (41.67%) | 16/24 (66.67%) |
| scValue | 24/24 (100.00%) | 24/24 (100.00%) | 10/24 (41.67%) | 9/24 (37.50%) | 14/24 (58.33%) | 12/24 (50.00%) |
| centroid | 17/24 (70.83%) | 24/24 (100.00%) | 16/24 (66.67%) | 24/24 (100.00%) | 11/24 (45.83%) | 17/24 (70.83%) |
| centroid-best4 | 19/24 (79.17%) | 24/24 (100.00%) | 16/24 (66.67%) | 24/24 (100.00%) | 10/24 (41.67%) | 15/24 (62.50%) |

**Optimized protocol · family-wise unconditional mean CS**

Hausdorff and runtime cells show geometric mean improvement factors. Bounded metrics use signed differences in Gini points or percentage points.

| Comparator | Hausdorff | Runtime | Macro recall | Gini | Rare types | Accuracy |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| hopper | 1.09× | 2.36× | +2.64 pp | +2.03 Gini pts | +10.42 pp | +1.55 pp |
| treehopper | 1.27× | 1/2.71× | +3.01 pp | +2.37 Gini pts | +11.67 pp | +1.42 pp |
| scValue | 2.97× | 318.76× | +0.28 pp | -3.13 Gini pts | +14.17 pp | +0.08 pp |
| centroid | 1.04× | 1.82× | +2.27 pp | +3.42 Gini pts | +11.67 pp | +1.03 pp |
| centroid-best4 | 1.04× | 6.35× | +1.51 pp | +3.14 Gini pts | +10.00 pp | +0.84 pp |

**Highest individual unconditional mean CS by metric**

Variant names omit the common CLUSTERFUCKS- prefix. Units match the family-wise table.

| Comparator | Hausdorff | Runtime | Macro recall | Gini | Rare types | Accuracy |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| hopper | L (1.06×) | L (2.36×) | AM (+1.71 pp) | AM (+0.31 Gini pts) | W-best4 (+4.17 pp) | AM (+0.71 pp) |
| treehopper | L (1.24×) | L (1/2.71×) | AM (+2.08 pp) | AM (+0.65 Gini pts) | W-best4 (+5.42 pp) | AM (+0.59 pp) |
| scValue | L (2.89×) | L (318.76×) | AM (-0.65 pp) | AM (-4.85 Gini pts) | W-best4 (+7.92 pp) | AM (-0.76 pp) |
| centroid | L (1.01×) | L (1.82×) | AM (+1.34 pp) | AM (+1.70 Gini pts) | W-best4 (+5.42 pp) | AM (+0.20 pp) |
| centroid-best4 | L (1.02×) | L (6.35×) | AM (+0.57 pp) | AM (+1.42 Gini pts) | W-best4 (+3.75 pp) | AM (+0.00 pp) |

## Detailed numerical findings

- **Complete clusterfucking on Hausdorff distance and runtime.** Optimized AM completely clusterfucks scValue at **24/24 (100.00%)**. Each of the other four variants does too, and this holds in all three protocols. On the same optimized panel, including recall lowers AM's rate against scValue to **10/24 (41.67%)** and the family rate to **12/24 (50.00%)**.
- **Hopper and Treehopper.** On the optimized primary three, AM has the highest individual CF rate against Hopper at **15/24 (62.50%)**, and the family reaches **20/24 (83.33%)**. Treehopper is unclusterfucked by the family whenever runtime is included. On Hausdorff distance and recall alone, the family reaches **20/24 (83.33%)** against Treehopper.
- **Secondary objectives.** In the optimized protocol, the family completely clusterfucks Hopper, centroid-best4, and scValue on rare-type preservation plus runtime. It also completely clusterfucks centroid-best4 on Gini plus runtime.

- **Complete clusterfucking.** The family wins on Hausdorff distance in 24/24 settings against Hopper, Treehopper, and scValue. CLUSTERFUCKS-L beats Hopper on runtime in all 24, with a 2.36× geometric mean speedup. Every variant wins on both Hausdorff distance and runtime against scValue in all 24.
- **Frequency and severity tell different stories.** The family beats Hopper on Hausdorff distance in all 24 settings with a 1.09× geometric mean improvement factor, versus 2.97× against scValue with the same win count. AM beats Hopper on macro recall in 18/24 settings. Its gain averages 2.50 points on those wins and 1.71 points across the entire panel.
- **Reverse-clusterfucking.** Even the fastest family variant in each setting loses to Treehopper in all 24, taking 2.71× as long by the geometric mean of the paired runtime ratios. Against scValue, CLUSTERFUCKS-AM has the highest individual mean Gini severity at -4.85 Gini points. AM has the highest individual mean recall severity against scValue at −0.65 points, even though it gains 3.63 points on average when it wins.

[All objective-set rates](clusterfuck_rates.csv) · [All metric-specific summaries](clusterfuck_metric_summary.csv) · [Setting-level severities and family winners](clusterfuck_severity_by_setting.csv)
