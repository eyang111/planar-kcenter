# Clusterfuck rates and severity supplement

These tables use five saved splits per setting in the optimized planar panel. The family includes both finalized planar AM configurations. [Definitions and heatmaps](../../../../../RESULTS.md#clusterfuck-rates-and-severity)

**Individual CF rates**

| Variant | Comparator | Hausdorff + time | Recall + time | Hausdorff + recall | Primary three |
| --- | --- | --- | --- | --- | --- |
| CLUSTERFUCKS-L | hopper | 20/24 (83.33%) | 12/24 (50.00%) | 11/24 (45.83%) | 11/24 (45.83%) |
| CLUSTERFUCKS-L | treehopper | 0/24 (0.00%) | 0/24 (0.00%) | 15/24 (62.50%) | 0/24 (0.00%) |
| CLUSTERFUCKS-L | scValue | 24/24 (100.00%) | 5/24 (20.83%) | 5/24 (20.83%) | 5/24 (20.83%) |
| CLUSTERFUCKS-AM | hopper | 12/24 (50.00%) | 11/24 (45.83%) | 6/24 (25.00%) | 6/24 (25.00%) |
| CLUSTERFUCKS-AM | treehopper | 0/24 (0.00%) | 0/24 (0.00%) | 14/24 (58.33%) | 0/24 (0.00%) |
| CLUSTERFUCKS-AM | scValue | 24/24 (100.00%) | 9/24 (37.50%) | 9/24 (37.50%) | 9/24 (37.50%) |
| CLUSTERFUCKS-AM (bio) | hopper | 19/24 (79.17%) | 16/24 (66.67%) | 18/24 (75.00%) | 15/24 (62.50%) |
| CLUSTERFUCKS-AM (bio) | treehopper | 0/24 (0.00%) | 0/24 (0.00%) | 16/24 (66.67%) | 0/24 (0.00%) |
| CLUSTERFUCKS-AM (bio) | scValue | 24/24 (100.00%) | 10/24 (41.67%) | 10/24 (41.67%) | 10/24 (41.67%) |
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
| --- | --- | --- | --- | --- | --- | --- | --- |
| hopper | 22/24 (91.67%) | 22/24 (91.67%) | 22/24 (91.67%) | 20/24 (83.33%) | 17/24 (70.83%) | 24/24 (100.00%) | 10/24 (41.67%) |
| treehopper | 0/24 (0.00%) | 0/24 (0.00%) | 20/24 (83.33%) | 0/24 (0.00%) | 0/24 (0.00%) | 0/24 (0.00%) | 0/24 (0.00%) |
| scValue | 24/24 (100.00%) | 12/24 (50.00%) | 12/24 (50.00%) | 12/24 (50.00%) | 10/24 (41.67%) | 24/24 (100.00%) | 7/24 (29.17%) |
| centroid | 14/24 (58.33%) | 14/24 (58.33%) | 10/24 (41.67%) | 7/24 (29.17%) | 17/24 (70.83%) | 23/24 (95.83%) | 6/24 (25.00%) |
| centroid-best4 | 19/24 (79.17%) | 19/24 (79.17%) | 14/24 (58.33%) | 13/24 (54.17%) | 24/24 (100.00%) | 24/24 (100.00%) | 7/24 (29.17%) |

**Family-wise metric-specific CF**

| Comparator | Hausdorff | Runtime | Macro recall | Gini | Rare types | Accuracy |
| --- | --- | --- | --- | --- | --- | --- |
| hopper | 24/24 (100.00%) | 24/24 (100.00%) | 20/24 (83.33%) | 21/24 (87.50%) | 12/24 (50.00%) | 19/24 (79.17%) |
| treehopper | 24/24 (100.00%) | 0/24 (0.00%) | 19/24 (79.17%) | 18/24 (75.00%) | 10/24 (41.67%) | 16/24 (66.67%) |
| scValue | 24/24 (100.00%) | 24/24 (100.00%) | 10/24 (41.67%) | 10/24 (41.67%) | 14/24 (58.33%) | 12/24 (50.00%) |
| centroid | 18/24 (75.00%) | 24/24 (100.00%) | 24/24 (100.00%) | 16/24 (66.67%) | 11/24 (45.83%) | 18/24 (75.00%) |
| centroid-best4 | 20/24 (83.33%) | 24/24 (100.00%) | 24/24 (100.00%) | 17/24 (70.83%) | 10/24 (41.67%) | 15/24 (62.50%) |

**Family-wise unconditional mean CS**

| Comparator | Hausdorff | Runtime | Macro recall | Gini | Rare types | Accuracy |
| --- | --- | --- | --- | --- | --- | --- |
| hopper | 1.09× | 2.36× | +2.13 Gini pts | +2.72 pp | +10.42 pp | +1.56 pp |
| treehopper | 1.27× | 1/2.71× | +2.46 Gini pts | +3.10 pp | +11.67 pp | +1.44 pp |
| scValue | 2.97× | 318.76× | -3.04 Gini pts | +0.37 pp | +14.17 pp | +0.09 pp |
| centroid | 1.04× | 1.82× | +3.52 Gini pts | +2.35 pp | +11.67 pp | +1.05 pp |
| centroid-best4 | 1.04× | 6.35× | +3.24 Gini pts | +1.59 pp | +10.00 pp | +0.86 pp |

**Highest individual unconditional mean CS**

| Comparator | Hausdorff | Runtime | Macro recall | Gini | Rare types | Accuracy |
| --- | --- | --- | --- | --- | --- | --- |
| hopper | CLUSTERFUCKS-L (1.06×) | CLUSTERFUCKS-L (2.36×) | CLUSTERFUCKS-AM (bio) (+0.31 Gini pts) | CLUSTERFUCKS-AM (bio) (+1.71 pp) | CLUSTERFUCKS-W-best4 (+4.17 pp) | CLUSTERFUCKS-AM (bio) (+0.71 pp) |
| treehopper | CLUSTERFUCKS-L (1.24×) | CLUSTERFUCKS-L (1/2.71×) | CLUSTERFUCKS-AM (bio) (+0.65 Gini pts) | CLUSTERFUCKS-AM (bio) (+2.08 pp) | CLUSTERFUCKS-W-best4 (+5.42 pp) | CLUSTERFUCKS-AM (bio) (+0.59 pp) |
| scValue | CLUSTERFUCKS-L (2.89×) | CLUSTERFUCKS-L (318.76×) | CLUSTERFUCKS-AM (bio) (-4.85 Gini pts) | CLUSTERFUCKS-AM (bio) (-0.65 pp) | CLUSTERFUCKS-W-best4 (+7.92 pp) | CLUSTERFUCKS-AM (bio) (-0.76 pp) |
| centroid | CLUSTERFUCKS-L (1.01×) | CLUSTERFUCKS-L (1.82×) | CLUSTERFUCKS-AM (bio) (+1.70 Gini pts) | CLUSTERFUCKS-AM (bio) (+1.34 pp) | CLUSTERFUCKS-W-best4 (+5.42 pp) | CLUSTERFUCKS-AM (bio) (+0.20 pp) |
| centroid-best4 | CLUSTERFUCKS-L (1.02×) | CLUSTERFUCKS-L (6.35×) | CLUSTERFUCKS-AM (bio) (+1.42 Gini pts) | CLUSTERFUCKS-AM (bio) (+0.57 pp) | CLUSTERFUCKS-W-best4 (+3.75 pp) | CLUSTERFUCKS-AM (bio) (+0.00 pp) |

Hausdorff and runtime severities are geometric mean improvement factors. Bounded metrics use Gini points or percentage points.

[All objective-set rates](clusterfuck_rates.csv) · [All metric-specific summaries](clusterfuck_metric_summary.csv) · [Setting-level severities and family winners](clusterfuck_severity_by_setting.csv)
