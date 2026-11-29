# CLUSTERFUCKS-AM on eight single-cell embeddings

The panel uses the saved five stratified splits and train-order seeds. Hausdorff distance measures coverage of the full normalized embedding by training representatives. Recall and accuracy use the held-out labels.

Each time is the median of 5 identical-seed constructions after one warm-up. Radius-based matched sketches time all configured radii, any fallback, and farthest-first top-up. Hopper and Treehopper stop at the requested budget. Evaluation is outside the timer. The two AM variants were timed in separate batches.

| Method | k | Baseline | Mean Hausdorff improvement | Mean speedup | Panels dominated | Mean within-panel split SD (improvement, speedup) |
|---|---:|---|---:|---:|---:|---:|
| CLUSTERFUCKS-AM | 32 | hopper | -0.13% | 1.52× | 2/8 | 5.70 pp, 0.22× |
| CLUSTERFUCKS-AM | 32 | treehopper | +18.30% | 0.17× | 0/8 | 6.22 pp, 0.02× |
| CLUSTERFUCKS-AM | 64 | hopper | +3.63% | 1.53× | 8/8 | 6.14 pp, 0.16× |
| CLUSTERFUCKS-AM | 64 | treehopper | +15.69% | 0.16× | 0/8 | 4.98 pp, 0.01× |
| CLUSTERFUCKS-AM | 128 | hopper | -1.81% | 1.41× | 2/8 | 8.77 pp, 0.12× |
| CLUSTERFUCKS-AM | 128 | treehopper | +9.11% | 0.18× | 0/8 | 6.79 pp, 0.02× |
| CLUSTERFUCKS-AM (bio) | 32 | hopper | +7.61% | 1.40× | 7/8 | 4.57 pp, 0.17× |
| CLUSTERFUCKS-AM (bio) | 32 | treehopper | +24.76% | 0.16× | 0/8 | 4.85 pp, 0.02× |
| CLUSTERFUCKS-AM (bio) | 64 | hopper | +5.41% | 1.42× | 7/8 | 6.46 pp, 0.14× |
| CLUSTERFUCKS-AM (bio) | 64 | treehopper | +17.30% | 0.15× | 0/8 | 4.88 pp, 0.01× |
| CLUSTERFUCKS-AM (bio) | 128 | hopper | +0.42% | 1.35× | 5/8 | 9.59 pp, 0.09× |
| CLUSTERFUCKS-AM (bio) | 128 | treehopper | +11.00% | 0.17× | 0/8 | 8.81 pp, 0.02× |

Averages weight embeddings equally. Improvement is positive when AM has smaller Hausdorff distance. Speedup is baseline time divided by AM time. Dominance requires neither metric to be worse and at least one to be better, using split means per panel.

## Pareto settings and CLUSTERFUCKS comparisons

- **CLUSTERFUCKS-AM, Fixed radius, centers and time** — Enteroendocrine (d=0.03), Tabula Sapiens bone marrow (d=0.06), Muraro pancreas (d=0.03), PBMC3k · t-SNE (d=0.03), PBMC3k · UMAP (d=0.03).
- **CLUSTERFUCKS-AM (bio), Fixed radius, centers and time** — PBMC3k · UMAP (d=0.06), PBMC3k · UMAP (d=0.12).
- **CLUSTERFUCKS-AM, Matched budget, Hausdorff and time** — Enteroendocrine (budget=64), Enteroendocrine (budget=128), PBMC3k · t-SNE (budget=128), PBMC3k · UMAP (budget=128).
- **CLUSTERFUCKS-AM (bio), Matched budget, Hausdorff and time** — Muraro pancreas (budget=128), PBMC3k · UMAP (budget=64), PBMC3k · UMAP (budget=128).

The paired CSVs show per-split differences and per-panel standard deviations. am_pareto_settings.csv lists the CLUSTERFUCKS variants AM beats at each setting.

## Reproducibility at k = 128

The saved radius-search comparison reported 2/8 panels dominated versus Hopper. With native fixed-k Hopper the count is 2/8. The radius-based methods reproduced 320/320 ordered sketches, including 40/40 for AM. The timing and baseline protocol changed, so the dominance counts are protocol-specific.

Replaying the old radius-search protocol with repeated timings yielded 2/8 panels dominated versus hopper.
Replaying the old radius-search protocol with repeated timings yielded 0/8 panels dominated versus treehopper.
The replay reproduced 160/160 historical ordered sketches.
