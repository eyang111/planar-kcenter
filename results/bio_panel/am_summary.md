# CLUSTERFUCKS-AM on eight single-cell embeddings

The panel uses the saved five stratified splits and train-order seeds. Hausdorff distance measures coverage of the full normalized embedding by training representatives. Recall and accuracy use the held-out labels.

Each time is the median of 5 identical-seed constructions after one warm-up. Radius-based matched sketches time all configured radii, any fallback, and farthest-first top-up. Hopper and Treehopper stop at the requested budget. Evaluation is outside the timer.

| k | Baseline | Mean Hausdorff improvement | Mean speedup | Panels dominated | Mean within-panel split SD (improvement, speedup) |
|---:|---|---:|---:|---:|---:|
| 32 | hopper | +7.61% | 0.72× | 1/8 | 4.57 pp, 0.07× |
| 32 | treehopper | +24.76% | 0.11× | 0/8 | 4.85 pp, 0.02× |
| 64 | hopper | +5.41% | 0.84× | 1/8 | 6.46 pp, 0.08× |
| 64 | treehopper | +17.30% | 0.11× | 0/8 | 4.88 pp, 0.02× |
| 128 | hopper | +0.42% | 0.86× | 1/8 | 9.59 pp, 0.07× |
| 128 | treehopper | +11.00% | 0.12× | 0/8 | 8.81 pp, 0.01× |

Averages weight embeddings equally. Improvement is positive when AM has smaller Hausdorff distance. Speedup is baseline time divided by AM time. Dominance requires neither metric to be worse and at least one to be better, using split means per panel.

## Pareto settings and CLUSTERFUCKS comparisons

- **Fixed radius, centers and time** — PBMC3k · UMAP (d=0.06), PBMC3k · UMAP (d=0.12).
- **Matched budget, Hausdorff and time** — Muraro pancreas (budget=128), PBMC3k · UMAP (budget=64), PBMC3k · UMAP (budget=128).

The paired CSVs show per-split differences and per-panel standard deviations. am_pareto_settings.csv lists the CLUSTERFUCKS variants AM beats at each setting.

## Reproducibility at k = 128

The saved radius-search comparison reported 6/8 panels dominated versus Hopper. With native fixed-k Hopper the count is 1/8. The radius-based methods reproduced 280/280 ordered sketches, including 40/40 for AM. The timing and baseline protocol changed, so the dominance counts are protocol-specific.

Replaying the old radius-search protocol with repeated timings yielded 6/8 panels dominated versus hopper.
Replaying the old radius-search protocol with repeated timings yielded 0/8 panels dominated versus treehopper.
The replay reproduced 120/120 historical ordered sketches.
