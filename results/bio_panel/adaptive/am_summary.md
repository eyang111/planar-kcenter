# CLUSTERFUCKS-AM on eight single-cell embeddings

The panel uses the saved five stratified splits and train-order seeds. Hausdorff distance measures coverage of the full normalized embedding by training representatives. Recall and accuracy use the held-out labels.

Each time is the median of 5 identical-seed constructions after one warm-up. Radius-based matched sketches time all configured radii, any fallback, and farthest-first top-up. Hopper and Treehopper stop at the requested budget. Evaluation is outside the timer.

| k | Baseline | Mean Hausdorff improvement | Mean speedup | Panels dominated | Mean within-panel split SD (improvement, speedup) |
|---:|---|---:|---:|---:|---:|
| 32 | hopper | +12.35% | 0.80× | 1/8 | 3.60 pp, 0.21× |
| 32 | treehopper | +28.62% | 0.11× | 0/8 | 4.03 pp, 0.03× |
| 64 | hopper | +6.46% | 0.84× | 1/8 | 6.90 pp, 0.15× |
| 64 | treehopper | +18.21% | 0.11× | 0/8 | 5.33 pp, 0.02× |
| 128 | hopper | +1.03% | 0.89× | 1/8 | 7.98 pp, 0.09× |
| 128 | treehopper | +11.63% | 0.12× | 0/8 | 7.30 pp, 0.01× |

Averages weight embeddings equally. Improvement is positive when AM has smaller Hausdorff distance. Speedup is baseline time divided by AM time. Dominance requires neither metric to be worse and at least one to be better, using split means per panel.

## Pareto settings and CLUSTERFUCKS comparisons

- **Fixed radius, centers and time** — Muraro pancreas (d=0.03), PBMC3k · UMAP (d=0.06), PBMC3k · UMAP (d=0.12).
- **Matched budget, Hausdorff and time** — Enteroendocrine (budget=128), CellBench five-line (budget=32), CellBench five-line (budget=128), Muraro pancreas (budget=32), PBMC3k · UMAP (budget=64).

The paired CSVs show per-split differences and per-panel standard deviations. am_pareto_settings.csv lists the CLUSTERFUCKS variants AM beats at each setting.
