# Planar AM offset and fallback ablations

The final geometric method is offset d with the backward scan. The final biological method is offset 2d/3 with fallback to the pivot. Files here retain their experimental labels and belong to the ablation.

- `previous/` retains the old planar AM rows and family statistics by source path, with the complete original wide-format tables.
- `left-half/`, `fallback-causes/`, and `pivot-check/` contain the targeted diagnostics.
- `backward-scan-d-quick/`, `backward-scan-d-full/`, and `backward-scan-two-thirds/` contain the scan runs. The complete paired 2×2 comparison is in [paired_comparisons.csv](backward-scan-two-thirds/paired_comparisons.csv), with means and ranking in [summary.txt](backward-scan-two-thirds/summary.txt).
- `placements/` retains the ablation center selections. `offset_runner.py.txt` preserves the historical runner.
