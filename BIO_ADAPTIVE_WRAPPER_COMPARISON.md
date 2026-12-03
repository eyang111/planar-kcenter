# Adaptive radius search versus the optimized coarse wrapper

Adaptive search produces much larger native covers at the same final budget. The effect on quality depends on the method. W improves on both metrics overall, with a larger geometric change. AM-bio gains native centers while its final macro recall falls. The geometric and biological rankings still differ, and the additional radius search changes the runtime tradeoff.

[Adaptive matched-budget PDF](paper_plots/bio/adaptive_matched_budget.pdf) · [Adaptive aggregate Pareto PDF](paper_plots/bio/adaptive_pareto_aggregate.pdf)

## Results by algorithm and budget

The [complete comparison table](results/bio_main/adaptive_panel_comparison/by_algorithm_budget.csv) has one row per algorithm and budget. It reports both wrappers and adaptive-minus-optimized differences for macro recall, accuracy, Hausdorff distance, two-rarest-type preservation, Gini, and construction time. It also includes native count and fraction, Gonzalez top-up count, the fraction reaching exactly the budget without top-up, and native and final population representation. Recall, accuracy, preservation, and fractions are on a 0–1 scale. Construction time is in milliseconds.

[Split-level results](results/bio_main/adaptive_panel_comparison/verified_runs.csv) · [Embedding–budget means](results/bio_main/adaptive_panel_comparison/setting_means.csv) · [Paired comparisons with Hopper, Treehopper, and scValue](results/bio_main/adaptive_panel_comparison/baseline_comparisons.csv) · [Coverage–recall rank correlations](results/bio_main/adaptive_panel_comparison/coverage_recall_correlations.csv)

The figures use the same seven displayed methods as the current optimized matched-budget and Pareto figures. The tables include all eleven benchmarked methods, including centroid-best4, which leads on both aggregate recall and Hausdorff distance under adaptive search.

## How much did Gonzalez contribute?

| Mean over the eight radius methods | Optimized | Adaptive |
|---|---:|---:|
| Native representatives per sketch | 42.49 | 69.93 |
| Native fraction | 59.73% | 93.68% |
| Gonzalez representatives per sketch | 32.18 | 4.73 |
| Sketches reaching exactly the budget without top-up | 1.25% | 13.23% |
| Additional populations represented after top-up | 1.43 | 0.14 |
| Macro recall gained after top-up | 4.26 pp | 0.30 pp |
| Hausdorff distance reduced after top-up | 0.02787 | 0.00085 |
| Construction time (ms) | 7.85 | 13.42 |

There are 960 radius-method sketches per wrapper. Adaptive search sharply reduces the amount of work done by Gonzalez, although most sketches still receive some top-up. The larger native prefixes recover much of the coverage and recall that Gonzalez supplied in the coarse-wrapper runs.

## Geometry, recall, and representation

**W improves more clearly on coverage.** Its mean Hausdorff distance falls from 0.05735 to 0.05205 (9.2%), and mean macro recall rises from 72.58% to 73.22%. W improves geometrically in 19 of 24 embedding–budget settings, including nine that see no recall improvement. At 128 centers, mean distance falls from 0.03555 to 0.03407 while mean recall falls by 0.15 percentage points. Across the 24 settings, the Spearman correlation between W's coverage and recall improvements is 0.018. W averages 4.81 top-up centers under adaptive search, down from 33.18.

**AM-bio still represents the most populations on average.** Its native prefix represents 13.94 populations, up from 12.09, and Gonzalez adds 0.05 instead of 1.94. The completed adaptive sketch represents 13.99 populations, slightly below its own coarse-wrapper mean of 14.03 and close to adaptive L at 13.98. AM-bio retains an advantage in total populations represented over Hopper, Treehopper, and scValue. On the two-rarest-type metric, adaptive AM-bio reaches 69.58%, behind L (70.42%) and centroid-best4 (70.00%). Its macro recall falls from 74.43% to 73.58%, with the largest decrease at 32 centers.

**The rankings remain weakly related.** On the 23 embedding–budget settings where both wrappers have a defined Spearman correlation between lower Hausdorff distance and higher recall, the mean correlation moves from +0.067 to −0.001 across all eleven algorithms. Among the eight radius methods it moves from +0.055 to −0.045. The coarse-wrapper recall values are tied across methods at CellBench 32, so that setting is excluded from both paired means. Adaptive search does not produce a consistent reversal or make geometric rank a reliable proxy for recall.

## Quality and construction time against the baselines

- **Hopper.** Adaptive AM-bio averages 5.27 ms versus Hopper's 5.43 ms, with lower Hausdorff distance and 0.65 percentage points more recall. It beats Hopper on all three metrics in 5 of 24 settings, down from 15 under the optimized wrapper. Adaptive L beats Hopper on all three in 12 settings. W has lower mean distance and 0.28 points more recall, but takes 14.24 ms.
- **Treehopper.** All eight adaptive radius methods have lower mean Hausdorff distance and higher mean recall. Treehopper averages 0.79 ms, and none of the eight wins on coverage, recall, and time simultaneously in any setting.
- **scValue.** All eight adaptive radius methods have lower mean Hausdorff distance, higher mean recall, and lower mean construction time. scValue averages 410.42 ms. Those are aggregate advantages. AM-bio beats scValue on all three metrics simultaneously in 7 of 24 settings, and W does so in 8.

## Protocol and checks

The comparison uses CellBench, SCAtlasHCL, Muraro pancreas, MacParland liver, PBMC3k UMAP, PBMC3k t-SNE, Zheng68k t-SNE, and Tabula Sapiens bone marrow. Each wrapper has 1,320 records across 11 algorithms, three budgets (32, 64, 128), and five matched stratified splits per embedding. Each algorithm–budget row averages splits within an embedding and then weights all eight embeddings equally. Overall comparisons also weight the three budgets equally.

The optimized wrapper uses the configured radius grid (0.03, 0.06, 0.12). The adaptive wrapper starts at 0.06, brackets the budget by halving or doubling, and takes up to three geometric bisection steps. Both apply incremental Gonzalez top-up if the native cover falls short. Hopper, Treehopper, and scValue select a fixed-size sketch directly and share identical records between conditions. Their native fraction is 100% by construction.

The benchmark used the same Apple arm64 host and one C++ binary built with Apple Clang 17 at `-O2`. Every runtime is the median of five constructions after one warm-up. The two C++ wrapper measurements alternate order across splits, methods, and budgets. The timer covers radius search, native construction, and incremental top-up. Evaluation and verification occur outside it. The unchanged scValue baseline was timed separately with the existing Python driver and used in both conditions. Use the fresh optimized times in this comparison for runtime ratios against the adaptive wrapper.

The re-exported normalized coordinates and train/test indices matched the archived exports byte-for-byte. Every sketch was checked for exactly (k) distinct cells and membership in its training split. The optimized replay was checked against the published ordered sketches, native counts, and all five quality metrics. For radius methods, the construction callback receives training coordinates, the radius or budget, and deterministic seed or workspace state. It does not receive labels or held-out metrics. Labels determine the saved stratified splits and score the results. The label-informed scValue baseline also receives training labels by design.

The native-prefix analysis evaluates the first `native_k` representatives of each realized sketch. Its change after top-up shows the measured contribution of adding those representatives to that prefix. The prefix often has fewer than (k) centers, and changing wrappers can also change the radius and native centers. These contrasts do not isolate a same-size causal effect of Gonzalez.

The historical audit found saved adaptive results for 1,080 of the 1,200 geometric algorithm–split–budget combinations. Those results reproduce the ordered sketches. The 120 gaps were centroid-best4, W11, W-best4, and Treehopper on SCAtlasHCL and MacParland. Some saved rows appear in more than one source. Their timing batches were separate from the optimized campaign, so the runtime tables use the new measurements. One shared measurement per fixed-size method and setting supplies both wrappers. [Historical adaptive audit](results/bio_main/adaptive_panel_comparison/historical_adaptive_checks.csv)

## Reproduction

The [paired configuration](results/bio_main/adaptive_panel_comparison/config.json) fixes the selected inputs and timing settings. Compile the suite from the repository root, then run the C++ and scValue commands sequentially. Replace `/path/to/scvalue-source` with the official checkout at commit `bcb4f13dc7d030cb44e52d136d866200af47c18e`. Use a fresh working directory for a new timing campaign because the scValue driver resumes existing CSVs.

```sh
project_dir="$PWD"
work_dir="$(mktemp -d)"
cp results/bio_main/adaptive_panel_comparison/config.json "$work_dir/config.json"
g++ -O2 -std=c++17 -I/opt/homebrew/include suite.cpp algorithms.cpp -o "$work_dir/suite"
(
  cd "$work_dir"
  ./suite bio-adaptive-comparison "$project_dir/saved_inputs/bio" .
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$project_dir/.venv/bin/python" \
    "$project_dir/bio_scvalue.py" "$project_dir/saved_inputs/bio" \
    --source /path/to/scvalue-source --out scvalue
)
```

To regenerate the tables and figures from the archived measurements, run `.venv/bin/python report_bio_adaptive_comparison.py` at the repository root.
