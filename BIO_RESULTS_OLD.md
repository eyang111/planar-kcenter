# Biological Sketching Results

For the geometric experiments, see [RESULTS.md](RESULTS.md). The original comparisons come first, followed by the complete benchmark.

### Single-cell cell-type preservation

So far, we have primarily evaluated the CLUSTERFUCKS based on geometric coverage and runtime. However, does better geometric coverage actually translate into better biological prediction?

We proved the asymptotic optimality of CLUSTERFUCKS-AM on separated uniform disks using an offset of $d$ (Theorems 2 and 4). However, after benchmarking offsets of $d$ and $2d/3$, I found that biology does not give a shit about my proof. The $2d/3$ offset achieved higher mean macro recall under both fallback rules. We therefore use CLUSTERFUCKS-AM-bio, which uses an offset of $2d/3$ and falls back to the leftmost uncovered point, for our biological comparisons.

We select centers from 80% of the cells without using cell-type labels and predict the labels of the remaining 20% using 1-NN classification.

**PBMC3k UMAP.** At $d=0.06$, CLUSTERFUCKS-W and centroid use approximately 38 centers, compared to 55 for Hopper, while achieving comparable macro recall. CLUSTERFUCKS-AM-bio uses 47.3 centers and achieves 93.2% macro recall, preserving both rarest cell types on all 20 splits.

Interestingly, uniformly sampling 40 cells from the same dataset achieves only 74.6% macro recall and fails to preserve megakaryocytes and dendritic cells in 78% and 56% of splits, respectively. Thus, even at comparable sketch sizes, geometric selection preserves considerably more cell-type information than uniform sampling.

**Zheng68k t-SNE.** We observe a similar reduction in center count on the larger Zheng68k dataset, although the differences in macro recall are much smaller. At $d=0.03$, centroid uses 318.3 centers and achieves 49.5% macro recall, compared to Hopper's 418.8 centers and 48.7% recall. W uses even fewer centers (313.5), but its recall drops to 45.5%.

At matched sketch budgets, the geometric algorithms achieve similar macro recall, while centroid and W generally achieve smaller covering radii. Hopper is still more reliable at preserving rare cell types at very small sketch budgets.

![Single-cell geometric sketching](results/plots/bio_sketching.png)

![PBMC 3k UMAP centers at d = 0.06](results/plots/bio_umap.png)

These experiments raise an interesting question: if the CLUSTERFUCKS can cover the same dataset with fewer representatives, can they make better use of the representatives when we give all algorithms the same sketch budget?

[Sketching results](results/bio_sketch.csv) · [Per-type results](results/bio_types.csv) · [Matched k = 8 comparison](results/bio_k8.csv) · [UMAP centers](results/bio_umap_centers.csv)

### Comparison with Hopper at fixed sketch budgets

Hopper is a particularly interesting baseline because it was designed specifically for geometric sketching of single-cell data. In a recent benchmark of seven sketching methods across 16 single-cell datasets, Hopper ranked first in Hausdorff distance, with an average rank of 1.3 (Huang et al., 2025). [Huang et al., Table 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC12165832/)

We compare the algorithms at fixed sketch budgets of $k=32,64,128$ across eight planar single-cell embeddings. Since the CLUSTERFUCKS were originally designed to minimize the number of centers at a fixed radius $d$, we search for a suitable radius and use farthest-first selection to fill any remaining sketch capacity.

Interestingly, CLUSTERFUCKS-L, one of our simplest algorithms, performs particularly well against Hopper. On average, L reduces Hausdorff distance by 5.73% while running 2.28× as fast. CLUSTERFUCKS-AM-bio achieves a 4.48% reduction in Hausdorff distance and a 1.42× speedup. L and CLUSTERFUCKS-AM-bio Pareto-dominate Hopper on Hausdorff distance and runtime in 20/24 and 19/24 settings, respectively.

Treehopper is considerably harder to beat on runtime. Although CLUSTERFUCKS-AM-bio reduces Hausdorff distance by 17.69% on average compared to Treehopper, Treehopper is faster in every setting.

In conclusion, not only did the baselines get clusterfucked, but so did the state of the art.

The runtime improvements over Hopper were also observed in a separate timing batch, with speedups of 2.43× for L and 1.46× for CLUSTERFUCKS-AM-bio. All relative improvements are averaged equally across the 24 embedding–budget settings.

[Full fixed-budget analysis](results/bio_panel/wrapper/wrapper_algorithm_analysis.md) · [Saved versus rerun comparisons](results/bio_panel/scvalue/rerun/rerun_historical_claims.csv)

#### Hausdorff–runtime Pareto frontiers

The three figures below compare the optimized heuristics, native fixed-budget Hopper and Treehopper, and label-informed scValue at `k = 32, 64, 128`. Each point averages five splits for one embedding. Runtime measurements come from separate batches.

![Hausdorff distance versus sketch construction runtime at k = 32](results/bio_panel/scvalue/rerun/optimized_hausdorff_distance_runtime_k32.png)

[Vector PDF for k = 32](results/bio_panel/scvalue/rerun/optimized_hausdorff_distance_runtime_k32.pdf)

![Hausdorff distance versus sketch construction runtime at k = 64](results/bio_panel/scvalue/rerun/optimized_hausdorff_distance_runtime_k64.png)

[Vector PDF for k = 64](results/bio_panel/scvalue/rerun/optimized_hausdorff_distance_runtime_k64.pdf)

![Hausdorff distance versus sketch construction runtime at k = 128](results/bio_panel/scvalue/rerun/optimized_hausdorff_distance_runtime_k128.png)

[Vector PDF for k = 128](results/bio_panel/scvalue/rerun/optimized_hausdorff_distance_runtime_k128.pdf)

### Biological performance across eight single-cell embeddings

Across eight planar single-cell embeddings, we select sketch representatives from the training cells in five stratified 80/20 splits and predict held-out cell types by nearest-neighbor label transfer. We compare three input radii (`d = 0.03, 0.06, 0.12`) and three matched sketch budgets (`k = 32, 64, 128`). Hausdorff distance measures coverage of the full normalized embedding. [Panel results](results/bio_panel/am_summary.md)

#### Fixed-radius label transfer, center count, and runtime

As the input radius increases from `d = 0.03` to `0.12`, CLUSTERFUCKS-AM-bio goes from 187.90 to 16.60 centers on average, and held-out macro recall falls from 70.22% to 63.55%. At `d = 0.06`, it uses fewer centers than Hopper on seven of eight embeddings, with a 10.05% mean reduction, a 3.17× speedup, and 1.16 percentage points higher recall. L uses 17.03% fewer centers than Hopper and is 4.55× faster. Centroid uses 28.80% fewer centers and is 2.96× faster. Treehopper is 6.53× faster than Hopper and uses 33.99% more centers. Relative improvements weight embeddings equally. [Fixed-radius measurements](results/bio_panel/scvalue/rerun/evaluated_runs.csv)

The label-transfer figure shows the radius-based methods at their observed sketch sizes and scValue at its tested budgets. The input-radius figures compare methods that accept a radius.

![Macro recall versus mean center count, including fixed-budget scValue](results/bio_panel/scvalue/rerun/fixed_radius_and_scvalue_macro_recall.png)

![Mean center count versus input radius](results/bio_panel/scvalue/rerun/centers_vs_input_radius.png)

![Relative center count versus construction runtime at d = 0.06](results/bio_panel/scvalue/rerun/quality_runtime_pareto.png)

[Vector PDFs for macro recall](results/bio_panel/scvalue/rerun/fixed_radius_and_scvalue_macro_recall.pdf) · [Center count](results/bio_panel/scvalue/rerun/centers_vs_input_radius.pdf) · [Runtime](results/bio_panel/scvalue/rerun/quality_runtime_pareto.pdf)

#### Matched-budget label transfer and geometric coverage

The coarse and optimized wrappers produce identical ordered representatives across all 1,200 matched-budget runs, so their biological and geometric results are identical, although their runtimes differ.

Among the label-free algorithms, CLUSTERFUCKS-AM-bio achieves the highest mean macro recall at all three budgets under these wrappers. At $k=32$, it reaches 66.07% compared with Hopper's 62.11%. By $k=128$, both round to 70.4%.

In conclusion, averaging held-out macro recall equally across all three budgets and eight embeddings, CLUSTERFUCKS-AM-bio fucks up the least (68.53%), while Treehopper fucks up the most (66.45%).

Under the adaptive wrapper, centroid-best4 achieves the highest label-free mean macro recall (68.26%), followed by W11 (68.06%) and CLUSTERFUCKS-AM-bio (67.89%).

![Macro recall versus matched sketch size, including scValue](results/bio_panel/scvalue/rerun/coarse_macro_recall_vs_k.png)

![Hausdorff distance versus matched sketch size, including scValue](results/bio_panel/scvalue/rerun/coarse_hausdorff_distance_vs_k.png)

[Vector PDFs for macro recall](results/bio_panel/scvalue/rerun/coarse_macro_recall_vs_k.pdf) · [Hausdorff distance](results/bio_panel/scvalue/rerun/coarse_hausdorff_distance_vs_k.pdf)

The earlier `k = 128` timing protocol is recorded in the original [run CSV](results/bio_panel/hausdorff_runtime_runs.csv) and [summary](results/bio_panel/hausdorff_runtime_summary.csv).

#### Label-informed scValue baseline

We evaluate Huang et al.'s scValue selector and the geometric methods on the same eight as-supplied embeddings and five saved stratified 80/20 splits. This adaptation gives scValue the normalized 2D training coordinates and cell-type labels. The geometric methods select from coordinates alone. Held-out cells and labels enter only at evaluation, although the embeddings themselves were made using the whole dataset. All 120 main and 80 small-budget scValue sketches contain exactly the requested number of distinct training representatives. [Rerun verification](results/bio_panel/scvalue/rerun/rerun_verification.csv) · [Implementation and reproducibility](README.md#label-informed-planar-scvalue-baseline)

Entries give **scValue / CLUSTERFUCKS-AM-bio / CLUSTERFUCKS-AM** with the optimized wrapper for radius-based methods. We average five splits per embedding, then weight the eight embeddings equally. Runtime averages per-split construction-time medians from separate batches.

| Budget | Macro recall | Accuracy | Hausdorff distance | Gini | Rare-type preservation | Construction (ms) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 32 | 66.32% / 66.07% / 63.47% | 78.08% / 76.85% / 74.97% | 0.2304 / 0.0774 / 0.0836 | 0.4332 / 0.4687 / 0.4840 | 51.25% / 61.25% / 58.75% | 470.61 / 4.66 / 4.01 |
| 64 | 70.01% / 69.11% / 67.78% | 79.85% / 78.82% / 78.54% | 0.1420 / 0.0512 / 0.0517 | 0.4364 / 0.4778 / 0.4893 | 63.75% / 68.75% / 66.25% | 468.92 / 5.57 / 4.80 |
| 128 | 71.21% / 70.41% / 69.97% | 80.09% / 80.07% / 79.86% | 0.1036 / 0.0361 / 0.0367 | 0.4332 / 0.5019 / 0.4947 | 67.50% / 72.50% / 73.75% | 473.05 / 6.64 / 5.68 |

- **Label transfer.** scValue leads mean macro recall at all three main budgets and averages 69.18% versus 68.53% for CLUSTERFUCKS-AM-bio, the highest-ranked label-free method. Centroid-best4 is the next label-free method at 67.96%. scValue beats CLUSTERFUCKS-AM-bio on 4, 4, and 6 of the eight embeddings at `k = 32, 64, 128`, with one tie at 32. It gains 7.62–9.20 percentage points on Enteroendocrine across budgets, while losing 7.70 points on PBMC3k UMAP at 32 and 7.74 points on Muraro at 128. In the adaptive comparison, centroid-best4 leads at 32 and scValue leads at 64 and 128.
- **Coverage and runtime.** scValue has the largest mean full-embedding Hausdorff distance at every main budget, 2.8–3.0× CLUSTERFUCKS-AM-bio by the ratio of means. Native Hopper, native Treehopper, and CLUSTERFUCKS-AM-bio each dominate scValue on Hausdorff distance and recorded construction time in all 24 optimized settings. scValue takes 71–101× as long as CLUSTERFUCKS-AM-bio by the ratio of budget means. Construction time includes AnnData preparation, random-forest training, out-of-bag scoring, and selection. The official multithreaded forest and the C++ methods ran in separate batches on the same machine.
- **Composition and rare types.** scValue has the lowest mean Gini at each main budget across the coarse, adaptive, and optimized comparisons. The underlying statistic uses zero counts for absent types. scValue preserves 60.83% of the two least abundant types per embedding on average, versus 67.50% for CLUSTERFUCKS-AM-bio and 68.75% for W-best4 in the optimized panel. scValue outright wins Gini in 14/24 optimized settings and ties for best rare-type preservation in 10/24, with zero outright rare-type wins.
- **Joint Pareto frontier.** On the three primary objectives in the optimized protocol, Treehopper is nondominated in 24/24 settings, L in 23/24, CLUSTERFUCKS-AM-bio in 13/24, and scValue in 10/24. scValue is on the Gini–runtime frontier in 14/24 settings and on the Hausdorff–runtime frontier in 0/24. [All frontier and dominance counts](results/bio_panel/scvalue/rerun/frontier_counts.csv) · [Pairwise dominance versus scValue](results/bio_panel/scvalue/rerun/dominance_counts.csv)
- **Very small budgets.** At `k = 8`, scValue reaches 53.10% macro recall versus 51.72% for CLUSTERFUCKS-AM-bio and 53.94% for L. At `k = 16`, CLUSTERFUCKS-AM-bio leads at 62.14% versus 61.27% for scValue and 61.44% for centroid-best4. scValue's accuracy exceeds CLUSTERFUCKS-AM-bio's by 11.06 and 3.32 percentage points, respectively, but scValue preserves 12.5% and 30.0% of the two rarest types versus 37.5% and 56.3% for CLUSTERFUCKS-AM-bio. [Small-budget recall](results/bio_panel/scvalue/rerun/small-coarse_macro_recall_vs_k.pdf) · [Small-budget rare-type preservation](results/bio_panel/scvalue/rerun/small-coarse_rare_preservation_vs_k.pdf)

![Gini coefficient versus matched sketch size](results/bio_panel/scvalue/rerun/coarse_gini_vs_k.png)

![Rare-type preservation versus matched sketch size](results/bio_panel/scvalue/rerun/coarse_rare_preservation_vs_k.png)

The rare-type preservation results suggest three distinct regimes. On easier datasets (CellBench, PBMC3k, and Enteroendocrine), most algorithms approach 100% preservation at moderate budgets. On PBMC3k UMAP at k = 32, CLUSTERFUCKS-L and CLUSTERFUCKS-AM-bio already represent both rarest types on every split, achieving 100% preservation versus 50% for scValue. On Enteroendocrine, both scValue and W-best4 achieve 100% at all three budgets.

On intermediate datasets, the CLUSTERFUCKS pull ahead. On both Zheng68k embeddings, scValue quadruples its sketch budget without improving rare-type preservation at all, remaining at 50%. Meanwhile, the best CLUSTERFUCKS variants reach 80% on UMAP, and L rises from 60% to 90% on t-SNE. On Muraro pancreas at k = 128, the best CLUSTERFUCKS variants reach 70%, compared to 40% for scValue.

On harder datasets, nearly everyone gets clusterfucked. On Tabula Sapiens bone marrow, scValue and CLUSTERFUCKS-AM-bio stay at 0%, while W-best4 reaches only 10% at k = 64 and 128. These results suggest that geometric sketching may be more effective at preserving rare cell types when they occupy distinct regions of the embedding rather than being intermingled with common populations, although this hypothesis remains to be tested. [Rare-type preservation vector PDF](results/bio_panel/scvalue/rerun/coarse_rare_preservation_vs_k.pdf)

![Spatial distribution of the two rarest cell types across the eight benchmark embeddings](results/bio_panel/scvalue/rerun/rare_type_embeddings.png)

The embeddings partly explain these results. In CellBench, both rare types form distinct clusters. In PBMC3k and Enteroendocrine, many rare cells form their own local groups, although some are scattered elsewhere. Across these easier datasets, 70–99% of a rare cell's ten nearest neighbors belong to the same type on average. In contrast, in bone marrow, neither of the two endothelial cells has a same-type neighbor among its ten nearest neighbors, and the seven fibroblasts average only 6%. In Muraro pancreas, the three epsilon cells occupy one small region, while the eight pancreatic endocrine cells are scattered across several regions.

Zheng68k is particularly interesting. CD34+ cells have 81–82% same-type neighbors in both embeddings, compared to only 2–3% for CD4+ T Helper2 cells. At k = 128, scValue preserves CD34+ on every split but fails to preserve T Helper2 on any split in either embedding. CLUSTERFUCKS-L also preserves CD34+ on every split, but manages to preserve T Helper2 on four t-SNE splits and two UMAP splits. This suggests that although geometric separation helps explain why some rare types are easier to preserve than others, the CLUSTERFUCKS are also capable of preserving rare types that are heavily intermingled with common populations.

Why are the CLUSTERFUCKS so good at preserving rare cell types without knowing anything about biology? Geometric separation may explain why geometric sketching works well in general, but it does not fully explain why the CLUSTERFUCKS outperform other geometric algorithms like Hopper. One possible explanation is that their center-placement strategies use the sketch budget more efficiently. As shown in our fixed-radius experiments, the CLUSTERFUCKS often need fewer centers than farthest-first to cover the same set of points. By using fewer representatives to cover large, common populations, they may have more of the budget left to represent smaller populations. The CLUSTERFUCKS are not explicitly looking for rare cells; they may simply be wasting fewer centers on common ones. [Embedding figure PDF](results/bio_panel/scvalue/rerun/rare_type_embeddings.pdf) · [Saved per-type results](results/bio_panel/scvalue/rerun/per_type.csv)

| Plot | Coarse wrapper | Adaptive wrapper | Optimized wrapper |
| --- | --- | --- | --- |
| Hausdorff–runtime | [32](results/bio_panel/scvalue/rerun/coarse_hausdorff_distance_runtime_k32.pdf) · [64](results/bio_panel/scvalue/rerun/coarse_hausdorff_distance_runtime_k64.pdf) · [128](results/bio_panel/scvalue/rerun/coarse_hausdorff_distance_runtime_k128.pdf) | [32](results/bio_panel/scvalue/rerun/adaptive_hausdorff_distance_runtime_k32.pdf) · [64](results/bio_panel/scvalue/rerun/adaptive_hausdorff_distance_runtime_k64.pdf) · [128](results/bio_panel/scvalue/rerun/adaptive_hausdorff_distance_runtime_k128.pdf) | [32](results/bio_panel/scvalue/rerun/optimized_hausdorff_distance_runtime_k32.pdf) · [64](results/bio_panel/scvalue/rerun/optimized_hausdorff_distance_runtime_k64.pdf) · [128](results/bio_panel/scvalue/rerun/optimized_hausdorff_distance_runtime_k128.pdf) |
| Gini–runtime | [32](results/bio_panel/scvalue/rerun/coarse_gini_runtime_k32.pdf) · [64](results/bio_panel/scvalue/rerun/coarse_gini_runtime_k64.pdf) · [128](results/bio_panel/scvalue/rerun/coarse_gini_runtime_k128.pdf) | [32](results/bio_panel/scvalue/rerun/adaptive_gini_runtime_k32.pdf) · [64](results/bio_panel/scvalue/rerun/adaptive_gini_runtime_k64.pdf) · [128](results/bio_panel/scvalue/rerun/adaptive_gini_runtime_k128.pdf) | [32](results/bio_panel/scvalue/rerun/optimized_gini_runtime_k32.pdf) · [64](results/bio_panel/scvalue/rerun/optimized_gini_runtime_k64.pdf) · [128](results/bio_panel/scvalue/rerun/optimized_gini_runtime_k128.pdf) |
| Metrics versus budget | [Recall](results/bio_panel/scvalue/rerun/coarse_macro_recall_vs_k.pdf) · [Hausdorff](results/bio_panel/scvalue/rerun/coarse_hausdorff_distance_vs_k.pdf) · [Gini](results/bio_panel/scvalue/rerun/coarse_gini_vs_k.pdf) | [Recall](results/bio_panel/scvalue/rerun/adaptive_macro_recall_vs_k.pdf) · [Hausdorff](results/bio_panel/scvalue/rerun/adaptive_hausdorff_distance_vs_k.pdf) · [Gini](results/bio_panel/scvalue/rerun/adaptive_gini_vs_k.pdf) · [Rare types](results/bio_panel/scvalue/rerun/adaptive_rare_preservation_vs_k.pdf) | [Recall](results/bio_panel/scvalue/rerun/optimized_macro_recall_vs_k.pdf) · [Hausdorff](results/bio_panel/scvalue/rerun/optimized_hausdorff_distance_vs_k.pdf) · [Gini](results/bio_panel/scvalue/rerun/optimized_gini_vs_k.pdf) · [Rare types](results/bio_panel/scvalue/rerun/optimized_rare_preservation_vs_k.pdf) |

The fixed-radius comparison plots each geometric method at the mean center count achieved at each input radius and scValue at its tested budgets. The paired table includes all 92 exact-size coincidences, matched within each split. scValue has no point on the input-radius or fixed-radius runtime frontier plots. [Recall versus center count](results/bio_panel/scvalue/rerun/fixed_radius_and_scvalue_macro_recall.pdf) · [Hausdorff distance versus center count](results/bio_panel/scvalue/rerun/fixed_radius_and_scvalue_hausdorff_distance.pdf) · [Exact-size comparisons](results/bio_panel/scvalue/rerun/fixed_radius_exact_size_matches.csv)

[Method rankings by budget and overall](results/bio_panel/scvalue/rerun/rankings.csv) · [Per-embedding means and frontier membership](results/bio_panel/scvalue/rerun/per_embedding.csv) · [Paired split differences](results/bio_panel/scvalue/rerun/paired_splits.csv) · [Mean and SD of paired differences](results/bio_panel/scvalue/rerun/paired_summary.csv) · [Per-cell-type recall and counts](results/bio_panel/scvalue/rerun/per_type.csv)

#### Multi-objective single-cell analysis

We average the five saved splits within each of the 24 embedding–budget settings. A method dominates another if it is at least as good on every objective and strictly better on at least one. The primary objectives are lower Hausdorff distance, lower construction time, and higher held-out macro recall. The secondary objectives are lower Gini, higher preservation of the two rarest types, and higher accuracy. The table shows optimized-protocol frontier membership out of 24. We compute the coarse and adaptive protocols separately. [All protocol counts](results/bio_panel/scvalue/rerun/multiobjective/frontier_counts.csv) · [Per-setting results](results/bio_panel/scvalue/rerun/multiobjective/per_setting.csv)

| Algorithm | Hausdorff + time | Recall + time | Hausdorff + recall | Primary three | Gini + time | Rare types + time | All six |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| centroid | 10 | 6 | 13 | 16 | 2 | 1 | 17 |
| centroid-best4 | 1 | 3 | 8 | 7 | 0 | 0 | 13 |
| CLUSTERFUCKS-L | 23 | 13 | 10 | 23 | 11 | 7 | 23 |
| CLUSTERFUCKS-AM | 4 | 6 | 6 | 10 | 2 | 2 | 19 |
| CLUSTERFUCKS-AM-bio | 3 | 9 | 10 | 13 | 7 | 3 | 20 |
| CLUSTERFUCKS-W | 2 | 1 | 4 | 7 | 4 | 0 | 15 |
| CLUSTERFUCKS-W11 | 1 | 2 | 4 | 7 | 5 | 2 | 17 |
| CLUSTERFUCKS-W-best4 | 3 | 3 | 6 | 6 | 3 | 0 | 14 |
| hopper | 2 | 1 | 2 | 4 | 3 | 0 | 13 |
| treehopper | 24 | 24 | 3 | 24 | 24 | 24 | 24 |
| scValue | 0 | 10 | 10 | 10 | 14 | 0 | 16 |

On the three primary objectives, Treehopper is on the frontier in 24/24 settings, CLUSTERFUCKS-L in 23/24, centroid in 16/24, and CLUSTERFUCKS-AM-bio in 13/24. At least one CLUSTERFUCKS variant dominates native Hopper in 20/24 settings and scValue in 12/24. Individually, CLUSTERFUCKS-AM-bio dominates them in 15/24 and 10/24, and L in 11/24 and 5/24. No method dominates Treehopper on all three. However, Treehopper's impressive Pareto frontier membership is largely attributable to how quickly it fucks up. Removing runtime from the three primary objectives reduces its frontier membership from 24/24 to 3/24. [Pairwise counts](results/bio_panel/scvalue/rerun/multiobjective/primary_dominance_counts.csv) · [Pairwise results by setting](results/bio_panel/scvalue/rerun/multiobjective/primary_dominance_by_setting.csv)

scValue gains 0.65 percentage points of mean recall over CLUSTERFUCKS-AM-bio (69.18% versus 68.53%) and 2.36 points over Hopper. Its mean construction time is 471 ms versus 5.62 ms for CLUSTERFUCKS-AM-bio and 6.39 ms for Hopper. By the ratio of means, scValue takes 83.7× as long and has 2.89× the Hausdorff distance of CLUSTERFUCKS-AM-bio. scValue uses the training cell-type labels for selection. The geometric methods use coordinates alone. The evaluation is limited to planar embeddings, so its results apply to this two-dimensional adaptation. [scValue comparisons by setting](results/bio_panel/scvalue/rerun/multiobjective/scvalue_tradeoffs.csv)

After subtracting the mean across methods within each embedding–budget setting, the optimized Pearson correlation is +0.091 between Hausdorff distance and macro recall and −0.135 between Gini and rare-type preservation. Among label-free methods, the correlations are −0.096 and −0.278, respectively. Better geometric coverage has little association with better label transfer in this panel, and lower Gini is only weakly associated with better rare-type preservation. Adding the three secondary metrics increases mean frontier size from 5.29 to 7.96 of 11 methods per setting. The three-objective frontier is more selective. [Correlations by protocol](results/bio_panel/scvalue/rerun/multiobjective/conditional_correlations.csv)

The tradeoff figure shows equal-weight means across 24 settings. Its lines connect frontiers of those displayed means. The heatmap counts frontiers computed separately within each setting.

![Primary tradeoffs across the 24 optimized settings](results/bio_panel/scvalue/rerun/multiobjective/primary_tradeoffs.png)

![Pareto frontier membership by method and objective combination](results/bio_panel/scvalue/rerun/multiobjective/frontier_membership.png)

[Tradeoffs vector PDF](results/bio_panel/scvalue/rerun/multiobjective/primary_tradeoffs.pdf) · [Frontier membership vector PDF](results/bio_panel/scvalue/rerun/multiobjective/frontier_membership.pdf)

#### Clusterfuck rates and severity

**Clusterfuck rate.** How frequently does an algorithm get clusterfucked?

Let $E$ be a finite, nonempty set of evaluation instances and $O$ a finite, nonempty set of objectives. Compare algorithms under the same instances, protocol, constraints, and objective definitions. Write $C\succ_{e,O}A$ if $C$ is at least as good as $A$ on every objective and strictly better on at least one. Exact ties contribute zero.

The individual **clusterfuck rate** is the fraction of instances on which $C$ dominates $A$.

$$
\mathrm{CF}_O(C,A;E)=\frac{1}{|E|}\sum_{e\in E}\mathbf{1}[C\succ_{e,O}A].
$$

For the CLUSTERFUCKS family $\mathcal C$, the **family-wise clusterfuck rate** counts an instance once if any variant dominates $A$.

$$
\mathrm{CF}_O(\mathcal C,A;E)=\frac{1}{|E|}\sum_{e\in E}\mathbf{1}[\exists\,C\in\mathcal C:\ C\succ_{e,O}A].
$$

For a single metric $m$, use $\mathrm{CF}_m=\mathrm{CF}_{\{m\}}$ for either rate. An algorithm is **unclusterfucked** if it is never dominated, **partially clusterfucked** if it is dominated on a proper nonempty subset, and **completely clusterfucked** if it is dominated on every instance.

**Clusterfuck severity.** How badly does an algorithm get clusterfucked?

CF counts wins equally. **Clusterfuck severity** measures their magnitude and records losses as well. Write $a=m(A,e)$ and $c=m(C,e)$ for the two measurements on instance $e$. For Hausdorff distance and runtime, use

$$
\mathrm{CS}_m(C,A;e)=\log_2\frac{a}{c},\qquad a,c>0.
$$

Zero represents a tie. Positive values mean $A$ gets clusterfucked. Negative values mean $C$ gets **reverse-clusterfucked**. Swapping the algorithms negates the severity. Each additional unit doubles the improvement factor. A severity of $+3$ means an eightfold improvement, and $-3$ means an eightfold disadvantage.

If both measurements are zero, the comparison is a tie with severity zero. If only $c$ is zero, severity is $+\infty$. If only $a$ is zero, severity is $-\infty$.

For bounded metrics, use signed absolute differences on a 0–100 scale:

$$
\mathrm{CS}_m(C,A;e)=
\begin{cases}
100(a-c), & m=\text{Gini},\\
100(c-a), & m=\text{macro recall, rare-type preservation, or accuracy}.
\end{cases}
$$

The units are Gini points for Gini and percentage points for the other three metrics.

**Aggregating clusterfuck severity.** How severe is the clusterfucking across evaluation instances?

The **unconditional mean** includes wins, ties, and losses.

$$
\overline{\mathrm{CS}}_m(C,A;E)=\frac{1}{|E|}\sum_{e\in E}\mathrm{CS}_m(C,A;e).
$$

For logarithmic severity, $2^{\overline{\mathrm{CS}}_m}$ is the geometric mean improvement factor. A zero–zero tie contributes a factor of 1 by convention.

Let $E^+=\{e\in E:\mathrm{CS}_m(C,A;e)>0\}$. The **conditional mean** measures severity on wins.

$$
\overline{\mathrm{CS}}_m^+(C,A;E)=\frac{1}{|E^+|}\sum_{e\in E^+}\mathrm{CS}_m(C,A;e).
$$

The conditional mean is undefined when $E^+$ is empty. A mean with infinite values of one sign takes that infinity. A mean containing both signs of infinity is undefined and flagged. No saved Hausdorff or runtime measurement is zero.

**Family-wise severity** selects the best variant on each instance and metric.

$$
\mathrm{CS}_m(\mathcal C,A;e)=\max_{C\in\mathcal C}\mathrm{CS}_m(C,A;e).
$$

Apply the same unconditional and conditional means to these maxima. Both family-wise statistics are retrospective best-of-family measurements. The contributing variant can change by instance and, for severity, by metric.

**Optimized planar benchmark.** We compare unrounded five-split means in 24 embedding–budget settings. The rates and severities are empirical and carry no claim of statistical significance or mathematical novelty.

- CLUSTERFUCKS-AM-bio completely clusterfucks scValue on Hausdorff distance and runtime in 24/24 settings. With recall included, CLUSTERFUCKS-AM-bio clusterfucks scValue in 10/24 and Hopper in 15/24. The family beats Hopper on each primary pair in 22/24 settings and on all three jointly in 20/24. Treehopper stays unclusterfucked whenever runtime is included, but the family beats it in 20/24 settings on Hausdorff distance and recall alone.
- The family wins on Hausdorff distance in all 24 settings against both Hopper and scValue. The geometric mean improvement factors are 1.09× and 2.97×, respectively. The same frequency can hide very different severity.
- CLUSTERFUCKS-L leads the family in geometric coverage and runtime, CLUSTERFUCKS-AM-bio in macro recall and accuracy, and CLUSTERFUCKS-W-best4 in rare-type preservation. Treehopper reverse-clusterfucks even the fastest family variant on runtime in all 24 settings, with a 2.71× geometric mean speedup. scValue reverse-clusterfucks CLUSTERFUCKS-AM-bio by 4.85 Gini points and 0.65 recall points on average. CLUSTERFUCKS-AM-bio's geometric mean improvement factors against scValue are 2.85× on Hausdorff distance and 190.85× on recorded runtime. The latter averages paired log severities. The 83.7× above is the ratio of arithmetic mean runtimes.

![Family-wise clusterfuck rates for the optimized protocol](results/bio_panel/scvalue/rerun/multiobjective/familywise_clusterfuck_rates.png)

![Clusterfuck severity by comparator and metric](results/bio_panel/scvalue/rerun/multiobjective/clusterfuck_severity.png)

[Supplementary tables](results/bio_panel/scvalue/rerun/multiobjective/clusterfuck_supplement.md) · [CF rates CSV](results/bio_panel/scvalue/rerun/multiobjective/clusterfuck_rates.csv) · [Metric-specific CF and CS CSV](results/bio_panel/scvalue/rerun/multiobjective/clusterfuck_metric_summary.csv) · [Setting-level severity CSV](results/bio_panel/scvalue/rerun/multiobjective/clusterfuck_severity_by_setting.csv) · [Rate vector PDF](results/bio_panel/scvalue/rerun/multiobjective/familywise_clusterfuck_rates.pdf) · [Severity vector PDF](results/bio_panel/scvalue/rerun/multiobjective/clusterfuck_severity.pdf)

### SCAtlasHCL — compact human cell-line populations

We added the authors' published 2D RNA UMAP from the SCAtlasHCL viewer for 23,089 cells from 42 human cell lines. These are the portal coordinates for the cohort shown in Figure 1c. We merge the two runs each for Caco-2, SCC-4, and MDA-MB-231, which the portal lists separately. This cohort uses the same fixed radii and five stratified 80/20 splits as the planar benchmark, with extra budgets of 8, 16, and 42. The UMAP is transductive. The geometric methods use coordinates alone, while scValue gets the training cell-line labels. We report this cohort separately from the eight-embedding aggregates. [Zhu et al. (2023), Figure 1](https://www.nature.com/articles/s41467-023-43991-9#Fig1) · [Original RNA viewer](https://db.cngb.org/cdcp/scatlashcl/sc_rna)

**Does it look like separated disks?** Locally, yes. On average, 99.54% of a cell's ten nearest neighbors belong to its own line. The full populations are messier. The median minimum gap to another line is 0.00075 after the usual unit-span normalization, and six lines share at least one published coordinate with another line. At `d = 0.06`, only eight lines both fit in one input-centered ball of radius $d$ and have no point of another line within $d$ of any of their cells. The visual clusters make this an interesting empirical comparison, while Theorem 4 requires stronger separation. [Per-line geometry](results/scatlashcl/cell_line_geometry.csv)

**Fixed-radius covering.** CLUSTERFUCKS-AM uses 100, 52, and 35 centers at `d = 0.03, 0.06, 0.12`, versus 133, 62, and 34 for Gonzalez. AM has a clear advantage at the two tighter radii, while W uses fewer centers at every radius (80, 42, and 27). The rankings depend on the radius even on this visually clustered input. [Geometric runs](results/scatlashcl/geometry.csv)

**Matched-budget macro recall.** The table uses the optimized coarse radius schedule and native fixed-budget baselines. Entries are means across the five splits.

| Method | `k = 8` | `k = 16` | `k = 32` | `k = 42` | `k = 64` | `k = 128` |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| CLUSTERFUCKS-AM | 19.03% | 37.57% | 74.28% | 95.55% | 97.84% | 98.00% |
| CLUSTERFUCKS-AM-bio | 18.96% | 37.23% | 71.49% | 95.41% | 97.90% | 98.21% |
| CLUSTERFUCKS-L | 19.04% | 37.81% | 73.51% | 94.09% | 98.74% | 98.66% |
| centroid | 19.04% | 37.31% | 72.81% | 94.08% | 99.02% | 98.74% |
| Hopper | 19.00% | 37.20% | 72.06% | 92.35% | 97.21% | 98.15% |
| Treehopper | 18.92% | 33.04% | 61.34% | 78.15% | 97.87% | 98.22% |
| scValue | 19.04% | 33.80% | 54.74% | 61.24% | 76.40% | 92.49% |
| uniform-sample | 17.35% | 29.36% | 46.91% | 55.88% | 70.61% | 86.49% |

With one label per representative, macro recall cannot exceed $k/42$ for $k<42$. At `k = 8`, both AM variants, Hopper, and scValue are already near the 19.05% ceiling. AM's advantage is clearer at `k = 32`. The geometric variant leads the optimized comparison at **74.28%**, ahead of L (73.51%) and Hopper (72.06%), with four wins over Hopper in five splits. However, its cover contributes only seven native centers on average. At `k = 8,16` it contributes one native center on every split, with Gonzalez top-up supplying the rest. That makes the smallest-budget result hard to attribute to AM's center placement.

At `k = 32`, both the recall leader and how much of its sketch comes from the native cover depend on the wrapper. [Matched and fixed-radius runs](results/scatlashcl/bio_runs.csv) · [All summary metrics](results/scatlashcl/bio_summary.csv)

#### Adaptive integer-budget sweep

We use adaptive radius search for the five radius-based methods and native fixed-budget Hopper at every integer budget from `k = 8` to `42`, on the same five stratified splits. All 1,050 sketches contain exactly $k$ distinct training representatives. Each point averages the five splits. Normalized recall divides by $\min(1,k/42)$, and native fraction is the share of representatives selected before Gonzalez top-up. Runtime is the mean of five per-split medians, each over five timed constructions after a warm-up. The original cohort (`k = 8, 16, 32, 42`), adaptive pilot (`k = 24, 36, 40`), and remaining 28 budgets were timed in separate batches. The runtime panel marks the batches separately.

![SCAtlasHCL adaptive budget sweep for recall, normalized recall, cell lines represented, native fraction, Hausdorff distance, and runtime](results/scatlashcl/adaptive_sweep_metrics.png)

[Vector PDF](results/scatlashcl/adaptive_sweep_metrics.pdf) · [Per-budget means and split SDs](results/scatlashcl/adaptive_sweep_summary.csv) · [Per-split runs and timing batches](results/scatlashcl/adaptive_sweep_runs.csv)

The paper figure shows the requested ten budgets (`k = 8, 12, 16, 20, 24, 28, 32, 36, 40, 42`). Its runtime panel shades the separate timing batches. The tables and comparisons below use all 35 budgets.

![SCAtlasHCL paper figure with normalized recall, Hausdorff distance, and construction runtime](results/scatlashcl/adaptive_sweep_paper.png)

[Paper figure PDF](results/scatlashcl/adaptive_sweep_paper.pdf)

| Method | Mean macro recall | Recall wins / 35 | Lowest Hausdorff / 35 |
| --- | ---: | ---: | ---: |
| CLUSTERFUCKS-AM-bio | 58.16% | 15 | 0 |
| CLUSTERFUCKS-L | 57.63% | 8 | 0 |
| centroid | 56.77% | 10 | 11 |
| Hopper | 56.69% | 1 | 0 |
| CLUSTERFUCKS-AM | 55.35% | 0 | 0 |
| CLUSTERFUCKS-W | 53.95% | 1 | 24 |

Each budget gets equal weight. Wins use the unrounded five-split means, with no ties for first. CLUSTERFUCKS-AM-bio leads at every budget from **32 through 41**, and beats Hopper on mean recall at every budget from **22 through 42**. At `k = 32` it reaches 75.13% recall (98.61% of the ceiling), with 32 lines represented and 32 native centers on all five splits. W takes the recall lead at `k = 42` (95.88% versus 95.09% for CLUSTERFUCKS-AM-bio), represents 41 lines on average, and uses all 42 native centers on every split.

The recall and Hausdorff winners differ at **28 of 35** budgets. At `k = 32`, W has the lowest Hausdorff distance (0.10919 versus 0.13589 for CLUSTERFUCKS-AM-bio) and the lowest recall (67.88% versus 75.13%). L also has a smaller Hausdorff distance (0.12358) and nearly matches CLUSTERFUCKS-AM-bio's recall (74.75%). Even on this locally well-separated embedding, putting every cell near a representative and putting it near a representative of its own line can favor different sketches.

In the new timing batch, at `k = 41` CLUSTERFUCKS-AM-bio takes 4.18 ms versus 5.99 ms for Hopper and 3.00 ms for L. That comparison uses a single budget within a single batch.

![Paired SCAtlasHCL macro recall differences between CLUSTERFUCKS-AM-bio and Hopper, default AM, and W](results/scatlashcl/adaptive_sweep_recall_advantage.png)

[Vector PDF](results/scatlashcl/adaptive_sweep_recall_advantage.pdf) · [Paired per-split differences](results/scatlashcl/adaptive_sweep_paired.csv)

| CLUSTERFUCKS-AM-bio vs. | Mean difference (pp) | Mean within-budget split SD (pp) | All paired wins / ties / losses | Fully native paired wins / ties / losses | Fully native mean difference (pp) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Hopper | +1.47 | 1.89 | 114 / 1 / 60 | 42 / 1 / 24 | +1.52 |
| CLUSTERFUCKS-AM | +2.81 | 1.47 | 151 / 0 / 24 | 23 / 0 / 10 | +2.25 |
| CLUSTERFUCKS-W | +4.21 | 1.49 | 160 / 0 / 15 | 30 / 0 / 3 | +3.86 |
| CLUSTERFUCKS-L | +0.53 | 0.73 | 94 / 0 / 81 | 15 / 0 / 15 | +0.22 |
| centroid | +1.39 | 1.00 | 112 / 0 / 63 | 31 / 0 / 6 | +1.74 |

The paired gaps are in percentage points. The shaded bands show one sample SD across splits at each budget. Hopper is the most variable comparison. At `k = 32`, the five gaps range from −0.56 to +4.18 points, and Hopper wins one split. At `k = 41`, CLUSTERFUCKS-AM-bio wins all five, with gaps from +0.14 to +6.68 points. Averaged over the full sweep separately for each saved split, the Hopper gap ranges from −0.85 to +2.55 points.

For the native-only comparison, we keep a budget–split pair only when both methods use all $k$ native representatives. The means weight each eligible pair equally. CLUSTERFUCKS-AM-bio's mean advantage stays positive against each comparator, though the smallest gap is against L, with 15 wins and 15 losses. Only one pair has all six methods fully native (`k = 14`, split 2 using zero-based split IDs), and L leads that pair (33.22% versus 32.98% for CLUSTERFUCKS-AM-bio). The native-only evidence supports a pairwise advantage on those subsets, with too little common coverage to establish a six-way ranking.

## Supplementary analysis on the complete 16-embedding panel

### Biological performance and geometry across 16 planar embeddings

The expanded panel adds SCAtlasHCL and seven embeddings to the original eight. We compare the six methods from the SCAtlasHCL sweep and include Gonzalez for fixed-radius covering. We use the same five stratified 80/20 splits, fixed radii (`d = 0.03, 0.06, 0.12`) and adaptive matched budgets (`k = 32, 64, 128`). The smaller budget sweeps target $0.5\le k/m\le1$, where $m$ is the number of types. Each point averages five splits. We keep the full SCAtlasHCL sweep above and use only its common budgets in the expanded figures. The original eight-embedding aggregates use their original method rosters and protocols. Timing batch labels in the run CSV distinguish saved panel measurements, the new cohorts, the Gonzalez replay, and the finer sweeps. [Benchmark runs](results/bio_geometry/benchmark_runs.csv) · [Means](results/bio_geometry/benchmark_means.csv) · [Paired recall](results/bio_geometry/paired_recall.csv)

**Datasets.** The existing CellBench five-line UMAP is already `sc_10x_5cl`. All 3,918 barcodes and labels match the source. The human pancreas addition uses the supplied scGPT query UMAP, which contains Xin, Segerstolpe, and Lawlor cells. The scGPT reference contains Baron and Muraro cells, so we use only the query here. The mouse E15.5 endocrinogenesis dataset uses the supplied scVelo UMAP and eight fine-grained cluster labels. MacParland uses GEO processed expression from 8,444 cells, with the 2,000 highest-variance genes and 30 PCs. The two CEL-seq2 and two Zhengmix embeddings use the archived 32-PC, 2,000-feature scran representations. The five locally computed UMAPs use 15 neighbors, minimum distance 0.5, Euclidean distance, and seed 42. The coordinates for the planar evaluation are transductive. [Source and preprocessing manifest](results/bio_geometry/sources.csv) · [MacParland GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE115469) · [scGPT pancreas](https://scgpt.readthedocs.io/en/v0.1.5/tutorial_reference_mapping.html) · [scVelo endocrinogenesis](https://scvelo.readthedocs.io/en/stable/scvelo.datasets.pancreas.html) · [CellBench and Zhengmix archive](https://zenodo.org/records/3966234)

![Labeled gallery of the 16 benchmark embeddings](results/bio_geometry/embedding_gallery.png)

[Vector PDF with rasterized point clouds](results/bio_geometry/embedding_gallery.pdf) · [Cell-type color and number key](results/bio_geometry/embedding_gallery_labels.csv)

#### Which populations resemble separated disks?

We use the benchmark's isotropic unit-span normalization. For a cell $x$ in type $T$, its margin $r(x)$ is the distance to its nearest cell of any other type. Macro overlap $O(d)$ averages the fraction of cells with $r(x)\le d$ equally across types. The separated one-center fraction $F(d)$ counts types with $a_T\le d<b_T$, where $a_T$ is the best input-centered covering radius and $b_T=\min_{x\in T}r(x)$. For the rare-type margin bound we also report the fraction with $d<\max_{x\in T}r(x)$. We compute these on the full embedding and each training split. The per-type tables also give covariance eigenvalue ratios, minimum enclosing disk radii, and the coefficient of variation of within-type nearest-neighbor distances. Population imbalance uses the size Gini and largest-to-smallest type ratio. Silhouette scores use every reference cell. Above 5,000 cells, the per-type mean uses up to 384 seeded query cells per type.

At `d = 0.06`, **only SCAtlasHCL has a nonzero $F(d)$**, with 8 of 42 types qualifying. Its macro 10-NN purity is 99.31%, yet 51.01% of a typical type falls within radius $d$ of a different type. Three-line CEL-seq2 has just 1.42% overlap at the same radius, but its types need larger radii to fit in one ball. One of its three types qualifies near `d = 0.1025`. These are the closest examples on the measured radius grid. The one-center condition says nothing about uniform sampling within a disk.

![Macro overlap and separated one-center fraction versus normalized radius](results/bio_geometry/overlap_and_separation.png)

![Local purity, overlap, elongation, and density variation across embeddings](results/bio_geometry/geometry_profiles.png)

[Overlap and separation PDF](results/bio_geometry/overlap_and_separation.pdf) · [Geometry profiles PDF](results/bio_geometry/geometry_profiles.pdf) · [Per-cell, per-type, and radius tables](results/bio_geometry/)

#### Does geometry explain who wins?

At `d = 0.06`, default AM uses **13.56% fewer centers than Gonzalez** on average, and W uses **28.84% fewer**. Each beats Gonzalez on all 16 embeddings at that radius. W uses fewer centers than AM on all 16 and fewer than centroid on 8. The center savings extend beyond the disk-like examples. On bone marrow, where $F(0.06)=0$, AM saves 20.31% and W saves 26.40% versus Gonzalez. The macro overlap of 90.73% exceeds the cell-weighted overlap of 75.79%. The margin bound guarantees a representative for only 4 of 25 full-embedding types at this radius.

At the three common matched budgets, CLUSTERFUCKS-AM-bio averages **76.72% recall**, alongside 76.74% for centroid, 76.00% for Hopper, 75.95% for W, and 75.60% for default AM. The paired mean gains over Hopper, default AM, and W are **0.72, 1.12, and 0.78 pp**. Restricting each comparison to pairs where both sketches are entirely native leaves 34, 5, and 6 pairs out of 240, respectively. The corresponding gains are 0.48, 2.57, and 3.12 pp. The fully native pairs are sparse at these budgets.

Changing the budget can flip the conclusion. At `k = 32, 64, 128`, CLUSTERFUCKS-AM-bio averages 5.56 pp over W on the scGPT pancreas query and 3.92 pp below W on Muraro. In the smaller sweeps, CLUSTERFUCKS-AM-bio trails default AM on the query at `k = 6–11` (46.16% versus 50.83%) and leads on Muraro at `k = 5–10` (60.93% versus 49.69% for Hopper). MacParland's sweep covers `k = 10–20`, with a contiguous CLUSTERFUCKS-AM-bio advantage over Hopper from 14 through 20 that reaches 11.39 pp at 17. On mouse endocrinogenesis, Hopper leads across `k = 4–8` on average (54.04% versus 48.86% for CLUSTERFUCKS-AM-bio). Bone marrow exposes a different limit. CLUSTERFUCKS-AM-bio leads on average over `k = 13–25`, with just 29.96% recall. At `k = 32`, W represents 14 of 25 types on average and gets 29.96% recall, while L gets 32.66% recall with 13.2 represented types.

![Fixed-radius center counts, macro recall, and Hausdorff distance](results/bio_geometry/fixed_radius.png)

![Adaptive sketching at common and relative budgets](results/bio_geometry/matched_budget.png)

[Fixed-radius PDF](results/bio_geometry/fixed_radius.pdf) · [Matched-budget PDF](results/bio_geometry/matched_budget.pdf)

The smallest Hausdorff distance and highest recall share a winner in **16 of 48** common settings. The mean within-setting rank correlation is **−0.11** across the 45 settings where it is defined. Across embeddings, the CLUSTERFUCKS-AM-bio–Hopper recall gap has Spearman $\rho=-0.10$ with 10-NN purity, and AM's center savings against Gonzalez have $\rho=0.20$ with $F(0.06)$. Likewise, overlap has $\rho=-0.19$ with W's savings and $\rho=0.07$ with CLUSTERFUCKS-AM-bio's recall gap over default AM. High purity with imperfect global separation describes SCAtlasHCL well. It does not predict CLUSTERFUCKS-AM-bio's advantage across the panel. CellBench five-line and Zhengmix4uneq both have roughly 99% purity and essentially no mean recall gain over Hopper. These are exploratory comparisons across embeddings, including paired views of the same cohorts.

The strongest paper examples are the contiguous SCAtlasHCL recall lead and the contrast between the two human pancreas panels at different relative budgets. For a limitation, mouse endocrinogenesis and bone marrow show how far label recovery can fall behind geometric coverage. The weak correlations make it hard to attribute a general advantage to any single geometry statistic.

![Exploratory relationships between geometry and sketch performance](results/bio_geometry/geometry_vs_performance.png)

[Vector PDF](results/bio_geometry/geometry_vs_performance.pdf) · [Per-embedding effects](results/bio_geometry/geometry_performance.csv) · [Correlations](results/bio_geometry/exploratory_correlations.csv)

#### Geometry and recall across real embeddings

We compare the held-out recall gap between CLUSTERFUCKS-AM-bio and each of Hopper, CLUSTERFUCKS-W, and CLUSTERFUCKS-AM. Each point is one embedding and averages the three common budgets equally. We use full-embedding geometry, with overlap measured at the existing reference radius `d = 0.06`. Separation uses the median minimum inter-type gap, compactness uses the median input-centered radius, elongation averages one minus the minor-to-major covariance eigenvalue ratio, and imbalance uses the population-size Gini. The overlap plot above uses the saved radius grid, and the separated one-center curve uses the exact per-type interval endpoints.

| CLUSTERFUCKS-AM-bio recall gap vs. | Macro overlap | Separation | Input-centered radius | Elongation | Size Gini |
| --- | ---: | ---: | ---: | ---: | ---: |
| Hopper | +0.34 | +0.05 | −0.27 | −0.23 | −0.07 |
| CLUSTERFUCKS-W | +0.22 | −0.31 | −0.12 | +0.11 | +0.09 |
| CLUSTERFUCKS-AM | +0.07 | +0.10 | −0.44 | +0.24 | −0.07 |

The entries are Spearman correlations across 16 embeddings. Smaller populations in geometric extent are associated with a larger CLUSTERFUCKS-AM-bio advantage over CLUSTERFUCKS-AM ($\rho=-0.44$, or $-0.40$ without SCAtlasHCL). The overlap association with the Hopper gap is positive at all three measured radii, with $\rho$ between +0.14 and +0.34. At `d = 0.06`, the separated one-center fraction is nonzero only for SCAtlasHCL, so that statistic gives little leverage for comparing the other embeddings. These are exploratory associations across a small panel that includes paired views of the same cells.

![CLUSTERFUCKS-AM-bio recall differences versus geometry, with one point per embedding](results/bio_geometry/recall_vs_population_geometry.png)

[Vector PDF](results/bio_geometry/recall_vs_population_geometry.pdf) · [Plot data](results/bio_geometry/recall_geometry_points.csv) · [Correlations by radius and leave-one-embedding-out sensitivity](results/bio_geometry/recall_geometry_correlations.csv)

Pooling embeddings and algorithms gives a moderately negative Hausdorff–recall correlation at each budget ($\rho=-0.54,-0.53,-0.48$ at `k = 32, 64, 128`). Within an embedding and budget, the mean rank correlations across the six algorithms are much weaker ($-0.11,+0.01,-0.23$). We can often tell which embeddings are easy from the Hausdorff distance. It tells us much less about which algorithm transfers labels better on a given embedding. Three-line CEL-seq2 is omitted from the within-embedding correlation means because recall ties across all methods at each budget.

![Hausdorff distance and macro recall by embedding and budget, before and after centering within embeddings](results/bio_geometry/hausdorff_vs_recall.png)

[Vector PDF](results/bio_geometry/hausdorff_vs_recall.pdf) · [Per-budget correlations](results/bio_geometry/hausdorff_recall_by_budget.csv) · [Per-embedding correlations](results/bio_geometry/hausdorff_recall_by_embedding.csv) · [Plot data](results/bio_geometry/hausdorff_recall_points.csv)

#### Which populations get the representatives?

We replayed held-out 1-NN on the saved adaptive sketches for all 16 embeddings, including the smaller sweeps and all 35 SCAtlasHCL budgets. Existing per-type scores were reused when the ordered representatives matched. The remaining scores came from the saved representatives and exact splits. The three comparisons against Hopper and CLUSTERFUCKS-W, plus every other pair among the five placement methods, give 6,150 paired decompositions. For each evaluated type we divide its recall difference by the number of types with held-out cells. The contributions from types represented by both, only the first, only the second, or neither sum to the saved macro recall gap. The jointly represented component can include changes in decision boundaries caused by representatives of other types.

![Fixed-radius center count and matched-budget performance across continuously varying overlap](results/bio_geometry/recall_decomposition/performance_by_overlap.png)

[Vector PDF](results/bio_geometry/recall_decomposition/performance_by_overlap.pdf) · [Fixed-radius runs relative to Gonzalez](results/bio_geometry/recall_decomposition/fixed_radius.csv) · [Matched-budget performance, including normalized recall, rare-type preservation, and runtime](results/bio_geometry/recall_decomposition/matched_budget.csv) · [Overlap correlations](results/bio_geometry/recall_decomposition/performance_overlap_correlations.csv)

**The synthetic pattern appears near one representative per type.** Across the available smaller settings with $0.5\le k/m\le1$, CLUSTERFUCKS-W has lower mean Hausdorff distance than Hopper (0.137 versus 0.168), but represents 0.68 fewer types and loses **3.67 recall points**. The net contribution from types present in only one sketch is **−4.21 points** and the contribution from jointly represented types is **+0.54**. Among the 139 fully native pairs, the respective contributions are −3.97 and +0.77 points. At the common budgets, the average CLUSTERFUCKS-W–Hopper recall gap is just −0.05 points, and CLUSTERFUCKS-W represents 0.05 more types on average. The smaller-budget averages weight saved settings equally and include more SCAtlasHCL settings than any other embedding.

**Overlap alone gives a weaker signal.** Across embeddings, the proportion of absolute type-level disagreement due to omissions has Spearman correlations of +0.32, +0.17, and +0.44 with overlap for CLUSTERFUCKS-W versus Hopper at the three common budgets. For CLUSTERFUCKS-AM-bio versus Hopper they are +0.09, +0.28, and +0.30. Exact ties have no defined omission share. These descriptive associations vary with the budget and leave substantial differences between embeddings. At the common budgets, the fraction of populations represented falls with overlap for all five methods. Its correlation ranges from −0.53 to −0.58 for CLUSTERFUCKS-AM-bio, CLUSTERFUCKS-W, and centroid. The fixed-radius center-count ratio varies less systematically with overlap ($\rho=+0.17$ for CLUSTERFUCKS-W and $-0.24$ for centroid). The near-one-per-type sweep covers six embeddings. Timing ratios use saved medians and the CSV retains batch labels for both methods.

![Diverging contributions at the common budgets](results/bio_geometry/recall_decomposition/macro_recall_components.png)

[Vector PDF](results/bio_geometry/recall_decomposition/macro_recall_components.pdf) · [Split-level decomposition](results/bio_geometry/recall_decomposition/paired_contributions.csv) · [All and fully native setting means](results/bio_geometry/recall_decomposition/contribution_means.csv) · [Per-population recall and representative counts](results/bio_geometry/recall_decomposition/per_population.csv.gz)

At common budgets, CLUSTERFUCKS-AM-bio gains 1.12 points over CLUSTERFUCKS-AM, split almost evenly between omission (+0.56) and jointly represented types (+0.57). In the smaller settings, the gain is +2.77 points, with +2.11 from omission and +0.67 from joint representation. The 67 fully native pairs give +3.39 and +0.63 points respectively. The sign flips on human pancreas at `k = 8`, where CLUSTERFUCKS-AM wins by 7.19 points and represents one more population on average. Against Hopper, CLUSTERFUCKS-AM-bio gains 13.92 points on Muraro at `k = 8` and loses 11.37 points on pancreatic endocrinogenesis at `k = 6`. Omissions are the larger component in both cases.

| Method | Mean duplicate reps | Types represented | Rare types preserved | Hausdorff | Macro recall |
| --- | ---: | ---: | ---: | ---: | ---: |
| CLUSTERFUCKS-AM | 3.12 | 60.09% | 30.32% | 0.156 | 52.07% |
| CLUSTERFUCKS-AM-bio | 2.56 | 61.96% | 24.84% | 0.155 | 54.85% |
| CLUSTERFUCKS-W | 3.82 | 56.38% | 27.10% | 0.137 | 48.78% |
| centroid | 3.16 | 59.09% | 19.84% | 0.138 | 51.94% |
| Hopper | 3.14 | 60.23% | 36.29% | 0.168 | 52.45% |

The table uses the same smaller settings. A duplicate here is an extra representative of an already represented population. Multiply represented types have a larger mean enclosing radius than singly represented types in 78% of eligible CLUSTERFUCKS-W runs and 81% of centroid runs. Hopper does so in 87%, so this allocation pattern extends across methods. The smaller-budget duplicate excess is clearer for CLUSTERFUCKS-W than for centroid. Omitted types tend to have fewer training cells, smaller enclosing and input-centered radii, and smaller typical inter-type margins. The minimum margin points in a different direction from the median margin. The geometry summaries distinguish those measures and retain elongation and overlap by allocation category. [Allocation means by budget](results/bio_geometry/recall_decomposition/allocation_means.csv) · [Allocation and geometry by type](results/bio_geometry/recall_decomposition/allocation_by_population.csv.gz) · [Omission geometry](results/bio_geometry/recall_decomposition/omission_geometry_summary.csv) · [Paired radius contrasts](results/bio_geometry/recall_decomposition/allocation_radius_contrasts.csv)

**Paper candidates.** SCAtlasHCL at 41 and 42 shows an allocation change at adjacent budgets. CLUSTERFUCKS-W's mean duplicate count falls from 3.2 to 1.0 and recall rises from 88.32% to 95.88%. PBMC3k at 32 provides a same-cell comparison. On UMAP, CLUSTERFUCKS-AM-bio represents dendritic cells and megakaryocytes on all five splits. On t-SNE it represents dendritic cells on none and megakaryocytes on two. Its recall gap against Hopper moves from +4.14 to −8.74 points, with the omission component moving from +2.19 to −9.52. On Zheng68k at 32, CLUSTERFUCKS-AM-bio's advantage over CLUSTERFUCKS-W instead grows from +1.85 on UMAP to +6.08 on t-SNE, mostly through jointly represented types. Barcodes, labels, and training membership match across each pair of views. Muraro and pancreatic endocrinogenesis provide a useful contrasting pair when the paper needs both a win and a loss. [Paired views](results/bio_geometry/recall_decomposition/paired_embedding_differences.csv) · [Paired type allocations](results/bio_geometry/recall_decomposition/paired_population_allocation.csv)

The placement figures show split 0. Gray cells belong to omitted populations. Circles are native, triangles are Gonzalez top-up, and color-filled markers indicate multiply represented types. The quantitative comparisons above use all five splits. [Population color key](results/bio_geometry/recall_decomposition/placement_color_key.csv)

- SCAtlasHCL · [PNG](results/bio_geometry/recall_decomposition/placements_scatlashcl_umap.png) · [Vector PDF](results/bio_geometry/recall_decomposition/placements_scatlashcl_umap.pdf)
- Muraro · [PNG](results/bio_geometry/recall_decomposition/placements_muraro_umap.png) · [Vector PDF](results/bio_geometry/recall_decomposition/placements_muraro_umap.pdf)
- MacParland · [PNG](results/bio_geometry/recall_decomposition/placements_macparland_umap.png) · [Vector PDF](results/bio_geometry/recall_decomposition/placements_macparland_umap.pdf)
- Human pancreas query · [PNG](results/bio_geometry/recall_decomposition/placements_scgpt_pancreas_umap.png) · [Vector PDF](results/bio_geometry/recall_decomposition/placements_scgpt_pancreas_umap.pdf)
- Pancreatic endocrinogenesis · [PNG](results/bio_geometry/recall_decomposition/placements_endocrinogenesis_umap.png) · [Vector PDF](results/bio_geometry/recall_decomposition/placements_endocrinogenesis_umap.pdf)
- Bone marrow · [PNG](results/bio_geometry/recall_decomposition/placements_marrow_umap.png) · [Vector PDF](results/bio_geometry/recall_decomposition/placements_marrow_umap.pdf)
- PBMC3k UMAP · [PNG](results/bio_geometry/recall_decomposition/placements_pbmc3k_umap_paired.png) · [Vector PDF](results/bio_geometry/recall_decomposition/placements_pbmc3k_umap_paired.pdf)
- PBMC3k t-SNE · [PNG](results/bio_geometry/recall_decomposition/placements_pbmc3k_tsne_paired.png) · [Vector PDF](results/bio_geometry/recall_decomposition/placements_pbmc3k_tsne_paired.pdf)

#### Does the smaller offset preserve small populations?

We traced the saved MacParland split 0 sketches at `k = 16`. Both use $d=0.1308609$ (rounded) and all 16 representatives are native. Replay matched both ordered sketches. CLUSTERFUCKS-AM-bio reaches 62.05% macro recall versus 51.51% for CLUSTERFUCKS-AM. At the first iteration, both offsets select a Hepatocyte 4 cell but choose different representatives while both candidate circles are nonempty.

![MacParland candidate neighborhoods, anchors, and selected representatives](results/am_offsets/macparland_trace.png)

The panels show each algorithm's own uncovered points, so later rows can have different prior states. The dashed circle is the candidate neighborhood and the solid circle is the cover. [Vector PDF](results/am_offsets/macparland_trace.pdf) · [Labeled trace](results/am_offsets/macparland_trace.json) · [Choices when holding the uncovered state fixed](results/am_offsets/macparland_same_state_choices.csv)

- **Iteration 13 of CLUSTERFUCKS-AM.** The anchor is a periportal LSEC. At offset $d$, none of the nine candidates has the anchor label, and the selected central venous LSEC covers the last uncovered cholangiocytes and portal endothelial cells. These have 95 and 168 training cells, versus 244 central venous LSECs. At offset $2d/3$ in that same uncovered state, two of seven candidates have the anchor label and a periportal LSEC wins. **That smaller-offset choice still covers the last cells of both omitted populations.** CLUSTERFUCKS-AM-bio represents those populations earlier in its own trajectory.
- **Iteration 16 of CLUSTERFUCKS-AM.** Both candidate circles are empty. With the backward scan at offset $d$, an NK-like cell wins and the alpha-beta T-cell population finishes uncovered-to-covered without a representative. In the same state, the pivot fallback or the shorter backward scan both select an alpha-beta T cell. This population has 768 training cells. The interaction of offset and fallback can therefore erase a comparatively abundant type too.

We varied $\alpha$ from 0 to 1 with pivot fallback, and tested the backward scan at $2/3$ and 1. The ablation uses five saved splits each on MacParland (`k = 10, 16, 20`), Muraro (`k = 5, 8, 10`), and SCAtlasHCL (`k = 16, 32, 42`), plus fixed $d=0.06$. Both production configurations reproduce their saved ordered representatives in all 60 settings each. Zero offset reproduces CLUSTERFUCKS-L in 0 of 60 settings. It retains AM's adaptive candidate radius and coverage scoring, whereas CLUSTERFUCKS-L uses offset $d$, a fixed candidate radius proportional to $d$, and takes the first eligible candidate.

| Dataset and budget | $2/3$, pivot | $1$, pivot | $2/3$, backward | $1$, backward |
| --- | ---: | ---: | ---: | ---: |
| MacParland, 16 | 59.81% | 50.56% | 55.13% | 50.74% |
| Muraro, 8 | 68.20% | 59.06% | 48.59% | 39.96% |
| SCAtlasHCL, 32 | 75.13% | 72.43% | 69.34% | 72.53% |

The pivot-fallback curves are nonmonotonic in offset. Averaged across the matched runs, cross-label choices occur in 15.4% of native iterations at $2/3$ versus 14.9% at 1 with pivot fallback. At these offsets, the backward scan raises those averages to 37.9% and 42.9%. On Muraro at `k = 8`, shorter offset with pivot fallback improves recall even though it produces more cross-label selections than offset $d$ with pivot fallback. On SCAtlasHCL at `k = 32`, shortening the offset **under backward scanning** lowers recall. At fixed $d=0.06$ on Muraro, both production variants average 20 centers, but CLUSTERFUCKS-AM-bio has 74.8% recall and CLUSTERFUCKS-AM has 52.6%. We see an offset-dependent change in candidate composition, plus fallback and path-dependent effects. The simple small-population overshoot hypothesis only accounts for part of the observed behavior.

[Matched-budget figure PNG](results/am_offsets/offset_ablation.png) · [PDF](results/am_offsets/offset_ablation.pdf) · [Fixed-radius figure PNG](results/am_offsets/offset_fixed_radius.png) · [PDF](results/am_offsets/offset_fixed_radius.pdf) · [Split-level runs](results/am_offsets/runs.csv) · [Geometry of omitted populations](results/am_offsets/omitted_populations.csv) · [Iteration records](results/am_offsets/traces.jsonl.gz) · [Trace requests](results/am_offsets/trace_requests.json)

#### Full offset × fallback factorial

We reused 600 saved runs, including CLUSTERFUCKS-L, and filled the 300 missing settings for backward scanning at $\alpha\in\{0,1/4,1/3,1/2,3/4\}$. The cohorts, three matched budgets per cohort, fixed $d=0.06$, and five splits are the same as in the pilot. Cohort means weight budgets equally, then the aggregate weights the three cohorts equally. Rare-type metrics average the two least abundant types per cohort. Candidate and fallback cross-label rates each use the iterations of that kind as their denominator. A zero-iteration denominator is undefined. CLUSTERFUCKS-L appears separately with its saved performance metrics.

| Offset and fallback | Matched recall | Matched Hausdorff | Matched rare recall | Fixed centers | Fixed recall |
| --- | ---: | ---: | ---: | ---: | ---: |
| $2/3$, pivot (CLUSTERFUCKS-AM-bio) | 62.35% | 0.1575 | 28.22% | 43.53 | 82.34% |
| $1/4$, backward | 60.06% | 0.1548 | 31.68% | 43.80 | 82.95% |
| $0$, either | 57.66% | 0.1732 | 42.58% | 54.80 | 81.49% |
| $3/4$, backward | 54.95% | 0.1474 | 19.70% | 37.33 | 72.76% |
| CLUSTERFUCKS-L | 59.69% | 0.1476 | 24.02% | 40.07 | 81.77% |

At zero offset the two rules select identical ordered sketches, with no fallback iterations. Backward scanning gains 1.24 matched recall points at $1/4$, including gains in all three cohorts. It loses 2.62–7.28 points at offsets $1/3$ through 1, with the largest loss at $2/3$. At $2/3$, backward scanning lowers matched Hausdorff distance (0.1464 versus 0.1575) and reduces cross-label choices **among candidate selections** (36.85% versus 48.94%). It also makes cross-label choices on 41.37% of fallback iterations, compared with zero for pivot fallback, and raises mean native extinctions from 8.11 to 9.24. The two conditional rates describe the trajectories produced by each rule, since a fallback can change which candidate sets are seen later.

The population tables group by training abundance and $d/R$, with $R$ the training population's minimum enclosing radius. For matched sketches $d$ is the selected native covering radius, so these bins are descriptive and can change with the policy. At fixed $d$ and offset $2/3$, 35 of 45 type–split observations below 1% abundance are represented with pivot fallback, versus 29 with backward scanning. For MacParland’s 1–5% abundance group, the difference is inside the $d/R<1$ bin (42/44 versus 40/44). Both rules represent all six observations in its $1\le d/R<1.5$ bin.

For the next evaluation, keep $2/3$ with pivot as the recall reference and test $1/4$ with backward scanning as the most promising alternative. Zero offset is a useful rare-type control (53.33% matched rare representation), and $3/4$ with backward scanning is a covering-efficiency control. The latter uses the fewest fixed-radius centers in this factorial and pays a substantial recall penalty.

![Matched-budget offset and fallback curves](results/am_offset_factorial/offset_factorial_matched.png)

![Fixed-radius offset and fallback curves](results/am_offset_factorial/offset_factorial_fixed.png)

[Matched PDF](results/am_offset_factorial/offset_factorial_matched.pdf) · [Fixed PDF](results/am_offset_factorial/offset_factorial_fixed.pdf) · [Cohort means](results/am_offset_factorial/cohort_means.csv) · [Equal-cohort means](results/am_offset_factorial/equal_cohort_means.csv) · [Backward-minus-pivot effects](results/am_offset_factorial/backward_minus_pivot.csv) · [Split-level runs](results/am_offset_factorial/runs.csv) · [Per-population results](results/am_offset_factorial/population_results.csv) · [Representation by radius and abundance](results/am_offset_factorial/population_representation_groups.csv) · [Equal-cohort grouped rates](results/am_offset_factorial/equal_cohort_representation_groups.csv) · [Iteration traces](results/am_offset_factorial/traces.jsonl.gz)

#### Zero-offset AM as a rare-cell sketcher

The comparison uses the original planar coordinates, five saved stratified splits, and common budgets `k = 32, 64, 128` across all 16 embeddings. Zero offset keeps the original adaptive candidate radius and coverage scoring. We report the two least abundant types in each full cohort (ties use the saved type order) and, separately, the types comprising strictly less than 1% of each training split. For each group, rare recall averages recall over its types with held-out cells. Representation averages the indicator that each group member has a representative. Empty groups are undefined. Split means are averaged over budgets and then equally over embeddings.

The radius-based methods use adaptive search, including Max Coverage where the grid work estimate permits the search. The two Zheng68k views exceed the existing Max Coverage cap when budgeting for $d=0.24$. Its aggregates use 14 embeddings. The paired tables use the same covered settings for zero-offset AM and each comparator. Gonzalez, Hopper, Treehopper, GeoSketch, scValue, and uniform sampling construct a fixed-budget sketch directly. Their native count is the entire sketch, and their chosen radius is undefined. scValue receives training labels for selection. The other methods use coordinates alone or uniform draws. GeoSketch runs on the same 2D embedding using the official 1.3 implementation. Saved and new runtime batches are identified in the run CSV. [GeoSketch implementation](https://github.com/brianhie/geosketch)

| Method | Two-rarest recall | Two-rarest representation | Below-1% recall | Below-1% representation | Overall recall | Hausdorff | Construction time (ms) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| CLUSTERFUCKS-AM (zero offset) | 63.61% | 76.67% | 47.79% | 62.21% | 76.09% | 0.0573 | 6.30 |
| CLUSTERFUCKS-AM-bio | 63.33% | 78.54% | 45.93% | 67.13% | 76.72% | 0.0529 | 4.78 |
| CLUSTERFUCKS-L | 63.59% | 78.54% | 48.76% | 68.68% | 76.43% | 0.0519 | 2.83 |
| Hopper | 65.02% | 78.33% | 44.91% | 59.97% | 76.00% | 0.0560 | 4.12 |
| GeoSketch | 60.32% | 72.92% | 39.41% | 54.72% | 75.54% | 0.0780 | 62.28 |
| scValue | 55.98% | 65.21% | 28.82% | 38.54% | 75.79% | 0.1443 | 337.13 |

The full table includes all methods, native counts, and chosen radii. Nine embeddings contribute to the below-1% results. For zero offset the mean native count is 70.47 of 74.67 requested representatives and the mean selected radius is 0.0634, versus 69.58 and 0.0532 for CLUSTERFUCKS-AM-bio. Construction times are means of saved split-level medians across the listed timing batches. Native Gonzalez and Hopper select identical ordered sketches on all 240 shared settings. On the 14 embeddings with Max Coverage, zero offset gains 2.57 pp on the two rarest in the paired comparison. The separate aggregate means have different embedding support. [Full aggregate table](results/zero_am/equal_embedding_means.csv) · [Coverage of each comparator](results/zero_am/availability.csv)

**Generalization depends on which rare cells and which budget.** On the 13 embeddings outside the pilot, zero offset gains 0.67 pp over CLUSTERFUCKS-AM-bio on the two rarest types and loses 3.02 pp to Hopper. On the six eligible outside-pilot embeddings for the below-1% definition, it gains 4.03 pp over CLUSTERFUCKS-AM-bio and 3.14 pp over Hopper, while trailing CLUSTERFUCKS-L by 1.86 pp. The two-rarest difference versus CLUSTERFUCKS-AM-bio ranges from +17.36 pp on PBMC3k t-SNE to −10.00 pp on Muraro. Across all embeddings at `k = 128`, zero offset reaches 73.35% on the two rarest and 60.23% below 1%, versus 70.95% and 56.53% for CLUSTERFUCKS-AM-bio. CLUSTERFUCKS-L and Hopper lead zero offset on two-rarest recall at both smaller budgets.

**Representation and classification contribute differently.** For the two rarest, zero offset gains +0.73 pp over CLUSTERFUCKS-AM-bio from types represented by only one sketch and loses −0.45 pp on jointly represented types. Its overall representation rate is lower, so the net contribution reflects which types were represented and how well they were classified. Below 1%, the gain against CLUSTERFUCKS-AM-bio instead comes mostly from jointly represented types (+1.54 of +1.86 pp). Against Hopper, the below-1% gain (+2.88 pp) comes almost entirely from differences in representation (+2.73 pp). The fully native comparison against CLUSTERFUCKS-AM-bio gives −0.67 pp for the two rarest across five qualifying embeddings and a tie below 1% across three. These are subsets of the matched settings. Zero offset is worth retaining as a rare-type control, especially at 128, while the smaller-budget results and coverage costs argue for keeping CLUSTERFUCKS-AM-bio and CLUSTERFUCKS-L in the comparison.

![Rare-type recall versus sketch budget and Hausdorff distance](results/zero_am/rare_recall_tradeoffs.png)

[Vector PDF](results/zero_am/rare_recall_tradeoffs.pdf) · [Per-dataset budget means](results/zero_am/dataset_budget_means.csv) · [Outside-pilot means](results/zero_am/equal_embedding_remaining.csv) · [Per-population metrics](results/zero_am/per_population.csv.gz) · [Recall grouped by abundance](results/zero_am/abundance_recall.csv) · [Paired split differences and contributions](results/zero_am/paired_decomposition.csv) · [Split variability](results/zero_am/paired_split_variability.csv) · [Fully native pairs summary](results/zero_am/paired_native_equal_embedding.csv) · [All runs](results/zero_am/runs.csv)

**Why Hopper leads on two-rarest recall.** Hopper and Gonzalez tie at 65.02% across all 16 embeddings and at 70.13% on the 14 embeddings shared by all 13 methods. Treehopper leads at $k=32$, Hopper and Gonzalez at $k=64$, and zero-offset AM at $k=128$ on both panels. The apparent lead for Max Coverage when each method uses its own available rows comes from comparing its 14-embedding mean with 16-embedding means.

Hopper scores 48.94% on the original eight embeddings and 81.10% on the added eight. It trails CLUSTERFUCKS-L by 1.73 pp on the original panel and leads it by 4.59 pp on the added panel. Across all 16, Hopper represents 78.33% of the two rarest types, versus 78.54% for both CLUSTERFUCKS-L and CLUSTERFUCKS-AM-bio. Which types get a representative matters. Among types present in only one sketch, the net contribution to Hopper’s lead is +1.92 pp against CLUSTERFUCKS-AM-bio, +1.39 against CLUSTERFUCKS-L, and +1.02 against zero-offset AM. Among jointly represented types the contributions are −0.22, +0.04, and +0.39 pp, respectively. The gap reverses against all three if the scGPT human pancreas embedding is left out. Hopper’s largest gains there include MHC class II, while MacParland liver’s Erythroid_Cells favor all three CLUSTERFUCKS comparators.

The historical coarse, adaptive, and optimized panels each contain the same 120 ordered Hopper sketches on the original eight embeddings, with matching held-out counts, rare-type flags, class-level recall, and Hausdorff distance. The audit uses the same five splits, budgets, and equal embedding weights. The radius-based methods can change with the wrapper, so historical rankings are tabulated separately. [Rankings by budget, panel, and wrapper](results/zero_am/hopper_audit/rankings.csv) · [Per-embedding and budget gaps](results/zero_am/hopper_audit/dataset_budget_differences.csv) · [Per-population recall gaps](results/zero_am/hopper_audit/population_means.csv) · [Paired split contributions](results/zero_am/hopper_audit/split_decomposition.csv) · [Hopper verification](results/zero_am/hopper_audit/hopper_verification.csv)

#### How much do the biological sketching rankings depend on the datasets?

We averaged the five saved splits within each embedding and budget. For overall rankings, we averaged the three budgets within each embedding before comparing datasets. PBMC3k UMAP and t-SNE count as one biological dataset, as do the two Zheng68k views. The remaining cohorts each get one vote, including the separately constructed CellBench and Zhengmix mixtures. The full panel has 16 embeddings and 14 biological datasets. The common Max Coverage panel has 14 embeddings and 13 biological datasets. For recall and representation below 1% training abundance, the eligible subsets are nine embeddings from seven biological datasets and seven embeddings from six biological datasets, respectively. Human pancreas is included in both panels wherever a metric is defined. [Metric support by setting](results/zero_am/ranking_robustness/metric_support.csv)

**Hopper's mean lead survives reweighting, but depends on human pancreas.** Hopper and Gonzalez tie for first in two-rarest recall under both mean aggregations on both panels. On the full panel, Hopper goes from 65.02% with equal embedding weights to 67.19% with equal biological dataset weights. Treehopper leads by median on both panels. Hopper stays first by biological mean after 13 of 14 possible dataset omissions, and falls to fourth when we leave out the scGPT human pancreas cohort. Across biological datasets, CLUSTERFUCKS-L beats Hopper on six, ties on three, and loses on five. Its median paired difference is zero, even though its mean trails by 1.79 pp. Thus Hopper's mean lead does not describe a consistent win over CLUSTERFUCKS-L.

**Zero offset still helps at k = 128, especially below 1% training abundance.** On the full panel, zero-offset AM leads two-rarest recall by both means. Against Hopper, its biological-dataset mean gap is +2.44 pp and its median paired gap is +0.52 pp (9 wins, 1 tie, 4 losses). Ranking methods by their own biological-dataset medians puts zero-offset AM fourth and Hopper second. Below 1%, zero-offset AM beats Hopper under all three aggregations. Its paired biological-dataset mean and median gaps are +5.67 and +2.50 pp (5 wins, 1 tie, 1 loss). CLUSTERFUCKS-L has the highest biological-dataset median on the full panel for this metric, while zero offset leads all three aggregations on the common panel. Zero offset stays first by biological mean on both rare-recall metrics at k = 128 after every single biological-dataset omission from the full panel.

**The overall macro recall winner changes with the aggregation.** On the full panel, centroid leads the embedding mean, CLUSTERFUCKS-AM-bio leads the biological-dataset mean, and CLUSTERFUCKS-W leads the biological-dataset median. Centroid has the lowest Hausdorff distance under all three. These rankings, paired gaps, and leave-one-out ranges are descriptive. They do not establish statistical superiority, and views or resampled splits of the same cohort do not constitute independent replications.

[Performance and ranks](results/zero_am/ranking_robustness/performance.csv) · [Paired differences and interquartile ranges](results/zero_am/ranking_robustness/paired_summary.csv) · [Differences by embedding and biological dataset](results/zero_am/ranking_robustness/paired_differences.csv) · [Win/tie/loss counts across embedding–budget settings](results/zero_am/ranking_robustness/embedding_budget_counts.csv) · [Leave-one-out ranks](results/zero_am/ranking_robustness/leave_one_out.csv) · [Rank ranges](results/zero_am/ranking_robustness/rank_ranges.csv) · [Abundance-stratified differences](results/zero_am/ranking_robustness/abundance_differences.csv)

![Paired recall differences against Hopper](results/zero_am/ranking_robustness/paired_recall.png)

[Vector PDF](results/zero_am/ranking_robustness/paired_recall.pdf) · [Mean versus median ranks, PNG](results/zero_am/ranking_robustness/mean_median_ranks.png) · [PDF](results/zero_am/ranking_robustness/mean_median_ranks.pdf) · [Leave-one-dataset-out stability, PNG](results/zero_am/ranking_robustness/leave_one_dataset_out.png) · [PDF](results/zero_am/ranking_robustness/leave_one_dataset_out.pdf) · [Recall differences by abundance, PNG](results/zero_am/ranking_robustness/abundance_recall_differences.png) · [PDF](results/zero_am/ranking_robustness/abundance_recall_differences.pdf)

#### Controlled perturbations of separated uniform disks

The reference model has eight equal-radius disks with 220 points per disk, center spacing $6R$, and uniform sampling. We vary spacing, radial density, ellipse aspect ratio, population size imbalance, radius imbalance, and label intermingling separately. The truncated Gaussian keeps disk support. The ellipses preserve area, and the radius and size sweeps keep the mean radius and total population size fixed, respectively. For intermingling we exchange labels between neighboring populations while keeping the full set of coordinates and population counts fixed. Across the label-exchange levels, the stratified split can change which points are in training.

We use six cloud seeds per setting and three stratified 80/20 splits per seed. All methods see the same training set and held-out cells on each split. We use the fixed radii $d/R\in\{1.15,1.5,1.85\}$ and adaptive budgets `k = 6, 7, 8, 9, 10`. Fixed-radius uniform sampling takes the shortest prefix of a uniform training-point permutation that covers the training set at radius $d$. At matched budgets, it takes exactly $k$ points from that permutation. Hopper and Treehopper use their native fixed-budget methods. Rare-type preservation is the fraction of the two smallest types represented, with ties favoring the same two types as in the imbalance sweep. Means first average splits within each cloud seed. The bands show one SD across cloud means for CLUSTERFUCKS-AM-bio and Hopper.

**Separated disks.** At $d=1.5R$, the optimum is eight centers on every reference split. CLUSTERFUCKS-AM-bio, CLUSTERFUCKS-W, and centroid attain it on all 18 splits. CLUSTERFUCKS-AM averages 8.89 centers and attains it on 8 of 18 splits. Hopper averages 15.33 and Treehopper 15.78. At $d=1.85R$, CLUSTERFUCKS-AM attains eight centers on all 18 splits. This finite-sample result depends on the radius and is consistent with the asymptotic guarantee. At `k = 8`, the two AM variants, L, W, centroid, and Hopper all reach 100% recall with fully native sketches. On this reference input, the fixed-radius covering advantage does not translate into a matched-budget recall advantage over Hopper.

![Population spacing, fixed-radius covering, and matched-budget label transfer](results/bio_synthetic/overlap_covering_and_recall.png)

The top row shows means and one SD across the six cloud means. The dotted line marks the certified optimum of one center per population in the separated regime. The bottom row uses the saved sketches at seed 701, split 0, and `k = 8`, with shared coordinates and limits within each column. The intermediate case ($2.25R$ spacing) has disjoint disk supports, but 91.22% of cells are within covering radius $1.5R$ of another population on average. At $1.5R$ spacing, the disk supports intersect and this fraction reaches 100%. [Vector PDF](results/bio_synthetic/overlap_covering_and_recall.pdf) · [Setting means and seed SDs](results/bio_synthetic/setting_means.csv)

**Overlap and shape.** At spacing $2.25R$, CLUSTERFUCKS-AM-bio scores 81.38% recall at `k = 8`, below Hopper's 85.75%. At spacing $1.5R$, it scores 62.20%, ahead of Hopper's 60.18% and W's 53.88%, with centroid highest at 63.16%. Against W, its 8.32-point gap falls to 6.73 points on the six pairs where both sketches are fully native. At aspect ratio 4, the two AM variants, L, W, and centroid still reach 100% recall with all eight representatives native, even though fixed-radius covering needs 16 to 23 centers on average. The strongest Gaussian concentration and radius heterogeneity also leave those five methods at 100% recall at `k = 8`.

**Size imbalance and mixed labels.** At the largest size imbalance, W keeps both rare types on every `k = 8` split, as do both AM variants, L, centroid, and Hopper. Treehopper averages 22.22% rare-type preservation and uniform sampling averages 8.33%. With 40% label exchange, W keeps 83.33% of the two rare types versus 75.00% for CLUSTERFUCKS-AM-bio, and their recall is only 52.34% and 53.08%. Keeping a representative of a type is one condition for recall. Its neighbors can still belong to the wrong type.

**Where CLUSTERFUCKS-W loses recall under strong overlap.** At `k = 8`, CLUSTERFUCKS-W has a smaller mean Hausdorff distance than Hopper ($1.50R$ versus $1.59R$) and the same 94.44% rare-type preservation. Its macro recall is 6.30 points lower. Across the 18 matched trials, the recall gap decomposes into **−7.20 points from populations represented by only one of the sketches** and **+0.90 points from populations represented by both**. All populations have the same held-out count here, so these contributions add directly to the macro recall gap. On the subset of held-out cells whose type appears in both sketches, CLUSTERFUCKS-W correctly classifies 68.35% versus 67.13% for Hopper. In the displayed split, CLUSTERFUCKS-W omits P2 and P6. Both sketches include P4 and P5, but their 1-NN regions differ. CLUSTERFUCKS-W gets 45.5% versus Hopper's 90.9% on P4, and 100% versus 47.7% on P5. This decomposition describes the errors in the saved sketches.

![Nearest-neighbor classification regions and per-population recall at strongest overlap](results/bio_synthetic/overlap_classification_regions.png)

Shading gives the predicted label, dots give the true held-out label, and rings mark errors. A dash in the recall strip means the population has no representative and its recall is zero. [Vector PDF](results/bio_synthetic/overlap_classification_regions.pdf) · [Per-population recall and representative counts](results/bio_synthetic/overlap_population_recall.csv) · [Error accounting by trial](results/bio_synthetic/overlap_error_attribution.csv)

Supplementary figures cover all six perturbations. [Fixed-radius sweep PNG](results/bio_synthetic/fixed_radius_geometry_sweep.png) · [PDF](results/bio_synthetic/fixed_radius_geometry_sweep.pdf) · [Matched-budget sweep PNG](results/bio_synthetic/matched_geometry_sweep.png) · [PDF](results/bio_synthetic/matched_geometry_sweep.pdf) · [Representative placements PNG](results/bio_synthetic/geometry_placements.png) · [PDF](results/bio_synthetic/geometry_placements.pdf)

The synthetic controls show that well-separated labels can saturate recall even when geometric coverage differs substantially. They also show a loss of recall when labels overlap or intermingle, including cases where W maintains better coverage or retains more rare types. That is one plausible reason for the weak within-embedding Hausdorff–recall relationship. The controls do not establish that the same mechanism explains a particular dataset or that being close to the separated-disk model predicts a CLUSTERFUCKS-AM-bio win.

[Design and input hashes](results/bio_synthetic/design.csv) · [Geometry by input and radius](results/bio_synthetic/geometry.csv) · [All runs](results/bio_synthetic/runs.csv) · [Setting means and seed SDs](results/bio_synthetic/setting_means.csv) · [Paired and fully native comparisons](results/bio_synthetic/paired_matched.csv)

## High-dimensional biological sketching

- Fixed-`k` sketching on `pbmc3k_pca` (`10` stratified 80/20 splits): `centroid-pc` and `centroid-pc-best4` retain 100% of rare cell types (`D >= 5`, vs 20%–75% for `uniform-sample`), beat Hopper on held-out 1-NN macro recall at `D = 10` (`0.906` vs `0.865` at `k = 64`; `0.875` vs `0.839` at `k = 32`) and `D = 20` (`0.897` vs `0.867` at `k = 128`), and reduce Hausdorff distance by `2.4%–4.8%` across `D = 10..50`.

#### High-dimensional generalization

So far, we have evaluated the CLUSTERFUCKS primarily in two dimensions, where we can exploit geometric data structures such as grids. We now investigate how our center-placement strategies generalize to higher dimensions, both in terms of geometric coverage and biological sketching.

Our initial high-dimensional benchmark compares CLUSTERFUCKS-L-pc, centroid-pc, and centroid-pc-best4 against Hopper, Treehopper, and random greedy covering. For each dataset, dimension, and target budget, we calibrate the covering radius using Hopper and compare the number of centers required by each algorithm at that radius.

The benchmark includes PBMC3k PCA at `D = 2, 5, 10, 20, 30, 50`, a 40,000-cell subset of PBMC68k at `D = 2, 5, 10`, and three synthetic distributions (clustered, manifold, and uniform) at `D = 2, 5, 10, 20, 50`.

The [calibrated-radius CSV](results/highd_fixed_d.csv) contains center counts, attained covering radii, construction times, and distance evaluations per point. The [original fixed-budget CSV](results/highd_bio_pca.csv) contains Hausdorff distance, construction time, held-out 1-NN macro recall and accuracy, and rare-type preservation on PBMC3k across ten stratified splits.

#### Matched-budget PCA sketching with scValue

We extend the fixed-budget benchmark to compare all five CLUSTERFUCKS variants, both centroid variants, Hopper, Treehopper, scValue, and uniform random sampling on PBMC3k PCA. We use dimensions `D = 2, 5, 10, 20, 50` and sketch budgets `k = 32, 64, 128`, with an additional budget of `k = 16` at 50D.

All algorithms use the same PCA coordinates, training instances, and ten stratified train/test splits. Only scValue has access to cell-type labels during sketch selection.

Unlike the previous biological experiments, which use 2D UMAP and t-SNE embeddings, this benchmark allows us to evaluate scValue in higher-dimensional PCA space, closer to its original experimental setting. The [complete CSV](results/highd_bio/pbmc3k_transductive.csv) also contains exploratory results at 30D and a 10% sketch budget. Huang et al. tested this budget fraction, although their annotation experiments used different datasets and evaluation models. [Huang et al., Figure 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC12165832/)

The PCA representation is transductive, since it was computed before splitting the dataset. Hausdorff distance measures coverage of the full dataset, while macro recall and accuracy are evaluated on held-out cells. Rare-type preservation measures the fraction of the two least abundant cell types represented in the sketch. Construction times exclude shared PCA preprocessing and evaluation. Since the algorithms were benchmarked in separate timing batches, runtime comparisons should be interpreted with some caution.

Additional experiments on [PBMC68k](results/highd_bio/pbmc68k_transductive.csv) and [training-only PCA](results/highd_bio/pbmc3k_inductive.csv) are currently incomplete and are not included in the following comparisons.

##### Generalizing the CLUSTERFUCKS

Instead of sweeping along the horizontal axis, the high-dimensional variants sweep along the first principal component of the training points. Let $v_1$ and $v_2$ be the first two principal directions.

**CLUSTERFUCKS-AM-pc.** We use the target $p+dv_1$, changing the original planar offset from $2d/3$ to $d$. We retain the original adaptive neighborhood radius

$$
\delta=2d\sqrt{\frac{\log n}{n}}.
$$

Among the uncovered points within distance $\delta$ of the target, we select the one that covers the most uncovered points. If there are no candidates, we select $p$. The pivot does not necessarily get covered in the current iteration.

**CLUSTERFUCKS-W-pc and W11-pc.** We retain the original 63 and 11 candidate offsets, respectively, but restrict the offsets to the plane spanned by $v_1$ and $v_2$. Each target is snapped to an uncovered point within distance $d$ of $p$. We evaluate coverage and remove covered points in the full $D$-dimensional space. The weight function uses the projected forward coordinate, with $\lambda=8$ as before.

**CLUSTERFUCKS-W-pc-best4.** We run W-pc in four orientations using the same signed principal directions as centroid-pc-best4, rotating the target frame by quarter-turns. At each trial radius, we keep the first orientation that achieves the smallest center count.

All variants use the existing radius-search and incremental farthest-first top-up procedure to obtain exactly $k$ distinct training representatives. Every completed radius trial covers all training points within distance $d$. We also record the number of centers selected before top-up (`native_k`) to distinguish the contribution of the original heuristic from that of farthest-first.

##### How does dimensionality affect biological sketching?

![Effect of dimensionality on biological sketching at k = 64](results/highd_bio/pbmc3k_paper_dimensions_k64.png)

The figure compares six representative algorithms at `k = 64`. Hausdorff distance and construction time are normalized against Hopper at each dimension, using the unrounded means across ten splits. The complete comparison across all eleven algorithms and three budgets is available in the supplementary figure.

[Dimensionality vector PDF](results/highd_bio/pbmc3k_paper_dimensions_k64.pdf) · [Supplementary PNG](results/highd_bio/pbmc3k_matched_dimensions.png) · [Supplementary vector PDF](results/highd_bio/pbmc3k_matched_dimensions.pdf) · [Setting means](results/highd_bio/pbmc3k_matched_setting_means.csv)

Most geometric algorithms achieve their highest macro recall around 5D–10D, after which their performance generally deteriorates. However, the extent of this deterioration varies considerably between algorithms. In particular, AM retains much more of its recall performance at higher dimensions than W or centroid.

Interestingly, the differences in Hausdorff distance between geometric algorithms remain relatively small at matched budgets, even when their differences in macro recall become substantial. This suggests that where we place the centers matters for biological prediction, even when the centers cover the dataset almost equally well in terms of worst-case distance.

##### What happens at 50D?

![Matched-budget sketching at 50D over four budgets](results/highd_bio/pbmc3k_paper_budgets_50d.png)

Each point represents the mean over ten matched splits, with lines connecting increasing sketch budgets. Since scValue's Hausdorff distances are substantially larger than those of the geometric algorithms, we omit the empty interval between the two ranges (0.360–0.401 and 0.617–1.013) to make the differences between geometric algorithms visible. The runtime axis is logarithmic. Uniform sampling is omitted from the figure but retained in the numerical results.

Runtime measurements come from separate timing batches, and scValue's worker count was capped at two in the `k = 16` experiment.

[50D vector PDF](results/highd_bio/pbmc3k_paper_budgets_50d.pdf) · [50D setting means](results/highd_bio/pbmc3k_50d_setting_means.csv)

| Algorithm | Macro recall, `k = 16` | `k = 32` | `k = 64` | `k = 128` | 50D mean |
|---|---:|---:|---:|---:|---:|
| CLUSTERFUCKS-L-pc | 52.87% | 70.89% | 70.11% | 79.00% | 68.22% |
| CLUSTERFUCKS-AM-pc | **60.74%** | **79.27%** | 76.84% | 81.35% | **74.55%** |
| CLUSTERFUCKS-W-pc | 45.52% | 52.06% | 57.75% | 68.91% | 56.06% |
| CLUSTERFUCKS-W11-pc | 40.99% | 52.01% | 59.65% | 71.09% | 55.93% |
| CLUSTERFUCKS-W-pc-best4 | 41.67% | 58.49% | 72.45% | 79.94% | 63.14% |
| centroid-pc | 38.12% | 46.96% | 63.70% | 76.26% | 56.26% |
| centroid-pc-best4 | 44.76% | 64.45% | 72.11% | 80.82% | 65.53% |
| Hopper | 46.59% | 66.52% | 75.05% | 81.70% | 67.46% |
| Treehopper | 59.49% | 63.09% | 70.33% | 80.65% | 68.39% |
| scValue | 58.28% | 66.83% | **79.04%** | **84.45%** | 72.15% |
| Uniform sample | 46.73% | 63.63% | 68.49% | 71.34% | 62.55% |

**Macro recall.** Surprisingly, CLUSTERFUCKS-AM remains our strongest algorithm for biological prediction even at 50D. Across the original 15 dimension–budget settings, AM achieves the highest mean macro recall (80.12%, compared to 77.50% for scValue). It also achieves the highest mean recall at both 20D and 50D when averaging across budgets.

At 50D, AM beats every tested algorithm at `k = 16` and `k = 32`, outperforming scValue by 2.46 and 12.44 percentage points, respectively. Although scValue leads at `k = 64` and `128`, AM still achieves the highest mean recall across all four budgets (74.55% versus 72.15%). L also outperforms scValue by 4.06 percentage points at `k = 32`.

In contrast, W and W11's mean recall drops from approximately 88% at 10D to 60–61% at 50D across the original three budgets. W-best4 recovers much of this loss, achieving 70.29% at 50D while still restricting its candidate offsets to the same two-dimensional plane.

The difference between AM and W is particularly interesting. Both restrict their target offsets to low-dimensional directions, yet their biological performance deteriorates very differently as dimensionality increases. One possible explanation is that AM's much smaller candidate neighborhood limits how aggressively it moves centers to optimize local coverage. However, we have not established whether the adaptive neighborhood radius, the direction of the offset, or some other property of AM is responsible for its recall advantage.

**Geometric coverage.** Across the original 15 settings, W and W11 achieve smaller Hausdorff distances than L in 8/15 and 7/15 settings, respectively. Their mean relative improvements at 50D are only 0.39% and 0.28%, compared to approximately 2% at 10D. W-best4 improves upon L in 10/15 settings, with a mean improvement of 1.43% at 50D.

Despite these improvements, W and W11 perform considerably worse than L and AM on macro recall in higher dimensions. Plain centroid also achieves good geometric coverage but has particularly poor recall at small budgets. Thus, minimizing Hausdorff distance alone does not necessarily preserve the biological information needed for classification.

**Rare-type preservation.** The CLUSTERFUCKS' ability to preserve rare cell types survives the transition to higher dimensions. At 50D and `k = 32, 64, 128`, all four single-direction CLUSTERFUCKS variants preserve both rarest types on every split. W-best4 averages 96.67% preservation across these budgets, compared to 81.67% for scValue.

The differences become much more apparent at `k = 16`, where the CLUSTERFUCKS achieve 90–95% preservation, compared to 90% for Hopper, 75% for Treehopper, 15% for scValue, and 10% for uniform sampling. In particular, AM clusterfucks scValue by 80 percentage points on rare-type preservation without knowing any cell-type labels.

**Runtime.** Unlike in 2D, our high-dimensional implementations cannot exploit the same grid structure to accelerate neighborhood queries. Hopper and Treehopper are generally faster than the CLUSTERFUCKS in this benchmark. However, all CLUSTERFUCKS variants remain substantially faster than scValue in the recorded measurements.

At 50D and `k = 16`, Hopper is the fastest algorithm shown (0.52 ms), W-best4 achieves the smallest Hausdorff distance (0.383 at 49.84 ms), and AM achieves the highest macro recall while maintaining a comparable Hausdorff distance (0.393 at 6.93 ms). These results illustrate the tradeoff between computational efficiency, geometric coverage, and biological prediction.

##### PBMC3k clusterfuck rates and severity

We apply the [clusterfuck definitions](#clusterfuck-rates-and-severity) to the original 15 dimension–budget settings, using unrounded means across ten splits. The CLUSTERFUCKS family contains all five PC variants, while the two centroid variants are evaluated separately. As before, a family-wise Pareto win requires a single variant to dominate the comparator on all included objectives, whereas family-wise severity selects the best variant for each metric and setting.

| Method versus scValue | Hausdorff + time | Recall + time | Hausdorff + recall | Primary three | Mean Hausdorff CS (factor) | Mean time CS (factor) |
|---|---:|---:|---:|---:|---:|---:|
| CLUSTERFUCKS-L-pc | 15/15 (100%) | 10/15 (66.67%) | 10/15 (66.67%) | 10/15 (66.67%) | +1.562 (2.95×) | +6.479 (89.19×) |
| CLUSTERFUCKS-AM-pc | 15/15 (100%) | 10/15 (66.67%) | 10/15 (66.67%) | 10/15 (66.67%) | +1.567 (2.96×) | +5.547 (46.74×) |
| CLUSTERFUCKS-W-pc | 15/15 (100%) | 8/15 (53.33%) | 8/15 (53.33%) | 8/15 (53.33%) | +1.559 (2.95×) | +4.385 (20.89×) |
| CLUSTERFUCKS-W11-pc | 15/15 (100%) | 10/15 (66.67%) | 10/15 (66.67%) | 10/15 (66.67%) | +1.560 (2.95×) | +4.814 (28.13×) |
| CLUSTERFUCKS-W-pc-best4 | 15/15 (100%) | 10/15 (66.67%) | 10/15 (66.67%) | 10/15 (66.67%) | +1.573 (2.98×) | +2.676 (6.39×) |
| CLUSTERFUCKS family | 15/15 (100%) | 12/15 (80%) | 12/15 (80%) | 12/15 (80%) | +1.594 (3.02×) | +6.479 (89.19×) |
| centroid-pc | 15/15 (100%) | 8/15 (53.33%) | 8/15 (53.33%) | 8/15 (53.33%) | +1.577 (2.98×) | +6.141 (70.56×) |
| centroid-pc-best4 | 15/15 (100%) | 8/15 (53.33%) | 8/15 (53.33%) | 8/15 (53.33%) | +1.572 (2.97×) | +4.595 (24.17×) |

Even after moving from planar embeddings to higher-dimensional PCA space, every CLUSTERFUCKS variant completely clusterfucks scValue on Hausdorff distance and recorded runtime. The family-wise geometric mean improvement factors are 3.02× and 89.19×, respectively. Including macro recall reduces the family-wise clusterfuck rate to 80%.

Hopper and Treehopper remain unclusterfucked when all three primary objectives are included. However, removing runtime results in family-wise clusterfuck rates of 8/15 (53.33%) and 10/15 (66.67%), respectively. The family also dominates centroid-pc and centroid-pc-best4 on all three objectives in 2/15 and 4/15 settings, respectively.

The family's retrospective Hausdorff improvement factors against Hopper, Treehopper, centroid-pc, and centroid-pc-best4 are 1.006×, 1.045×, 1.011×, and 1.015×, respectively. Thus, the differences in geometric coverage between these algorithms are relatively small compared to their differences with scValue.

[Pairwise and family-wise rates](results/highd_bio/pbmc3k_clusterfuck_rates.csv) · [Metric-specific rates and unconditional and winning severity](results/highd_bio/pbmc3k_clusterfuck_metric_summary.csv) · [Setting-level severity](results/highd_bio/pbmc3k_clusterfuck_severity_by_setting.csv)

**50D only.** Across the four budgets (`k = 16, 32, 64, 128`), every CLUSTERFUCKS variant still completely clusterfucks scValue on Hausdorff distance and recorded runtime. Including macro recall, AM achieves a clusterfuck rate of 50%, L achieves 25%, and the three W variants achieve 0%. The family-wise rate is therefore 50%, with both wins attributable to AM.

At 50D, scValue is clusterfucked by the family by geometric mean factors of 2.16× on Hausdorff distance and 37.26× on recorded runtime. Hopper and Treehopper remain unclusterfucked on the three primary objectives jointly. These four-budget statistics are reported separately from the original 15-setting comparison to avoid giving additional weight to 50D.

All rates and severities are empirical summaries, and the runtime comparisons use measurements from separate timing batches.

[50D clusterfuck rates](results/highd_bio/pbmc3k_50d_clusterfuck_rates.csv) · [50D metric summary](results/highd_bio/pbmc3k_50d_clusterfuck_metric_summary.csv) · [50D setting-level severity](results/highd_bio/pbmc3k_50d_clusterfuck_severity_by_setting.csv)

In conclusion, increasing dimensionality does not necessarily improve biological prediction, and neither does improving geometric coverage. Although W and centroid achieve good geometric coverage, AM retains considerably better macro recall as dimensionality increases. Somehow, the CLUSTERFUCKS variant with the adaptive square root in its neighborhood radius remains our strongest biological prediction algorithm on this benchmark, even at 50D, without knowing anything about biology.


#### Does label-aware sketching actually help?

One of the most surprising results is how well the CLUSTERFUCKS perform on biological metrics without knowing anything about biology. Unlike our algorithms, scValue trains a random forest on the labeled training population to estimate the value of each cell before selecting representatives. This raises the question of whether the additional biological information and computational cost actually lead to better sketches.

Across both the planar and PCA benchmarks, every CLUSTERFUCKS variant completely clusterfucks scValue on Hausdorff distance and recorded runtime. More surprisingly, scValue often fails to preserve rare cell types despite knowing exactly which cells belong to those types. At 50D and `k = 16`, AM achieves 95% rare-type preservation compared to 15% for scValue, while also achieving higher macro recall.

scValue does perform better in some settings. In particular, it achieves the highest macro recall at `k = 64` and `128` in 50D and generally achieves better Gini coefficients in our planar experiments. However, AM achieves higher mean macro recall across both the full PBMC3k PCA benchmark and the four-budget 50D comparison.

Another interesting question is how many representatives each algorithm needs to achieve comparable biological performance. At 50D, CLUSTERFUCKS-AM achieves 79.27% macro recall with only 32 representatives, while scValue achieves 79.04% with 64. In other words, scValue trains an entire random forest on labeled biological data and still gets clusterfucked by AM and its square root, which somehow achieves better recall with half as many representatives in approximately 1/24.5 of the recorded construction time. Given that the purpose of sketching is to reduce the amount of data needed for downstream tasks, this may be more meaningful than comparing algorithms at the same sketch budget.

These results suggest that explicit knowledge of cell types is not necessary for constructing biologically useful sketches. The geometric structure of the data already contains biological information, which the CLUSTERFUCKS can exploit without knowing what that information means. In particular, efficient geometric coverage may help preserve rare populations without explicitly allocating representatives based on cell-type labels.

Although scValue is the only label-aware algorithm we test, it is a strong baseline. Huang et al. (2025) showed that scValue outperforms several established sketching algorithms on downstream biological tasks. Despite differences in our experimental protocols, it is surprising that the CLUSTERFUCKS can achieve comparable or better biological performance without cell-type labels and at a fraction of the computational cost. These results suggest that label-aware sketching may not be worth the additional cost, particularly at small sketch budgets.

### Rare-type margin validation

[Experiment data](results/paper/rare_threshold.csv) · [Combined validation figure](results/plots/adversaries_and_attribution.png)

- **Rare-type margin sufficient-condition check (`pbmc3k_umap` & `zheng68k_tsne`):** Using exact nearest-other-type margins `r_T` (verified against brute force on `pbmc3k_umap`), across all 62 `(dataset, celltype, d)` cells satisfying the sufficient condition `d < r_T`, **all valid `d`-covers** (`centroid`, `CLUSTERFUCKS-W`, and `hopper`) achieve `100.0%` preservation (`min = 1.000`) versus `uniform-sample` down to `8.0%` (mean `84.5%`, matching the matched-bin hypergeometric prediction of `84.3%`). For `d >= r_T`, `hopper` averages `84.7%` preservation vs `71.4%` (`centroid`), `73.5%` (`CLUSTERFUCKS-W`), and `61.3%` for matched `uniform-sample`, with `hopper` using `31%–34%` more centers on average (`134.4` vs `102.7` and `100.0`; in the largest `d / r_T ≈ 10` bin, `centroid` dips slightly below `uniform-sample`, `0.58` vs `0.63`).

The [AM offset ablation](RESULTS.md#am-offset-ablation) includes the paired geometric and optimized biological results.
