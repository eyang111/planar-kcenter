# Biological sketching results

For the geometric experiments, see [RESULTS.md](RESULTS.md). The primary planar benchmark uses the controlled optimized wrapper on eight embeddings and the complete 11-method roster. The original eight, expanded adaptive panel, and PCA experiments are separate comparisons. [Biological supplement](BIO_SUPPLEMENTARY.md)

## Does better coverage mean better biological prediction?

So far, we have primarily evaluated the CLUSTERFUCKS based on geometric coverage and runtime. However, does better geometric coverage actually translate into better biological prediction?

We proved the asymptotic optimality of CLUSTERFUCKS-AM on separated uniform disks using an offset of $d$ (Theorems 2 and 4). However, after benchmarking offsets of $d$ and $2d/3$, I found that biology does not give a shit about my proof. The $2d/3$ offset achieved higher mean macro recall under both fallback rules. We therefore use CLUSTERFUCKS-AM-bio, which uses an offset of $2d/3$ and falls back to the leftmost uncovered point, for our biological comparisons.

We select centers from 80% of the cells without using cell-type labels and predict the labels of the remaining 20% using 1-NN classification.

The initial fixed-radius experiment used its own split counts, uniform controls, and small budgets.

**PBMC3k UMAP.** At $d=0.06$, CLUSTERFUCKS-W and centroid use approximately 38 centers, compared to 55 for Hopper, while achieving comparable macro recall. CLUSTERFUCKS-AM-bio uses 47.3 centers and achieves 93.2% macro recall, preserving both rarest cell types on all 20 splits.

Interestingly, uniformly sampling 40 cells from the same dataset achieves only 74.6% macro recall and fails to preserve megakaryocytes and dendritic cells in 78% and 56% of splits, respectively. Thus, even at comparable sketch sizes, geometric selection preserves considerably more cell-type information than uniform sampling.

**Zheng68k t-SNE.** We observe a similar reduction in center count on the larger Zheng68k dataset, although the differences in macro recall are much smaller. At $d=0.03$, centroid uses 318.3 centers and achieves 49.5% macro recall, compared to Hopper's 418.8 centers and 48.7% recall. W uses even fewer centers (313.5), but its recall drops to 45.5%.

These experiments raise an interesting question: if the CLUSTERFUCKS can cover the same dataset with fewer representatives, can they make better use of the representatives when we give all algorithms the same sketch budget?

[Sketching results](results/bio_sketch.csv) · [Per-type results](results/bio_types.csv) · [Matched k = 8 comparison](results/bio_k8.csv) · [UMAP centers](results/bio_umap_centers.csv)

## Fixed-radius covering

Across eight planar single-cell embeddings, we select sketch representatives from the training cells in five stratified 80/20 splits and predict held-out cell types by nearest-neighbor label transfer. We compare three input radii (`d = 0.03, 0.06, 0.12`) and three matched sketch budgets (`k = 32, 64, 128`). Hausdorff distance measures coverage of the full normalized embedding. [Controlled matched-budget results](results/bio_main/optimized_panel_comparison/metric_means.csv) · [Selected fixed-radius results](results/bio_main/fixed_runs.csv)

As the input radius increases from `d = 0.03` to `0.12`, CLUSTERFUCKS-AM-bio goes from 178.45 to 19.30 centers on average, and held-out macro recall falls from 77.90% to 68.09%. At `d = 0.06`, it uses fewer centers than Hopper on seven of eight embeddings, with a 10.68% mean reduction, a 3.22× speedup, and 1.63 percentage points higher recall. L uses 17.46% fewer centers than Hopper and is 4.29× faster. Centroid uses 28.90% fewer centers and is 3.16× faster. Relative improvements weight embeddings equally. Treehopper has no corresponding complete fixed-radius results on the selected panel. [Fixed-radius measurements](results/bio_main/fixed_runs.csv)

![Figure 1. Fixed-radius sketching.](results/bio_main/publication/fixed_radius.png)

**Figure 1. Fixed-radius sketching.** (a) Achieved center count, (b) held-out macro recall, (c) construction time on a log scale, and (d) full-embedding Hausdorff distance, all versus input radius. Each point averages five split measurements within each embedding, then weights the eight embeddings equally. The legend gives the seven methods with complete fixed-radius results. [Vector PDF](results/bio_main/publication/fixed_radius.pdf)

## Matched-budget biological sketching

We compare the algorithms at fixed sketch budgets of $k=32,64,128$ across eight planar single-cell embeddings. Since the CLUSTERFUCKS were originally designed to minimize the number of centers at a fixed radius $d$, we search for a suitable radius and use farthest-first selection to fill any remaining sketch capacity.

CellBench, SCAtlasHCL, Muraro pancreas, MacParland liver, PBMC3k UMAP, PBMC3k t-SNE, Zheng68k t-SNE, and Tabula Sapiens bone marrow make up the selected eight. The controlled replay reproduces the original ordered sketches and quality records, with fresh timings for the union of both panels. Geometric methods select on coordinates alone. scValue also gets the training cell-type labels. [Protocols and timing audit](BIO_SUPPLEMENTARY.md#protocols-and-reproducibility)

CLUSTERFUCKS-AM-bio achieves the highest mean macro recall at $k=32$ and $64$ (69.13% and 76.61%), compared with Hopper's 66.25% and 74.80%. At $k=128$, Hopper leads at 77.76%, while CLUSTERFUCKS-AM-bio reaches 77.54%. Averaging held-out macro recall equally across all three budgets and eight embeddings, CLUSTERFUCKS-AM-bio fucks up the least (74.43%), while Treehopper fucks up the most (71.15%). Meanwhile, scValue has access to 80% of the answers (the training labels) and still manages to fuck up more than AM-bio (72.42%).

Across all three budgets, our methods lead five of the six aggregate metrics. L has the lowest Hausdorff distance and Gini, CLUSTERFUCKS-AM-bio has the highest macro recall and rare-type preservation, and centroid-best4 has the highest accuracy. Treehopper remains the fastest.

![Figure 2. Controlled optimized benchmark.](results/bio_main/publication/optimized_matched_budget.png)

**Figure 2. Matched-budget sketching performance across eight biological embeddings.** (a) Held-out macro recall, (b) Hausdorff distance to the full embedding, (c) sketch construction time (log scale), and (d) fraction of the two rarest training cell types represented in the sketch. For each budget, we average over five train/test splits per embedding and weight all eight embeddings equally. Construction times are averaged using the median runtime of each split. [Vector PDF](results/bio_main/publication/optimized_matched_budget.pdf)

The optimized wrapper can still rely substantially on Gonzalez top-up: CLUSTERFUCKS-AM-bio contributes an average of 19.500, 44.825, and 77.525 native representatives at the three budgets. These results evaluate the complete fixed-budget sketching pipeline, not just its native covering algorithm.

### Rare types and sketch composition

- **Composition and rare types.** scValue no longer has the lowest mean Gini at any main budget. L has the lowest overall mean Gini (0.4343), followed by CLUSTERFUCKS-AM-bio (0.4347), versus 0.4613 for scValue. The underlying statistic uses zero counts for absent types. scValue preserves 50.00% of the two least abundant types per embedding on average, versus 70.42% for CLUSTERFUCKS-AM-bio and 69.58% for L and W-best4. scValue wins Gini outright in 8/24 settings and ties for best rare-type preservation in 7/24, with zero outright rare-type wins.

The rare-type preservation results suggest three distinct regimes. On easier datasets (CellBench and PBMC3k), most algorithms approach 100% preservation at moderate budgets. On PBMC3k UMAP at k = 32, CLUSTERFUCKS-L and CLUSTERFUCKS-AM-bio already represent both rarest types on every split, achieving 100% preservation versus 50% for scValue. On SCAtlasHCL, scValue preserves 0%, 10%, and 30% of the two rarest types at the three main budgets, while L and W-best4 achieve 100% at all three.

On intermediate datasets, the CLUSTERFUCKS pull ahead. On Zheng68k t-SNE, scValue quadruples its sketch budget without improving rare-type preservation at all, remaining at 50%. Meanwhile, L rises from 60% to 90%. On Muraro pancreas at k = 128, the best CLUSTERFUCKS variants reach 70%, compared to 40% for scValue (centroid reaches 80%). On MacParland, default AM reaches 100% at k = 128, while scValue stays at 50% across budgets.

On harder datasets, nearly everyone gets clusterfucked. On Tabula Sapiens bone marrow, scValue and CLUSTERFUCKS-AM-bio stay at 0%, while W-best4 reaches only 10% at k = 64 and 128. These results suggest that geometric sketching may be more effective at preserving rare cell types when they occupy distinct regions of the embedding rather than being intermingled with common populations, although this hypothesis remains to be tested.

[Accuracy, Gini, and per-embedding figures](BIO_SUPPLEMENTARY.md#selected-optimized-benchmark)

### Hausdorff–runtime tradeoffs

Hopper is a particularly interesting baseline because it was designed specifically for geometric sketching of single-cell data. In a recent benchmark of seven sketching methods across 16 single-cell datasets, Hopper ranked first in Hausdorff distance, with an average rank of 1.3 (Huang et al., 2025). [Huang et al., Table 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC12165832/)

On average, L reduces Hausdorff distance by 7.14% while running 2.45× as fast as Hopper. CLUSTERFUCKS-AM-bio achieves a 5.58% reduction and a 1.53× speedup. L and CLUSTERFUCKS-AM-bio Pareto-dominate Hopper on Hausdorff distance and runtime in 21/24 and 21/24 settings, respectively.

Treehopper is considerably harder to beat on runtime. CLUSTERFUCKS-AM-bio reduces Hausdorff distance by 19.61% on average, but Treehopper is faster in every setting.

![Figure 3. Aggregate pairwise tradeoffs across the eight selected embeddings.](results/bio_main/publication/optimized_pareto_aggregate.png)

**Figure 3. Aggregate pairwise tradeoffs.** Each point gives one algorithm's equal-weight mean across 24 embedding–budget settings in the controlled optimized benchmark. Each setting contributes its five-split mean. All eleven algorithms are shown. Dashed lines connect the Pareto frontier of the unrounded aggregate means for each objective pair. CLUSTERFUCKS-AM-bio is the sole frontier member for recall and rare-type preservation. Construction time uses a logarithmic axis. [Vector PDF](results/bio_main/publication/optimized_pareto_aggregate.pdf) · [Budget-specific panels](BIO_SUPPLEMENTARY.md#budget-specific-pairwise-tradeoffs)

We average the five saved splits within each of the 24 embedding–budget settings. A method dominates another if it is at least as good on every objective and strictly better on at least one. The primary objectives are lower Hausdorff distance, lower construction time, and higher held-out macro recall. The secondary objectives are lower Gini, higher preservation of the two rarest types, and higher accuracy. Figure 4 shows the within-setting results for the selected optimized panel with the complete original 11-method roster. [Counts for both optimized panels](results/bio_main/optimized_panel_comparison/frontier_counts.csv)

On the three primary objectives, Treehopper and CLUSTERFUCKS-L are on the frontier in 24/24 settings, centroid in 16/24, and CLUSTERFUCKS-AM-bio in 15/24. At least one CLUSTERFUCKS variant dominates native Hopper in 21/24 settings and scValue in 16/24. Individually, CLUSTERFUCKS-AM-bio dominates them in 16/24 and 14/24, and L in 13/24 and 8/24. No method dominates Treehopper on all three. However, Treehopper's impressive Pareto frontier membership is largely attributable to how quickly it fucks up. Removing runtime from the three primary objectives reduces its frontier membership from 24/24 to 1/24. L, on the other hand, remains nondominated on Hausdorff distance and recall in 12/24 settings. [Pairwise counts and results by setting](results/bio_main/optimized_panel_comparison/primary_dominance.csv)

CLUSTERFUCKS-AM-bio gains 2.01 percentage points of mean recall over scValue (74.43% versus 72.42%) and 1.49 points over Hopper. Its mean construction time is 3.59 ms versus 394 ms for scValue and 5.22 ms for Hopper. By the ratio of means, scValue takes 109.8× as long and has 2.63× the Hausdorff distance of CLUSTERFUCKS-AM-bio. The geometric methods are label-free and use coordinates alone for selection. scValue uses both the coordinates and the training cell-type labels. The evaluation is limited to planar embeddings, so its results apply to this two-dimensional adaptation. [scValue comparisons](results/bio_main/optimized_panel_comparison/pairwise_summary.csv)

On the original eight, scValue leads CLUSTERFUCKS-AM-bio by 0.65 percentage points in mean recall. On the selected eight, CLUSTERFUCKS-AM-bio leads by 2.01 points under the same optimized protocol. SCAtlasHCL contributes the largest gain (+14.66 points). Excluding it leaves an advantage of about 0.20 points, so the reversal depends on which embeddings we include.

After subtracting the mean across methods within each embedding–budget setting, the Pearson correlation between Hausdorff distance and macro recall changes from +0.091 on the original eight to −0.207 on the selected eight. For Gini and rare-type preservation, it changes from −0.135 to −0.507. Lower Hausdorff distance is only weakly associated with higher recall on the selected panel. Lower Gini is more strongly associated with preserving rare types, though that association weakens when we exclude scValue. These are descriptive associations across methods and settings. [Controlled correlations](results/bio_main/optimized_panel_comparison/correlations.csv)

### Clusterfuck rates and severity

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

**Clusterfuck severity** asks how badly a method gets clusterfucked. Write $a$ for the comparator and $c$ for the variant. For Hausdorff distance and runtime the severity is $\log_2(a/c)$ for positive values. For bounded metrics it is the signed difference in points, with positive values favoring the variant. Negative values mean the variant gets **reverse-clusterfucked**. Family-wise severity takes the best variant per metric and setting. The unconditional mean includes wins, ties, and losses. [Full definitions, edge cases, and severity results](BIO_SUPPLEMENTARY.md#clusterfuck-definitions-and-severity)

**Optimized planar benchmark.** We compare unrounded five-split means in 24 embedding–budget settings. The rates and severities are empirical and carry no claim of statistical significance or mathematical novelty.

- CLUSTERFUCKS-AM-bio completely clusterfucks scValue on Hausdorff distance and runtime in 24/24 settings. With recall included, CLUSTERFUCKS-AM-bio clusterfucks scValue in 14/24 and Hopper in 16/24. The family beats Hopper on Hausdorff and runtime in 23/24, recall and runtime in 22/24, Hausdorff and recall in 21/24, and all three jointly in 21/24. Treehopper stays unclusterfucked whenever runtime is included, but the family beats it in 22/24 settings on Hausdorff distance and recall alone.
- The family wins on Hausdorff distance in all 24 settings against both Hopper and scValue. The geometric mean improvement factors are 1.10× and 2.74×, respectively. The same frequency can hide very different severity.
- CLUSTERFUCKS-L leads the family in geometric coverage, runtime, and Gini, and CLUSTERFUCKS-AM-bio in macro recall, accuracy, and rare-type preservation. Across the full roster, centroid-best4 has the highest accuracy. Treehopper reverse-clusterfucks even the fastest family variant on runtime in all 24 settings, with a 3.32× geometric mean speedup. Meanwhile, the reverse-clusterfucking has been reversed: CLUSTERFUCKS-AM-bio now clusterfucks scValue by 2.66 Gini points and 2.01 recall points on average. Its geometric mean improvement factors against scValue are 2.63× on Hausdorff distance and 196.52× on recorded runtime. The latter averages paired log severities. The 109.8× above is the ratio of arithmetic mean runtimes.

![Figure 4. Within-setting frontiers and clusterfuck rates.](results/bio_main/publication/optimized_dominance.png)

**Figure 4. Within-setting frontiers and clusterfuck rates.** (a) Number of settings in which each method is nondominated and (b) number in which at least one CLUSTERFUCKS variant dominates each comparator. Both panels use the five-split means of each of the 24 embedding–budget settings. The primary three are Hausdorff distance, construction time, and macro recall. [Vector PDF](results/bio_main/publication/optimized_dominance.pdf)

In conclusion, not only did the baselines get clusterfucked, but so did the state of the art.

## When does geometric sketching work?

Why are the CLUSTERFUCKS so good at preserving rare cell types without knowing anything about biology? Geometric separation may explain why geometric sketching works well in general, but it does not fully explain why the CLUSTERFUCKS outperform other geometric algorithms like Hopper. One possible explanation is that their center-placement strategies use the sketch budget more efficiently. As shown in our fixed-radius experiments, the CLUSTERFUCKS often need fewer centers than farthest-first to cover the same set of points. By using fewer representatives to cover large, common populations, they may have more of the budget left to represent smaller populations. The CLUSTERFUCKS are not explicitly looking for rare cells; they may simply be wasting fewer centers on common ones. [Embedding figure PDF](results/bio_panel/scvalue/rerun/rare_type_embeddings.pdf) · [Saved per-type results](results/bio_panel/scvalue/rerun/per_type.csv)

### Near one representative per cell type

We added the authors' published 2D RNA UMAP from the SCAtlasHCL viewer for 23,089 cells from 42 human cell lines. These are the portal coordinates for the cohort shown in Figure 1c. We merge the two runs each for Caco-2, SCC-4, and MDA-MB-231, which the portal lists separately. This cohort uses the same fixed radii and five stratified 80/20 splits as the planar benchmark, with extra budgets of 8, 16, and 42. The UMAP is transductive. The geometric methods use coordinates alone, while scValue gets the training cell-line labels. SCAtlasHCL is one of the selected eight embeddings at the three common budgets. We report its additional budget sweeps separately. [Zhu et al. (2023), Figure 1](https://www.nature.com/articles/s41467-023-43991-9#Fig1) · [Original RNA viewer](https://db.cngb.org/cdcp/scatlashcl/sc_rna)

**Does it look like separated disks?** Locally, yes. On average, 99.54% of a cell's ten nearest neighbors belong to its own line. The full populations are messier. The median minimum gap to another line is 0.00075 after the usual unit-span normalization, and six lines share at least one published coordinate with another line. At `d = 0.06`, only eight lines both fit in one input-centered ball of radius $d$ and have no point of another line within $d$ of any of their cells. The visual clusters make this an interesting empirical comparison, while Theorem 4 requires stronger separation. [Per-line geometry](results/scatlashcl/cell_line_geometry.csv)

**Fixed-radius covering.** CLUSTERFUCKS-AM uses 100, 52, and 35 centers at `d = 0.03, 0.06, 0.12`, versus 133, 62, and 34 for Gonzalez. AM has a clear advantage at the two tighter radii, while W uses fewer centers at every radius (80, 42, and 27). The rankings depend on the radius even on this visually clustered input. [Geometric runs](results/scatlashcl/geometry.csv)

With one label per representative, macro recall cannot exceed $k/42$ for $k<42$. At `k = 8`, both AM variants, Hopper, and scValue are already near the 19.05% ceiling. AM's advantage is clearer at `k = 32`. The geometric variant leads the optimized comparison at **74.28%**, ahead of L (73.51%) and Hopper (72.06%), with four wins over Hopper in five splits. However, its cover contributes only seven native centers on average. At `k = 8,16` it contributes one native center on every split, with Gonzalez top-up supplying the rest. That makes the smallest-budget result hard to attribute to AM's center placement.

At `k = 32`, both the recall leader and how much of its sketch comes from the native cover depend on the wrapper. [Matched and fixed-radius runs](results/scatlashcl/bio_runs.csv) · [All summary metrics](results/scatlashcl/bio_summary.csv)

We use adaptive radius search for the five radius-based methods and native fixed-budget Hopper at every integer budget from `k = 8` to `42`, on the same five stratified splits. All 1,050 sketches contain exactly $k$ distinct training representatives. Each point averages the five splits. Normalized recall divides by $\min(1,k/42)$, and native fraction is the share of representatives selected before Gonzalez top-up. Runtime is the mean of five per-split medians, each over five timed constructions after a warm-up. The original cohort (`k = 8, 16, 32, 42`), adaptive pilot (`k = 24, 36, 40`), and remaining 28 budgets were timed in separate batches. The runtime panel marks the batches separately.

![SCAtlasHCL paper figure with normalized recall, Hausdorff distance, and construction runtime](results/scatlashcl/adaptive_sweep_paper.png)

**Figure 5. SCAtlasHCL adaptive sweep.** Normalized recall, Hausdorff distance, and construction time at ten budgets, each averaged over five saved splits. Normalized recall divides by the ceiling $\min(1,k/42)$. Runtime shading marks separate timing batches. [Vector PDF](results/scatlashcl/adaptive_sweep_paper.pdf)

Each budget gets equal weight. Wins use the unrounded five-split means, with no ties for first. CLUSTERFUCKS-AM-bio leads at every budget from **32 through 41**, and beats Hopper on mean recall at every budget from **22 through 42**. At `k = 32` it reaches 75.13% recall (98.61% of the ceiling), with 32 lines represented and 32 native centers on all five splits. W takes the recall lead at `k = 42` (95.88% versus 95.09% for CLUSTERFUCKS-AM-bio), represents 41 lines on average, and uses all 42 native centers on every split.

The recall and Hausdorff winners differ at **28 of 35** budgets. At `k = 32`, W has the lowest Hausdorff distance (0.10919 versus 0.13589 for CLUSTERFUCKS-AM-bio) and the lowest recall (67.88% versus 75.13%). L also has a smaller Hausdorff distance (0.12358) and nearly matches CLUSTERFUCKS-AM-bio's recall (74.75%). Even on this locally well-separated embedding, putting every cell near a representative and putting it near a representative of its own line can favor different sketches.

[Full sweep, native-only subset, and optimized small budgets](BIO_SUPPLEMENTARY.md#scatlashcl-small-budgets-and-adaptive-sweep)

### What happens when we perturb the disks?

The reference model has eight equal-radius disks with 220 points per disk, center spacing $6R$, and uniform sampling. We vary spacing, radial density, ellipse aspect ratio, population size imbalance, radius imbalance, and label intermingling separately. The truncated Gaussian keeps disk support. The ellipses preserve area, and the radius and size sweeps keep the mean radius and total population size fixed, respectively. For intermingling we exchange labels between neighboring populations while keeping the full set of coordinates and population counts fixed. Across the label-exchange levels, the stratified split can change which points are in training.

We use six cloud seeds per setting and three stratified 80/20 splits per seed. All methods see the same training set and held-out cells on each split. We use the fixed radii $d/R\in\{1.15,1.5,1.85\}$ and adaptive budgets `k = 6, 7, 8, 9, 10`. Fixed-radius uniform sampling takes the shortest prefix of a uniform training-point permutation that covers the training set at radius $d$. At matched budgets, it takes exactly $k$ points from that permutation. Hopper and Treehopper use their native fixed-budget methods. Rare-type preservation is the fraction of the two smallest types represented, with ties favoring the same two types as in the imbalance sweep. Means first average splits within each cloud seed. The bands show one SD across cloud means for CLUSTERFUCKS-AM-bio and Hopper.

**Separated disks.** At $d=1.5R$, the optimum is eight centers on every reference split. CLUSTERFUCKS-AM-bio, CLUSTERFUCKS-W, and centroid attain it on all 18 splits. CLUSTERFUCKS-AM averages 8.89 centers and attains it on 8 of 18 splits. Hopper averages 15.33 and Treehopper 15.78. At $d=1.85R$, CLUSTERFUCKS-AM attains eight centers on all 18 splits. This finite-sample result depends on the radius and is consistent with the asymptotic guarantee. At `k = 8`, the two AM variants, L, W, centroid, and Hopper all reach 100% recall with fully native sketches. On this reference input, the fixed-radius covering advantage does not translate into a matched-budget recall advantage over Hopper.

![Population spacing, fixed-radius covering, and matched-budget label transfer](results/bio_synthetic/overlap_covering_and_recall.png)

**Figure 6. Synthetic population spacing.** The top row shows means and one SD across the six cloud means. The dotted line marks the certified optimum of one center per population in the separated regime. The bottom row uses the saved sketches at seed 701, split 0, and `k = 8`, with shared coordinates and limits within each column. The intermediate case ($2.25R$ spacing) has disjoint disk supports, but 91.22% of cells are within covering radius $1.5R$ of another population on average. At $1.5R$ spacing, the disk supports intersect and this fraction reaches 100%. [Vector PDF](results/bio_synthetic/overlap_covering_and_recall.pdf) · [Setting means and seed SDs](results/bio_synthetic/setting_means.csv)

**Overlap and shape.** At spacing $2.25R$, CLUSTERFUCKS-AM-bio scores 81.38% recall at `k = 8`, below Hopper's 85.75%. At spacing $1.5R$, it scores 62.20%, ahead of Hopper's 60.18% and W's 53.88%, with centroid highest at 63.16%. Against W, its 8.32-point gap falls to 6.73 points on the six pairs where both sketches are fully native. At aspect ratio 4, the two AM variants, L, W, and centroid still reach 100% recall with all eight representatives native, even though fixed-radius covering needs 16 to 23 centers on average. The strongest Gaussian concentration and radius heterogeneity also leave those five methods at 100% recall at `k = 8`.

**Size imbalance and mixed labels.** At the largest size imbalance, W keeps both rare types on every `k = 8` split, as do both AM variants, L, centroid, and Hopper. Treehopper averages 22.22% rare-type preservation and uniform sampling averages 8.33%. With 40% label exchange, W keeps 83.33% of the two rare types versus 75.00% for CLUSTERFUCKS-AM-bio, and their recall is only 52.34% and 53.08%. Keeping a representative of a type is one condition for recall. Its neighbors can still belong to the wrong type.

**Where CLUSTERFUCKS-W loses recall under strong overlap.** At `k = 8`, CLUSTERFUCKS-W has a smaller mean Hausdorff distance than Hopper ($1.50R$ versus $1.59R$) and the same 94.44% rare-type preservation. Its macro recall is 6.30 points lower. Across the 18 matched trials, the recall gap decomposes into **−7.20 points from populations represented by only one of the sketches** and **+0.90 points from populations represented by both**. All populations have the same held-out count here, so these contributions add directly to the macro recall gap. On the subset of held-out cells whose type appears in both sketches, CLUSTERFUCKS-W correctly classifies 68.35% versus 67.13% for Hopper. In the displayed split, CLUSTERFUCKS-W omits P2 and P6. Both sketches include P4 and P5, but their 1-NN regions differ. CLUSTERFUCKS-W gets 45.5% versus Hopper's 90.9% on P4, and 100% versus 47.7% on P5. This decomposition describes the errors in the saved sketches.

![Nearest-neighbor classification regions and per-population recall at strongest overlap](results/bio_synthetic/overlap_classification_regions.png)

**Figure 7. Label transfer at strongest overlap.** In the displayed $k=8$ split, shading gives the predicted label, dots give the true held-out label, and rings mark errors. A dash in the recall strip means the population has no representative and its recall is zero. [Vector PDF](results/bio_synthetic/overlap_classification_regions.pdf) · [Per-population recall and representative counts](results/bio_synthetic/overlap_population_recall.csv) · [Error accounting by trial](results/bio_synthetic/overlap_error_attribution.csv)

The synthetic controls show that well-separated labels can saturate recall even when geometric coverage differs substantially. They also show a loss of recall when labels overlap or intermingle, including cases where W maintains better coverage or retains more rare types. That is one plausible reason for the weak within-embedding Hausdorff–recall relationship. The controls do not establish that the same mechanism explains a particular dataset or that being close to the separated-disk model predicts a CLUSTERFUCKS-AM-bio win.

[Full synthetic perturbation sweeps](BIO_SUPPLEMENTARY.md#synthetic-perturbations)

### Where the representatives go

The population-allocation and relative-budget results come from saved sketches in the expanded 16-embedding adaptive benchmark. The smaller-budget analysis uses the embeddings with sweeps near one representative per type.

Rare-type representation asks whether a type gets any representative. Held-out recall also depends on where those representatives land and which labels win near a boundary.

**The synthetic pattern appears near one representative per type.** Across the available smaller settings with $0.5\le k/m\le1$, CLUSTERFUCKS-W has lower mean Hausdorff distance than Hopper (0.137 versus 0.168), but represents 0.68 fewer types and loses **3.67 recall points**. The net contribution from types present in only one sketch is **−4.21 points** and the contribution from jointly represented types is **+0.54**. Among the 139 fully native pairs, the respective contributions are −3.97 and +0.77 points. At the common budgets, the average CLUSTERFUCKS-W–Hopper recall gap is just −0.05 points, and CLUSTERFUCKS-W represents 0.05 more types on average. The smaller-budget averages weight saved settings equally and include more SCAtlasHCL settings than any other embedding.

At common budgets, CLUSTERFUCKS-AM-bio gains 1.12 points over CLUSTERFUCKS-AM, split almost evenly between omission (+0.56) and jointly represented types (+0.57). In the smaller settings, the gain is +2.77 points, with +2.11 from omission and +0.67 from joint representation. The 67 fully native pairs give +3.39 and +0.63 points respectively. The sign flips on human pancreas at `k = 8`, where CLUSTERFUCKS-AM wins by 7.19 points and represents one more population on average. Against Hopper, CLUSTERFUCKS-AM-bio gains 13.92 points on Muraro at `k = 8` and loses 11.37 points on pancreatic endocrinogenesis at `k = 6`. Omissions are the larger component in both cases.

The paired PBMC3k views show how much the embedding matters. At $k=32$, CLUSTERFUCKS-AM-bio's recall gap against Hopper goes from +4.14 points on UMAP to −8.74 on t-SNE, mostly through omissions. The points are the same cells with the same labels and splits. [Population geometry and allocation on the complete panel](BIO_SUPPLEMENTARY.md#complete-16-embedding-adaptive-analysis)

![Figure 8. Saved split-zero sketches on SCAtlasHCL and MacParland.](results/bio_main/publication/population_placement.png)

**Figure 8. Saved split-zero sketches on SCAtlasHCL and MacParland.** Each panel shows the full embedding and one saved adaptive sketch. Labels give the held-out macro recall, number of represented types, and representative counts for the two smallest populations in the displayed embedding. These are individual examples, with five-split comparisons in the supplement. [Vector PDF](results/bio_main/publication/population_placement.pdf)

We traced the saved MacParland split 0 sketches at `k = 16`. Both use $d=0.1308609$ (rounded) and all 16 representatives are native. Replay matched both ordered sketches. CLUSTERFUCKS-AM-bio reaches 62.05% macro recall versus 51.51% for CLUSTERFUCKS-AM. At the first iteration, both offsets select a Hepatocyte 4 cell but choose different representatives while both candidate circles are nonempty.

## Why the AM variants behave differently

Does the theoretically motivated offset also preserve smaller cell populations? The saved MacParland trace illustrates how the offset changes the candidate set. The factorial separates that effect from the fallback rule.

The pivot-fallback curves are nonmonotonic in offset. Averaged across the matched runs, cross-label choices occur in 15.4% of native iterations at $2/3$ versus 14.9% at 1 with pivot fallback. At these offsets, the backward scan raises those averages to 37.9% and 42.9%. On Muraro at `k = 8`, shorter offset with pivot fallback improves recall even though it produces more cross-label selections than offset $d$ with pivot fallback. On SCAtlasHCL at `k = 32`, shortening the offset **under backward scanning** lowers recall. At fixed $d=0.06$ on Muraro, both production variants average 20 centers, but CLUSTERFUCKS-AM-bio has 74.8% recall and CLUSTERFUCKS-AM has 52.6%. We see an offset-dependent change in candidate composition, plus fallback and path-dependent effects. The simple small-population overshoot hypothesis only accounts for part of the observed behavior.

At zero offset the two rules select identical ordered sketches, with no fallback iterations. Backward scanning gains 1.24 matched recall points at $1/4$, including gains in all three cohorts. It loses 2.62–7.28 points at offsets $1/3$ through 1, with the largest loss at $2/3$. At $2/3$, backward scanning lowers matched Hausdorff distance (0.1464 versus 0.1575) and reduces cross-label choices **among candidate selections** (36.85% versus 48.94%). It also makes cross-label choices on 41.37% of fallback iterations, compared with zero for pivot fallback, and raises mean native extinctions from 8.11 to 9.24. The two conditional rates describe the trajectories produced by each rule, since a fallback can change which candidate sets are seen later.

**Generalization depends on which rare cells and which budget.** On the 13 embeddings outside the pilot, zero offset gains 0.67 pp over CLUSTERFUCKS-AM-bio on the two rarest types and loses 3.02 pp to Hopper. On the six eligible outside-pilot embeddings for the below-1% definition, it gains 4.03 pp over CLUSTERFUCKS-AM-bio and 3.14 pp over Hopper, while trailing CLUSTERFUCKS-L by 1.86 pp. The two-rarest difference versus CLUSTERFUCKS-AM-bio ranges from +17.36 pp on PBMC3k t-SNE to −10.00 pp on Muraro. Across all embeddings at `k = 128`, zero offset reaches 73.35% on the two rarest and 60.23% below 1%, versus 70.95% and 56.53% for CLUSTERFUCKS-AM-bio. CLUSTERFUCKS-L and Hopper lead zero offset on two-rarest recall at both smaller budgets.

![Matched-budget offset and fallback curves](results/am_offset_factorial/offset_factorial_matched.png)

**Figure 9. Offset × fallback at matched budgets.** Panels summarize coverage, recall, and representative choices across offsets and fallback rules. Cohort means weight the three matched budgets equally after averaging five splits. The aggregate weights the three cohorts equally. The zero-offset rules select identical ordered sketches, while the sign of the recall effect changes with offset. [Vector PDF](results/am_offset_factorial/offset_factorial_matched.pdf)

[Full factorial, fixed-radius results, MacParland trace, and native subsets](BIO_SUPPLEMENTARY.md#am-offset-and-fallback)

## Higher-dimensional biological sketching

We extend the fixed-budget benchmark to compare all five CLUSTERFUCKS variants, both centroid variants, Hopper, Treehopper, scValue, and uniform random sampling on PBMC3k PCA. We use dimensions `D = 2, 5, 10, 20, 50` and sketch budgets `k = 32, 64, 128`, with an additional budget of `k = 16` at 50D.

All algorithms use the same PCA coordinates, training instances, and ten stratified train/test splits. Only scValue has access to cell-type labels during sketch selection.

Unlike the previous biological experiments, which use 2D UMAP and t-SNE embeddings, this benchmark allows us to evaluate scValue in higher-dimensional PCA space, closer to its original experimental setting. The [complete CSV](results/highd_bio/pbmc3k_transductive.csv) also contains exploratory results at 30D and a 10% sketch budget. Huang et al. tested this budget fraction, although their annotation experiments used different datasets and evaluation models. [Huang et al., Figure 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC12165832/)

The PCA representation is transductive, since it was computed before splitting the dataset. Hausdorff distance measures coverage of the full dataset, while macro recall and accuracy are evaluated on held-out cells. Rare-type preservation measures the fraction of the two least abundant cell types represented in the sketch. Construction times exclude shared PCA preprocessing and evaluation. Since the algorithms were benchmarked in separate timing batches, runtime comparisons should be interpreted with some caution.

Additional experiments on [PBMC68k](results/highd_bio/pbmc68k_transductive.csv) and [training-only PCA](results/highd_bio/pbmc3k_inductive.csv) are currently incomplete and are not included in the following comparisons.

![Effect of PCA dimensionality on biological sketching at k = 32, 64, and 128](results/highd_bio/pbmc3k_paper_dimensions.png)

**Figure 10. PBMC3k PCA across dimensions.** Columns show `k = 32, 64, 128` for six representative algorithms. Hausdorff distance and construction time are normalized against Hopper at the same dimension and budget, using the unrounded means across ten splits. Runtime uses a logarithmic axis, and each row shares its y-axis limits across budgets. The supplementary figure includes all eleven algorithms.

[Dimensionality figure PDF](results/highd_bio/pbmc3k_paper_dimensions.pdf)

Most geometric algorithms achieve their highest macro recall around 5D–10D, after which their performance generally deteriorates. However, the extent of this deterioration varies considerably between algorithms. In particular, AM retains much more of its recall performance at higher dimensions than W or centroid.

Interestingly, the differences in Hausdorff distance between geometric algorithms remain relatively small at matched budgets, even when their differences in macro recall become substantial. This suggests that where we place the centers matters for biological prediction, even when the centers cover the dataset almost equally well in terms of worst-case distance.

![Matched-budget sketching at 50D over four budgets](results/highd_bio/pbmc3k_paper_budgets_50d.png)

**Figure 11. PBMC3k at 50D.** Each point represents the mean over ten matched splits, with lines connecting increasing sketch budgets. Since scValue's Hausdorff distances are substantially larger than those of the geometric algorithms, we omit the empty interval between the two ranges (0.360–0.401 and 0.617–1.013) to make the differences between geometric algorithms visible. The runtime axis is logarithmic. Uniform sampling is omitted from the figure but retained in the numerical results.

Runtime measurements come from separate timing batches, and scValue's worker count was capped at two in the `k = 16` experiment.

[50D vector PDF](results/highd_bio/pbmc3k_paper_budgets_50d.pdf) · [50D setting means](results/highd_bio/pbmc3k_50d_setting_means.csv)

**Macro recall.** Surprisingly, CLUSTERFUCKS-AM remains our strongest algorithm for biological prediction even at 50D. Across the original 15 dimension–budget settings, AM achieves the highest mean macro recall (80.12%, compared to 77.50% for scValue). It also achieves the highest mean recall at both 20D and 50D when averaging across budgets.

At 50D, AM beats every tested algorithm at `k = 16` and `k = 32`, outperforming scValue by 2.46 and 12.44 percentage points, respectively. Although scValue leads at `k = 64` and `128`, AM still achieves the highest mean recall across all four budgets (74.55% versus 72.15%). L also outperforms scValue by 4.06 percentage points at `k = 32`.

In contrast, W and W11's mean recall drops from approximately 88% at 10D to 60–61% at 50D across the original three budgets. W-best4 recovers much of this loss, achieving 70.29% at 50D while still restricting its candidate offsets to the same two-dimensional plane.

The difference between AM and W is particularly interesting. Both restrict their target offsets to low-dimensional directions, yet their biological performance deteriorates very differently as dimensionality increases. One possible explanation is that AM's much smaller candidate neighborhood limits how aggressively it moves centers to optimize local coverage. However, we have not established whether the adaptive neighborhood radius, the direction of the offset, or some other property of AM is responsible for its recall advantage.

Across both the planar and PCA benchmarks, every CLUSTERFUCKS variant completely clusterfucks scValue on Hausdorff distance and recorded runtime. More surprisingly, scValue often fails to preserve rare cell types despite knowing exactly which cells belong to those types. At 50D and `k = 16`, AM achieves 95% rare-type preservation compared to 15% for scValue, while also achieving higher macro recall.

scValue does perform better in some settings. In particular, it achieves the highest macro recall at `k = 64` and `128` in 50D and wins Gini outright in 8 of 24 settings in the selected optimized planar comparison. However, AM achieves higher mean macro recall across both the full PBMC3k PCA benchmark and the four-budget 50D comparison.

[PCA design, full tables, and clusterfuck summaries](BIO_SUPPLEMENTARY.md#high-dimensional-benchmark-details)

## Limitations and conclusions

**The overall macro recall winner changes with the aggregation.** On the full panel, centroid leads the embedding mean, CLUSTERFUCKS-AM-bio leads the biological-dataset mean, and CLUSTERFUCKS-W leads the biological-dataset median. Centroid has the lowest Hausdorff distance under all three. These rankings, paired gaps, and leave-one-out ranges are descriptive. They do not establish statistical superiority, and views or resampled splits of the same cohort do not constitute independent replications.

The planar coordinates are transductive. Cell-type labels are held out from geometric selection, but the embedding already sees the held-out coordinates. The optimized comparison evaluates complete fixed-budget pipelines, including Gonzalez top-up. The adaptive SCAtlasHCL sweep, offset ablations, and fully native subsets help isolate placement effects in particular settings.

On that complete adaptive panel, Hopper and Gonzalez tie for mean recall on the two rarest types. The Hopper lead depends on the human pancreas cohort. These results complement the selected optimized comparison with a different wrapper, roster, and panel. [Complete panel](BIO_SUPPLEMENTARY.md#complete-16-embedding-adaptive-analysis) · [Ranking robustness](BIO_SUPPLEMENTARY.md#ranking-robustness)

Better geometric coverage can save centers without improving label transfer. Around one representative per type, an omitted population can wipe out recall for the whole type. At the three common adaptive budgets, the mean W–Hopper recall gap is just −0.05 points, compared with −3.67 points in the smaller sweep. CLUSTERFUCKS-AM-bio fucks up the least on mean recall in the selected optimized benchmark, but the winner changes with the embedding, budget, and metric. These experiments describe the saved settings. The separated-disk guarantees concern the model in [BIO_PROOFS.md](BIO_PROOFS.md).
