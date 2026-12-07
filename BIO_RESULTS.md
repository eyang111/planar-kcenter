# Biological sketching results

For the geometric experiments, see [RESULTS.md](RESULTS.md). Here, we're clusterfucking some actual cells. Our main benchmark covers eight planar single-cell embeddings: CellBench, SCAtlasHCL, Muraro pancreas, MacParland liver, PBMC3k UMAP, PBMC3k t-SNE, Zheng68k t-SNE, and Tabula Sapiens bone marrow. The goal is not just to cover cells efficiently, but to see whether the resulting sketches retain anything biologically useful. [Biological supplement](BIO_SUPPLEMENTARY.md)

## Does better coverage mean better biological prediction?

So far, we have primarily evaluated the CLUSTERFUCKS based on geometric coverage and runtime. However, does better geometric coverage actually translate into better biological prediction?

We proved that CLUSTERFUCKS-AM with offset $d$ uses one center per separated random disk and achieves perfect macro recall with high probability as the sample size increases, when each disk corresponds to a cell type.
[Separated-disk covering proof](PROOFS.md#clusterfucks-am-optimality-on-multiple-separated-disks) · [Perfect-recall proof](BIO_PROOFS.md#optimally-clusterfucking-cells-with-clusterfucks-am)

After benchmarking offsets of $d$ and $2d/3$ on real embeddings, I found that biology does not give a shit about my proof. Across the MacParland, Muraro, and SCAtlasHCL offset experiments, the $2d/3$ offset achieves higher mean macro recall under both fallback rules. We therefore introduce CLUSTERFUCKS-AM-bio, which uses an offset of $2d/3$ and falls back to the leftmost uncovered point.

**Does AM-bio have an optimality proof?** No.

**Can it tell apart a T cell from a Megakaryocyte?** No.

**Does it give a shit about biology?** Technically, no. Emotionally, yes.

For these two examples, we use 20 splits on PBMC3k UMAP and 10 on Zheng68k t-SNE. We select centers from 80% of the cells without using cell-type labels and predict the labels of the remaining 20% using 1-NN classification.

**PBMC3k UMAP.** At $d=0.06$, CLUSTERFUCKS-W and centroid use approximately 38 centers, compared to 55 for Hopper, while achieving comparable macro recall. CLUSTERFUCKS-AM-bio uses 47.3 centers and achieves 93.2% macro recall, preserving both rarest cell types on all 20 splits.

Interestingly, uniformly sampling 40 cells from the same dataset achieves only 74.6% macro recall and fails to preserve megakaryocytes and dendritic cells in 78% and 56% of draws, respectively, across 200 draws (10 per split). Thus, even at comparable sketch sizes, geometric selection preserves considerably more cell-type information than uniform sampling.

**Zheng68k t-SNE.** We observe a similar reduction in center count on the larger Zheng68k dataset, although the differences in macro recall are much smaller. At $d=0.03$, centroid uses 318.3 centers and achieves 49.5% macro recall, compared to Hopper's 418.8 centers and 48.7% recall. W uses even fewer centers (313.5), but its recall drops to 45.5%.

These experiments raise an interesting question: if the CLUSTERFUCKS can cover the same dataset with fewer representatives, can they make better use of the representatives when we give all algorithms the same sketch budget?

[Sketching results](results/bio_sketch.csv) · [Per-type results](results/bio_types.csv) · [Matched k = 8 comparison](results/bio_k8.csv) · [UMAP centers](results/bio_umap_centers.csv)

## Fixed-radius covering

For the eight-embedding benchmark, we select representatives in five stratified 80/20 splits and predict held-out labels by 1-NN. The planar embeddings were computed before splitting. Geometric methods select on coordinates alone. scValue also gets the training cell-type labels.

- **Macro recall** averages the fraction of correctly classified held-out cells within each type, giving every type present in the test split equal weight. **Accuracy** gives every held-out cell equal weight.
- **Hausdorff distance** is the maximum distance from any cell in the full embedding to its nearest sketch representative. **Construction time** measures the work of selecting the sketch, including any radius trials and top-up. We use the median of the timed constructions for each split.
- **Gini** measures inequality in sketch cell-type proportions, including zeros for absent types. Lower Gini means a more even composition. **Rare-type preservation** is the fraction of the two least abundant types in the full embedding represented in the sketch.

We test fixed radii of 0.03, 0.06, and 0.12. [Fixed-radius results](results/bio_main/fixed_runs.csv)

At $d=0.06$, CLUSTERFUCKS-AM-bio uses fewer centers than Hopper on seven of eight embeddings, with a mean reduction of 10.68%, a 3.22× speedup, and 1.63 percentage points higher macro recall. CLUSTERFUCKS-L uses 17.46% fewer centers and runs 4.29× as fast, while centroid uses 28.90% fewer centers and runs 3.16× as fast. Relative improvements weight embeddings equally. [Fixed-radius measurements](results/bio_main/fixed_runs.csv)

![Figure 1. Fixed-radius sketching.](results/bio_main/publication/fixed_radius.png)

**Figure 1. Fixed-radius sketching.** (a) Achieved center count, (b) held-out macro recall, (c) construction time on a log scale, and (d) full-embedding Hausdorff distance, all versus input radius. Each point averages five split measurements within each embedding, then weights the eight embeddings equally. The legend gives the seven methods with complete fixed-radius results. [Vector PDF](results/bio_main/publication/fixed_radius.pdf)

## Matched-budget biological sketching

We compare all 11 methods at budgets of 32, 64, and 128. For the radius-based methods, the optimized wrapper tries preset radii, takes the largest cover that fits the budget, and fills the remaining slots by farthest-first selection. [Controlled results](results/bio_main/optimized_panel_comparison/metric_means.csv) · [Protocols and timing audit](BIO_SUPPLEMENTARY.md#protocols-and-reproducibility)

Averaging held-out macro recall equally across all three budgets and eight embeddings, CLUSTERFUCKS-AM-bio achieves the highest recall (74.43%), while Treehopper achieves the lowest (71.15%). Meanwhile, scValue sees the training cell-type labels but still achieves lower recall than AM-bio (72.42%). AM-bio leads at budgets 32 and 64. Hopper leads at 128.

Across all three budgets, our methods lead five of the six aggregate metrics. L has the lowest Hausdorff distance and Gini, CLUSTERFUCKS-AM-bio has the highest macro recall and rare-type preservation, and centroid-best4 has the highest accuracy. Treehopper remains the fastest.

![Figure 2. Controlled optimized benchmark.](results/bio_main/publication/optimized_matched_budget.png)

**Figure 2. Matched-budget sketching performance across eight biological embeddings.** (a) Held-out macro recall, (b) Hausdorff distance to the full embedding, (c) sketch construction time (log scale), and (d) fraction of the two rarest cell types in the full embedding represented in the sketch. For each budget, we average over five train/test splits per embedding and weight all eight embeddings equally. Construction times are averaged using the median runtime of each split. [Vector PDF](results/bio_main/publication/optimized_matched_budget.pdf)

AM-bio selects an average of 19.5, 44.8, and 77.5 native representatives at budgets 32, 64, and 128, respectively. This comparison measures the complete pipeline, including farthest-first top-up. The adaptive and fully native comparisons below let us ask how much the cover's own placements contribute. [Run data and native counts](results/bio_main/optimized_panel_comparison/runs.csv)

### Rare types and sketch composition

CLUSTERFUCKS-L has the lowest mean Gini (0.4343), and CLUSTERFUCKS-AM-bio preserves the most rare types on average (70.42% versus 50.00% for scValue).

Rare-type preservation varies considerably across embeddings. On PBMC3k UMAP at a budget of 32, CLUSTERFUCKS-L and CLUSTERFUCKS-AM-bio represent both rarest types on every split, versus 50% preservation for scValue. On Zheng68k t-SNE, scValue quadruples its budget and stays at 50%, while L rises from 60% to 90%.

On Tabula Sapiens bone marrow, nearly everyone gets clusterfucked. scValue and CLUSTERFUCKS-AM-bio stay at 0%, while W-best4 reaches only 10% at budgets 64 and 128. What makes a rare type easy to preserve?

[Accuracy, Gini, and per-embedding figures](BIO_SUPPLEMENTARY.md#selected-optimized-benchmark)

### Hausdorff–runtime tradeoffs

Hopper and Treehopper were designed for geometric sketching of single-cell data. Across seven methods and 16 datasets, Treehopper ranked first in Hausdorff distance, with a mean rank of 1.3. Huang et al. label it Hopper in Table 4. Here, Hopper means the exact farthest-first method, and Treehopper means its partitioned variant. [Huang et al., Table 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC12165832/#bbaf279-T4) · [DeMeo and Berger](https://pmc.ncbi.nlm.nih.gov/articles/PMC7355272/)

L and AM-bio each beat exact Hopper on both Hausdorff distance and runtime in 21 of 24 settings. L reduces Hausdorff distance by 7.14% on average while running 2.45× as fast.

Treehopper is considerably harder to beat on runtime. CLUSTERFUCKS-AM-bio reduces Hausdorff distance by 19.61% on average, but Treehopper is faster in every setting.

![Figure 3. Aggregate pairwise tradeoffs across the eight embeddings.](results/bio_main/publication/optimized_pareto_aggregate.png)

**Figure 3. Aggregate pairwise tradeoffs.** Each point gives one algorithm's equal-weight mean across 24 embedding–budget settings in the controlled optimized benchmark. Each setting contributes its five-split mean. All eleven algorithms are shown. Dashed lines connect the Pareto frontier of the unrounded aggregate means for each objective pair. CLUSTERFUCKS-AM-bio is the sole frontier member for recall and rare-type preservation. Construction time uses a logarithmic axis. [Vector PDF](results/bio_main/publication/optimized_pareto_aggregate.pdf) · [Budget-specific panels](BIO_SUPPLEMENTARY.md#budget-specific-pairwise-tradeoffs)

A method dominates another if it is at least as good on every objective and strictly better on at least one. The primary objectives are lower Hausdorff distance, lower construction time, and higher macro recall. The secondary objectives are lower Gini, higher rare-type preservation, and higher accuracy. [Frontier counts](results/bio_main/optimized_panel_comparison/frontier_counts.csv)

Treehopper and CLUSTERFUCKS-L are on the three-objective frontier in all 24 settings. Treehopper's consistent Pareto frontier membership is largely attributable to its speed rather than its coverage or recall. On Hausdorff distance and recall alone, Treehopper is nondominated in 1 of 24 settings and L in 12. [Pairwise counts and results by setting](results/bio_main/optimized_panel_comparison/primary_dominance.csv)

CLUSTERFUCKS-AM-bio gains 2.01 points of macro recall over scValue and 1.49 points over Hopper. By the ratio of means, scValue takes 109.8× as long to construct a sketch as AM-bio and has 2.63× the Hausdorff distance. [scValue comparisons](results/bio_main/optimized_panel_comparison/pairwise_summary.csv)

After subtracting the mean across methods within each embedding–budget setting, the Pearson correlation is −0.207 between Hausdorff distance and macro recall and −0.507 between Gini and rare-type preservation. Better geometric coverage is only weakly associated with higher macro recall, while a more even sketch composition is more strongly associated with rare-type preservation. The Gini association weakens when we exclude scValue. [Controlled correlations](results/bio_main/optimized_panel_comparison/correlations.csv)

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

For a single metric $m$, use $\mathrm{CF}_m=\mathrm{CF}_{\{m\}}$ for either rate. Relative to the chosen comparator, objectives, and evaluation instances, an algorithm is **unclusterfucked** if the comparator never dominates it, **partially clusterfucked** if the comparator dominates it in some but fewer than all instances, and **completely clusterfucked** if the comparator dominates it in every instance.

**Clusterfuck severity** asks how badly a method gets clusterfucked. Write $a$ for the comparator's metric value and $c$ for the variant's. For positive Hausdorff distances and runtimes, severity is $\log_2(a/c)$. For metrics on $[0,1]$, severity is $100(c-a)$ when higher is better and $100(a-c)$ when lower is better. Negative values mean the variant gets **reverse-clusterfucked**. Family-wise severity takes the best variant per metric and setting. The unconditional mean includes wins, ties, and losses. [Full definitions, edge cases, and severity results](BIO_SUPPLEMENTARY.md#clusterfuck-definitions-and-severity)

**Optimized planar benchmark.** We compare unrounded five-split means in 24 embedding–budget settings.

- CLUSTERFUCKS-AM-bio completely clusterfucks scValue on Hausdorff distance and runtime. With recall included, it clusterfucks scValue in 14 of 24 settings and Hopper in 16. Treehopper stays unclusterfucked by the family whenever runtime is included. On Hausdorff distance and recall alone, the family beats it in 22 of 24 settings.
- The family wins on Hausdorff distance in all 24 settings against both Hopper and scValue. The geometric mean improvement factors are 1.10× and 2.74×, respectively. The same frequency can hide very different severity.
- Treehopper reverse-clusterfucks even the fastest family variant on runtime in all 24 settings, with a 3.32× geometric mean speedup. AM-bio beats scValue by 2.66 Gini points on average. On runtime, its 196.52× geometric mean improvement over scValue summarizes paired log severities. The 109.8× above is the ratio of arithmetic means.

![Figure 4. Within-setting frontiers and clusterfuck rates.](results/bio_main/publication/optimized_dominance.png)

**Figure 4. Within-setting frontiers and clusterfuck rates.** (a) Number of settings in which each method is nondominated and (b) number in which at least one CLUSTERFUCKS variant dominates each comparator. Both panels use the five-split means of each of the 24 embedding–budget settings. The primary three are Hausdorff distance, construction time, and macro recall. [Vector PDF](results/bio_main/publication/optimized_dominance.pdf)

Being state of the art does not confer immunity to clusterfucking.

## When does geometric sketching work?

Why are the CLUSTERFUCKS so good at preserving rare cell types without knowing anything about biology? If a cell in the point set being covered lies more than $d$ from every cell of another type in that set, any valid $d$-cover with centers drawn from that set must include a representative of its type. On the full PBMC3k UMAP and Zheng68k t-SNE embeddings, centroid, CLUSTERFUCKS-W, and Hopper preserve the type in all 62 type–radius settings that satisfy this margin condition. The CLUSTERFUCKS often need fewer centers than farthest-first to cover the same set of points. They may simply be wasting fewer centers on common ones. [Rare-type margin proof](BIO_PROOFS.md#cell-type-preservation) · [Margin validation](BIO_SUPPLEMENTARY.md#rare-type-margin-validation)

### Near one representative per cell type

SCAtlasHCL gives us a real embedding with visually distinct populations. Its published RNA UMAP contains 23,089 cells from 42 human cell lines after merging the paired runs for Caco-2, SCC-4, and MDA-MB-231. We use the same five stratified 80/20 splits for its optimized and adaptive comparisons. [Zhu et al. (2023), Figure 1](https://www.nature.com/articles/s41467-023-43991-9#Fig1) · [RNA viewer](https://db.cngb.org/cdcp/scatlashcl/sc_rna)

**Does it look like separated disks?** Locally, yes. On average, 99.54% of a cell's ten nearest neighbors belong to its own line. If nearby cells usually share a label, putting every cell closer to a representative seems like a good way to improve recall. The full populations are messier. Six lines share a published coordinate with another line, and at $d=0.06$ only eight lines both fit inside one input-centered ball and lie more than $d$ from all other lines. [Per-line geometry](results/scatlashcl/cell_line_geometry.csv)

**Fixed-radius covering.** CLUSTERFUCKS-AM uses fewer centers than Gonzalez at the two tighter radii. At $d=0.03$, it uses 100 centers versus 133 for Gonzalez. CLUSTERFUCKS-W uses the fewest centers of the three at every radius. [Geometric runs](results/scatlashcl/geometry.csv)

With one label per representative, macro recall cannot exceed $k/42$ for $k<42$. At $k=8$, both AM variants, Hopper, and scValue are already near the 19.05% ceiling. At $k=32$, CLUSTERFUCKS-AM leads the optimized comparison at **74.28%**, ahead of Hopper at 72.06%. The AM cover contributes seven native centers on average at that budget. How do the methods compare when they can fill the budget with their own placements? [Optimized and fixed-radius runs](results/scatlashcl/bio_runs.csv) · [Summary metrics](results/scatlashcl/bio_summary.csv)

We use adaptive radius search for five radius-based methods and native fixed-budget Hopper at every integer budget from 8 to 42. Each point averages five splits. Normalized recall divides by $\min(1,k/42)$, and native fraction is the share of representatives selected before top-up. We time five constructions after a warm-up for each split and average the split medians. Shading in Figure 5 identifies the separate timing batches. [Full sweep](results/scatlashcl/adaptive_sweep_summary.csv)

![SCAtlasHCL paper figure with normalized recall, Hausdorff distance, and construction runtime](results/scatlashcl/adaptive_sweep_paper.png)

**Figure 5. SCAtlasHCL adaptive sweep.** Normalized recall, Hausdorff distance, and construction time at ten budgets, each averaged over five splits. Normalized recall divides by the ceiling $\min(1,k/42)$. Runtime shading marks separate timing batches. [Vector PDF](results/scatlashcl/adaptive_sweep_paper.pdf)

CLUSTERFUCKS-AM-bio leads recall at every adaptive budget from **32 through 41** and beats Hopper from **22 through 42**. At a budget of 32, it reaches 75.13% recall with 32 lines represented and all 32 centers native on every split. W takes the recall lead at 42, with all centers native on every split.

The recall and Hausdorff winners differ at **28 of 35** budgets. At a budget of 32, W has the lowest Hausdorff distance (0.10919 versus 0.13589 for AM-bio) and the lowest recall (67.88% versus 75.13%). Across all 35 budgets, CLUSTERFUCKS-AM-bio gains 4.21 percentage points of mean macro recall over W, of which 3.79 points (90%) come from cell lines represented by only one of the two sketches. Even here, where neighbors almost always share a label, the better geometric cover can give worse predictions by leaving some populations unrepresented. To understand how population geometry affects this behavior, we vary population spacing directly in our synthetic experiments. [Paired sweep](results/scatlashcl/adaptive_sweep_paired.csv) · [Recall decomposition](results/bio_geometry/recall_decomposition/paired_contributions.csv)

[Full sweep, native-only subset, and optimized small budgets](BIO_SUPPLEMENTARY.md#scatlashcl-small-budgets-and-adaptive-sweep)

### What happens when we perturb the disks?

The reference model has eight equal-radius disks with 220 points per disk, center spacing $6R$, and uniform sampling. We vary spacing, radial density, ellipse aspect ratio, population size imbalance, radius imbalance, and label intermingling separately. The truncated Gaussian keeps disk support. The ellipses preserve area, and the radius and size sweeps keep the mean radius and total population size fixed, respectively. For intermingling we exchange labels between neighboring populations while keeping the full set of coordinates and population counts fixed. Across the label-exchange levels, the stratified split can change which points are in training.

We use six cloud seeds per setting and three stratified 80/20 splits per seed. All methods see the same training set and held-out cells on each split. We use the fixed radii $d/R\in\{1.15,1.5,1.85\}$ and adaptive budgets `k = 6, 7, 8, 9, 10`. Fixed-radius uniform sampling takes the shortest prefix of a uniform training-point permutation that covers the training set at radius $d$. At matched budgets, it takes exactly $k$ points from that permutation. Hopper and Treehopper use their native fixed-budget methods. Rare-type preservation is the fraction of the two smallest types represented, with ties favoring the same two types as in the imbalance sweep. Means first average splits within each cloud seed. The bands show one SD across cloud means for CLUSTERFUCKS-AM-bio and Hopper.

**Separated disks.** At $d=1.5R$, the optimum is eight centers on every reference split. CLUSTERFUCKS-AM-bio, CLUSTERFUCKS-W, and centroid attain it on all 18 splits. CLUSTERFUCKS-AM averages 8.89 centers and attains it on 8 of 18 splits. Hopper averages 15.33 and Treehopper 15.78. At $d=1.85R$, CLUSTERFUCKS-AM attains eight centers on all 18 splits. At `k = 8`, the two AM variants, L, W, centroid, and Hopper all reach 100% recall with fully native sketches. On this reference input, the fixed-radius covering advantage does not translate into a matched-budget recall advantage over Hopper.

![Population spacing, fixed-radius covering, and matched-budget label transfer](results/bio_synthetic/overlap_covering_and_recall.png)

**Figure 6. Synthetic population spacing.** The top row shows means and one SD across the six cloud means. The dotted line marks the certified optimum of one center per population in the separated regime. The bottom row uses example sketches at seed 701, split 0, and `k = 8`, with shared coordinates and limits within each column. The intermediate case ($2.25R$ spacing) has disjoint disk supports, but 91.22% of cells are within covering radius $1.5R$ of another population on average. At $1.5R$ spacing, the disk supports intersect and this fraction reaches 100%. [Vector PDF](results/bio_synthetic/overlap_covering_and_recall.pdf) · [Setting means and seed SDs](results/bio_synthetic/setting_means.csv)

**Overlap and shape.** At $k=8$, CLUSTERFUCKS-AM-bio trails Hopper at spacing $2.25R$ and pulls ahead at $1.5R$. Stretching the disks into ellipses raises the fixed-radius center count, yet both AM variants, L, W, and centroid still reach 100% recall with eight native representatives at aspect ratio 4.

**Size imbalance and mixed labels.** Several geometric methods keep both rare types even at the largest size imbalance. Label mixing is harder. With 40% label exchange, W preserves 83.33% of the two rarest types, yet gets just 52.34% macro recall. Keeping a representative of a type is one condition for recall. Its neighbors can still belong to the wrong type.

**Where CLUSTERFUCKS-W loses recall under strong overlap.** At $k=8$, W covers the points better than Hopper ($1.50R$ versus $1.59R$ Hausdorff distance) and matches it on rare-type preservation, yet loses 6.30 macro recall points. Across the 18 matched trials, the gap is **−7.20 points from populations represented by only one sketch** and **+0.90 points from populations represented by both**. Figure 7 shows how that happens. W omits P2 and P6 entirely, and the two sketches give P4 and P5 different 1-NN regions.

![Nearest-neighbor classification regions and per-population recall at strongest overlap](results/bio_synthetic/overlap_classification_regions.png)

**Figure 7. Label transfer at strongest overlap.** In the displayed $k=8$ split, shading gives the predicted label, dots give the true held-out label, and rings mark errors. A dash in the recall strip means the population has no representative and its recall is zero. [Vector PDF](results/bio_synthetic/overlap_classification_regions.pdf) · [Per-population recall and representative counts](results/bio_synthetic/overlap_population_recall.csv) · [Error accounting by trial](results/bio_synthetic/overlap_error_attribution.csv)

[Full synthetic perturbation sweeps](BIO_SUPPLEMENTARY.md#synthetic-perturbations)

### Where the representatives go

Does omission also explain the recall gaps on real embeddings? We compare matched sketches from a separate adaptive analysis covering 16 embeddings, focusing on budgets near one representative per type.

Rare-type representation asks whether a type gets any representative. Held-out recall also depends on where those representatives land and which labels win near a boundary.

**The synthetic pattern appears near one representative per type.** At budgets between half and one times the number of types, CLUSTERFUCKS-W has lower mean Hausdorff distance than Hopper (0.137 versus 0.168), but represents fewer types and loses **3.67 recall points**. Types present in only one sketch account for −4.21 points, while jointly represented types contribute +0.54. The same pattern holds in fully native pairs. At the three common budgets, the W–Hopper gap is just −0.05 points. The smaller-budget averages give each setting equal weight and include more SCAtlasHCL settings than any other embedding.

AM-bio also gains recall by keeping more populations represented. Near one representative per type, it gains 2.77 points over CLUSTERFUCKS-AM, with 2.11 points coming from types present in only one sketch.

The paired PBMC3k views show how much the embedding matters. At $k=32$, CLUSTERFUCKS-AM-bio's recall gap against Hopper goes from +4.14 points on UMAP to −8.74 on t-SNE, mostly through omissions. The points are the same cells with the same labels and splits. [Population geometry and allocation on the complete panel](BIO_SUPPLEMENTARY.md#complete-16-embedding-adaptive-analysis)

![Figure 8. Example sketches on SCAtlasHCL and MacParland.](results/bio_main/publication/population_placement.png)

**Figure 8. Example sketches on SCAtlasHCL and MacParland.** Each panel shows the full embedding and an adaptive sketch from split 0. Labels give the held-out macro recall, number of represented types, and representative counts for the two smallest populations in the displayed embedding. These are individual examples, with five-split comparisons in the supplement. [Vector PDF](results/bio_main/publication/population_placement.pdf)

## Why the AM variants behave differently

CLUSTERFUCKS-AM and CLUSTERFUCKS-AM-bio differ in two ways. From the leftmost uncovered point, the pivot, AM shifts its target by $d$ and AM-bio shifts it by $2d/3$. When the target neighborhood has no eligible candidate, AM scans backward for a center and AM-bio selects the pivot. A longer shift might skip smaller populations near the left frontier.

We vary the offset and fallback independently on MacParland, Muraro, and SCAtlasHCL. A **cross-label selection** picks a center with a different label from the pivot. A **native population extinction** occurs when an iteration covers the last uncovered points of a type that still has no representative in the native cover. We use labels to diagnose these events after selection.

**Shorter offsets do not consistently improve recall.** With pivot fallback on Muraro at $k=8$, shifting by $2d/3$ improves recall over shifting by $d$, despite producing more cross-label selections. Under backward scanning on SCAtlasHCL at $k=32$, shortening the offset lowers recall.

**Fallback can change which populations survive.** At offset $2d/3$, backward scanning raises mean native extinctions from 8.11 to 9.24 and lowers matched-budget recall. At fixed $d=0.06$, pivot fallback represents 35 of 45 type–split observations below 1% training abundance, versus 29 with backward scanning. At zero offset the rules select identical ordered sketches because neither needs a fallback.

**Every center changes the next decision.** On MacParland at $k=16$, both variants use the same radius and all 16 centers are native. They pick different Hepatocyte 4 cells on the first iteration, while both candidate neighborhoods contain eligible points. By the time AM covers the last uncovered cholangiocytes and portal endothelial cells, changing the offset alone in that same state would still omit both populations. AM-bio has already represented both along its own trajectory. It reaches 62.05% macro recall versus 51.51% for AM on this split. [Split 0 trace](results/am_offsets/macparland_trace.pdf) · [Choices from the same uncovered state](results/am_offsets/macparland_same_state_choices.csv)

![Matched-budget offset and fallback curves](results/am_offset_factorial/offset_factorial_matched.png)

**Figure 9. Offset × fallback at matched budgets.** Panels summarize coverage, recall, and representative choices across offsets and fallback rules. Cohort means weight the three matched budgets equally after averaging five splits. The aggregate weights the three cohorts equally. The zero-offset rules select identical ordered sketches, while the sign of the recall effect changes with offset. [Vector PDF](results/am_offset_factorial/offset_factorial_matched.pdf)

[Full factorial, fixed-radius results, MacParland trace, and native subsets](BIO_SUPPLEMENTARY.md#am-offset-and-fallback) · [Zero-offset results](BIO_SUPPLEMENTARY.md#zero-offset-am-as-a-rare-cell-sketcher)

## Higher-dimensional biological sketching

We extend the fixed-budget benchmark to compare all five CLUSTERFUCKS variants, both centroid variants, Hopper, Treehopper, scValue, and uniform random sampling on PBMC3k PCA. We use dimensions `D = 2, 5, 10, 20, 50` and sketch budgets `k = 32, 64, 128`, with an additional budget of `k = 16` at 50D.

All algorithms use the same PCA coordinates, training instances, and ten stratified train/test splits. Only scValue has access to cell-type labels during sketch selection.

PBMC3k PCA lets us test scValue in a representation closer to the one used by Huang et al. The benchmark also asks whether algorithms designed for planar covering still select useful representatives as the dimension grows. [Full PCA results, including exploratory settings](results/highd_bio/pbmc3k_transductive.csv) · [Huang et al., Figure 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC12165832/)

We compute PCA before splitting. Construction time excludes shared PCA preprocessing and evaluation.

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

**Macro recall.** Surprisingly, CLUSTERFUCKS-AM-pc has the highest mean recall at 50D. Its underlying heuristic was designed to cover planar disks. Across the four budgets it averages 74.55% versus 72.15% for scValue. AM wins at 16 and 32, and scValue wins at 64 and 128. Averaged across all 15 settings in the three-budget dimensionality sweep, AM leads with 80.12% recall versus 77.50% for scValue.

In contrast, W and W11's mean recall drops from approximately 88% at 10D to 60–61% at 50D across budgets 32, 64, and 128. W-best4 recovers much of this loss, achieving 70.29% at 50D while still restricting its candidate offsets to the same two-dimensional plane.

The difference between AM and W is particularly interesting. Both restrict their target offsets to low-dimensional directions, yet their biological performance deteriorates very differently as dimensionality increases. One possible explanation is that AM's much smaller candidate neighborhood limits how aggressively it moves centers to optimize local coverage.

Across both the planar and PCA benchmarks, every CLUSTERFUCKS variant outperforms scValue on Hausdorff distance and recorded runtime in every setting. More surprisingly, scValue often fails to preserve rare cell types despite knowing exactly which cells belong to those types. At 50D and `k = 16`, AM achieves 95% rare-type preservation compared to 15% for scValue, while also achieving higher macro recall.

[PCA design, full tables, and clusterfuck summaries](BIO_SUPPLEMENTARY.md#high-dimensional-benchmark-details)

## Conclusions

The CLUSTERFUCKS were designed to cover points. They turn out to be good at biological sketching without knowing anything about cell types. In the primary planar benchmark, CLUSTERFUCKS-AM-bio fucks up the least on mean macro recall and preserves the most rare types. CLUSTERFUCKS-L has the lowest mean Hausdorff distance, and Treehopper is the fastest.

Better geometric coverage can save centers without improving label transfer. Near one representative per type, an omitted population can wipe out recall for the whole type. The synthetic controls and real-data recall decomposition show how that can happen even when the sketch reduces the worst-case distance to a representative.

CLUSTERFUCKS-AM's performance on 50D PCA was a surprise for an algorithm designed to cover planar disks. Across these experiments, the choice of center-selection strategy depends on population geometry, sketch budget, and whether we care most about coverage, prediction, or speed.

## Acknowledgements
CLUSTERFUCKS-AM-bio would like to thank the cells in the eight embeddings for their patience.
