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

[Historical timing and reproducibility](BIO_SUPPLEMENTARY.md#historical-timing-and-reproducibility)


[Original-panel Pareto figures](BIO_SUPPLEMENTARY.md#historical-hausdorffruntime-pareto-frontiers)

### Biological performance across eight single-cell embeddings

Across eight planar single-cell embeddings, we select sketch representatives from the training cells in five stratified 80/20 splits and predict held-out cell types by nearest-neighbor label transfer. We compare three input radii (`d = 0.03, 0.06, 0.12`) and three matched sketch budgets (`k = 32, 64, 128`). Hausdorff distance measures coverage of the full normalized embedding. [Panel results](results/bio_panel/am_summary.md)

#### Fixed-radius label transfer, center count, and runtime

As the input radius increases from `d = 0.03` to `0.12`, CLUSTERFUCKS-AM-bio goes from 187.90 to 16.60 centers on average, and held-out macro recall falls from 70.22% to 63.55%. At `d = 0.06`, it uses fewer centers than Hopper on seven of eight embeddings, with a 10.05% mean reduction, a 3.17× speedup, and 1.16 percentage points higher recall. L uses 17.03% fewer centers than Hopper and is 4.55× faster. Centroid uses 28.80% fewer centers and is 2.96× faster. Treehopper is 6.53× faster than Hopper and uses 33.99% more centers. Relative improvements weight embeddings equally. [Fixed-radius measurements](results/bio_panel/scvalue/rerun/evaluated_runs.csv)

[Original-panel fixed-radius figures](BIO_SUPPLEMENTARY.md#historical-fixed-radius-figures)

#### Matched-budget label transfer and geometric coverage

The coarse and optimized wrappers produce identical ordered representatives across all 1,200 matched-budget runs, so their biological and geometric results are identical, although their runtimes differ.

Among the label-free algorithms, CLUSTERFUCKS-AM-bio achieves the highest mean macro recall at all three budgets under these wrappers. At $k=32$, it reaches 66.07% compared with Hopper's 62.11%. By $k=128$, both round to 70.4%.

In conclusion, averaging held-out macro recall equally across all three budgets and eight embeddings, CLUSTERFUCKS-AM-bio fucks up the least (68.53%), while Treehopper fucks up the most (66.45%).

Under the adaptive wrapper, centroid-best4 achieves the highest label-free mean macro recall (68.26%), followed by W11 (68.06%) and CLUSTERFUCKS-AM-bio (67.89%).

[Original-panel matched-budget figures and timing](BIO_SUPPLEMENTARY.md#historical-matched-budget-figures-and-timing)

#### Label-informed scValue baseline

We evaluate Huang et al.'s scValue selector and the geometric methods on the same eight as-supplied embeddings and five saved stratified 80/20 splits. This adaptation gives scValue the normalized 2D training coordinates and cell-type labels. The geometric methods select from coordinates alone. Held-out cells and labels enter only at evaluation, although the embeddings themselves were made using the whole dataset. All 120 main and 80 small-budget scValue sketches contain exactly the requested number of distinct training representatives. [Rerun verification](results/bio_panel/scvalue/rerun/rerun_verification.csv) · [Implementation and reproducibility](README.md#label-informed-planar-scvalue-baseline)

[Original-panel scValue benchmark table](BIO_SUPPLEMENTARY.md#historical-scvalue-benchmark-table)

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

[Historical wrapper comparison figures](BIO_SUPPLEMENTARY.md#historical-wrapper-comparison-figures)

The fixed-radius comparison plots each geometric method at the mean center count achieved at each input radius and scValue at its tested budgets. The paired table includes all 92 exact-size coincidences, matched within each split. scValue has no point on the input-radius or fixed-radius runtime frontier plots. [Recall versus center count](results/bio_panel/scvalue/rerun/fixed_radius_and_scvalue_macro_recall.pdf) · [Hausdorff distance versus center count](results/bio_panel/scvalue/rerun/fixed_radius_and_scvalue_hausdorff_distance.pdf) · [Exact-size comparisons](results/bio_panel/scvalue/rerun/fixed_radius_exact_size_matches.csv)

[Method rankings by budget and overall](results/bio_panel/scvalue/rerun/rankings.csv) · [Per-embedding means and frontier membership](results/bio_panel/scvalue/rerun/per_embedding.csv) · [Paired split differences](results/bio_panel/scvalue/rerun/paired_splits.csv) · [Mean and SD of paired differences](results/bio_panel/scvalue/rerun/paired_summary.csv) · [Per-cell-type recall and counts](results/bio_panel/scvalue/rerun/per_type.csv)

#### Multi-objective single-cell analysis

[Full original-panel frontier membership table](BIO_SUPPLEMENTARY.md#historical-frontier-membership)

On the three primary objectives, Treehopper is on the frontier in 24/24 settings, CLUSTERFUCKS-L in 23/24, centroid in 16/24, and CLUSTERFUCKS-AM-bio in 13/24. At least one CLUSTERFUCKS variant dominates native Hopper in 20/24 settings and scValue in 12/24. Individually, CLUSTERFUCKS-AM-bio dominates them in 15/24 and 10/24, and L in 11/24 and 5/24. No method dominates Treehopper on all three. However, Treehopper's impressive Pareto frontier membership is largely attributable to how quickly it fucks up. Removing runtime from the three primary objectives reduces its frontier membership from 24/24 to 3/24. [Pairwise counts](results/bio_panel/scvalue/rerun/multiobjective/primary_dominance_counts.csv) · [Pairwise results by setting](results/bio_panel/scvalue/rerun/multiobjective/primary_dominance_by_setting.csv)

scValue gains 0.65 percentage points of mean recall over CLUSTERFUCKS-AM-bio (69.18% versus 68.53%) and 2.36 points over Hopper. Its mean construction time is 471 ms versus 5.62 ms for CLUSTERFUCKS-AM-bio and 6.39 ms for Hopper. By the ratio of means, scValue takes 83.7× as long and has 2.89× the Hausdorff distance of CLUSTERFUCKS-AM-bio. scValue uses the training cell-type labels for selection. The geometric methods use coordinates alone. The evaluation is limited to planar embeddings, so its results apply to this two-dimensional adaptation. [scValue comparisons by setting](results/bio_panel/scvalue/rerun/multiobjective/scvalue_tradeoffs.csv)

After subtracting the mean across methods within each embedding–budget setting, the optimized Pearson correlation is +0.091 between Hausdorff distance and macro recall and −0.135 between Gini and rare-type preservation. Among label-free methods, the correlations are −0.096 and −0.278, respectively. Better geometric coverage has little association with better label transfer in this panel, and lower Gini is only weakly associated with better rare-type preservation. Adding the three secondary metrics increases mean frontier size from 5.29 to 7.96 of 11 methods per setting. The three-objective frontier is more selective. [Correlations by protocol](results/bio_panel/scvalue/rerun/multiobjective/conditional_correlations.csv)

[Original-panel tradeoff figures](BIO_SUPPLEMENTARY.md#historical-tradeoff-figures)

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

[Original-panel rate and severity figures and data](BIO_SUPPLEMENTARY.md#historical-clusterfuck-files)

### SCAtlasHCL — compact human cell-line populations

We added the authors' published 2D RNA UMAP from the SCAtlasHCL viewer for 23,089 cells from 42 human cell lines. These are the portal coordinates for the cohort shown in Figure 1c. We merge the two runs each for Caco-2, SCC-4, and MDA-MB-231, which the portal lists separately. This cohort uses the same fixed radii and five stratified 80/20 splits as the planar benchmark, with extra budgets of 8, 16, and 42. The UMAP is transductive. The geometric methods use coordinates alone, while scValue gets the training cell-line labels. We report this cohort separately from the eight-embedding aggregates. [Zhu et al. (2023), Figure 1](https://www.nature.com/articles/s41467-023-43991-9#Fig1) · [Original RNA viewer](https://db.cngb.org/cdcp/scatlashcl/sc_rna)

**Does it look like separated disks?** Locally, yes. On average, 99.54% of a cell's ten nearest neighbors belong to its own line. The full populations are messier. The median minimum gap to another line is 0.00075 after the usual unit-span normalization, and six lines share at least one published coordinate with another line. At `d = 0.06`, only eight lines both fit in one input-centered ball of radius $d$ and have no point of another line within $d$ of any of their cells. The visual clusters make this an interesting empirical comparison, while Theorem 4 requires stronger separation. [Per-line geometry](results/scatlashcl/cell_line_geometry.csv)

**Fixed-radius covering.** CLUSTERFUCKS-AM uses 100, 52, and 35 centers at `d = 0.03, 0.06, 0.12`, versus 133, 62, and 34 for Gonzalez. AM has a clear advantage at the two tighter radii, while W uses fewer centers at every radius (80, 42, and 27). The rankings depend on the radius even on this visually clustered input. [Geometric runs](results/scatlashcl/geometry.csv)

**Matched-budget macro recall.** The table uses the optimized coarse radius schedule and native fixed-budget baselines. Entries are means across the five splits.

[SCAtlasHCL optimized budget table](BIO_SUPPLEMENTARY.md#scatlashcl-small-budgets-and-adaptive-sweep)

With one label per representative, macro recall cannot exceed $k/42$ for $k<42$. At `k = 8`, both AM variants, Hopper, and scValue are already near the 19.05% ceiling. AM's advantage is clearer at `k = 32`. The geometric variant leads the optimized comparison at **74.28%**, ahead of L (73.51%) and Hopper (72.06%), with four wins over Hopper in five splits. However, its cover contributes only seven native centers on average. At `k = 8,16` it contributes one native center on every split, with Gonzalez top-up supplying the rest. That makes the smallest-budget result hard to attribute to AM's center placement.

At `k = 32`, both the recall leader and how much of its sketch comes from the native cover depend on the wrapper. [Matched and fixed-radius runs](results/scatlashcl/bio_runs.csv) · [All summary metrics](results/scatlashcl/bio_summary.csv)

[SCAtlasHCL adaptive sweep and native-only analysis](BIO_SUPPLEMENTARY.md#scatlashcl-small-budgets-and-adaptive-sweep)

## Supplementary analyses

[Complete 16-embedding benchmark and population allocation](BIO_SUPPLEMENTARY.md#complete-16-embedding-adaptive-analysis)

[Offset and fallback ablations](BIO_SUPPLEMENTARY.md#am-offset-and-fallback)

[Ranking robustness](BIO_SUPPLEMENTARY.md#ranking-robustness)

[Synthetic perturbations](BIO_SUPPLEMENTARY.md#synthetic-perturbations)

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

[High-dimensional algorithm details](BIO_SUPPLEMENTARY.md#high-dimensional-benchmark-details)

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

[50D budget table](BIO_SUPPLEMENTARY.md#high-dimensional-benchmark-details)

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

[Detailed PCA clusterfuck rates and severity](BIO_SUPPLEMENTARY.md#pbmc3k-clusterfuck-rates-and-severity)

#### Does label-aware sketching actually help?

One of the most surprising results is how well the CLUSTERFUCKS perform on biological metrics without knowing anything about biology. Unlike our algorithms, scValue trains a random forest on the labeled training population to estimate the value of each cell before selecting representatives. This raises the question of whether the additional biological information and computational cost actually lead to better sketches.

Across both the planar and PCA benchmarks, every CLUSTERFUCKS variant completely clusterfucks scValue on Hausdorff distance and recorded runtime. More surprisingly, scValue often fails to preserve rare cell types despite knowing exactly which cells belong to those types. At 50D and `k = 16`, AM achieves 95% rare-type preservation compared to 15% for scValue, while also achieving higher macro recall.

scValue does perform better in some settings. In particular, it achieves the highest macro recall at `k = 64` and `128` in 50D and generally achieves better Gini coefficients in our planar experiments. However, AM achieves higher mean macro recall across both the full PBMC3k PCA benchmark and the four-budget 50D comparison.

Another interesting question is how many representatives each algorithm needs to achieve comparable biological performance. At 50D, CLUSTERFUCKS-AM achieves 79.27% macro recall with only 32 representatives, while scValue achieves 79.04% with 64. In other words, scValue trains an entire random forest on labeled biological data and still gets clusterfucked by AM and its square root, which somehow achieves better recall with half as many representatives in approximately 1/24.5 of the recorded construction time. Given that the purpose of sketching is to reduce the amount of data needed for downstream tasks, this may be more meaningful than comparing algorithms at the same sketch budget.

These results suggest that explicit knowledge of cell types is not necessary for constructing biologically useful sketches. The geometric structure of the data already contains biological information, which the CLUSTERFUCKS can exploit without knowing what that information means. In particular, efficient geometric coverage may help preserve rare populations without explicitly allocating representatives based on cell-type labels.

Although scValue is the only label-aware algorithm we test, it is a strong baseline. Huang et al. (2025) showed that scValue outperforms several established sketching algorithms on downstream biological tasks. Despite differences in our experimental protocols, it is surprising that the CLUSTERFUCKS can achieve comparable or better biological performance without cell-type labels and at a fraction of the computational cost. These results suggest that label-aware sketching may not be worth the additional cost, particularly at small sketch budgets.

[Rare-type margin validation](BIO_SUPPLEMENTARY.md#rare-type-margin-validation)
