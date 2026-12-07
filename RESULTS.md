# Geometric covering results

For the biological experiments, see [BIO_RESULTS.md](BIO_RESULTS.md). Here, we investigate the geometry before worrying about what the points represent. We want to cover a cloud of points with as few representatives as possible. The representatives have to come from the cloud, and every point has to be within distance $d$ of one of them. Now imagine the cloud is a single, densely sampled disk. If $d$ is a little bigger than the disk's radius, we can get away with one point near the middle. Gonzalez keeps picking the point farthest from its current centers. Once it has a reason to visit the disk, that rule can send it straight to the rim. The middle was right there.

The CLUSTERFUCKS started with a different question. Given the leftmost point we still have to cover, where would we put a center if we had a choice? AM looks one radius to the right. W looks at several local candidates and gives extra credit for covering points near the left edge of what's left. Centroid gathers the nearby uncovered points and looks for a representative close to their centroid. All three use the fact that we can see the coordinates.

We can prove that AM finds the right place to look on separated random disks. How much does that buy us at the sample sizes we actually run? Once the disks overlap or give way to messier point clouds, we'd also like to know which mistakes we can undo, how much work that takes, and whether we'd pick the same method if we had a fixed budget of centers.

[Algorithm overview](README.md) · [Proofs](PROOFS.md) · [Full benchmark tables](results/summary.md) · [Reproduction instructions](REPRODUCIBILITY.md) · [Single-cell results](BIO_RESULTS.md)

## Where Gonzalez spends four centers

Based on our analysis of random disks, we wanted to construct an
input distribution on which Gonzalez provably does much worse than AM.
We arrange $m$ disks of radius $R$ horizontally, with exponentially
increasing center-to-center distances $5R,10R,20R,\ldots$.

Under the separated uniform-disk assumptions, Theorems 4 and 5 give
$m$ centers for CLUSTERFUCKS-AM with high probability as $n\to\infty$ with fixed $m$.
Gonzalez needs at least $4m-3$ centers for $R<d<\sqrt{2}R$ and at
least $2m-1$ centers for $\sqrt{2}R<d<2R$ with high probability. The backward scan
does not change the event used in the AM proof. On that event,
the target circle already contains a candidate that covers the disk.
[Proofs](PROOFS.md#clusterfucks-am-asymptotic-separation-from-gonzalez)

![Exponential-disk geometry and selected centers for Gonzalez and both AM variants](results/plots/exponential_disks_example.png)

Here's what that looks like with five disks and 20,000 points per disk, at $R=0.08$ and $d/R=1.20$. Gonzalez spends four centers on every disk, even the one it starts in. AM needs five centers in total and we can certify that five is optimal. AM-bio finds five too.

The covers were verified on all 100,000 points. For readability,
we plot 500 randomly sampled background points per disk and all
selected centers. This is trial 0 with seed `2648407400`
(display seed `2026`).
[Example coordinates and center orders](results/paper/exponential_disks_example.csv)

### From one example to 4,050 trials

We tested $m=2,5,10$, with 100, 500, 1,000, 5,000, and 20,000
points per disk and nine values of $d/R$ between 1.05 and 1.90.
We ran 30 trials per configuration with identical inputs across
algorithms. Gonzalez and Hopper both start at the first input point,
a uniform sample from the leftmost disk, and select the same centers.

The minimum gap between disks is $3R>d$, so any valid input-center
cover needs at least $m$ centers. We certified $\mathrm{OPT}=m$ in
3,839/4,050 trials, including every trial with at least 5,000 points
per disk. The plots report the number of centers divided by $m$.

![Center count divided by disk count versus sample size and radius](results/plots/exponential_disks_counts.png)

### The transition at $\sqrt{2}$

At $d/R=1.20$, Gonzalez approaches four centers per disk as the
sample grows, while AM approaches one. For $m=10$ and 20,000
points per disk, Gonzalez uses 29–34 centers at $d/R=1.40$
and 19–21 at $d/R=1.45$. Two opposite boundary centers suffice
to cover a disk once $d>\sqrt{2}R$.

| Points per disk | Gonzalez below $4m-3$, $d/R<\sqrt{2}$ | Gonzalez below $2m-1$, $d/R>\sqrt{2}$ | CLUSTERFUCKS-AM achieves OPT | CLUSTERFUCKS-AM-bio achieves OPT |
|---:|---:|---:|---:|---:|
| 100 | 196/450 | 66/360 | 439/810 (54.2%) | 588/810 (72.6%) |
| 500 | 106/450 | 0/360 | 519/810 (64.1%) | 597/810 (73.7%) |
| 1,000 | 86/450 | 0/360 | 543/810 (67.0%) | 605/810 (74.7%) |
| 5,000 | 68/450 | 0/360 | 615/810 (75.9%) | 613/810 (75.7%) |
| 20,000 | 61/450 | 0/360 | 669/810 (82.6%) | 619/810 (76.4%) |

The OPT columns count certified hits out of all trials. At 20,000
points per disk, AM averages 1.053 centers per disk
versus 2.905 for Gonzalez, across the whole radius sweep.

![Trial counts below the asymptotic Gonzalez bounds](results/plots/exponential_disks_bound_violations.png)

At 20,000 points per disk, all trials below the asymptotic lower
bounds occur at $d/R=1.40$. The count at that radius drops from
68/90 to 61/90 between 5,000 and 20,000 points per disk, but all
30 dense trials with $m=10$ still fall below 37 centers. Close to
$\sqrt{2}$, finite samples can miss the regions that would force
Gonzalez to choose another center. Above $\sqrt{2}$, no trials with
at least 500 points per disk fall below the bound.

### How often does AM find OPT?

AM reaches OPT in 54.2% of trials at 100 points per disk and 82.6% at 20,000. Near $d=R$, even 20,000 points per disk can leave AM looking in the wrong place. At $d/R=1.20$ with ten disks, it finds OPT in only 13 of 30 trials. Meanwhile, W and centroid each find OPT in all 90 dense trials at that radius across the three disk counts.

| $d/R$ at 20,000 points per disk | CLUSTERFUCKS-AM achieves OPT | CLUSTERFUCKS-AM-bio achieves OPT |
|---:|---:|---:|
| 1.05 | 35/90 | 0/90 |
| 1.10 | 50/90 | 0/90 |
| 1.20 | 72/90 | 79/90 |
| 1.30 | 76/90 | 90/90 |

### Timing widely separated disks

For $m=10$, the sparse grid spans up to 2,436 columns and stores at
most 56 occupied cells. We use distance-array Gonzalez and exact
Hopper since grid-based farthest-first can end up searching empty
space. At $m=10$ and 5,000 points per disk, median runtimes across
radii and trials are 2.89 ms for Gonzalez, 7.86 ms for Hopper,
and 3.57 ms for AM. AM and the baselines were timed in separate batches.

[Trial CSV with per-disk counts](results/paper/exponential_disks.csv) · [Configuration summaries](results/paper/exponential_disks_summary.csv) · [Example PDF](results/plots/exponential_disks_example.pdf) · [Counts PDF](results/plots/exponential_disks_counts.pdf) · [Bound violations PDF](results/plots/exponential_disks_bound_violations.pdf)

Run `make exponential-disks plot-exponential-disks` to fill in
missing benchmark rows and regenerate the aggregate figures.
Run `make exponential-disks-example plot-exponential-disks-example`
to reproduce the illustrative instance and its figure.

## What carries over to other point clouds

W and centroid just beat AM at its own game in some of the disk trials. We wanted to see how often that happens when the neighborhood around the leftmost point looks less like a disk. We compare covers on 13 synthetic datasets with 30,000 points and 10 seeds each, and four real datasets. The real inputs are PBMC3k UMAP, PBMC68k t-SNE, and the TSPLIB instances `usa13509` and `pla85900`. Each comparison uses the same radius, $d = 0.03$, $0.06$, or $0.12$.

![Center-count ratios across 17 datasets](results/plots/suite_heatmap.png)

![Center counts at d = 0.06](results/plots/suite_centers.png)

W and centroid often need fewer centers than exact greedy Max Coverage. At $d=0.06$, centroid has the lower count on the largest `spirals` instances, while W has the lower count on `rings` and `gaussian`. The placements show where the algorithms spend their disks on five 10,000-point inputs. We use $d=0.12$ for ellipses and $d=0.06$ for `decoy4`, disks, `ring-trap`, and uniform points.

[Suite trials](results/suite.csv) · [Paired centroid-to-W ratios and 95% confidence intervals](results/summary.md) · [Placement coordinates](results/placements/)

![Disk placements on five synthetic inputs](results/plots/placements.png)

### How close are we to the smallest cover?

How many centers are we still wasting? For 237 instances with at most 3,000 points, we solve the fractional LP for a lower bound and give HiGHS 10 seconds per integer program. It certifies 202 optima. The exact ratios describe that subset, which includes only 6 of 18 uniform instances and 9 of 18 touching instances. The LP ratios cover all 237.

AM averages 89.05 centers across 1,572 paired fixed-radius instances. It uses 14.38% fewer centers than Gonzalez and runs 2.17× as fast. On the 1,571 instances with a Max Coverage measurement, AM uses 1.80% more centers and runs 16.04× as fast. It saves 1.65% of the centers relative to L and takes 1.54× as long. Centroid uses fewer centers than AM and runs 1.47× as fast. M-p, W, and W-best4 also use fewer centers, while AM runs 2.28×, 1.43×, and 5.75× as fast as those methods, respectively.

On the certified subset, AM averages $1.296\times\mathrm{OPT}$, compared with $1.604\times$ for Gonzalez and $1.261\times$ for Max Coverage. Centroid and W get closer at $1.149\times$ and $1.109\times$. The suite reports mean paired relative changes in center count and median paired runtime ratios. AM and the baselines were timed in separate batches.

[Suite trials](results/suite.csv) · [LP and ILP bounds](results/lp.csv) · [Solve counts by dataset](results/summary.md)

![Center count relative to the LP lower bound](results/plots/suite_lp_gap.png)

### How much does direction matter?

We gave our algorithms a left edge to work from. The point cloud itself has no obligation to have a useful left edge. We test 12 angles from 0° to 165° in 15° steps, then average the within-seed minimum, mean, and maximum counts across seeds and normalize by Max Coverage. The four-orientation variants put that sensitivity to work by keeping the smallest cover from 0°, 90°, 180°, and 270°.

We also change how much geometry each step can see. At $d=0.06$, the ablations compare centroid gather radii of $d$, $1.5d$, and $2d$ and the four-orientation wrapper, along with W's 11- and 63-target versions. For L and M-p we vary $\delta/d$ across 14 datasets and compare counts with the default $\delta/d=0.5$.

[Rotation trials](results/rotation.csv) · [Suite trials](results/suite.csv) · [Candidate-radius sweep](results/delta.csv)

![Center counts across sweep orientations](results/plots/rotation.png)

![Gather-radius, target-count, and candidate-radius ablations](results/plots/ablations.png)

<a id="am-offset-ablation"></a>

### When AM finds an empty target

On a well-sampled disk, AM can look around the target and find a point that covers the whole disk. In practice, the target circle can be completely empty of uncovered points. We still have to cover the pivot, so where should the center go? We compare falling back to the pivot $p$ with scanning backward for an uncovered point that still covers $p$. We also test the two offsets used by AM and AM-bio. All four combinations use the same adaptive $\delta$ and coverage scoring.

Each cell gives the total centers over the same 26 geometric cases and the mean macro recall over 24 optimized biological settings.

| Offset | Fallback to $p$ | Backward scan |
|---|---:|---:|
| $2d/3$ | 4,259 / 68.53% | 3,327 / 67.91% |
| $d$ | 4,577 / 66.56% | 3,369 / 67.08% |

When the target circle had no uncovered candidate, the scan found a point other than $p$ in 88.2% of geometric fallbacks at offset $d$ and 90.3% at $2d/3$. We still cover $p$. The interesting part is which other points we get to cover for free. On average across paired cases, scanning cuts the center count by 21.01% at $d$ and 15.19% at $2d/3$. At offset $d$, it uses fewer centers on all 26 cases. The median recorded runtimes at that offset are 0.772 ms and 0.782 ms for the original and scanned fallbacks, respectively, from separate timing batches.

[Complete 2×2 ablation and diagnostics](results/archive/am-offset-fallback/README.md) · [Per-case paired comparisons](results/archive/am-offset-fallback/backward-scan-two-thirds/paired_comparisons.csv)

The backward scan saves centers at both offsets. The biological results are less obliging. The shorter offset gives higher mean recall under either fallback, and the highest recall comes from the simplest thing we tried at that offset, taking $p$.

## What can we fix after the sweep?

Sometimes two centers in a cover are doing a job that one could do. Can we erase enough of those mistakes that the starting algorithm stops mattering? We try a deterministic first-fit 2-for-1 move. For active center pairs within $2d$, the post-pass uses `Grid(pts, d)` to find a single replacement that keeps the cover valid. A successful swap preserves the original cardinality bound and can relax the original $>d$ separation. We call this restricted search LS.

### Giving every method the same repair

We pair LS with four baselines (random, Hopper, Max Coverage, and greedy set cover) and four sweeps (L, AM, centroid, and W). We rotate execution order across the 237 small instances and compare on 12 held-out TSPLIB pairs from `rl11849`, `brd14051`, `d15112`, and `d18512` at $d \in \{0.03, 0.06, 0.12\}$. The changed random seed gives random $1.531\times$ OPT on the 202 certified instances, versus $1.547\times$ in the fixed-order suite. The other 35 instances have LP bounds and timed-out integer solves. We also test 20 separated copies of a planar peanut-tripod, with OPT = 40.

[Small instances](results/paper/ls_controls_lp.csv) · [Held-out TSPLIB](results/paper/ls_controls_tsplib.csv) · [Peanut-tripod](results/paper/ls_3for2_adversary.csv)

| Method | Exact `OPT` (202) | Max `OPT` (202) | Mean swaps (202) | Mean ms (202) | Held-out TSPLIB `c / Hopper` (12) | TSPLIB mean ms | Peanut-tripod (`OPT=40`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `random` / `random+LS` | `1.531` / `1.114` | `3.22` / `1.33` | `0.0` / `17.7` | `0.04` / `0.34` | `1.020` / `0.745` | `0.26` / `4.11` | --- |
| `hopper` / `hopper+LS` | `1.604` / `1.135` | `3.22` / `1.44` | `0.0` / `18.1` | `0.36` / `0.63` | `1.000` / `0.761` | `3.92` / `7.45` | `2.45×` / `1.00×` (`58` sw) |
| `CLUSTERFUCKS-L` / `L+LS` | `1.409` / `1.108` | `3.22` / `1.44` | `0.0` / `12.1` | `0.11` / `0.36` | `0.861` / `0.765` | `0.64` / `3.96` | `1.00×` / `1.00×` (`0` sw) |
| `CLUSTERFUCKS-AM` / `AM+LS` | `1.296` / `1.101` | `1.89` / `1.38` | `0.0` / `8.5` | `0.14` / `0.37` | `0.942` / `0.738` | `1.31` / `4.96` | `1.00×` / `1.00×` (`0` sw) |
| `maxcov` / `maxcov+LS` | `1.261` / `1.105` | `1.75` / `1.50` | `0.0` / `7.5` | `1.62` / `1.82` | `0.942` / `0.736` | `157.3` / `157.2` | `1.50×` / `1.50×` (`0` sw) |
| `greedySC` / `greedySC+LS` | `1.230` / `1.084` | `1.75` / `1.44` | `0.0` / `7.1` | `13.87` / `14.03` | `0.891` / `0.741` | `971.8` / `973.9` | `1.50×` / `1.00×` (`20` sw) |
| `centroid` / `centroid+LS` | `1.149` / `1.082` | `1.53` / `1.30` | `0.0` / `3.7` | `0.09` / `0.28` | `0.746` / `0.688` | `0.68` / `3.23` | `1.50×` / `1.50×` (`0` sw) |
| `CLUSTERFUCKS-W` / `W+LS` | `1.109` / **`1.064`** | `1.62` / **`1.25`** | `0.0` / `1.9` | `0.24` / `0.39` | `0.737` / **`0.681`** | `2.24` / `4.76` | `1.50×` / `1.50×` (`0` sw) |

On the 202 certified instances, W+LS beats greedy set cover with LS on the mean (1.064× versus 1.084× OPT) and on the worst case (1.25× versus 1.44×). It wins 85 instances, ties 78, and loses 39. The mean times are 0.39 and 14.0 ms. On the 35 timeouts, W+LS also has the smallest ratio to the LP bound at 1.188×, followed by centroid+LS at 1.221×, raw W at 1.228×, and greedy set cover with LS at 1.247×.

On held-out TSPLIB, raw W gives about the same center count as greedy set cover with LS (0.737× versus 0.741× Hopper) in less than 1/400 of the time. W+LS uses 8.2% fewer centers than greedy set cover with LS on average across the pairs and wins all 12. Centroid+LS comes close at 0.688× Hopper and wins three pairs and ties two against W+LS.

On the peanut-tripod, W+LS, centroid+LS, and Max Coverage with LS all get stuck at 1.50× OPT with zero swaps. Greedy set cover with LS and Hopper with LS reach OPT, and L and AM find OPT on the initial sweep.

![Causal LS controls, held-out TSPLIB, and peanut-tripod trap](results/plots/ls_controls_and_3for2.png)

[Vector PDF](results/plots/ls_controls_and_3for2.pdf)

We'd be tempted to blame the repair rule for getting stuck on the tripod. But the very same rule cleans up Hopper's cover. The starting centers determine whether there is a pair we can afford to throw away.

### Should we try another orientation or repair the first?

A separate counterbalanced 12-method batch compares LS with four orientations for W and centroid and four starts for Hopper. It uses the same 237 LP instances, including 202 with exact OPT, and the four untouched TSPLIB datasets at the same three radii. Centroid's counts match the original suite on all 237 instances.

[Local search and restart trials](results/paper/local_search_lp.csv) · [Untouched TSPLIB trials](results/paper/untouched_validation.csv)

| Method | LP ratio (237) | Exact OPT (202) | Mean ms (LP suite) | Untouched TSPLIB `c / Hopper` (12) | Untouched TSPLIB mean ms |
|---|---:|---:|---:|---:|---:|
| `hopper` | 1.663 | 1.604 | 0.40 | 1.000 | 3.94 |
| `hopper-best4` (4-start) | 1.606 | 1.547 | 1.54 | 0.962 | 15.54 |
| `maxcov` | 1.347 | 1.261 | 2.11 | 0.942 | 154.46 |
| `CLUSTERFUCKS-L` (BLMS-style) | 1.464 | 1.409 | 0.11 | 0.861 | 0.80 |
| `centroid` | 1.211 | 1.149 | 0.10 | 0.746 | 0.55 |
| `centroid-best4` | 1.180 | 1.118 | 0.43 | 0.721 | 3.19 |
| `centroid + 2-for-1 LS` | **1.143** | **1.082** | 0.32 | **0.688** | **2.85** |
| `centroid-best4 + 2-for-1 LS` | **1.134** | **1.072** | 0.60 | - | - |
| `CLUSTERFUCKS-W` | 1.168 | 1.109 | 0.25 | 0.737 | 2.17 |
| `CLUSTERFUCKS-W-best4` | 1.132 | 1.074 | 1.03 | 0.711 | 9.70 |
| `CLUSTERFUCKS-W + 2-for-1 LS` | **1.122** | **1.064** | 0.42 | **0.681** | 4.67 |
| `CLUSTERFUCKS-W-best4 + 2-for-1 LS` | **1.107** | **1.049** | 1.21 | - | - |

For centroid, repairing the first cover pays off more than giving the sweep four chances to get it right. A single pass with LS cuts the excess over exact OPT by 45%, from 1.149× to 1.082×. Four orientations get to 1.118× and take longer on average (0.43 versus 0.32 ms). W shows the same pattern. The repair gets to 1.064× compared with 1.074× for W-best4, and runs 2.4× as fast (0.42 versus 1.03 ms). Combining both brings W down to 1.049× at 1.21 ms.

On the four untouched TSPLIB datasets, centroid uses 25.4% fewer centers than Hopper and runs 7.2× as fast (0.55 versus 3.94 ms). Its speedup over Max Coverage ranges from 19× to 2,317×, with a median of 207×. Adding LS brings the reduction relative to Hopper to 31.2%, with a mean runtime of 2.85 ms, still 1.4× as fast as Hopper.

![Exact OPT gap closure and untouched TSPLIB validation](results/plots/untouched_and_ls.png)

[Vector PDF](results/plots/untouched_and_ls.pdf)

## Where local choices go wrong

We spent the last section trying to fix bad covers. To see why the sweeps make those covers in the first place, it helps to build an input where we know exactly how many centers we ought to use. We already did that to Gonzalez. It's only fair to do it to our own algorithms.

Panel A shows the asymptotic separation on exponential disks. Panel B adds off-center clutter to planted disks with known OPT. The double-star in panel C forces uncovered-only rules to use at least five centers when OPT is two. The peanut-tripod in panel D can trap strict 2-for-1 search at three centers when OPT is two.

![Four geometric hard constructions](results/plots/hard_input_gallery.png)

[Vector PDF](results/plots/hard_input_gallery.pdf)

### How much slack does a disk need?

How forgiving is a disk once we move some of its mass away from the middle? We plant disks of radius $R=(1-\rho)d$ on a jittered hexagonal lattice. We put a fraction $\alpha$ of the points near an off-center anchor at $0.75R$ in `skew_blob` or at $0.85R$ toward a neighbor in `bridge_rim`. The witnesses cover all points and are more than $2d$ apart. Those two checks certify $\mathrm{OPT}(d)=k^*$ in $O(n)$ and $O((k^*)^2)$ work, respectively.

[Phase diagram trials](results/paper/rho_planted_phase.csv) · [Scaling trials](results/paper/rho_planted_scale.csv)

We first vary slack and clutter on `skew_blob` with 10,000 points, $k^*=25$, and eight trials per cell. Centroid already has trouble before we add any clutter. At $\rho\le0.10$, it averages 1.77–2.04× OPT even with $\alpha=0$. Its $1.5d$ gather neighborhood can clip disks up to $1.96d$ wide. At $\rho\ge0.20$, the phase diagram shows centroid degrading across the analytical threshold $\alpha > \rho/[0.75(1-\rho)]$. In the tightest disks ($\rho\le0.05$), greedy set cover with LS gets to 1.06× OPT versus 1.33× for W+LS, at roughly 100 times the runtime. At $\rho\ge0.20$, W+LS matches or beats it in every cell mean, averaging 1.001× versus 1.011× OPT and taking about one hundredth of the time.

For the scaling runs we omit the deliberately planted witness points and verify that suitable witnesses exist among the samples. At 100,000 points with $k^*=100$ and $\alpha=0.50$, W+LS wins seven of the 12 shared trials against greedy set cover with LS and ties the other five. For `skew_blob` at $\rho=0.12$, W+LS averages 1.004× OPT in 23 ms median over five trials. Greedy set cover with LS averages 1.040× in 19.4 s over two trials, a greater than 800× difference between the recorded medians. At 250,000 points with $k^*=250$, W+LS reaches exact OPT on 21 of 30 trials and averages 1.004× OPT in 47 ms median across both clutter regimes and all three slack values ($\rho \ge 0.12$). Greedy set cover with LS averages 1.017× OPT with 0 of 12 exact covers in 37.4 s median (roughly 800× slower), losing to W+LS on 11 of the 12 shared trials. W+LS also beats raw Hopper (2.40× OPT in 119 ms) and every other LS control (`random+LS` 1.152× in 47 ms, `Hopper+LS` 1.191× in 162 ms, and `centroid+LS` 1.280× in 57 ms).

![Planted-disk phase diagram and certified scaling](results/plots/rho_planted_phase.png)

[Vector PDF](results/plots/rho_planted_phase.pdf)

### Overlapping disks and the double-star

So far we could certify large instances by keeping the witnesses far apart. Once disks overlap, the algorithms have a different decision to make. A center near the overlap might cover points from both disks. The hard-input benchmark covers seven families, 810 instances, and 9,720 runs with optima from HiGHS or analytical certificates. The overlap family uses 16 disks of radius $0.85d$, 1,600 points, and 10 trials per setting, varying spacing as well as background and rim clutter.

[Hard-input trials](results/paper/karger_bakeoff.csv)

W+LS has the lowest mean across the 810 instances at 1.040× OPT. Centroid+LS follows at 1.058×, greedy set cover with LS at 1.064×, and Max Coverage with LS at 1.069×.

On overlapping disks at spacings of $1.2d$–$1.6d$, W+LS gets to 1.16–1.21× OPT and beats L, AM, and Hopper. Centroid+LS beats W+LS on clean overlaps at $1.6d$–$1.9d$, including 1.10× versus 1.16× at $1.6d$. With 10% background and rim clutter, greedy set cover with LS and Max Coverage with LS slightly edge W+LS at $1.6d$ and $2.2d$.

On the clean double-star, every uncovered-only sweep starts at 2.50× OPT or worse. Raw centroid reaches 3.00× on light hubs. Greedy set cover with LS and the tested sweeps equipped with LS recover OPT.

![Certified hard-input benchmark across 7 families](results/plots/karger_hard_inputs_bakeoff.png)

[Vector PDF](results/plots/karger_hard_inputs_bakeoff.pdf)

### A decoy for each sweep

Centroid goes where the points are. We can use that against it by putting enough points in a decoy lobe. In the sampled decoy experiment, we place 9 gadgets in a 9,000-point input at $d=0.08$ with OPT = 9. We test decoy-to-main lobe mass ratios of 0, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, and 5.0. Centroid finds OPT through 0.75, then jumps to 25 centers at 1.0 and uses 27 at 1.5 and above. W and L stay at nine.

W escapes that decoy, so we gave it one of its own. This time we put the bait on the left, where W is specifically trying to help. On 16 disjoint left-bait gadgets at $d=0.05$, OPT is 32. At a bait-to-lobe mass ratio of $5/30$, both the usual 63-target W and an all-candidates oracle with the same left weight ($\lambda=8$) jump to 64 centers. The unweighted versions with 63 targets or all candidates, Max Coverage, and weighted W with LS all stay at 32. Centroid uses 64 at $1/30$ and returns to 32 at $2/30$ and up. Expanding the candidate set leaves the failure in place. Removing the left weight restores the optimal cover even with the original shortlist.

Does that make the left weight a bad idea on the suite? The five-dataset ablation gives a mixed answer. Here a positive difference means more centers than centroid.

| Dataset | $nd^2$ | W ($K=63$, $\lambda=8$) vs centroid |
|---|---:|---:|
| `uniform_10k` | 9 | −8.1% |
| `uniform_100k` | 360 | +7.5% |
| `uniform_300k` | 270 | +7.4% |
| `pla85900` | 309 | −0.7% (137 vs 138 centers) |
| `pbmc68k_tsne` | 144 | +2.2% |

On dense uniform points, unweighted W uses 15.0–22.4% more centers than centroid at 100,000 points and 19.5–24.4% more at 300,000 across $K=11,63,191$. Finer target resolution alone leaves the gap. Increasing the left weight from 8 to 16 helps on the two dense uniform inputs and on `pla85900`, though on `pla85900` the count first rises from 149 to 151 between weights 0 and 2. The higher weight hurts on `uniform_10k` and `pbmc68k_tsne` and strengthens the left-bait trap. On PBMC68k, W trails centroid at every tested weight, including +12.4% at 0, +2.2% at 8, and +4.5% at 16.

The weighted pentagon rim is worse for centroid. There is a one-center cover and centroid manages to spend five, attaining Marathe et al.'s (1995) $5\,\mathrm{OPT}(d)$ bound for maximal independent sets in unit-disk graphs. W, L, and centroid with LS all find the one-center cover.

[Decoy trial](results/paper/adversary_decoy.csv) · [Left-bait trial](results/paper/adversary_w.csv) · [Weight and target ablation](results/paper/lambda_ablation.csv) · [Packing gadget](results/paper/mis_packing_check.csv)

## What the sweep costs

A cover with fewer disks is only half the result. We also wanted to know how much time we were saving by looking locally. We measure runtime and count centers on uniform clouds and on PBMC68k t-SNE, Zheng68k t-SNE, and `pla85900`. The two t-SNE datasets embed the same 10x PBMC cohort separately. In the Pareto plot, quality is the number of centers divided by the fewest found for the same input and radius. The uniform cloud has 100,000 points.

[Timing trials](results/timing.csv)

![Median runtime against center count relative to the fewest found](results/plots/pareto.png)

### How far do uniform timing fits travel?

We measure median and IQR runtime on uniform $[0,1]^2$ from 10,000 to 300,000 points at $d=0.015$ through $0.12$. The power-law fits use $n\ge30,000$. On the three structured inputs, the fits predict the measured winner in all 44 tested pairwise comparisons, although absolute times differ by as much as about 2.4×. Those fits would make life easy if all we wanted was to rank the methods in this panel. Turn one thin cloud on its side, though, and even two implementations of the same sweep trade places.

[Timing trials](results/timing.csv) · [Timing fits and prediction ratios](results/summary.md)

![Runtime scaling on uniform points](results/plots/timing.png)

![Out-of-sample timing predictions](results/plots/timing_oos.png)

### Density, packing, and work per grid cell

Uniform points look like the dullest input here. They give us two different ways to make a cover harder. Add points and the holes in the sample start to fill in. Shrink the radius and we need more disks. Which of those changes makes the sweep do more work? We use $n=10,000$ to $300,000$ and $d=0.015$ to $0.06$.

[Packing and density measurements](results/paper/kershner_packing.csv) · [Phase measurements](results/paper/phase_breakdown.csv)

Kershner's continuum reference for $kd^2$ is $2/(3\sqrt{3})\approx0.3849$. At $n=10,000$ and $d=0.015$, W and both LS variants fall below 0.385. They only have to cover sampled points, leaving gaps between them. Centroid gives 0.388–0.392 and Max Coverage about 0.397. At $d=0.03$, the measured densities are as follows.

| Method | 100,000 points (3 seeds) | 300,000 points |
|---|---:|---:|
| W | 0.481 ± 0.005 | 0.5355 |
| centroid | 0.486 ± 0.003 | 0.4986 |
| L | 0.580 ± 0.003 | 0.6093 |
| Max Coverage | 0.647 ± 0.008 | 0.6750 |
| Hopper | 0.660 ± 0.012 | 0.6876 |
| random | 0.687 ± 0.007 | 0.7056 |

W wins on average at 100,000 points and $d=0.03$, though centroid wins seed 0. Across the tested uniform configurations, W wins on average at every $nd^2\le90$ (10k at $d=0.03$, 300k at $d=0.015$, and the 100k mean at $d=0.03$). Centroid wins on average at every $nd^2\ge108$. W uses 0.7–1.2% more centers at $nd^2=108$–120, though W uses 2.0% fewer on seed 2 at 108. Its excess is 3.9–13.6% at $nd^2\ge270$. That includes 3.9%, 7.4%, and 8.7% at 300k for $d=0.06$, $0.03$, and $0.04$, respectively, and 7.5% on suite seed 100000 versus 13.6% on Kershner seed 0 at 100k and $d=0.06$.

A small disk count can hide a lot of repeated work. We count how many distinct center-selection steps visit each occupied cell. Across the 480-fold range $nd^2\in[2.25,1080]$, centroid and W reach maxima of 19 and 21 visits on the uniform sweep, with means of 10.5 and 10.2. Both maxima are at least a factor of 9.3 below the packing bound $4\cdot49=196$. Grid-backed L reaches 11 visits with a mean of 5.4, a factor of 9.1 below its tighter $4\cdot25=100$ bound for a $5\times5$ block. The phase measurements raise the observed maxima to 22 for W and 12 for L, both on `pla85900` at $d=0.06$.

At 300,000 points, reducing $d$ from 0.06 to 0.015 raises centroid's count from 154 to 2,084 (13.5×) and Hopper's from 196 to 2,819. If every center sent us back through the whole cloud, this would be a terrible time to pick more centers. The sweep timings barely move.

| Implementation | Time at $d=0.06$ (ms) | Time at $d=0.015$ (ms) |
|---|---:|---:|
| centroid, hash grid | 21.7 | 24.7 |
| L, hash grid | 20.9 | 23.8 |
| W, hash grid | 68.3 | 63.3 |
| centroid, TreeGrid | 27.8 | 35.7 |
| W, TreeGrid | 73.3 | 73.1 |
| Hopper | 113.7 | 184.1 |

Hopper takes 7.4× as long as hash-grid centroid at $d=0.015$. Max Coverage takes 81–441× as long as centroid over $d=0.015$–0.03. Hash grids and deterministic TreeGrid give bit-for-bit identical ordered center lists for centroid and W on all 28 uniform $(n,d,\mathrm{seed})$ instances. Floating-point summation order can affect ties on other inputs.

![Covering density, grid-cell visits, and timing as center counts grow](results/plots/kershner_packing.png)

[Vector PDF](results/plots/kershner_packing.pdf)

### Where the time goes

If centroid is that quick, what are we spending the time on? We instrument the same compacting grid traversal used in the timed sweeps and count each phase separately. We also count Hopper's distance checks, heap operations, and Voronoi cell moves at $d=0.06$ and $d=0.015$.

[Phase measurements](results/paper/phase_breakdown.csv) · [Hopper operation counts](results/paper/hopper_overhead.csv)

On the 100,000-point uniform input at $d=0.06$ (suite seed 100000, 147 centroid centers), the centroid phases sum to 6.76 ms. The separate clean median is 6.62 ms, with 7.34 distance evaluations per point. Sorting takes 4.93 ms, or 72.9% of the phase sum. Across the four datasets, that share is 71.9–73.3% at $d=0.06$ and falls to 43.9–53.9% at $d=0.015$ as the covers grow. W spends most of its time scoring candidates, which takes 11.27 ms out of a 21.06 ms phase sum (53.5%). Its clean median is 20.83 ms with 69.5 distance evaluations per point.

Centroid with a hash grid is 4.6–9.2× as fast as Hopper across all eight dataset–radius pairs (2.3–8.8 ms versus 11.4–58.6 ms). Hopper is slower than grid-based Gonzalez in seven of eight settings. The exception is `pla85900` at $d=0.06$, where Hopper takes 28.4 ms and grid-based Gonzalez takes 31.2 ms.

Against the linear scan, Hopper's pruning saves a lot of distance evaluations. The annoying thing about counting distances is that the clock also counts heap operations and Voronoi updates. At $d=0.06$ and 120–189 centers, Hopper does 9.9–12.5 distance evaluations per point versus the scan's 120–189, a 12–17× reduction. It still takes 1.4–1.8× as long, with 4.3–5.9 heap pushes and 3.3–4.9 Voronoi cell moves per point. On uniform 100k, that is 34.3 ms versus 24.6 ms. At $d=0.015$ and 1,388–2,750 centers, Hopper is 3.8–6.1× as fast as the scan (58.6 versus 357.3 ms on uniform 100k). In those four settings it does more distance evaluations than grid-based Gonzalez (30.8–54.7 versus 29.4–34.7 per point) and remains slower than both grid-based Gonzalez and hash-grid centroid.

![Sweep timing by phase and Hopper bookkeeping](results/plots/phase_and_hopper.png)

[Vector PDF](results/plots/phase_and_hopper.pdf)

### When a strip becomes too wide

The strip is appealing because we already have the points in $x$ order. On a long horizontal cloud, the $x$ window gets us straight to a small neighborhood. Now stand the same cloud on end. We time crossover and selector runs after one shared warm-up, with nine cyclic repeats across three orders. The vertical adversary uses eight repeats across four orders.

[Crossover trials](results/paper/strip_grid_crossover.csv) · [Vertical-line trials](results/paper/vertical_adversary.csv) · [Backend selector trials](results/paper/selector_eval.csv)

Rotating a 30:1 cloud ($n=40,000$, $d=0.03$) from 0° to 90° preserves the ordered centers across strip, grid, and auto at all 12 tested orientations. The strip is faster through 60°, starting at 1.78 versus 2.06 ms at 0° and reaching 2.22 versus 2.26 ms at 60°. By 75° it takes 2.83 versus 2.33 ms. At 90° it takes 7.61 ms while the grid stays near its earlier times at 2.41 ms. Auto switches to grid at 45° and 60°. At those angles the strip is 3–5% faster than auto (1.95 versus 2.05 ms and 2.22 versus 2.29 ms), or 2–3% faster than grid.

A vertical line makes the strip scan revisit the entire $x$ window at each center step, giving $\Theta(nk)$ work. With 20,000 points, we reduce $d$ from 0.06 to 0.0007. Centroid grows from 13 to 997 centers and L from 14 to 1,036. The strip and grid versions keep identical ordered centers at every radius.

| Sweep | Strip time (ms) | Grid time (ms) | Log–log slope, strip / grid | Grid speedup at smallest radius |
|---|---:|---:|---:|---:|
| centroid | 2.30 → 68.63 (30×) | 0.97 → 1.40 | 0.79 / 0.08 | 49× |
| L | 1.39 → 20.38 (15×) | 0.89 → 1.16 | 0.64 / 0.07 | 18× |

The centroid strip slope rises to 0.87 over the range $k\ge92$. These slopes describe the measured timings on the finite sweep.

Can we cheaply pick the backend? The $O(1)$ selector `sweepCentroidAutoR` samples 256 points and chooses grid when `spanY / d > 2.5`. We chose the threshold heuristically without a separate calibration split. The selector chooses the measured faster backend in 13 of 14 geometries. It misses on `thin20_deg35`, where auto takes 2.82% longer than the faster backend. Across all instances, the median and maximum excesses are −0.35% and +2.84%. The negative median reflects separately measured timings. Always-strip has a worst excess of +576%, and always-grid stays within +21.2%. The 256-sample check adds a measured 0.005 ms on the 0.16 ms `usa13509` run (IQR 0.006 ms). All three backends agree on the center count in all 14 cases and on the ordered list in 13. On `pla85900`, a 1-ULP difference at a symmetric lattice tie changes the choice at zero-based index 174, with all three returning valid 265-center covers.

![Strip–grid crossover, vertical adversary, and backend selector](results/plots/crossover_and_selector.png)

[Vector PDF](results/plots/crossover_and_selector.pdf)

## What changes when the budget is fixed?

Up to this point, we have told each algorithm how far a point can be from its representative. Often what we actually know is how many representatives we can afford. We search for a radius that gives a sweep cover within budget, then let Gonzalez fill the remaining slots up to $k$ distinct centers. We compare the resulting covering radius with plain Gonzalez and, where published bounds are available, with the optimum.

[TSPLIB radii and published bounds](results/certified.csv) · [Suite radii](results/radius.csv)

On `usa13509`, we compare eight budgets spanning 2 to 30. The sources are Gaar & Sinnl (2022) and Contardo et al. (2019). We have exact published optima for five budgets and brackets for 20, 25, and 30. Across the eight budgets, dividing by the published lower bound gives averages of 1.294× for wrapped W, 1.293× for wrapped random, and 1.522× for plain Gonzalez. At $k=2$, W manages to finish at radius 282,334 (1.61× OPT), slightly worse than the 281,125 we could have had by running plain Gonzalez. Gonzalez fills the spare slots, but the wrapper keeps the sweep centers. Its final cover can therefore be worse than plain Gonzalez's. Gonzalez's worst ratio is 1.971×.

The ranges below span all eight budgets. At a bracketed budget we allow the full interval from radius divided by the upper bound to radius divided by the lower bound.

| Method | Range across the eight budgets |
|---|---:|
| centroid-best4 | 1.027–1.234× |
| W-best4 | 1.009–1.224× |
| Max Coverage | 1.230–1.603× |
| Gonzalez | 1.326–1.971× |

Centroid-best4 ranges from 1.027× to 1.205× on the five exact budgets alone. Across the 15 suite datasets, centroid-best4 gives the smallest mean radius at $k=9$ among the methods below. W-best4 leads at 50 and 200. We take the ratio to Gonzalez on each instance, average over seeds within each dataset, then give the datasets equal weight.

| Method | $k=9$ | $k=50$ | $k=200$ |
|---|---:|---:|---:|
| centroid-best4 | 0.717 | 0.815 | 0.839 |
| centroid | 0.749 | 0.827 | 0.848 |
| W-best4 | 0.760 | 0.780 | 0.807 |
| W | 0.808 | 0.794 | 0.816 |
| Max Coverage | 0.877 | 0.920 | 0.896 |

![Covering radius relative to published optima or bounds on usa13509](results/plots/certified_usa13509.png)

![Fixed-budget covering radius across the suite](results/plots/suite_radius.png)

### Do the sweep centers still matter after top-up?

How much credit should the sweep get for a cover that Gonzalez helped finish? Maybe we just needed a few points to start from. We keep the prefix size and top-up rule fixed and replace the sweep prefix with randomly sampled points. We compare five-split mean Hausdorff distances at budgets 32, 64, and 128 on Zheng68k t-SNE (32,000 training points) and PBMC3k UMAP (2,110 training points). Positive values give the percentage reduction relative to native Hopper.

| Dataset | Prefix and radius protocol | $k=32$ | $k=64$ | $k=128$ |
|---|---|---:|---:|---:|
| Zheng68k | centroid, adaptive | +9.9% | +6.1% | +3.3% |
| Zheng68k | random, adaptive control | −49.9% | −50.7% | −81.7% |
| Zheng68k | centroid, coarse | +7.1% | +3.1% | +0.7% |
| Zheng68k | random, coarse control | −34.1% | −5.4% | −33.7% |
| PBMC3k | centroid, adaptive | +8.2% | −12.2% | −15.2% |
| PBMC3k | random, adaptive control | −77.5% | −111.8% | −71.3% |
| PBMC3k | centroid, coarse | +9.8% | −5.8% | −10.2% |
| PBMC3k | random, coarse control | −1.9% | −24.2% | −31.6% |

Gonzalez consistently does better with the centers from the sweep than with the same number of random starting points. It matters which points we hand it. On PBMC3k at 64 and 128, native Hopper beats both wrappers. These budgets use a larger fraction of the training set. Radius discretization is one possible contributor, which this prefix control does not isolate.

The last panel returns to fixed-radius coverage. Let $r_T$ be the largest distance from a point of type $T$ to its nearest point outside $T$. If $d<r_T$, any valid $d$-cover must use a center of that type. In the saved margin check, centroid, W, and Hopper preserve the type in all 62 settings with $d<r_T$. Uniform sampling reaches full preservation in 32 of those settings.

[Matched-prefix trials](results/paper/topup_attribution.csv) · [Margin measurements](results/paper/rare_threshold.csv) · [Margin proof](BIO_PROOFS.md#cell-type-preservation) · [Single-cell results](BIO_RESULTS.md)

![Decoy and left-bait trials, matched-prefix controls, and population margin check](results/plots/adversaries_and_attribution.png)

[Vector PDF](results/plots/adversaries_and_attribution.pdf)

## What survives beyond the plane?

The algorithms were meant to cover planar point clouds. Sorting points by one coordinate still makes sense in 50 dimensions. How much can we get away with if we keep that idea and give up the planar grid? We sort on PC1. The strip scans $|z_0[i]-z_0[p]|\le1.5d$, rejects candidates with an exact four-PC lower-bound prefilter, and selects the centroid representative in the full $D$ dimensions. We compare centroid-pc, its four-orientation variant, and L-pc against exact metric Hopper, Treehopper ($P=8$), and random.

The real inputs are PBMC3k PCA from 2D to 50D and 40,000 PBMC68k cells from 2D to 10D. The synthetic tests use clustered, manifold, and uniform samples in $\mathbb{R}^D$ with 10,000 points and three seeds. We calibrate $d$ to a target Hopper count and report each count relative to Hopper at the same radius.

[Fixed-radius high-dimensional trials](results/highd_fixed_d.csv) · [PBMC3k PCA sketching trials](results/highd_bio_pca.csv)

| Dataset (calibrated to Hopper `target_k`) | `D` | `hopper` | `treehopper` | `CLUSTERFUCKS-L-pc` | `centroid-pc` | `centroid-pc-best4` |
|---|---:|---:|---:|---:|---:|---:|
| `pbmc3k_pca` (`n = 2,638`, `k = 50`) | 2 / 10 / 50 | 1.00 / 1.00 / 1.00 | 1.43 / 1.50 / 1.22 | 0.86 / 1.00 / 0.92 | 0.84 / 0.80 / 0.66 | 0.82 / 0.70 / 0.56 |
| `pbmc3k_pca` (`n = 2,638`, `k = 128`) | 2 / 10 / 50 | 1.00 / 1.00 / 1.00 | 1.16 / 1.35 / 1.12 | 0.90 / 0.94 / 0.88 | 0.81 / 0.77 / 0.69 | 0.78 / 0.69 / 0.69 |
| `pbmc68k_pca` (`n = 40,000`, `k = 150`) | 2 / 5 / 10 | 1.00 / 1.00 / 1.00 | 1.05 / 1.38 / 1.25 | 0.91 / 0.92 / 1.03 | 0.85 / 0.82 / 0.89 | 0.82 / 0.77 / 0.85 |
| `clustered` (`n = 10,000`, 20 Gaussians) | 2 / 10 / 50 | 1.00 / 1.00 / 1.00 | 1.27 / 1.38 / 1.23 | 0.85 / 0.67 / 0.87 | 0.77 / 0.24 / 0.21 | 0.73 / 0.22 / 0.21 |
| `manifold` (`n = 10,000`, 3D in $\mathbb{R}^D$) | 2 / 10 / 50 | 1.00 / 1.00 / 1.00 | 1.25 / 1.37 / 1.43 | 0.84 / 0.93 / 1.19 | 0.77 / 0.70 / 0.76 | 0.76 / 0.65 / 0.75 |
| `uniform` (`n = 10,000`, $[0,1]^D$) | 2 / 10 / 50 | 1.00 / 1.00 / 1.00 | 1.31 / 2.29 / 2.59 | 0.88 / 0.96 / 0.92 | 0.71 / 0.67 / 0.39 | 0.69 / 0.63 / 0.34 |

At $D=50$, centroid-pc uses 24–79% fewer centers in these fixed-radius tests. With the one-dimensional strip, it takes 1.2–4.3× as long as Hopper. On PBMC3k PCA the range is 1.2–3.3×, including a comparison of 3.27 versus 0.99 ms. Uniform 10k gives 14.3 versus 11.8 ms. The clustered cloud gives the largest center reduction (79%) and the largest runtime penalty (4.3×). If we choose centroid here, we're paying for a smaller cover. In 2D we were often getting one while saving time.

![Fixed-radius coverage and PCA sketching in higher dimensions](results/plots/highd.png)

[Vector PDF](results/plots/highd.pdf)

## What we learned

We started with a disk and the nagging feeling that four representatives ought to be three too many. AM can find the one point we wanted in the separated-disk limit. At finite sample sizes, W and centroid can beat it on the same construction. Once we start moving mass around, each sweep fails in a different way. The nice thing about knowing OPT on these inputs is that we can see exactly how bad the mistake was.

Some mistakes are cheap to fix. W with local search does well on the certified and held-out tests, and the tripod taught us how much that repair can depend on the initial cover. We also got two different answers to whether a sweep is cheap. With the planar grid, adding centers can cost very little. In 50 dimensions, even a sweep that saves most of the centers can take longer than Hopper.

If we have a fixed budget, the centers we pick before top-up still matter. On PBMC3k at the larger budgets, we'd have done better with plain Hopper. And if the representatives are supposed to tell us something about a cell population, there is one more question to answer. Did we save disks by getting a better cover, or did we also save the cells we needed? [Biological sketching results](BIO_RESULTS.md)

## Benchmark reference

### Methods

| Name | Description |
|---|---|
| `random` | Random uncovered point (enforces separation `> d`) |
| `uniform-sample` | Uniform random sample of `k` training points (single-cell sketching control) |
| `sampled20` | Best of 20 random uncovered points |
| `maxcov` | Exact max coverage via uniform grid + lazy max-heap (same centers as brute force) |
| `maxcov-any` | Max coverage allowing already-covered centers (greedy set cover) |
| `farthest` | Gonzalez farthest-first until all points are within `d` (grid + lazy max-heap, same traversal as Hopper started at index 0) |
| `hopper` | Hopper (DeMeo & Berger 2020) runs exact Gonzalez with both metric triangle-inequality pruning rules over Voronoi cells (same centers as `farthest`) |
| `treehopper`, `treehopper32` | Treehopper (DeMeo & Berger 2020) uses PC-tree median splits into `P = 8` or `32` leaves, farthest-first inside each leaf, hopping in the largest-radius leaf (centers not separated across leaves, designed for high-D sketching, evaluated here on 2D embeddings) |
| `CLUSTERFUCKS-L`, `CLUSTERFUCKS-M` | Leftmost uncovered `p`, candidate within `delta = 0.5d` of `p + (d, 0)` (leftmost / max coverage) |
| `CLUSTERFUCKS-M-p` | `CLUSTERFUCKS-M` restricted to candidates within `d` of `p` |
| `CLUSTERFUCKS-AM` | Max coverage among uncovered candidates within $\delta=2d\sqrt{\log(n)/n}$ of $p+(d,0)$. If the circle has no uncovered candidates, scan backward from the target in $x$ order and take the first uncovered point within $d$ of $p$, falling back to $p$. |
| `CLUSTERFUCKS-AM-bio` | Same adaptive $\delta$ and candidate scoring, offset $2d/3$, and original fallback to $p$. |
| `CLUSTERFUCKS-W`, `CLUSTERFUCKS-W11` | `K = 63` or `11` half-disk targets in `B(p, d)`, left-weighted (`lambda = 8`) coverage over `B(p, 2d)` on shared `Grid` |
| `CLUSTERFUCKS-W-best4` | `CLUSTERFUCKS-W` over 0/90/180/270-degree rotations, keeping the fewest centers |
| `centroid` | At the leftmost uncovered point `p`, choose the center in `B(p, d)` closest to centroid of uncovered points in `B(p, 1.5d)` |
| `centroid-g1`, `centroid-g2` | `centroid` with gather radius `1.0d` or `2.0d` |
| `centroid-best4` | `centroid` over 0/90/180/270-degree rotations, keeping the fewest centers |

We use `greedySC` for unrestricted greedy set cover (`maxcov-any`) and LS for the restricted 2-for-1 post-pass. Hopper and Treehopper are metric-only, anytime methods designed for high-dimensional sketching (around 100 dimensions). The planar experiments use the same 2D coordinates for all methods. The tables omit Treehopper from LP/OPT, $k=9$, and `usa13509` fixed-budget comparisons, where $k$ is near or below the partition count $P$.

### Quality, work, and runtime

The LP and exact OPT columns give mean ratios on the 237 bounded and 202 certified instances, respectively. Distance and target evaluations per point and setup shares are medians over the uniform timing configurations with $n\ge30,000$, the same configurations used to fit the scaling exponents. The last three columns report centers and median runtime at $d=0.06$. Each timing cell uses 10 repeats for single-pass fast methods and three for Max Coverage, M, M-p, and the four-orientation variants.

[Suite trials](results/suite.csv) · [LP and ILP bounds](results/lp.csv) · [Timing trials](results/timing.csv)

| Method | LP ratio (237) | Exact OPT (202) | Dist/target evals per pt | Setup share | Scaling (`n >= 30k`) | `pbmc68k_tsne` (`d=0.06`) | `zheng68k_tsne` (`d=0.06`) | `pla85900` (`d=0.06`) |
|---|---:|---:|---:|---:|---|---:|---:|---:|
| `random` | 1.619 | 1.547 | 2.2 / 0 | - | `n^0.88 d^-0.41` | 121 (0.56 ms) | 122 (0.96 ms) | 190 (0.67 ms) |
| `sampled20` | 1.403 | 1.313 | 33.0 / 0 | - | `n^1.00 d^-0.44` | 114 (2.58 ms) | 115 (4.60 ms) | 179 (4.49 ms) |
| `maxcov` | 1.347 | 1.261 | 929.7 / 0 | - | `n^2.09 d^1.93` | 110 (614.47 ms) | 114 (2,516.41 ms) | 160 (4,181.16 ms) |
| `farthest` | 1.663 | 1.604 | 29.0 / 0 | - | `n^1.12 d^-0.39` | 120 (9.10 ms) | 123 (16.29 ms) | 177 (27.79 ms) |
| `hopper` | 1.663 | 1.604 | 13.4 / 0 | - | `n^1.09 d^-0.41` | 120 (10.73 ms) | 123 (19.09 ms) | 177 (27.43 ms) |
| `treehopper` (`P=8`) | - | - | 63.9 / 0 | 19% | `n^1.05 d^-1.32` | 153 (2.53 ms) | 166 (4.34 ms) | 221 (3.95 ms) |
| `treehopper32` (`P=32`) | - | - | 18.4 / 0 | 52% | `n^1.05 d^-0.75` | 205 (2.21 ms) | 214 (3.75 ms) | 269 (2.53 ms) |
| `CLUSTERFUCKS-L` | 1.464 | 1.409 | 10.8 / 0 | - | `n^1.06 d^-0.42` | 103 (2.92 ms) | 114 (5.31 ms) | 173 (3.68 ms) |
| `CLUSTERFUCKS-M-p` | 1.299 | 1.227 | 232.2 / 0 | - | `n^1.66 d^0.55` | 100 (31.63 ms) | 105 (78.79 ms) | 162 (92.20 ms) |
| `CLUSTERFUCKS-AM` | 1.371 | 1.296 | 14.9 / 0 | - | `n^1.09 d^-0.26` | 112 (5.59 ms) | 114 (9.48 ms) | 183 (7.21 ms) |
| `CLUSTERFUCKS-AM-bio` | 1.503 | 1.412 | 16.6 / 0 | - | `n^1.10 d^-0.28` | 125 (6.11 ms) | 134 (10.28 ms) | 184 (7.75 ms) |
| `CLUSTERFUCKS-W11` | 1.210 | 1.149 | 20.1 / 4 | 48% | `n^1.00 d^-0.16` | 92 (3.79 ms) | 95 (6.81 ms) | 143 (4.98 ms) |
| `CLUSTERFUCKS-W` | 1.168 | 1.109 | 63.6 / 21 | 28% | `n^1.04 d^0.01` | 91 (6.76 ms) | 99 (12.01 ms) | 137 (8.52 ms) |
| `CLUSTERFUCKS-W-best4` | 1.132 | 1.074 | 253.3 / 86 | 28% | `n^1.03 d^0.01` | 89 (27.23 ms) | 96 (46.61 ms) | 137 (36.50 ms) |
| `centroid` | 1.211 | 1.149 | 7.2 / 0 | 63% | `n^1.02 d^-0.17` | 89 (2.84 ms) | 99 (5.28 ms) | 138 (3.81 ms) |
| `centroid-best4` | 1.180 | 1.118 | 28.4 / 0 | 63% | `n^1.00 d^-0.16` | 87 (11.88 ms) | 91 (20.99 ms) | 134 (17.80 ms) |

W and centroid share a grid implementation. Centroid and centroid-strip agree on center counts across the timing cells, as do Hopper and grid-based Gonzalez. On the same uniform 100,000-point input at $d=0.06$ (seed 100000, 147 centers), the timing table's instrumentation recorded 6.98 distance evaluations per point for centroid. The later phase breakdown includes the candidate-to-centroid distance and measures 7.34. The 7.2 in the table is the median from the timing configurations. [Phase measurements](results/paper/phase_breakdown.csv)

### Peak memory

We measure peak resident memory in standalone processes with `/usr/bin/time -l`. On the 100,000-point uniform run, Max Coverage's peak is 410.62 MB, compared with 4.88 MB for centroid and 5.16 MB for W. [Memory measurements](results/memory.csv)

| Dataset | `n` | `d` | `random` | `CLUSTERFUCKS-L` | `treehopper` | `centroid` | `CLUSTERFUCKS-W` | `farthest` | `hopper` | `maxcov` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `uniform` | 100,000 | 0.06 | 5.25 MB | 3.77 MB | 4.42 MB | 4.88 MB | 5.16 MB | 11.73 MB | 12.66 MB | 410.62 MB |
| `uniform` | 300,000 | 0.015 | 12.55 MB | 7.81 MB | 9.81 MB | 11.42 MB | 11.80 MB | 28.02 MB | 32.28 MB | - |
| `zheng68k_tsne` | 68,579 | 0.06 | 5.52 MB | 4.84 MB | 4.84 MB | 5.55 MB | 5.73 MB | 8.28 MB | 8.52 MB | 239.77 MB |

### Reproducing the figures

The figures use saved measurements in `results/`. The implementation and validation batches use `make paper-exp`, `make ls-controls`, `make rho-planted`, and `make karger-bench`. Their plotting scripts are `plot_hard_input_gallery.py`, `plot_ls_controls.py`, `plot_rho_planted.py`, `plot_karger_bakeoff.py`, and `plot_paper_exp.py`. The exponential-disk commands are listed with that experiment. [Environment, archive checks, and full commands](REPRODUCIBILITY.md)

## Acknowledgements
We thank the points for remaining stationary throughout these experiments.
