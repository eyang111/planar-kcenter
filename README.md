# K-center experiments

Greedy covering at a fixed radius `d`: repeatedly pick an uncovered point as a
center and cover everything within `d`. Every single-pass covering method selects
centers more than `d` apart and therefore uses at most `OPT(d/2)` centers (except
`maxcov-any`, which allows already-covered centers). The optional `localSearch2to1`
post-pass preserves a valid `d`-cover and monotonically reduces cardinality (keeping
any count bound inherited from a separated starting cover), uses deterministic
first-fit traversal for a fixed input order, and may place two centers within `d`
of each other (filtering candidate pairs by distance `<= 2d` rather than certifying
unrestricted 2-for-1 local optimality).

## Code

- `algorithms.h/.cpp`: shared generators and covering algorithms. Each `...R`
  function returns the chosen centers and distance-evaluation count; includes
  deterministic `WGrid::Tree` support for both `CLUSTERFUCKS-W` and `centroid`,
  grid-backed `shiftSweepGridLR`, frozen $O(1)$ backend selector `sweepCentroidAutoR`,
  practical 2-for-1 local search `localSearch2to1`, and optional `DiagStats`
  instrumentation. Legacy count-only wrappers (`randomGreedy`, `maxCoverage`,
  `farthestFirst`, `CLUSTERFUCKS_L/M/AM/W`) remain compatible with the earlier drivers.
- `grid.h`: uniform spatial grid (cell side `d`, `Grid` / `TreeGrid`) with order-preserving in-place cell compaction (`nearUncovered` / `coverNear`) and optional cell-visit diagnostics (`nearDiag`) for $O(1)$-cell neighborhood queries.
- `suite.cpp`: full 17-dataset benchmark suite (`main`, `radius`, `certified`,
  `rotation`, `delta`, `timing`, `placements`, `bio`, `bio-panel*`), comparing baselines,
  `CLUSTERFUCKS-L/M/M-p/AM/W/W11/W-best4`, and `centroid` (`centroid`,
  `centroid-g1`, `centroid-g2`, `centroid-best4`).
- `paper_experiments.cpp`, `plot_paper_exp.py`: targeted experiments and publication
  figures (`results/paper/*.csv`, `results/plots/{untouched_and_ls,kershner_packing,phase_and_hopper,crossover_and_selector,adversaries_and_attribution,exponential_disks_*}.{png,pdf}`)
  covering Kershner constants, cell-visit packing bounds, mutually exclusive phase
  profiling, Hopper bookkeeping overhead, strip-vs-grid crossover and frozen selector,
  targeted adversaries, untouched TSPLIB validation, 16-method 2-for-1 local-search controls
  (`ls-controls`), $\rho$-slack phase diagrams and certified large-scale runs (`rho-planted`),
  exponential-disk separation, top-up attribution, and rare-type margin thresholds.
- `karger_bench_driver.cpp`, `run_karger_bench.py`, `plot_karger_bakeoff.py`,
  `plot_hard_input_gallery.py`, `plot_ls_controls.py`, `plot_rho_planted.py`:
  certified hard-input benchmark driver (810 instances across 7 families including
  overlapping disks and double-star traps) and paper figure scripts for
  `hard_input_gallery.{png,pdf}`, `ls_controls_and_3for2.{png,pdf}`,
  `rho_planted_phase.{png,pdf}`, and `karger_hard_inputs_bakeoff.{png,pdf}`.
- `highd.cpp`, `plot_highd.py`: 2D-to-50D generalization study (`centroid-pc`,
  `centroid-pc-best4`, `CLUSTERFUCKS-L-pc` vs `hopper` and `treehopper`) on real
  single-cell PCA (`pbmc3k_pca50`, `pbmc68k_pca10`) and synthetic $\mathbb{R}^D$ data.
- `hard_experiments.cpp`, `hard_config.json`, `hard_large_config.json`,
  `plotting_hard.py`: Anna's hard benchmark harness for `CLUSTERFUCKS-W`.
- `kcenter.cpp`, `experiments.cpp`, `try_clusterfucks_deltas.cpp`,
  `algorithm_registry.h`: original fixed-`n`, scaling, and delta-sweep drivers.

| name in suite results | algorithm |
|---|---|
| `random` | random uncovered point |
| `sampled20` | best of 20 random uncovered points |
| `maxcov` | exact max coverage (grid + lazy heap; same centers as brute force) |
| `maxcov-any` (`greedySC`) | max coverage allowing already-covered points (plain greedy set cover) |
| `farthest` | Gonzalez farthest-first until all points are within `d` (grid + lazy heap; same traversal as Hopper started at index 0) |
| `hopper` | Hopper (DeMeo & Berger 2020): exact Gonzalez with metric triangle-inequality Voronoi pruning (timing comparison) |
| `treehopper`, `treehopper32` | Treehopper (DeMeo & Berger 2020): PC-tree median splits into `P = 8` or `32` leaves + per-leaf farthest-first (timing and bio comparison) |
| `CLUSTERFUCKS-L`, `CLUSTERFUCKS-M` | leftmost uncovered `p`, candidates within `delta` of `p + (d, 0)` (leftmost / max coverage) |
| `CLUSTERFUCKS-M-p` | `CLUSTERFUCKS-M`, requiring the chosen center to cover `p` |
| `CLUSTERFUCKS-AM` | adaptive `delta = 2d sqrt(log(n)/n)`, offset `d`, backward scan fallback within `d` of `p` |
| `CLUSTERFUCKS-AM-bio` | adaptive `delta = 2d sqrt(log(n)/n)`, offset `2d/3`, direct fallback to `p` |
| `CLUSTERFUCKS-W`, `CLUSTERFUCKS-W11` | `K = 63` or `11` half-disk targets in `B(p, d)`, left-weighted (`lambda = 8`) coverage over `2d` ball |
| `CLUSTERFUCKS-W-best4` | `CLUSTERFUCKS-W` across 0/90/180/270-degree rotations, keeping the fewest centers |
| `centroid` | leftmost uncovered `p`; center in `B(p, d)` closest to centroid of uncovered points within `1.5d` of `p` |
| `centroid-g1`, `centroid-g2` | `centroid` with gather radius `d` or `2d` (ablation) |
| `centroid-best4` | `centroid` across 0/90/180/270-degree rotations, keeping the fewest centers |
| `farthest-scan`, `centroid-strip` | O(nk) scan and x-strip implementations (timing comparison only) |

Random numbers use only raw `mt19937` output, so a seed produces identical data on macOS and Linux.

## Running

Use Python 3.14.7. From this checkout, create the local environment:

```sh
python3.14 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
```

The requirements pin the package versions used for the saved figures. If your configured
index lacks a pin, use `--index-url https://pypi.org/simple` or
`--no-index --find-links PATH` for a wheelhouse.

Rebuild figures from the saved CSVs and archived plotting inputs:

```sh
make plots
make plots-geometric
make plots-bio
make plots-highd
```

These targets only render figures. They default to `.venv/bin/python` and accept
`PYTHON=/path/to/python`. No external datasets or C++ builds are required for plotting.
[saved_inputs](saved_inputs/) contains the exact exported coordinates, labels, train
splits, and placement point clouds used by the renderers. It also stores the raw
offset-pilot timing cache used by the zero-offset report. Verify the inputs and saved
measurements with `shasum -a 256 -c saved_inputs/SHA256SUMS` and
`shasum -a 256 -c saved_inputs/results.sha256` from the repository root.

To run new experiments, use a C++17 compiler and the nlohmann/json headers
(`brew install nlohmann-json` on macOS). The commands below can write new measurements.
Use a separate output directory or checkout when you want to keep the saved results.

```bash
make data           # download core datasets + 4 untouched TSPLIB sets (brd14051, d15112, d18512, rl11849) into data/
make suite          # run every suite mode -> results/*.csv
make lp             # LP / ILP lower bounds for n <= 3000 -> results/lp.csv
make plot-suite     # regenerate results/plots/*.png and results/summary.md
make highd          # run 2D-to-50D PCA & synthetic high-D benchmark -> results/highd_*.csv
make plot-highd     # regenerate results/plots/highd.png and highd.pdf
make paper-exp      # run deep-dive experiments -> results/paper/*.csv
make ls-controls    # run 16-method +LS controls (237 LP/ILP, 12 TSPLIB, peanut-tripod)
make rho-planted    # run rho-slack phase diagram + certified n=100k/250k scaling
make karger-bench   # run 810-instance certified hard-input benchmark (7 families)
make plot-paper-exp # regenerate paper figures in results/plots/
```

To regenerate the main paper geometric figures directly from the saved CSVs:

```bash
.venv/bin/python plot_hard_input_gallery.py
.venv/bin/python plot_ls_controls.py
.venv/bin/python plot_rho_planted.py
.venv/bin/python plot_karger_bakeoff.py
```

Anna's hard benchmark and legacy targets also work:

```bash
make hard        # hard_config.json -> results/hard_*.csv + results/plots/hard/*.png
make hard-plot   # replot hard benchmark from existing CSVs
make run         # original fixed-n experiments
make exp         # n/k scaling experiments
make deltas      # delta sweep experiments
make plot        # regenerate legacy plots
```

See [RESULTS.md](RESULTS.md) for geometric experiment summaries, [BIO_RESULTS.md](BIO_RESULTS.md) for single-cell sketching results, and [results/summary.md](results/summary.md) for the full suite tables.

### Matched PBMC3k PCA variants

The PC-variant runner appends missing AM, W, W11, and W-best4 measurements to the
combined transductive CSV. It uses the saved split seeds and the archived PCA
scores in `pbmc3k.h5ad`. Use `--count-only` to check the number of remaining
configurations. The report regenerates the existing figure and tables from the CSV.

```sh
make build/highd
.venv/bin/python benchmark_highd_bio.py --dataset pbmc3k_pca --pc-variants \
    --pbmc3k data/pbmc3k.h5ad --out results/highd_bio/pbmc3k_transductive.csv
.venv/bin/python report_highd_bio.py
```

## Eight-embedding biological panel

The committed CSVs under `results/bio_panel` already allow regenerating all panel and wrapper
figures without downloading external datasets:

```sh
make bio-panel-plots
make bio-wrapper-plots
```

Rerunning the C++ panel drivers expects all eight labeled CSVs named in
`suite.bio_panel.datasets` (`<name>_labels.csv`, header `barcode,x,y,celltype`) under
`BIO_DATA` (default `data/`). Note that `make data` fetches the five core datasets
(`usa13509`, `pla85900`, `pbmc3k_umap`, `pbmc68k_tsne`, `zheng68k_tsne`); the additional
labeled cohort embeddings (`cellbench5_umap`, `muraro_umap`, `marrow_umap`,
`Enteroendocrine`, and the paired UMAP/t-SNE exports) must be supplied in `BIO_DATA`:

```sh
make bio-panel BIO_DATA=data            # coarse 3-radius schedule [0.03, 0.06, 0.12]
make bio-panel-adaptive BIO_DATA=data   # adaptive radius bracketing + 3 bisection steps
make bio-panel-plots
make bio-panel-adaptive-plots
```

`bio-panel` writes `am_comparison_runs.csv` under `results/bio_panel` (and `bio-panel-adaptive`
writes under `results/bio_panel/adaptive`). Plotting regenerates the panel figures as PNG and
PDF, plus the AM paired summaries. To repeat the historical 128-center radius-search comparison
for AM, Hopper, and Treehopper, run `./build/suite bio-panel-replay data` before plotting. The
saved historical measurements and doublet-QC figures are kept.

### SCAtlasHCL cohort

The authors' [RNA viewer](https://db.cngb.org/cdcp/scatlashcl/sc_rna) serves the
published UMAP and cell-line annotations from [Zhu et al. (2023)](https://doi.org/10.1038/s41467-023-43991-9).
The importer preserves the portal's coordinates and row order, assigns row IDs,
and merges the three duplicate-run labels. It writes the two input CSVs to
`data/`. The [processed RNA-seq accession](https://ngdc.cncb.ac.cn/omix/release/OMIX005191)
is separate from the raw accessions CNP0004330 and PRJCA021248.

```sh
python fetch_data.py --scatlashcl
make build/suite
python benchmark_scatlashcl.py --work-dir /tmp/scatlashcl-benchmark --scvalue-source /tmp/scvalue
```

Use the pinned scValue checkout described below. The cohort driver runs the
existing fixed-radius suite and optimized-coarse and adaptive biological wrappers,
with native Hopper, Treehopper, and uniform sampling controls. The results are
saved in `results/scatlashcl/` and reported separately from the eight-embedding panel.
Pass a saved viewer response to `fetch_data.py --scatlashcl PORTAL_JSON` for offline import.

## Expanded planar biological panel

The expanded comparisons use the original eight embeddings, SCAtlasHCL, and seven
additional embeddings. The original aggregates are still under `results/bio_panel/`.
`CLUSTERFUCKS-AM-bio` is the canonical result label. The suite and plot readers
accept the previous spelling, and CLUSTERFUCKS-AM-bio keeps its historical seed keys.

[Dataset sources, label fields, and input hashes](results/bio_geometry/sources.csv)
record the exact inputs. Set `SOURCE` to a local directory with the MacParland GEO
files named `macparland_counts.csv.gz` and `macparland_labels.tsv.gz`, the scGPT
query as `scgpt_test.h5ad`, and scVelo's pancreas file as `endocrinogenesis.h5ad`.
Set `BIO_DATA` to a directory with the original nine labeled input files.
For new PCA runs, supply the original Scanpy PBMC3k `pbmc3k.h5ad` and, for
PBMC68k, the Zheng counts archive. The pinned scValue source checkout is needed
only for new scValue runs. Keep downloaded raw data locally under
`data/external/` and pass the paths explicitly to the relevant experiment commands.


```sh
make build/suite
python prepare_bio_geometry_inputs.py "$SOURCE" "$BIO_DATA" published
python prepare_bio_geometry_inputs.py "$SOURCE" "$BIO_DATA" macparland
python prepare_bio_geometry_inputs.py "$SOURCE" "$BIO_DATA" zenodo --fetch-zenodo
python benchmark_bio_geometry.py "$BIO_DATA" /tmp/bio-new \
    macparland_umap scgpt_pancreas_umap sc_celseq2_umap sc_celseq2_5cl_umap \
    zhengmix4uneq_umap zhengmix8uneq_umap endocrinogenesis_umap
```

The Zenodo importer caches only one published representation and the needed
annotation fields per file. `benchmark_bio_geometry.py` accepts `--gonzalez-only`
for missing fixed-radius baselines on the original cohorts, or `--budgets` for a
matched-only sweep. It reuses the raw runs in its work directory when their input
hashes and settings match. To regenerate the geometry and figures, export a
combined directory of normalized input JSONs with `suite bio-panel-inputs`
using the cohort list from the manifest, then run:

```sh
python bio_geometry.py "$EXPORTED_INPUTS" results/bio_geometry
python report_bio_geometry.py "$EXPORTED_INPUTS"
```

The last command uses the saved combined run CSV. Pass the new-run and Gonzalez
work directories and optional `--fine PATH [PATH ...]` to rebuild that CSV from
the individual timing batches.

The added local UMAPs were generated with umap-learn 0.6.0, scikit-learn 1.9.1,
and NumPy 2.5.5.

### Geometry follow-up and controlled biological benchmarks

The real-data follow-up and compact SCAtlasHCL figure read the saved CSVs.

```sh
python report_bio_geometry_followup.py
python report_scatlashcl_sweep.py --compact-only
```

The synthetic benchmark generates labeled clouds, then calls the existing
`bio-panel-adaptive` driver for fixed-radius and adaptive matched-budget runs.
It uses a common coordinate frame, eight populations, cloud seeds 701–706,
and three existing panel splits per cloud. All parameter levels are in
`benchmark_synthetic_bio.py` and the input hashes are in
`results/bio_synthetic/design.csv`.

```sh
make build/suite
python benchmark_synthetic_bio.py --work /tmp/bio-synthetic-controlled
python report_synthetic_bio.py
```

With the same configuration and input hashes, the benchmark command reuses
the raw suite runs in the work directory and verifies the saved representatives
and scores. The reporting command reads the saved `results/bio_synthetic/runs.csv`.
It averages the repeated splits within each seed before computing setting means
and seed variability. The example panels use seed 701, split 0, and the strongest
level of each perturbation alongside the reference.

To redraw the spacing-only figure and inspect the saved classifications, use the archived synthetic inputs.

```sh
python plot_synthetic_overlap.py saved_inputs/synthetic --plots-only
```

### Exact fixed-budget wrapper benchmark

Run `make bio-wrapper BIO_DATA=data` for the matched-budget comparison, then
`make bio-wrapper-plots` for the verification, phase summaries, and three Pareto figures. These
targets write to `results/bio_panel/wrapper` by default, separate from the historical
eight-embedding outputs. Each phase-profile row is one radius trial from an instrumented run
outside the timed samples. Construction-level top-up time, added-center counts, and
duplicate-trial counts appear on its first row.

### Label-informed planar scValue baseline

The scValue comparisons use the same cached planar inputs, normalization,
and saved 80/20 splits as the geometric panel. The C++ exporter reuses
`bioPanelSplit`. Python passes only the training coordinates and training
cell-type labels to the official selector. The full normalized embedding
and held-out labels are used after selection for evaluation. The geometric
methods use no labels during selection.

Use the official [scValue source](https://github.com/LHBCB/scvalue) at commit
`bcb4f13dc7d030cb44e52d136d866200af47c18e`. The benchmark uses normalized
2D coordinates through `use_rep="X"`, 100 trees, inverse-CV type allocation,
full binning, and seed `20260 + split`. Timings include construction of the
training AnnData, model fit, out-of-bag scoring, and selection. They use five
repeats after one warm-up, with the official multithreaded random forest.
The local run used Python 3.14, pandas 3.1.1, scikit-learn 1.9.1, and AnnData
0.13.4. It imported the pinned source directly because the package metadata
sets upper bounds on pandas and AnnData below those installed versions.
The runner and report require AnnData, NumPy, pandas, SciPy, scikit-learn,
and Matplotlib in the project Python environment.

```sh
make build/suite
./build/suite bio-panel-inputs data /tmp/scvalue-panel-inputs
git clone https://github.com/LHBCB/scvalue /tmp/scvalue
git -C /tmp/scvalue checkout bcb4f13dc7d030cb44e52d136d866200af47c18e
.venv/bin/python bio_scvalue.py /tmp/scvalue-panel-inputs --source /tmp/scvalue
.venv/bin/python report_bio_scvalue.py /tmp/scvalue-panel-inputs
```

For a fresh timing comparison, run the coarse, adaptive, and wrapper
drivers into a new output directory, sequentially to avoid timing
contention. Run `bio_scvalue.py` with a new `--out` directory as well,
since it resumes existing measurements by split and budget. Pass the
fresh driver directory as `--panel-results` and the fresh scValue
directory as `--out` to the reporter. After collecting the small-budget
runs below, pass `--verify-against results/bio_panel --png` to compare
the ordered sketches and geometric metrics with the saved panel and
render PNG versions of the main figures.

The [verified scValue rerun](results/bio_panel/scvalue/rerun) contains the
current eight-embedding figures and their source runs. The earlier raw CSVs
remain available for `--verify-against results/bio_panel`.

To reproduce the exploratory `k = 8, 16` comparison, use the same C++ panel
driver with a temporary config so the main runs stay intact. Keep the coarse
matched-budget radius schedule in `budget_radii`, skip fixed-radius runs,
and use one timing repeat after warm-up for both sets of methods.

```sh
project_dir="$PWD"
scvalue_small_dir="$(mktemp -d)"
python3 - "$scvalue_small_dir/config.json" <<'PY'
import json
from pathlib import Path
import sys

config = json.loads(Path("config.json").read_text())
panel = config["suite"]["bio_panel"]
panel["budget_radii"] = panel.get("budget_radii", panel["radii"])
panel.update(radii=[], budgets=[8, 16], timing_repeats=1)
Path(sys.argv[1]).write_text(json.dumps(config))
PY
(cd "$scvalue_small_dir" && "$project_dir/build/suite" bio-panel "$project_dir/data" "$scvalue_small_dir")
cp "$scvalue_small_dir/am_comparison_runs.csv" results/bio_panel/scvalue/small_geometric_runs.csv
.venv/bin/python bio_scvalue.py /tmp/scvalue-panel-inputs --source /tmp/scvalue --budgets 8 16 --repeats 1
.venv/bin/python report_bio_scvalue.py /tmp/scvalue-panel-inputs
```

The scorer does not fill short sketches. It records incompatible budgets in
`unsupported_budgets.csv`. The report reuses saved representatives for the
coarse, adaptive, and optimized protocols and keeps their timing comparisons
separate. Gini follows Huang et al.'s sorted, epsilon-adjusted formula on
sketch cell-type proportions, including zeros for missing types. Rare-type
preservation is the fraction of the two least abundant types that appear in
the sketch for each embedding. The older runs without representative IDs
cannot be rescored. The whole-dataset embeddings make label transfer
transductive. This planar adaptation tests one part of the paper's
high-dimensional benchmark. [Figures and findings](BIO_RESULTS_OLD.md#label-informed-scvalue-baseline)

### Real-data recall decomposition and representative placements

Replay the saved sketches using the normalized input exports and the labeled
CSVs for the paired UMAP and t-SNE views.

```sh
python report_bio_recall_decomposition.py "$EXPORTED_INPUTS" "$BIO_DATA"
python plot_bio_representatives.py "$EXPORTED_INPUTS"
```

The replay checks each input export against the published benchmark hash.
The plotting command saves split-zero plates and five-split summaries under
`results/bio_geometry/recall_decomposition/`.

### AM offset and fallback ablation

Use the same planar input exports and labeled CSVs as the recall decomposition.
The command runs the three-cohort ablation and replays complete native covers
from the selected radius. Matching inputs and configurations reuse the cached
suite runs in the work directory.

```sh
make build/suite
python report_am_offsets.py "$EXPORTED_INPUTS" "$BIO_DATA" --work /tmp/am-offset-ablation
```

To complete the factorial from the saved pilot and its iteration traces, use
a separate cache directory. The command benchmarks only the missing backward
configurations and writes the combined analysis under `results/am_offset_factorial`.

```sh
python report_am_offset_factorial.py "$EXPORTED_INPUTS" "$BIO_DATA" --work /tmp/am-offset-factorial
```

### Zero-offset AM rare-type comparison

This comparison uses the 16 saved normalized planar embeddings and the common
budgets 32, 64, and 128. Prepare the external selectors in the Python environment
with `pip install geosketch==1.3` and the official scValue checkout used by the
planar panel. Run the timing stages sequentially.

```sh
make build/suite
python report_zero_am.py "$EXPORTED_INPUTS" "$BIO_DATA" --work /tmp/zero-am-work --phase scvalue --scvalue-source /tmp/scvalue-official
python report_zero_am.py "$EXPORTED_INPUTS" "$BIO_DATA" --work /tmp/zero-am-work --phase cpp
python report_zero_am.py "$EXPORTED_INPUTS" "$BIO_DATA" --work /tmp/zero-am-work --phase score
```

The C++ phase reuses the saved adaptive sketches and the common-budget
zero-offset pilot sketches. Pass `--offset-work` if the pilot's raw timing cache
lives outside the saved offset-pilot timing cache in `saved_inputs/am-offset-timings/`. The score phase writes split-level
metrics, population scores, availability, equal-embedding summaries, paired
decompositions, and the PNG and PDF under `results/zero_am/`.

### Reproduce the paper's biological panel

See [BIO_RESULTS.md](BIO_RESULTS.md) for the selected eight embeddings, the
separate 16-embedding benchmark, and the figures. Build the paper tables and
curves from the saved CSVs, and use the normalized input exports described
above to regenerate the split-0 placement figures:

```sh
python report_bio_main.py --inputs "$EXPORTED_INPUTS"
```

Run without `--inputs` to regenerate only the benchmark tables and curves.
The command reads the saved representative indices and trace artifacts. It
writes to `results/bio_main/`.
