# Reproducing the experiments

- [Environment and archive checks](#environment-and-archive-checks)
- [Geometric benchmarks](#geometric-benchmarks)
- [Higher-dimensional benchmarks](#higher-dimensional-benchmarks)
- [Selected biological panel](#selected-biological-panel)
- [Historical eight-embedding panel](#historical-eight-embedding-biological-panel)
- [SCAtlasHCL](#scatlashcl-cohort) and the [expanded planar panel](#expanded-planar-biological-panel)
- [Synthetic experiments](#synthetic-biological-benchmarks)
- [scValue setup](#label-informed-planar-scvalue-baseline)
- [Recall decomposition](#real-data-recall-decomposition-and-representative-placements), [offset and fallback](#am-offset-and-fallback-ablation), and [zero-offset AM](#zero-offset-am-rare-type-comparison)

## Environment and archive checks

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

These targets read saved measurements and archived inputs. They use `.venv/bin/python` when present, fall back to `python3`, and accept
`PYTHON=/path/to/python`. No external datasets or C++ builds are required for plotting.
[saved_inputs](saved_inputs/) contains the exact exported coordinates, labels, train
splits, and placement point clouds used by the renderers. It also stores the raw
offset-pilot timing cache used by the zero-offset report. Verify the inputs and saved
measurements with `shasum -a 256 -c saved_inputs/SHA256SUMS` and
`shasum -a 256 -c saved_inputs/results.sha256` from the repository root.

## Geometric benchmarks

To run new experiments, use a C++17 compiler and the nlohmann/json headers
(`brew install nlohmann-json` on macOS). The LP and integer bounds use SciPy’s HiGHS solver. Run the commands below from the repository root. They can write new measurements.
Run measurement commands and reports that rebuild tables in a separate checkout with the archive, or use the output options shown below. Several drivers write directly under `results/`. Time methods sequentially.

```bash
make data           # download core datasets + 4 untouched TSPLIB sets (brd14051, d15112, d18512, rl11849) into data/
make suite          # run main, radius, certified, rotation, delta, placements, bio, timing -> results/*.csv
make lp             # LP / ILP lower bounds for n <= 3000 -> results/lp.csv
make plot-suite     # regenerate results/plots/*.png and results/summary.md
make paper-exp      # run deep-dive experiments -> results/paper/*.csv
make plot-paper-exp # regenerate the 5 publication figures in results/plots/
```

### Hard-input experiments and figures

Generate the LP bounds before the paper experiments and local-search controls.

```sh
make ls-controls
make rho-planted    # runs rho-planted, rho-scale-extra, and rho-scale-greedy250k
make karger-bench
make exponential-disks
make exponential-disks-example
```

Rebuild the hard-input and exponential-disk figures from the archive:

```sh
.venv/bin/python plot_selectcenter_strip.py
.venv/bin/python plot_hard_input_gallery.py
.venv/bin/python plot_ls_controls.py
.venv/bin/python plot_rho_planted.py
.venv/bin/python plot_theorem23_proof.py
.venv/bin/python plot_karger_bakeoff.py
.venv/bin/python plot_paper_exp.py exponential-disks --plots-only
make plot-exponential-disks-example
.venv/bin/python plot_paper_exp.py exponential-disks-compact
```

The compact command reads the archived sweep summary and creates the three-panel
figure used in the README. The aggregate `--plots-only` command leaves the sweep
summary intact.

### Historical geometric drivers

Anna's hard benchmark and the original drivers can also be reproduced:

```bash
make hard        # hard_config.json -> results/hard_*.csv + results/plots/hard/*.png
make hard-plot   # replot hard benchmark from existing CSVs
make run         # original fixed-n experiments
make exp         # n/k scaling experiments
make deltas      # delta sweep experiments
make plot        # regenerate legacy plots
```

See [RESULTS.md](RESULTS.md) for plots and summary numbers, and [results/summary.md](results/summary.md) for the full tables.

## Higher-dimensional benchmarks

```sh
make data
make highd
make plots-highd
```

The C++ study uses the PBMC3k PCA50 and PBMC68k PCA10 exports from `make data`,
plus synthetic data. The matched biological PCA benchmark uses the original
H5AD and the [pinned scValue checkout](#label-informed-planar-scvalue-baseline).

### Matched PBMC3k PCA variants

The PC-variant runner appends missing AM, W, W11, and W-best4 measurements to the
combined transductive CSV. It uses the saved split seeds and the archived PCA
scores in `pbmc3k.h5ad`. Use `--count-only` to check the number of remaining
configurations. The report regenerates the existing figure and tables from the CSV.

```sh
make build/highd
pca_work="$(mktemp -d)"
cp results/highd_bio/pbmc3k_transductive.csv "$pca_work/"
.venv/bin/python benchmark_highd_bio.py --dataset pbmc3k_pca --pc-variants \
    --pbmc3k data/pbmc3k.h5ad --out "$pca_work/pbmc3k_transductive.csv"
```

The reporter reads the benchmark CSV at its repository-relative path. To report
from fresh measurements, place the new CSV there in a separate checkout.
Use `--small-50d --source "$SCVALUE_SOURCE"` in place of `--pc-variants` to
append the 50D budget-16 rows. For a new PBMC3k campaign use `--fresh` and
`--source "$SCVALUE_SOURCE"` in place of either append mode. Exploratory PBMC68k
runs require `--dataset pbmc68k_pca --pbmc68k-analysis PATH --pbmc68k-labels PATH`.
PBMC68k training-only PCA also requires `--protocol inductive --pbmc68k-counts PATH`.

## Selected biological panel

The primary planar comparison uses the selected eight in [BIO_RESULTS.md](BIO_RESULTS.md).
Regenerate its paper figures from the archive:

```sh
.venv/bin/python report_bio_main.py --plots-only
.venv/bin/python plot_bio_publication.py
```

The report reads placements from `saved_inputs/bio` and writes to `results/bio_main/`.
Publication figures also appear in `paper_plots/bio/`. To rebuild the underlying
report tables, run `.venv/bin/python report_bio_main.py --inputs saved_inputs/bio`
in a separate checkout.

The controlled optimized timing campaign uses the implementation at `41c676f`.
See the [archived panel configuration and patch](results/bio_main/optimized_panel_comparison/)
and the [protocol and verification](BIO_SUPPLEMENTARY.md#protocols-and-reproducibility).
For a fresh controlled replay, use the source, patch, and config below. Set
`SCVALUE_SOURCE` using the [scValue setup](#label-informed-planar-scvalue-baseline)
first. Run the final reporter in a separate checkout if you want to retain the
archived comparison tables.

```sh
project_dir="$PWD"
panel_work="$(mktemp -d)"
mkdir "$panel_work/source"
panel_archive="$project_dir/results/bio_main/optimized_panel_comparison"
git archive 41c676f Makefile suite.cpp algorithms.cpp algorithms.h algorithm_registry.h grid.h |
  tar -x -C "$panel_work/source"
patch -d "$panel_work/source" -p0 < "$panel_archive/optimized_only.patch"
make -C "$panel_work/source" build/suite
.venv/bin/python - "$panel_work/config.json" "$panel_archive/panel_config.json" <<'PYCONFIG'
import json
from pathlib import Path
import sys

config = json.loads(Path("config.json").read_text())
config["suite"]["bio_panel"] = json.loads(Path(sys.argv[2]).read_text())
Path(sys.argv[1]).write_text(json.dumps(config))
PYCONFIG
(
  cd "$panel_work"
  ./source/build/suite bio-panel-inputs "$project_dir/saved_inputs/bio" inputs
  ./source/build/suite bio-wrapper "$project_dir/saved_inputs/bio" geometric
  "$project_dir/.venv/bin/python" "$project_dir/bio_scvalue.py" inputs \
    --source "$SCVALUE_SOURCE" --out scvalue
)
.venv/bin/python report_bio_optimized_panels.py "$panel_work"
```

The [adaptive wrapper comparison](BIO_ADAPTIVE_WRAPPER_COMPARISON.md#reproduction)
provides its own configuration and replay commands.

## Historical eight-embedding biological panel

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
`Enteroendocrine`, and the paired UMAP/t-SNE exports) are available under `saved_inputs/bio`:

```sh
make bio-panel BIO_DATA=saved_inputs/bio            # coarse 3-radius schedule [0.03, 0.06, 0.12]
make bio-panel-adaptive BIO_DATA=saved_inputs/bio   # adaptive radius bracketing + 3 bisection steps
make bio-panel-plots
make bio-panel-adaptive-plots
```

`bio-panel` writes `am_comparison_runs.csv` under `results/bio_panel` (and `bio-panel-adaptive`
writes under `results/bio_panel/adaptive`). Plotting regenerates the panel figures as PNG and
PDF, plus the AM paired summaries. To repeat the historical 128-center radius-search comparison
for AM, Hopper, and Treehopper, run `./build/suite bio-panel-replay saved_inputs/bio` before plotting. The
saved historical measurements and doublet-QC figures are kept.

## SCAtlasHCL cohort

The authors' [RNA viewer](https://db.cngb.org/cdcp/scatlashcl/sc_rna) serves the
published UMAP and cell-line annotations from [Zhu et al. (2023)](https://doi.org/10.1038/s41467-023-43991-9).
The importer preserves the portal's coordinates and row order, assigns row IDs,
and merges the three duplicate-run labels. It writes the two input CSVs to
`data/`. The [processed RNA-seq accession](https://ngdc.cncb.ac.cn/omix/release/OMIX005191)
is separate from the raw accessions CNP0004330 and PRJCA021248.

```sh
.venv/bin/python fetch_data.py --scatlashcl
make build/suite
scatlashcl_work="$(mktemp -d)"
.venv/bin/python benchmark_scatlashcl.py --work-dir "$scatlashcl_work/work" --out "$scatlashcl_work/results" --scvalue-source "$SCVALUE_SOURCE"
```

Use the pinned scValue checkout described below. The cohort driver runs the
existing fixed-radius suite and optimized-coarse and adaptive biological wrappers,
with native Hopper, Treehopper, and uniform sampling controls. The cohort has its own sweeps beyond the selected panel’s common budgets. The output defaults to `results/scatlashcl/`.
Pass a saved viewer response to `fetch_data.py --scatlashcl PORTAL_JSON` for offline import.

## Expanded planar biological panel

The expanded adaptive comparison uses the original eight embeddings, SCAtlasHCL, and seven
additional embeddings. The original aggregates are still under `results/bio_panel/`.
`CLUSTERFUKS-AM-bio` is the canonical documentation label (the underlying C++ CLI,
plotting scripts, and archived CSVs in `results/` retain the legacy `CLUSTERFUCKS-*`
identifiers so `saved_inputs/results.sha256` stays reproducible).

[Dataset sources, label fields, and input hashes](results/bio_geometry/sources.csv)
record the exact inputs. Set `SOURCE` to a local directory with the MacParland GEO
files named `macparland_counts.csv.gz` and `macparland_labels.tsv.gz`, the scGPT
query as `scgpt_test.h5ad`, and scVelo's pancreas file as `endocrinogenesis.h5ad`.
Set `BIO_DATA` to a writable directory with the original eight and SCAtlasHCL labeled CSVs. Copy them from `saved_inputs/bio` before adding the new cohorts.
For new PCA runs, supply the original Scanpy PBMC3k `pbmc3k.h5ad` and, for
PBMC68k, the Zheng counts archive. The pinned scValue source checkout is needed
only for new scValue runs. Keep downloaded raw data locally under
`data/external/` and pass the paths explicitly to the relevant experiment commands.


```sh
make build/suite
.venv/bin/python prepare_bio_geometry_inputs.py "$SOURCE" "$BIO_DATA" published
.venv/bin/python prepare_bio_geometry_inputs.py "$SOURCE" "$BIO_DATA" macparland
.venv/bin/python prepare_bio_geometry_inputs.py "$SOURCE" "$BIO_DATA" zenodo --fetch-zenodo
.venv/bin/python benchmark_bio_geometry.py "$BIO_DATA" /tmp/bio-new \
    macparland_umap scgpt_pancreas_umap sc_celseq2_umap sc_celseq2_5cl_umap \
    zhengmix4uneq_umap zhengmix8uneq_umap endocrinogenesis_umap
```

The Zenodo importer caches only one published representation and the needed
annotation fields per file. `benchmark_bio_geometry.py` accepts `--gonzalez-only`
for missing fixed-radius baselines on the original cohorts, or `--budgets` for a
matched-only sweep. It reuses the raw runs in its work directory when their input
hashes and settings match.

The archive already contains all 16 normalized input exports. To export
fresh inputs, set `suite.bio_panel.datasets` in a copy of `config.json` to
the full cohort list from the manifest and run
`/path/to/build/suite bio-panel-inputs LABELED_DIR OUTPUT_DIR` from the
directory containing that config. Use absolute input and output paths.
The root config exports the original eight.

```sh
EXPORTED_INPUTS=saved_inputs/bio
.venv/bin/python bio_geometry.py "$EXPORTED_INPUTS" results/bio_geometry
.venv/bin/python report_bio_geometry.py "$EXPORTED_INPUTS"
```

The last command uses the saved combined run CSV. Pass the new-run and Gonzalez
work directories and optional `--fine PATH [PATH ...]` to rebuild that CSV from
the individual timing batches.

The added local UMAPs were generated with umap-learn 0.6.0, scikit-learn 1.9.1,
and NumPy 2.5.5.

### Geometry follow-up

The real-data follow-up and compact SCAtlasHCL figure read the saved CSVs.

```sh
.venv/bin/python report_bio_geometry_followup.py
.venv/bin/python report_scatlashcl_sweep.py --compact-only
```

## Synthetic biological benchmarks

The synthetic benchmark generates labeled clouds, then calls the existing
`bio-panel-adaptive` driver for fixed-radius and adaptive matched-budget runs.
It uses a common coordinate frame, eight populations, cloud seeds 701–706,
and three existing panel splits per cloud. All parameter levels are in
`benchmark_synthetic_bio.py` and the input hashes are in
`results/bio_synthetic/design.csv`.

```sh
make build/suite
synthetic_work="$(mktemp -d)"
.venv/bin/python benchmark_synthetic_bio.py --work "$synthetic_work/work" --out "$synthetic_work/results"
.venv/bin/python report_synthetic_bio.py --out "$synthetic_work/results"
```

With the same configuration and input hashes, the benchmark command reuses
the raw suite runs in the work directory and verifies the saved representatives
and scores. The reporting command reads `runs.csv` from the selected output directory, which defaults to `results/bio_synthetic/`.
It averages the repeated splits within each seed before computing setting means
and seed variability. The example panels use seed 701, split 0, and the strongest
level of each perturbation alongside the reference.

To redraw the spacing-only figure and inspect the saved classifications, use the archived synthetic inputs.

```sh
.venv/bin/python plot_synthetic_overlap.py saved_inputs/synthetic --plots-only
```

## Historical exact fixed-budget wrapper benchmark

Run `make bio-wrapper BIO_DATA=saved_inputs/bio` for the matched-budget comparison, then
`make bio-wrapper-plots` for the verification, phase summaries, and three Pareto figures. These
targets write to `results/bio_panel/wrapper` by default, separate from the historical
eight-embedding outputs. Each phase-profile row is one radius trial from an instrumented run
outside the timed samples. Construction-level top-up time, added-center counts, and
duplicate-trial counts appear on its first row.

## Label-informed planar scValue baseline

Set up the pinned source once for new scValue runs. The benchmark commands
use `SCVALUE_SOURCE` for the path to that checkout. The commands below also
reproduce the original eight-embedding scValue baseline.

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
scvalue_work="$(mktemp -d)"
SCVALUE_SOURCE="$scvalue_work/source"
git clone https://github.com/LHBCB/scvalue "$SCVALUE_SOURCE"
git -C "$SCVALUE_SOURCE" checkout bcb4f13dc7d030cb44e52d136d866200af47c18e
./build/suite bio-panel-inputs saved_inputs/bio "$scvalue_work/inputs"
.venv/bin/python bio_scvalue.py "$scvalue_work/inputs" --source "$SCVALUE_SOURCE" --out "$scvalue_work/results"
.venv/bin/python report_bio_scvalue.py "$scvalue_work/inputs" --out "$scvalue_work/results"
```

For a fresh timing comparison, run the coarse, adaptive, and wrapper
drivers into a new output directory, sequentially to avoid timing
contention. Run `bio_scvalue.py` with a new `--out` directory as well,
since it resumes existing measurements by split and budget. Pass the
fresh driver directory as `--panel-results` (using the usual `adaptive/` and
`wrapper/` subdirectories) and the fresh scValue
directory as `--out` to the reporter. After collecting the small-budget
runs below, pass `--verify-against results/bio_panel --png` to compare
the ordered sketches and geometric metrics with the saved panel and
render PNG versions of the main figures.

The [verified scValue rerun](results/bio_panel/scvalue/rerun) contains the
historical eight-embedding figures and their source runs. The earlier raw CSVs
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
(cd "$scvalue_small_dir" && "$project_dir/build/suite" bio-panel "$project_dir/saved_inputs/bio" "$scvalue_small_dir")
cp "$scvalue_small_dir/am_comparison_runs.csv" "$scvalue_work/results/small_geometric_runs.csv"
.venv/bin/python bio_scvalue.py "$scvalue_work/inputs" --source "$SCVALUE_SOURCE" --out "$scvalue_work/results" --budgets 8 16 --repeats 1
.venv/bin/python report_bio_scvalue.py "$scvalue_work/inputs" --out "$scvalue_work/results"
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

## Real-data recall decomposition and representative placements

Replay the saved sketches using the normalized input exports and the labeled
CSVs for the paired UMAP and t-SNE views.

```sh
.venv/bin/python report_bio_recall_decomposition.py saved_inputs/bio saved_inputs/bio
.venv/bin/python plot_bio_representatives.py saved_inputs/bio
```

The replay checks each input export against the published benchmark hash.
The plotting command saves split-zero plates and five-split summaries under
`results/bio_geometry/recall_decomposition/`.

## AM offset and fallback ablation

Use the same planar input exports and labeled CSVs as the recall decomposition.
The command runs the three-cohort biological ablation and replays complete native covers
from the selected radius. Matching inputs and configurations reuse the cached
suite runs in the work directory.

```sh
make build/suite
offset_work="$(mktemp -d)"
.venv/bin/python report_am_offsets.py saved_inputs/bio saved_inputs/bio --work "$offset_work/pilot-work" --out "$offset_work/pilot"
```

To complete the factorial from the saved pilot and its iteration traces, use
a separate cache directory. The command benchmarks only the missing backward
configurations and reads the archived pilot by default. To use a fresh pilot, pass
`--pilot "$offset_work/pilot"`. The default output is `results/am_offset_factorial/`.

```sh
.venv/bin/python report_am_offset_factorial.py saved_inputs/bio saved_inputs/bio --work "$offset_work/factorial-work" --out "$offset_work/factorial"
```

For the earlier geometric and optimized biological 2×2 ablation, see the
[archived configurations, commands, and diagnostics](results/archive/am-offset-fallback/README.md).

## Zero-offset AM rare-type comparison

This comparison uses the 16 saved normalized planar embeddings and the common
budgets 32, 64, and 128. Prepare the external selectors in the Python environment
with `.venv/bin/python -m pip install geosketch==1.3` and the official scValue checkout used by the
planar panel. Run the timing stages sequentially.

```sh
make build/suite
zero_work="$(mktemp -d)"
.venv/bin/python report_zero_am.py saved_inputs/bio saved_inputs/bio --work "$zero_work/work" --out "$zero_work/results" --phase scvalue --scvalue-source "$SCVALUE_SOURCE"
.venv/bin/python report_zero_am.py saved_inputs/bio saved_inputs/bio --work "$zero_work/work" --out "$zero_work/results" --phase cpp
.venv/bin/python report_zero_am.py saved_inputs/bio saved_inputs/bio --work "$zero_work/work" --out "$zero_work/results" --phase score
```

The C++ phase reuses the saved adaptive sketches and the common-budget
zero-offset pilot sketches. Pass `--offset-work` if the pilot's raw timing cache
lives outside the saved offset-pilot timing cache in `saved_inputs/am-offset-timings/`. The score phase writes split-level
metrics, population scores, availability, equal-embedding summaries, paired
decompositions, and the PNG and PDF. The default output is `results/zero_am/`.
