CXX = g++
NLOHMANN_INC := $(shell brew --prefix nlohmann-json 2>/dev/null)/include
CXXFLAGS = -O2 -std=c++17 -Wall -Wextra $(if $(wildcard $(NLOHMANN_INC)/nlohmann/json.hpp),-I$(NLOHMANN_INC),)
PYTHON ?= $(if $(wildcard .venv/bin/python),.venv/bin/python,python3)

BUILD_DIR = build

TARGET = $(BUILD_DIR)/kcenter
EXP_TARGET = $(BUILD_DIR)/experiments
DELTA_TARGET = $(BUILD_DIR)/try_clusterfucks_deltas
HARD_TARGET = $(BUILD_DIR)/hard_experiments
SUITE_TARGET = $(BUILD_DIR)/suite
HIGHD_TARGET = $(BUILD_DIR)/highd
PAPER_TARGET = $(BUILD_DIR)/paper_experiments
HARD_CONFIG ?= hard_config.json
HARD_RESULTS ?= results
BIO_DATA ?= data
BIO_RESULTS ?= results/bio_panel
WRAPPER_RESULTS ?= $(BIO_RESULTS)/wrapper
ADAPTIVE_RESULTS ?= $(BIO_RESULTS)/adaptive

.PHONY: all run exp deltas plot plot-deltas hard hard-plot suite highd plot-highd paper-exp plot-paper-exp lp plot-suite data bio bio-panel bio-panel-plots bio-panel-adaptive bio-panel-adaptive-plots bio-wrapper bio-wrapper-plots clean

# Run main and scaling experiments, then plot
all: run exp
	$(MAKE) plot

$(BUILD_DIR):
	mkdir -p $(BUILD_DIR)

# Compile executables
$(TARGET): kcenter.cpp algorithms.cpp algorithms.h algorithm_registry.h grid.h | $(BUILD_DIR)
	$(CXX) $(CXXFLAGS) kcenter.cpp algorithms.cpp -o $@

$(EXP_TARGET): experiments.cpp algorithms.cpp algorithms.h algorithm_registry.h grid.h | $(BUILD_DIR)
	$(CXX) $(CXXFLAGS) experiments.cpp algorithms.cpp -o $@

$(DELTA_TARGET): try_clusterfucks_deltas.cpp algorithms.cpp algorithms.h grid.h | $(BUILD_DIR)
	$(CXX) $(CXXFLAGS) try_clusterfucks_deltas.cpp algorithms.cpp -o $@

$(HARD_TARGET): hard_experiments.cpp algorithms.cpp algorithms.h algorithm_registry.h grid.h | $(BUILD_DIR)
	$(CXX) $(CXXFLAGS) hard_experiments.cpp algorithms.cpp -o $@

$(SUITE_TARGET): suite.cpp algorithms.cpp algorithms.h algorithm_registry.h grid.h | $(BUILD_DIR)
	$(CXX) $(CXXFLAGS) suite.cpp algorithms.cpp -o $@

$(HIGHD_TARGET): highd.cpp algorithms.cpp algorithms.h grid.h | $(BUILD_DIR)
	$(CXX) $(CXXFLAGS) highd.cpp algorithms.cpp -o $@

$(PAPER_TARGET): paper_experiments.cpp algorithms.cpp algorithms.h algorithm_registry.h grid.h | $(BUILD_DIR)
	$(CXX) $(CXXFLAGS) paper_experiments.cpp algorithms.cpp -o $@

highd: $(HIGHD_TARGET)
	./$(HIGHD_TARGET)

plot-highd:
	$(PYTHON) plot_highd.py

paper-exp: $(PAPER_TARGET)
	./$(PAPER_TARGET)

plot-paper-exp:
	$(PYTHON) plot_paper_exp.py

.PHONY: exponential-disks exponential-disks-example plot-exponential-disks plot-exponential-disks-example planted-clutter plot-planted-clutter karger-bench
$(BUILD_DIR)/karger_bench_driver: karger_bench_driver.cpp algorithms.cpp algorithms.h algorithm_registry.h grid.h | $(BUILD_DIR)
	$(CXX) $(CXXFLAGS) karger_bench_driver.cpp algorithms.cpp -o $@

karger-bench: $(BUILD_DIR)/karger_bench_driver
	$(PYTHON) run_karger_bench.py

ls-controls: $(PAPER_TARGET)
	./$(PAPER_TARGET) ls-controls

rho-planted: $(PAPER_TARGET)
	./$(PAPER_TARGET) rho-planted
	./$(PAPER_TARGET) rho-scale-extra
	./$(PAPER_TARGET) rho-scale-greedy250k
exponential-disks: $(PAPER_TARGET)
	./$(PAPER_TARGET) exponential-disks

exponential-disks-example: $(PAPER_TARGET)
	./$(PAPER_TARGET) exponential-disks-example

plot-exponential-disks:
	$(PYTHON) plot_paper_exp.py exponential-disks

plot-exponential-disks-example:
	$(PYTHON) plot_paper_exp.py exponential-disks-example

planted-clutter: $(PAPER_TARGET)
	./$(PAPER_TARGET) planted-clutter

plot-planted-clutter:
	$(PYTHON) plot_paper_exp.py planted-clutter

# Anna's hard benchmark (hard_config.json / hard_large_config.json)
hard: $(HARD_TARGET)
	"$(abspath $(HARD_TARGET))" "$(HARD_CONFIG)" "$(HARD_RESULTS)"
	$(MAKE) hard-plot

hard-plot:
	$(PYTHON) plotting_hard.py --results-dir "$(HARD_RESULTS)"

# Full comparison on synthetic + real data (config.json "suite"), then LP bounds and plots
suite: $(SUITE_TARGET)
	for m in main radius certified rotation delta placements bio; do ./$(SUITE_TARGET) $$m; done
	./$(SUITE_TARGET) timing   # alone, so other runs do not disturb the timings

bio: $(SUITE_TARGET)
	./$(SUITE_TARGET) bio

bio-panel: $(SUITE_TARGET)
	./$(SUITE_TARGET) bio-panel "$(BIO_DATA)" "$(BIO_RESULTS)"

bio-panel-plots:
	$(PYTHON) plot_bio_panel.py "$(BIO_RESULTS)"

bio-panel-adaptive: $(SUITE_TARGET)
	./$(SUITE_TARGET) bio-panel-adaptive "$(BIO_DATA)" "$(ADAPTIVE_RESULTS)"

bio-panel-adaptive-plots:
	$(PYTHON) plot_bio_panel.py "$(ADAPTIVE_RESULTS)"

bio-wrapper: $(SUITE_TARGET)
	./$(SUITE_TARGET) bio-wrapper "$(BIO_DATA)" "$(WRAPPER_RESULTS)"

bio-wrapper-plots:
	$(PYTHON) plot_bio_wrapper.py "$(WRAPPER_RESULTS)" --historical "$(BIO_RESULTS)/am_comparison_runs.csv"

lp:
	$(PYTHON) lp_bound.py

plot-suite:
	$(PYTHON) plot_suite.py

# Download usa13509 and the PBMC 3k UMAP embedding into data/
data:
	$(PYTHON) fetch_data.py

# Run original experiments
run: $(TARGET)
	./$(TARGET)

# Run scaling experiments (reads config.json)
exp: $(EXP_TARGET)
	./$(EXP_TARGET)

# Run delta experiments (still uses command-line arguments)
deltas: $(DELTA_TARGET)
	./$(DELTA_TARGET) --clusters $(K) --trials $(TRIALS) --sizes $(SIZES) --R $(R) --d $(D) --seed $(SEED) --fractions $(FRACTIONS)
	$(PYTHON) plotting_deltas.py

# Plot existing results without rerunning experiments
plot:
	$(PYTHON) plotting.py
	$(PYTHON) plotting_scaling.py --mode $(shell $(PYTHON) -c 'import json; print(json.load(open("config.json"))["scaling"]["mode"])')

plot-deltas:
	$(PYTHON) plotting_deltas.py

clean:
	rm -rf $(BUILD_DIR)

# Regenerate figures from saved inputs and results. These targets never build or run benchmarks.
.PHONY: plots plots-geometric plots-bio plots-highd
plots plots-geometric plots-bio plots-highd: export MPLBACKEND ?= Agg
plots: plots-geometric plots-bio plots-highd

plots-geometric: plot plot-deltas plot-paper-exp plot-exponential-disks-example
	$(PYTHON) plotting_hard.py --results-dir "$(HARD_RESULTS)" --plots-only
	$(PYTHON) plot_suite.py --plots-only
	$(PYTHON) plot_paper_exp.py exponential-disks --plots-only

plots-highd: plot-highd
	$(PYTHON) report_highd_bio.py --paper-figures
	$(PYTHON) report_highd_bio.py --supplementary-figure

plots-bio:
	$(PYTHON) report_am_offsets.py saved_inputs/bio --plots-only
	$(PYTHON) report_am_offset_factorial.py --plots-only
	$(PYTHON) report_bio_main.py --plots-only
	$(PYTHON) plot_bio_publication.py
	$(PYTHON) report_bio_selected_evidence.py --plots-only
	$(PYTHON) report_bio_geometry.py saved_inputs/bio --plots-only
	$(PYTHON) report_bio_geometry_followup.py --plots-only
	$(PYTHON) plot_bio_representatives.py saved_inputs/bio --plots-only
	$(PYTHON) report_scatlashcl_sweep.py --plots-only
	$(PYTHON) report_synthetic_bio.py --plots-only
	$(PYTHON) plot_synthetic_overlap.py saved_inputs/synthetic --plots-only
	$(PYTHON) report_zero_am.py --plots-only
	$(PYTHON) report_bio_ranking_robustness.py --plots-only
	$(PYTHON) plot_bio_panel.py --doublet-qc
	$(PYTHON) plot_bio_rare_embeddings.py saved_inputs/bio
	$(PYTHON) report_bio_scvalue.py --out results/bio_panel/scvalue/rerun --saved-plots
	$(PYTHON) report_bio_multiobjective.py --plots-only
	$(PYTHON) report_bio_cf_rates.py --plot
	$(PYTHON) report_bio_cf_rates.py --severity-plot
