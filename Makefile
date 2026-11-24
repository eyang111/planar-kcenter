CXX = g++
CXXFLAGS = -O2 -std=c++17 -Wall -Wextra -Ithird_party
PYTHON ?= $(if $(wildcard .venv/bin/python),.venv/bin/python,python3)

BUILD_DIR = build

TARGET = $(BUILD_DIR)/kcenter
EXP_TARGET = $(BUILD_DIR)/experiments
DELTA_TARGET = $(BUILD_DIR)/try_clusterfucks_deltas
SUITE_TARGET = $(BUILD_DIR)/suite

.PHONY: all run exp deltas plot plot-deltas suite lp plot-suite data clean

# Run main and scaling experiments, then plot
all: run exp
	$(MAKE) plot

$(BUILD_DIR):
	mkdir -p $(BUILD_DIR)

# Compile executables
$(TARGET): kcenter.cpp algorithms.cpp algorithms.h grid.h | $(BUILD_DIR)
	$(CXX) $(CXXFLAGS) kcenter.cpp algorithms.cpp -o $@

$(EXP_TARGET): experiments.cpp algorithms.cpp algorithms.h grid.h | $(BUILD_DIR)
	$(CXX) $(CXXFLAGS) experiments.cpp algorithms.cpp -o $@

$(DELTA_TARGET): try_clusterfucks_deltas.cpp algorithms.cpp algorithms.h grid.h | $(BUILD_DIR)
	$(CXX) $(CXXFLAGS) try_clusterfucks_deltas.cpp algorithms.cpp -o $@

$(SUITE_TARGET): suite.cpp algorithms.cpp algorithms.h grid.h | $(BUILD_DIR)
	$(CXX) $(CXXFLAGS) suite.cpp algorithms.cpp -o $@

# Full comparison on synthetic + real data (config.json "suite"), then LP bounds and plots
suite: $(SUITE_TARGET)
	for m in main radius certified rotation delta placements; do ./$(SUITE_TARGET) $$m; done
	./$(SUITE_TARGET) timing   # alone, so other runs do not disturb the timings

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
