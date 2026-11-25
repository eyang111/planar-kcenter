CXX = g++
CXXFLAGS = -O2 -std=c++17 -Wall -Wextra -I$(shell brew --prefix nlohmann-json)/include
PYTHON = python

BUILD_DIR = build

TARGET = $(BUILD_DIR)/kcenter
EXP_TARGET = $(BUILD_DIR)/experiments
DELTA_TARGET = $(BUILD_DIR)/try_clusterfucks_deltas
HARD_TARGET = $(BUILD_DIR)/hard_experiments
HARD_CONFIG ?= hard_config.json
HARD_RESULTS ?= results

.PHONY: all run exp deltas plot plot-deltas hard hard-plot clean

# Run main and scaling experiments, then plot
all: run exp
	$(MAKE) plot

$(BUILD_DIR):
	mkdir -p $(BUILD_DIR)

# Compile executables
$(TARGET): kcenter.cpp algorithms.cpp algorithms.h algorithm_registry.h | $(BUILD_DIR)
	$(CXX) $(CXXFLAGS) kcenter.cpp algorithms.cpp -o $@

$(EXP_TARGET): experiments.cpp algorithms.cpp algorithms.h algorithm_registry.h | $(BUILD_DIR)
	$(CXX) $(CXXFLAGS) experiments.cpp algorithms.cpp -o $@

$(DELTA_TARGET): try_clusterfucks_deltas.cpp algorithms.cpp algorithms.h | $(BUILD_DIR)
	$(CXX) $(CXXFLAGS) try_clusterfucks_deltas.cpp algorithms.cpp -o $@

$(HARD_TARGET): hard_experiments.cpp algorithms.cpp algorithms.h algorithm_registry.h | $(BUILD_DIR)
	$(CXX) $(CXXFLAGS) hard_experiments.cpp algorithms.cpp -o $@

hard: $(HARD_TARGET)
	"$(abspath $(HARD_TARGET))" "$(HARD_CONFIG)" "$(HARD_RESULTS)"
	$(MAKE) hard-plot

hard-plot:
	$(PYTHON) plotting_hard.py --results-dir "$(HARD_RESULTS)"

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
	$(PYTHON) plotting_scaling.py --mode $(shell python -c 'import json; print(json.load(open("config.json"))["scaling"]["mode"])')

plot-deltas:
	$(PYTHON) plotting_deltas.py

clean:
	rm -rf $(BUILD_DIR)
