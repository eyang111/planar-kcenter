
CXX = g++
CXXFLAGS = -O2 -std=c++17 -Wall -Wextra
PYTHON = python

BUILD_DIR = build

TARGET = $(BUILD_DIR)/kcenter
EXP_TARGET = $(BUILD_DIR)/experiments
DELTA_TARGET = $(BUILD_DIR)/try_clusterfucks_deltas

TRIALS ?= 30
MODE ?= n
K ?= 10
POINTS_PER_DISK ?= 200
SIZES ?=
R ?= 0.08
D ?= 0.12
SEED ?= 42
FRACTIONS ?= 0.05,0.1,0.2,0.25,0.333333333333,0.4,0.5,0.6,0.75

.PHONY: all run exp deltas plot plot-deltas clean

# Run main and scaling experiments, then plot results
all: run exp
	$(MAKE) plot

# Create build directory
$(BUILD_DIR):
	mkdir -p $(BUILD_DIR)

# Compile executables
$(TARGET): kcenter.cpp algorithms.cpp algorithms.h | $(BUILD_DIR)
	$(CXX) $(CXXFLAGS) kcenter.cpp algorithms.cpp -o $@

$(EXP_TARGET): experiments.cpp algorithms.cpp algorithms.h | $(BUILD_DIR)
	$(CXX) $(CXXFLAGS) experiments.cpp algorithms.cpp -o $@

$(DELTA_TARGET): try_clusterfucks_deltas.cpp algorithms.cpp algorithms.h | $(BUILD_DIR)
	$(CXX) $(CXXFLAGS) try_clusterfucks_deltas.cpp algorithms.cpp -o $@

# Run original experiments
run: $(TARGET)
	./$(TARGET)

# Run scaling experiments
exp: $(EXP_TARGET)
	./$(EXP_TARGET) --mode $(MODE) --trials $(TRIALS) --clusters $(K) --points-per-disk $(POINTS_PER_DISK) --R $(R) --d $(D) --seed $(SEED) $(if $(SIZES),--sizes $(SIZES),) $(if $(DELTA),--delta $(DELTA),)

# Run delta experiments
deltas: $(DELTA_TARGET)
	./$(DELTA_TARGET) --clusters $(K) --trials $(TRIALS) --sizes $(if $(SIZES),$(SIZES),200,500,1000,2000) --R $(R) --d $(D) --seed $(SEED) --fractions $(FRACTIONS)
	$(PYTHON) plotting_deltas.py

# Plot existing results without rerunning experiments
plot:
	$(PYTHON) plotting.py
	$(PYTHON) plotting_scaling.py --mode $(MODE)

# Remove compiled executables
clean:
	rm -rf $(BUILD_DIR)
