
CXX = g++
CXXFLAGS = -O2 -std=c++17 -Wall -Wextra
PYTHON = python

TARGET = kcenter
EXP_TARGET = experiments

TRIALS ?= 30
MODE ?= n
K ?= 10
POINTS_PER_DISK ?= 200
SIZES ?=
R ?= 0.08
D ?= 0.12
SEED ?= 42

.PHONY: all run exp plot clean

all: run exp plot

$(TARGET): kcenter.cpp algorithms.cpp algorithms.h
	$(CXX) $(CXXFLAGS) kcenter.cpp algorithms.cpp -o $@

$(EXP_TARGET): experiments.cpp algorithms.cpp algorithms.h
	$(CXX) $(CXXFLAGS) experiments.cpp algorithms.cpp -o $@

run: $(TARGET)
	./$(TARGET)

exp: $(EXP_TARGET)
	./$(EXP_TARGET) --mode $(MODE) --trials $(TRIALS) --clusters $(K) --points-per-disk $(POINTS_PER_DISK) --R $(R) --d $(D) --seed $(SEED) $(if $(SIZES),--sizes $(SIZES),) $(if $(DELTA),--delta $(DELTA),)

plot:
	$(PYTHON) plotting.py
	$(PYTHON) plotting_scaling.py --mode $(MODE)

clean:
	rm -f $(TARGET) $(EXP_TARGET)
