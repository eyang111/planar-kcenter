CXX = g++
CXXFLAGS = -O2 -std=c++17 -Wall -Wextra
PYTHON = python

TARGET = kcenter

.PHONY: all run plot clean

# Default: compile, run experiments, and generate plots
all: run plot

# Compile C++ if the source changed
$(TARGET): kcenter.cpp
	$(CXX) $(CXXFLAGS) kcenter.cpp -o $(TARGET)

# Run clustering experiments
run: $(TARGET)
	./$(TARGET)

# Generate plots
plot: run
	$(PYTHON) plotting.py

# Remove compiled executable
clean:
	rm -f $(TARGET)
