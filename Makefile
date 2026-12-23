CXX ?= g++
CXXFLAGS ?= -O3
FLAGS = -std=c++17 -Wall -Wextra
BUILD ?= build
COMMON = src/main.cpp $(wildcard src/*.hpp)

.PHONY: all mc rm
all: mc rm
mc: $(BUILD)/mc
rm: $(BUILD)/rm

$(BUILD):
	mkdir -p $@

$(BUILD)/mc: $(COMMON) | $(BUILD)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $(FLAGS) src/main.cpp $(LDFLAGS) -o $@

$(BUILD)/rm: $(COMMON) $(wildcard src/revenue/*.hpp) src/revenue/recovery.cpp | $(BUILD)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $(FLAGS) -DREVENUE_BENCHMARK -march=native -fopenmp-simd -ffp-contract=off \
		src/main.cpp src/revenue/recovery.cpp $(LDFLAGS) -lmpfr -lgmp -lquadmath -o $@
