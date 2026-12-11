# Build the four NuCount-DC programs.
CXX      ?= g++
CXXFLAGS ?= -O2 -Wall -std=c++17

PROGRAMS = nucount_map extract_reference analyze_coverage evaluate_assignments

.PHONY: all clean test

all: $(PROGRAMS)

nucount_map: src/nucount_map.cpp
	$(CXX) $(CXXFLAGS) -pthread -o $@ $<

extract_reference: src/extract_reference.cpp
	$(CXX) $(CXXFLAGS) -o $@ $<

analyze_coverage: src/analyze_coverage.cpp
	$(CXX) $(CXXFLAGS) -o $@ $<

evaluate_assignments: src/evaluate_assignments.cpp
	$(CXX) $(CXXFLAGS) -o $@ $<

test: all
	bash tests/smoke_test.sh

clean:
	rm -f $(PROGRAMS)
