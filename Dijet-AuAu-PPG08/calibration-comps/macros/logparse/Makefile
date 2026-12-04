CXX        := c++
CXXFLAGS   := -O3 -std=c++17 -Wall -Wextra -Wpedantic
ROOTCFLAGS := $(shell root-config --cflags)
ROOTLIBS   := $(shell root-config --libs)

all: parse_runs summarize_runs

parse_runs: parse_runs.cpp
	$(CXX) $(CXXFLAGS) $(ROOTCFLAGS) -o $@ $^ $(ROOTLIBS)

summarize_runs: summarize_runs.cpp
	$(CXX) $(CXXFLAGS) $(ROOTCFLAGS) -o $@ $^ $(ROOTLIBS)

clean:
	rm -f parse_runs summarize_runs
