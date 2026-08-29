CXX = g++
CXXFLAGS = -O3 -Wall -std=c++17 -march=native

all: az_topology

az_topology: main.cpp az_topology.hpp
	$(CXX) $(CXXFLAGS) -o az_topology main.cpp

clean:
	rm -f az_topology
