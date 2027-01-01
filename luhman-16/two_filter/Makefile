CXX ?= c++
CXXFLAGS ?= -O3 -std=c++17 -fPIC -Wall -Wextra
LINK = $(if $(filter Darwin,$(shell uname)),-dynamiclib,-shared)

joint.so: joint.cpp joint.hpp search.hpp ../refit/core.hpp ../refit/scan.hpp
	$(CXX) $(CXXFLAGS) $(LINK) joint.cpp -o $@

.PHONY: check
check: joint.so
	python3 -m unittest -v test_joint_filters
