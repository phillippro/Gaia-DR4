CXX ?= c++
CXXFLAGS ?= -O3 -std=c++17 -Wall -Wextra -fPIC
LINK = $(if $(filter Darwin,$(shell uname)),-dynamiclib,-shared)

engine.so: engine.cpp core.hpp $(wildcard scan.hpp)
	$(CXX) $(CXXFLAGS) $(if $(filter Darwin,$(shell uname)),-isystem $(shell xcrun --show-sdk-path)/usr/include/c++/v1) $(LINK) engine.cpp -o $@

.PHONY: check
check: engine.so
	python3 -m unittest -v test_refit test_limits
