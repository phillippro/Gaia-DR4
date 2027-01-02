CXX ?= c++
CXXFLAGS ?= -O3 -std=c++17 -fPIC -Wall -Wextra
LINK = $(if $(filter Darwin,$(shell uname)),-dynamiclib,-shared)

all: exact.so ../joint.so

exact.so: exact.cpp ../joint.cpp ../joint.hpp ../search.hpp ../../refit/core.hpp ../../refit/scan.hpp
	$(CXX) $(CXXFLAGS) $(LINK) $< -o $@

../joint.so: ../joint.cpp ../joint.hpp ../search.hpp ../../refit/core.hpp ../../refit/scan.hpp
	$(MAKE) -C .. joint.so

.PHONY: all check check-offline explore
check: all
	python3 -m unittest -v test_periods test_injections test_statistics test_envelope

check-offline:
	python3 verify.py --checksums

explore:
	python3 explore.py
