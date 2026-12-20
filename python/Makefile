CXX ?= c++
PYTHON ?= python3
SOLVER ?= glpk
BASELINE = 75f5f6425716b2d41c6e7e760d2b91ba71bb2554
LIB = _gap_index.so
INDEX_FLAGS = -std=c++14 -O3 -fPIC -fno-fast-math -ffp-contract=off
ifeq ($(OPENMP),1)
INDEX_FLAGS += -fopenmp
endif

.PHONY: all test compare
# Rebuild this single source file so a change in OPENMP always takes effect.
# Replace the library only after linking, in case another process is using it.
all: gap_index.cpp
	$(CXX) $(CXXFLAGS) $(INDEX_FLAGS) -shared $< -o $(LIB).tmp
	mv $(LIB).tmp $(LIB)

test: all
	$(PYTHON) -m unittest -v test_gap_index

# Read the original sampler from Git without switching branches.
compare: all
	@set -e; \
	ref=$$(mktemp -d); \
	trap 'rm -f "$$ref/gapsplit.py"; rmdir "$$ref"' EXIT; \
	git show $(BASELINE):python/gapsplit.py > "$$ref/gapsplit.py"; \
	GAPSPLIT_MASTER="$$ref/gapsplit.py" GAPSPLIT_SOLVER="$(SOLVER)" \
	    $(PYTHON) -B -m unittest -v test_gap_index
