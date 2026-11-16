# Makefile - runs the pipeline. One target per analysis step.
#
# Use:   mamba activate pqtl      (once per terminal)
#        make step1               (run one step)
#        make test                (run the tests)
#
# PYTHON can be replaced on the command line, for example:
#        make step1 PYTHON=~/miniforge3/envs/pqtl/bin/python

PYTHON ?= python

.PHONY: all test step1

all: step1

test:
	$(PYTHON) -m pytest -q

# Step 1. Look before you load: manifest, variant position, file inspection.
step1:
	$(PYTHON) src/01a_manifest.py
	$(PYTHON) src/01b_ensembl_position.py
	$(PYTHON) src/01c_inspect.py
	$(PYTHON) src/01d_supplement_sheets.py
