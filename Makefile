# Makefile - runs the pipeline. One target per analysis step.
#
# Use:   mamba activate pqtl      (once per terminal)
#        make step1               (run one step)
#        make test                (run the tests)
#        make verification        (write VERIFICATION.md from the check tables)
#        make report              (write README.md and the report from the result tables)
#
# PYTHON can be replaced on the command line, for example:
#        make step1 PYTHON=~/miniforge3/envs/pqtl/bin/python

PYTHON ?= python

.PHONY: all test step1 step2 step3 step4 step5 step6 step7 step8 step9 verification report github-tests

all: step1 step2 step3 step4 step5 step6 step7 step8 step9 verification report

test:
	$(PYTHON) -m pytest -q

# Step 1. Look before you load: manifest, variant position, file inspection.
step1:
	$(PYTHON) src/01a_manifest.py
	$(PYTHON) src/01b_ensembl_position.py
	$(PYTHON) src/01c_inspect.py
	$(PYTHON) src/01d_supplement_sheets.py

# Step 2. Convert the five big tables to Parquet, then count how the deCODE
# tables overlap (diagnosis of the row count that failed in step 1).
step2:
	$(PYTHON) src/02a_convert.py
	$(PYTHON) src/02b_row_count_diagnosis.py

# Step 3. Quality control of the protein file.
step3:
	$(PYTHON) src/03_qc.py

# Step 4. The genome-wide picture: lambda, QQ plot, Manhattan plot.
step4:
	$(PYTHON) src/04_genome_wide.py

# Step 5. Find the signals: loci, cis or trans, nearest gene.
step5:
	$(PYTHON) src/05_loci.py

# Step 6. Check the pQTL result against the paper and two other methods.
step6:
	$(PYTHON) src/06_verify_pqtl.py

# Step 7. Zoom into the cis region: regional plot, variant effect, correlations.
step7:
	$(PYTHON) src/07_cis_region.py

# Step 8. The same variant in the cholesterol and heart-disease files.
step8:
	$(PYTHON) src/08_harmonise.py

# Step 9. The Mendelian randomization estimate and the forest plot.
step9:
	$(PYTHON) src/09_mr.py

# VERIFICATION.md: the fourteen checks of the plan, filled in from the check
# tables of steps 1 to 9. Also runs the tests.
verification:
	$(PYTHON) src/make_verification.py

# README.md, report/report.md and report/target_card.md, filled in from the
# result tables. Then pandoc turns the report into one web page,
# report/report.html, which a browser can print to PDF (two pages, A4).
# Ask GitHub how its last test run ended and save the answer for check 14.
# Not part of `make all`: it needs the internet and a GitHub login (gh).
github-tests:
	$(PYTHON) src/fetch_github_tests.py

report:
	$(PYTHON) src/make_report.py
	cd report && pandoc report.md --standalone --embed-resources --css report.css --output report.html
