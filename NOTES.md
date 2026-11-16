# NOTES

Problems and surprises met during the project, and how each one was found.
Newest step last.

## Setup (13 to 16 Nov 2026)

1. **A download was cut off and still looked fine.** The excluded-variants file
   arrived as 9.4 MB instead of 53.5 MB. It opened and showed a normal header.
   Found by `gzip -t`, which reads the whole compressed file and reports a
   broken end. Fixed by downloading it again. Lesson: looking at the first
   lines does not prove a file is complete.
2. **The first Ubuntu install failed** (`Wsl/Service/E_UNEXPECTED`, `failed to
   read passwd database`). WSL itself was two years old (2.3.26) and could not
   install the Ubuntu 26.04 image. Found by checking that another Linux image
   still ran, reading the kernel log, and comparing version dates. Fixed by
   `wsl --unregister Ubuntu`, `wsl --update`, reinstall.
3. **deCODE's readme disagrees with its file.** The readme names a column
   `min_log10_pval`; the file's header says `minus_log10_pval`. Found by
   printing the header. The file wins.
4. **The plan wrote `impMAF`; the file says `ImpMAF`** (capital I). Found the
   same way. This is why column names are never typed from memory.
5. **A missing rsID is written in two ways:** `NA` in the protein file, `.` in
   the annotation and excluded files. Found in the first data rows.
6. **The CAD file writes numbers without a leading zero** (`.8901843`,
   `-.11632669`). To be checked in Step 2: are they read as decimals?
7. **The annotation file uses `!` as the other allele** for some variants with
   more than two alleles. Explained in deCODE's readme. To be handled in Step 3.
8. **deCODE is one of the studies inside the CAD meta-analysis** (CAD readme,
   lists "Cardiogram" and "Exome"). So the protein data and the CAD data share
   some Icelanders. The plan calls the overlap small; the report must state it.
   UK Biobank is in both the LDL and the CAD data.
9. **The CAD column `meta_analysis` has three values, not two:** Cardiogram,
   Exome, Metabo (CAD readme). The plan named two.

## Step 1, look before you load (16 Nov 2026)

10. **FAILED CHECK: the protein file has 30,831,555 rows, not "about 27 million".**
    Found by `src/01c_inspect.py`, which counts lines and compares the count
    with the paper's 27.2 million tested variants (tolerance 5%, fixed before
    counting). The count is 13% too high. Recorded as FAIL in
    `results/tables/step1_checks.csv`; the check was not changed.
    Likely reason, not yet proven: the protein file still contains the variants
    that deCODE tells users to drop. The excluded list has 3,725,210 rows, and
    30,831,555 - 3,725,210 = 27,106,345. The annotation file, which per the
    readme leaves the excluded variants out, has 27,178,728 rows = 27.2 million.
    The proof needs the join of Step 3: how many protein-file rows remain after
    the excluded variants are removed. The two numbers also differ by 72,383,
    which Step 3 must explain as well.
11. **The LDL p-value of our variant is 5.18e-1390.** A computer's decimal
    number cannot go below about 1e-308, so the column `pvalue` would be read
    as 0. Found in the printed row. Use `pvalue_neg_log10` (1389.29) instead.
    This is the underflow problem the plan describes for Step 3, met already here.
12. **The LDL file pads positions with spaces** (`" 55505647"`). Found by
    printing the first rows with visible tabs. Strip the spaces before
    comparing or converting to a whole number (Step 2).
13. **Ensembl lists three alleles for rs11591147: G/A/T.** The plan speaks of
    two (G and T). All four tables that hold the variant have one row for it,
    with G and T. The A allele does not appear in our files.
14. **N in the protein file differs between variants** (35,287 and 35,363 in
    the printed rows) and is below the 35,559 people of the paper.
15. **The LDL readme does not state the unit of EFFECT_SIZE.** "INV" in the
    file name points to inverse-normal transformed LDL, so about SD units.
    To be confirmed in the paper's Methods before Step 8.
16. **Supplementary Table 2 holds 28,191 "sentinel and secondary" pQTL
    associations.** The plan expects 1,881 cis + 16,203 trans = 18,084
    sentinels. Step 6 must filter to the sentinels before comparing.
