<!-- Made by src/make_verification.py from the check tables in results/tables. Do not edit by hand. -->

# Verification

Can the numbers of this project be trusted? This file lists fourteen checks that were fixed in the project plan before the analysis started. Each one compares a value from this analysis with a source outside it: deCODE's own paper, other studies, or a rule of thumb.

How to read it:

- Every value is copied by code from a check table in `results/tables`. The step scripts write those tables when the pipeline runs. Only the explanations in words were typed.
- PASS or FAIL is decided by the step script, with limits set in `config.yaml`. A FAIL stops the pipeline. INFO marks a value that is reported, not judged.
- SAFEGUARD marks a row in which the program tested its own bookkeeping, for example that every significant row ended up in exactly one locus. As the code stands such a row cannot fail, so it is not counted as a check. It would stop the pipeline if a later change broke the bookkeeping.
- Every effect is per copy of the T allele of rs11591147. Positions are GRCh38 in deCODE's files, GRCh37 in the LDL file and GRCh37 in the heart-disease file.
- "The plan" in a row means the project plan, written before the analysis started. It is not part of this repository.

## Result

**14 of 14 checks pass.**

| # | Check | Expected | Our value | Checked against | Result |
|-|-|-|-|-|-|
| 1 | Rows in the protein file | About 27 million | 27133666 | The paper: 27.2 million variants tested | PASS |
| 2 | Position of rs11591147 | Chromosome 1, 55,039,974 | 1:55039974 (and 1 more, see below) | UK Biobank record (GRCh38) | PASS |
| 3 | Our -log10 p against the file's | Correlation above 0.99 | correlation 1.000000 (and 1 more, see below) | The file itself | PASS |
| 4 | Lambda | About 0.98 to 1.10 | 0.9865 | Rule of thumb | PASS |
| 5 | Significance threshold | 1.8 x 10^-9 = 0.05 / 27.2 million | 1.8e-09 | The paper | PASS |
| 6 | A cis locus at PCSK9, with rs11591147 strongly associated | Yes | 1 cis locus/loci, lead rs11591147 (and 1 more, see below) | Independent study on the same file | PASS |
| 7 | Lead variants, beta and p for SeqId 5231_79 | Same as published | rs11591147 (chr1:55039974) (and 9 more, see below) | The paper's Supplementary Tables | PASS |
| 8 | Direction of the T allele on PCSK9 | Negative | -0.8924 SD (SomaScan aptamer, deCODE) | UK Biobank: -1.15 SD. Lab tests: -0.29 | PASS |
| 9 | Frequency of T in all three files | 1 to 2% | pcsk9 0.01208; ldl 0.0163; cad 0.0154 | UK Biobank: 1.8% | PASS |
| 10 | T allele on LDL | Lower, about -0.34 mmol/L (about -0.4 SD) | -0.433696 per allele (SD of LDL per copy of the effect allele) | UCL study (Schmidt 2019) | PASS |
| 11 | T allele on coronary disease | Lower, odds ratio near 0.8 | odds ratio 0.778 per allele (beta -0.25133779) (and 1 more, see below) | The plan's conversion of the UCL result | PASS |
| 12 | Odds ratio per 1 mmol/L lower LDL | Near 0.4 to 0.6 | 0.51 (95% CI 0.46 to 0.58) (and 1 more, see below) | Ference 2016: 0.44. UCL (Schmidt 2019): 0.53 | PASS |
| 13 | F-statistics | Far above 10 | 529 and 6389 | Rule of thumb | PASS |
| 14 | Tests on GitHub's Linux machine | Green badge | run 1 of 2026-11-24, commit ec627a1: success | GitHub Actions | PASS |

## Every check the pipeline makes

The fourteen checks are a selection. While it runs, the pipeline makes 70 checks in all: 70 pass and 0 fail. 6 more rows are safeguards and 23 are information. Many of the checks compare one stage of the pipeline with another: a row count before and after an operation, or a value before and after conversion. They guard against slips in the code. They are not outside evidence; that is the job of the fourteen checks above.

| Step | What the step does | Check table | Checks | Pass | Fail | Safeguards | Information rows |
|-|-|-|-|-|-|-|-|
| 1 | Look at the raw files, position of the variant | [step1_checks.csv](results/tables/step1_checks.csv) | 8 | 8 | 0 | 0 | 0 |
| 2 | Convert the five tables to Parquet | [step2_checks.csv](results/tables/step2_checks.csv) | 14 | 14 | 0 | 0 | 0 |
| 3 | Quality control of the protein file | [step3_checks.csv](results/tables/step3_checks.csv) | 10 | 10 | 0 | 0 | 1 |
| 4 | Lambda, QQ plot, Manhattan plot | [step4_checks.csv](results/tables/step4_checks.csv) | 1 | 1 | 0 | 3 | 0 |
| 5 | Loci, cis or trans | [step5_checks.csv](results/tables/step5_checks.csv) | 3 | 3 | 0 | 2 | 2 |
| 6 | Comparison with the paper and two other measuring methods | [verification_pqtl.csv](results/tables/verification_pqtl.csv) | 12 | 12 | 0 | 0 | 10 |
| 7 | The cis region | [step7_checks.csv](results/tables/step7_checks.csv) | 5 | 5 | 0 | 0 | 1 |
| 8 | The same variant in the LDL and heart-disease files | [step8_checks.csv](results/tables/step8_checks.csv) | 9 | 9 | 0 | 1 | 5 |
| 9 | Mendelian randomization | [step9_checks.csv](results/tables/step9_checks.csv) | 7 | 7 | 0 | 0 | 4 |
| GitHub | The tests, run by GitHub on its own Linux machine | [github_tests.csv](results/tables/github_tests.csv) | 1 | 1 | 0 | 0 | 0 |
|  | All steps |  | 70 | 70 | 0 | 6 | 23 |

## How to repeat this

From the project folder, with the raw files listed in `data/MANIFEST.md` in `data/raw`:

```bash
make all            # steps 1 to 9, then this file; stops at the first failed check
make test           # the tests alone
make verification   # this file alone, from the check tables that exist
```

## The fourteen checks, one by one

### 1. Rows in the protein file

- Expected: About 27 million
- Checked against: The paper: 27.2 million variants tested
- Result: **PASS**
- Made in: step 3 ([step3_checks.csv](results/tables/step3_checks.csv))

| Check | Our value | Outside value | Source | Result |
|-|-|-|-|-|
| Rows of the protein file after removing excluded variants | 27133666 | 27200000 (within 5%) | Ferkingstad 2021: 27.2 million variants tested | PASS |

The file as downloaded has more rows than the paper tested, so this check does not hold for the raw file. deCODE's readme gives the reason: the files still hold variants that "should be excluded due to quality issues", and these are listed in a separate file. The check is therefore made after removing them. The table shows the number of rows at each stage.

From [qc_log.csv](results/tables/qc_log.csv):

| operation | rows_before | rows_removed | rows_after | genome_build |
|-|-|-|-|-|
| protein file as converted in step 2 | 30831555 | 0 | 30831555 | GRCh38 |
| remove variants on deCODE's excluded list | 30831555 | 3697889 | 27133666 | GRCh38 |
| add effect allele frequency from the annotation file (rows must not change) | 27133666 | 0 | 27133666 | GRCh38 |
| remove rows with a missing Beta or SE | 27133666 | 0 | 27133666 | GRCh38 |
| add frequency class and genome build (rows must not change) | 27133666 | 0 | 27133666 | GRCh38 |
| recompute -log10 p and write pcsk9_qc.parquet (rows must not change) | 27133666 | 0 | 27133666 | GRCh38 |

### 2. Position of rs11591147

- Expected: Chromosome 1, 55,039,974
- Checked against: UK Biobank record (GRCh38)
- Result: **PASS**
- Made in: step 1 ([step1_checks.csv](results/tables/step1_checks.csv))

| Check | Our value | Outside value | Source | Result |
|-|-|-|-|-|
| Position of rs11591147 in the plan, GRCh38 | 1:55039974 | 1:55039974 | Ensembl GRCh38 | PASS |
| rs11591147 in table pcsk9: found by rsID, at Ensembl's GRCh38 position | 1 rows by rsID, 1 of them at the position | 1:55039974 | Ensembl GRCh38 | PASS |

The plan names a UK Biobank record as the reference. The check asks Ensembl instead, because a script can do that for both genome builds. Ensembl's answers are saved in results/tables/step1_ensembl_positions.csv.

### 3. Our -log10 p against the file's

- Expected: Correlation above 0.99
- Checked against: The file itself
- Result: **PASS**
- Made in: step 3 ([step3_checks.csv](results/tables/step3_checks.csv))

| Check | Our value | Outside value | Source | Result |
|-|-|-|-|-|
| Our -log10 p (from Beta and SE) correlates with the file's minus_log10_pval | correlation 1.000000 | above 0.99 | the protein file itself | PASS |
| Our -log10 p differs from the file's minus_log10_pval by no more than the limit in any row | largest difference 0.0079 | at most 0.05 | the protein file itself | PASS |

The plan asks for the correlation only. Correlation ignores scale, so on its own it would not notice a wrong unit, for example a natural logarithm in place of log10. The second row was added after the review: it judges the largest difference between our value and the file's. Its limit was set when that difference was already known (config.yaml, checks, max_pvalue_difference).

### 4. Lambda

- Expected: About 0.98 to 1.10
- Checked against: Rule of thumb
- Result: **PASS**
- Made in: step 4 ([step4_checks.csv](results/tables/step4_checks.csv))

| Check | Our value | Outside value | Source | Result |
|-|-|-|-|-|
| Lambda of all variants | 0.9865 | between 0.98 and 1.1 | rule of thumb (the plan) | PASS |

The range was set for all variants together, before lambda was computed. The table also shows lambda for each frequency class; these were not part of the check.

From [lambda.csv](results/tables/lambda.csv):

| group | n_variants | lambda | genome_build |
|-|-|-|-|
| all | 27133666 | 0.9865 | GRCh38 |
| common | 8166727 | 1.0108 | GRCh38 |
| low | 3556060 | 0.9766 | GRCh38 |
| rare | 15410879 | 0.976 | GRCh38 |

### 5. Significance threshold

- Expected: 1.8 x 10^-9 = 0.05 / 27.2 million
- Checked against: The paper
- Result: **PASS**
- Made in: step 5 ([step5_checks.csv](results/tables/step5_checks.csv))

| Check | Our value | Outside value | Source | Result |
|-|-|-|-|-|
| Significance threshold equals 0.05 / number of variants tested (2 digits) | 1.8e-09 | 1.8e-09 | Ferkingstad 2021: 0.05 / 27.2 million | PASS |

### 6. A cis locus at PCSK9, with rs11591147 strongly associated

- Expected: Yes
- Checked against: Independent study on the same file
- Result: **PASS**
- Made in: step 5 ([step5_checks.csv](results/tables/step5_checks.csv))

| Check | Our value | Outside value | Source | Result |
|-|-|-|-|-|
| There is a cis locus at PCSK9 | 1 cis locus/loci, lead rs11591147 | at least 1 | the plan, verification check 6 | PASS |
| rs11591147 is strongly associated (above the significance line) | -log10 p 116.39957 | above 8.74 | the plan, verification check 6 | PASS |

The plan's reference is an independent study of the same deCODE file (medRxiv, doi 10.1101/2023.12.05.23299535). The table shows what our file says about each variant that the plan lists from that study.

From [step5_named_variants.csv](results/tables/step5_named_variants.csv):

| rsid | variant | genome_build | effect_allele | beta | minus_log10_p | above_significance_line | is_lead_variant |
|-|-|-|-|-|-|-|-|
| rs11591147 | chr1:55039974:T:G | GRCh38 | T | -0.8924 | 116.39957 | yes | yes |
| rs472495 | chr1:55055640:T:G | GRCh38 | T | 0.1566 | 73.05183 | yes | no |
| rs505151 | chr1:55063514:A:G | GRCh38 | A | -0.2025 | 27.08959 | yes | no |
| rs58255540 | chr1:55053155:G:A | GRCh38 | G | -0.1442 | 6.77963 | no | no |

### 7. Lead variants, beta and p for SeqId 5231_79

- Expected: Same as published
- Checked against: The paper's Supplementary Tables
- Result: **PASS**
- Made in: step 6 ([verification_pqtl.csv](results/tables/verification_pqtl.csv))

| Check | Our value | Outside value | Source | Result |
|-|-|-|-|-|
| The lead variant of our cis locus is the paper's first-ranked cis signal | rs11591147 (chr1:55039974) | rs11591147 (chr1:55039974) | Ferkingstad 2021, Supplementary Table 2 | PASS |
| Cis lead variant: beta per copy of the same allele | -0.8924 per T | -0.89 per T (within 0.02) | Ferkingstad 2021, Supplementary Table 2 | PASS |
| Cis lead variant: -log10 p | 116.39957 | 116.4 (within 5%) | Ferkingstad 2021, Supplementary Table 2 | PASS |
| Cis lead variant: frequency of the rarer allele, in percent | 1.208 | 1.21 (within 0.02) | Ferkingstad 2021, Supplementary Table 2 | PASS |
| The paper's associations are found in our QC file | 15 of 15 | 15 of 15 | Ferkingstad 2021, Supplementary Table 2 | PASS |
| Beta has the same sign as in the paper (same allele) | 15 of 15 | 15 of 15 | Ferkingstad 2021, Supplementary Table 2 | PASS |
| Beta agrees with the paper's unadjusted beta within 0.02 | 15 of 15 | 15 of 15 | Ferkingstad 2021, Supplementary Table 2 | PASS |
| -log10 p agrees with the paper's unadjusted value within 5% | 15 of 15 | 15 of 15 | Ferkingstad 2021, Supplementary Table 2 | PASS |
| MAF agrees with the paper within 0.02 percentage points | 15 of 15 | 15 of 15 | Ferkingstad 2021, Supplementary Table 2 | PASS |
| The paper's trans lead variants are lead variants of our loci | 7 of 7 | 7 of 7 | Ferkingstad 2021, Supplementary Table 2 | PASS |

The paper's table prints two versions of each number, "adj." and "unadj.". The public file agrees with "unadj.", so that is the version compared here. Across the whole table "adj." differs from "unadj." almost only for second and later signals of a region, so it is the value after allowing for the other signals (information rows of step 6). The tolerances are in config.yaml (verification), with a comment on which of the paper's rows had been seen before they were set. They allow more than rounding alone, so "agrees" here does not mean "equal to the last printed digit". Every row with both values: results/tables/step6_paper_comparison.csv.

### 8. Direction of the T allele on PCSK9

- Expected: Negative
- Checked against: UK Biobank: -1.15 SD. Lab tests: -0.29
- Result: **PASS**
- Made in: step 6 ([verification_pqtl.csv](results/tables/verification_pqtl.csv))

| Check | Our value | Outside value | Source | Result |
|-|-|-|-|-|
| Direction of the T allele of rs11591147 on PCSK9: negative in all three methods | -0.8924 SD (SomaScan aptamer, deCODE) | -1.15328 (UK Biobank, antibodies (Olink)); -0.293 (Pott 2022, mostly standard immunoassays) | UK Biobank file (Sun 2023) and Pott 2022, Table 1; see config.yaml | PASS |

The three studies measure PCSK9 in different ways and report it in different units, so only the direction is compared, not the size.

### 9. Frequency of T in all three files

- Expected: 1 to 2%
- Checked against: UK Biobank: 1.8%
- Result: **PASS**
- Made in: step 8 ([step8_checks.csv](results/tables/step8_checks.csv))

| Check | Our value | Outside value | Source | Result |
|-|-|-|-|-|
| Frequency of the T allele in all three files | pcsk9 0.01208; ldl 0.0163; cad 0.0154 | between 0.01 and 0.02 | the plan (about 1 to 2%; UK Biobank: 0.0176885) | PASS |

### 10. T allele on LDL

- Expected: Lower, about -0.34 mmol/L (about -0.4 SD)
- Checked against: UCL study (Schmidt 2019)
- Result: **PASS**
- Made in: step 8 ([step8_checks.csv](results/tables/step8_checks.csv))

| Check | Our value | Outside value | Source | Result |
|-|-|-|-|-|
| The T allele lowers LDL cholesterol | -0.433696 per allele (SD of LDL per copy of the effect allele) | negative; published -0.34 mmol/L per allele (95% CI -0.36 to -0.32) | Schmidt 2019 (the UCL study of the plan) | PASS |

The check judges the direction only. The LDL file gives the effect in SD of LDL and the published value is in mmol/L, so the two sizes are printed side by side and not compared by a rule.

### 11. T allele on coronary disease

- Expected: Lower, odds ratio near 0.8
- Checked against: The plan's conversion of the UCL result
- Result: **PASS**
- Made in: step 8 ([step8_checks.csv](results/tables/step8_checks.csv))

| Check | Our value | Outside value | Source | Result |
|-|-|-|-|-|
| The T allele lowers the risk of coronary artery disease | odds ratio 0.778 per allele (beta -0.25133779) | below 1; rough guide 0.81 = 0.53 to the power 0.34 | Schmidt 2019, converted as in the plan | PASS |
| Odds ratio of coronary artery disease per T allele lies inside the 95% interval of a published one | 0.778 | 0.774 (95% CI 0.692 to 0.866) | Lotta 2016, Table 2 (CARDIoGRAMplusC4D data, which also contribute to our CAD file) | PASS |

The first row judges the direction; the plan's rough guide for the size is printed beside it. The second row judges the size against a published odds ratio per allele of the same variant. It was added when both numbers were known, and the published study's data also contribute to our CAD file, so it is a check for mistakes, not independent evidence.

### 12. Odds ratio per 1 mmol/L lower LDL

- Expected: Near 0.4 to 0.6
- Checked against: Ference 2016: 0.44. UCL (Schmidt 2019): 0.53
- Result: **PASS**
- Made in: step 9 ([step9_checks.csv](results/tables/step9_checks.csv))

| Check | Our value | Outside value | Source | Result |
|-|-|-|-|-|
| Odds ratio of coronary artery disease per 1 mmol/L lower LDL, through PCSK9 | 0.51 (95% CI 0.46 to 0.58) | near 0.4 to 0.6; published: 0.60 (Lotta 2016), 0.53 (Schmidt 2019), 0.44 (Ference 2016) | the plan; Lotta 2016, Schmidt 2019, Ference 2016 | PASS |
| The same with the other sizes of 1 SD of LDL | 0.56 (1 SD = 1.0 mmol/L); 0.48 (1 SD = 0.78 mmol/L) | near 0.4 to 0.6 | the plan | PASS |

The LDL file gives effects in SD of LDL. To speak of mmol/L, 1 SD needs a size in mmol/L, and that size is an assumption (config.yaml, mr). The second row repeats the check with the other sizes.

### 13. F-statistics

- Expected: Far above 10
- Checked against: Rule of thumb
- Result: **PASS**
- Made in: step 9 ([step9_checks.csv](results/tables/step9_checks.csv))

| Check | Our value | Outside value | Source | Result |
|-|-|-|-|-|
| F-statistic of the instrument for PCSK9 and for LDL | 529 and 6389 | far above 10 | rule of thumb (the plan) | PASS |

### 14. Tests on GitHub's Linux machine

- Expected: Green badge
- Checked against: GitHub Actions
- Result: **PASS**
- Made in: GitHub ([github_tests.csv](results/tables/github_tests.csv))

| Check | Our value | Outside value | Source | Result |
|-|-|-|-|-|
| The tests pass on GitHub's Linux machine | run 1 of 2026-11-24, commit ec627a1: success | success | GitHub Actions, https://github.com/folprada/pqtl-target-check/actions/runs/45419641438 | PASS |

After every upload GitHub runs the tests on its own Linux machine. The row is the answer GitHub gave when src/fetch_github_tests.py last asked, so it names the run and the version that was tested; `make github-tests` asks again. This script also ran the tests itself before it wrote this file.

## Information rows

Values that the step scripts report without judging them. They are listed here because several of them limit what the checks above can claim.

| Step | What | Our value | Outside value | Source |
|-|-|-|-|-|
| 3 | Rows of the QC file, and the different positions they stand for | 27133666 rows at 23733445 positions | a position with several alleles has several rows; the paper's 27.2 million variants tested is close to the number of rows, not of positions | the QC file itself; Ferkingstad 2021 |
| 5 | Significant rows, and the different positions they stand for | 743 rows at 688 positions | a position with several alleles has several rows, and two rows can state one test | the QC file itself |
| 5 | Lead variants that are the same test as a variant on deCODE's excluded list | locus 2: chr1:53805966:C:C (-log10 p 75.22738) is the mirror of chr1:53805966:A:C (rs995135773); strongest row of the locus at another position: rs779177629, -log10 p 9.04891 | kept, because deCODE's annotation file (its list of variants that are not excluded) keeps the row | deCODE excluded-variants file, annotation file and protein file |
| 6 | Rows equal to the paper after rounding our value to the paper's 2 decimals | beta: 14 of 15, not rs58255540 (-0.1442 / -0.15). -log10 p: 6 of 15 equal, 5 differ by one unit of the last digit, 4 by more: rs58255540 (6.77963 / 6.94); chr1:55056870 (22.20859 / 22.03); rs150641967 (12.31408 / 12.26); rs4665972 (8.98422 / 9.05) | written as ours / paper's; all are inside the tolerances of the checks above | Ferkingstad 2021, Supplementary Table 2 |
| 6 | The paper calls a signal cis when its region holds the start of the gene | this rule gives the paper's label in 28183 of 28191 rows of its table; 'variant within 1 Mb of the gene's start' in 28062 | read off the paper's table, all proteins; the Methods were not read | Ferkingstad 2021, Supplementary Table 2 |
| 6 | 'adj.' in the paper's table is the value after allowing for other signals | adj. equals unadj. in 12554 of 14310 rows that are the only signal of their region, and differs in 10100 of 10107 rows that are a second or later signal | read off the paper's table, all proteins; the Methods were not read | Ferkingstad 2021, Supplementary Table 2 |
| 6 | The paper's region for PCSK9 | chr1:54039974-57212195; first signal minus 1000000, last signal plus 1000000; lead variants of our loci inside it: 1, 3 | our window is 1000000 | Ferkingstad 2021, Supplementary Table 2 |
| 6 | Our -log10 p is closer to the paper's unadjusted than to its adjusted value | 15 of 15 rows |  | Ferkingstad 2021, Supplementary Table 2 |
| 6 | cis/trans label by our 1 Mb rule equals the paper's label | 14 of 15 rows |  | Ferkingstad 2021, Supplementary Table 2 |
| 6 | Start of the PCSK9 gene | chr1:55039445 (gencodeV50) | chr1:55039475 | Ferkingstad 2021, Supplementary Table 2, column TSS (prot.) |
| 6 | Number of signals | 15 loci by distance: 1 cis, 6 on the gene's chromosome beyond the window, 8 on other chromosomes | 15 associations: 8 cis in one region, 7 trans | Ferkingstad 2021, Supplementary Table 2 |
| 6 | Our loci whose lead variant is also a lead variant in the paper | 8 of 15; the others are listed with a likely explanation in step6_our_loci_vs_paper.csv |  | Ferkingstad 2021, Supplementary Table 2 |
| 6 | Pott 2022 lead variants that do not pass our significance line | rs11206510 (PCSK9): -log10 p 6.23935, same direction yes; rs673548 (APOB): -log10 p 6.92372, same direction yes; rs71180459 (19q13.41): -log10 p 0.31061, same direction no |  | Pott 2022, Table 1 |
| 7 | Correlation with the lead variant could be looked up | 2 of 13 other signals; rs472495: r2 0.050514 in FIN (separate signals); rs547260049: r2 0.120558 in FIN (unclear) |  | Ensembl, 1000 Genomes Project phase 3 (no Icelanders: an approximation) |
| 8 | Was any effect flipped to count the wanted allele? | pcsk9: file counts T, flipped no; ldl: file counts T, flipped no; cad: file counts t, flipped no |  | the files themselves |
| 8 | People behind each estimate for this variant | pcsk9 35,363; ldl 1,224,401; cad 993,122; CAD cases 137,383 | LDL file, all Europeans: 1,320,016 | the files; Graham 2021, Table 1 |
| 8 | Which CAD meta-analysis the row for this variant comes from | Exome (11 studies; among them: deCODE, UK Biobank) | deCODE measured the protein, so the protein data and the CAD data share people | CAD readme (READMEEU.txt) |
| 8 | People shared between the LDL data and the CAD data | UK Biobank is one of the studies of the CAD meta-analysis 'Exome' | UK Biobank is part of the LDL data: the LDL study tested its scores on "UK Biobank individuals not present in datasets used to generate the summary statistics". deCODE probably is too: the Methods name "deCode association software" among the programs its cohorts used, and deCODE staff are among the authors. | CAD readme (READMEEU.txt); Graham 2021, Methods (PubMed Central PMC8730582) |
| 8 | Rows in the LDL file | 47,006,483 | 47 million variants in the European analysis | Graham 2021, Table 1 |
| 9 | Lotta's LDL effect is probably in SD of LDL, printed as mmol/L | -0.497 per allele in Lotta's table; ours -0.4337 SD per allele; our odds ratio if 1 SD = 1.0 mmol/L: 0.56 | Lotta took it from the lipid study of 2013, which analysed inverse normal transformed LDL (SD units) and states no conversion; so Lotta's 0.60 is best compared with our result for 1 SD = 1.0 mmol/L, and its LDL effect is not used to give 1 SD a size | Lotta 2016, Table 2 and Methods; Willer 2013, Methods |
| 9 | Genetics against the drug trials, per 1 mmol/L lower LDL | 0.51 | 0.90 (PCSK9 inhibitor trials, pooled, odds ratio); 0.89 (FOURIER 2017: evolocumab, hazard ratio) | Schmidt 2019; FOURIER 2017 |
| 9 | FOURIER per 1 mmol/L if the LDL reduction is read from the medians of its abstract | 0.90 (reduction 62 mg/dL) | 0.89 with the plan's 56 mg/dL, which could not be confirmed | FOURIER 2017, abstract |
| 9 | Size of 1 SD of LDL implied by this variant | 0.78 mmol/L (= -0.34 mmol/L / -0.4337 SD) | 0.87 mmol/L assumed for the main result | Schmidt 2019 against the LDL file; Richardson 2020 |

## Safeguard rows

Rows in which the program tested its own bookkeeping. They held, and as the code stands they cannot fail, so they are listed here and not counted as checks.

| Step | What | Our value | Compared with |
|-|-|-|-|
| 4 | Lambda computed in Python equals lambda computed by SQL, all four groups | all 0.9865 / 0.9865; common 1.0108 / 1.0108; low 0.9766 / 0.9766; rare 0.976 / 0.976 | equal to 4 decimals |
| 4 | The three frequency classes together hold every variant | 27133666 | 27133666 |
| 4 | Every variant above the significance line is drawn in the Manhattan plot | 743 | 743 |
| 5 | Every significant row belongs to exactly one locus | 743 | 743 |
| 5 | No two lead variants lie within the window of each other | 0 pairs | 0 pairs |
| 8 | The variant is found in all three files, at Ensembl's position for each build | pcsk9 1:55039974 (GRCh38, rsID and position); ldl 1:55505647 (GRCh37, rsID and position); cad 1:55505647 (GRCh37, position (file has no rsID column)) | GRCh37 1:55505647; GRCh38 1:55039974 |

## The plan's three conversions, redone in code

The plan converts three published numbers to the units of this analysis. `src/09_mr.py` redoes each conversion and compares. The converted values, with the formula used, are in [step9_comparison.csv](results/tables/step9_comparison.csv).

| Check | Our value | Outside value | Source | Result |
|-|-|-|-|-|
| The plan's three conversions, redone in code | Ference 0.44 (0.31 to 0.64); FOURIER 0.89; Schmidt per allele 0.81 | Ference 0.44 (0.31 to 0.64); FOURIER 0.89; Schmidt per allele 0.81 | the plan, section on conversions | PASS |
| Our conversion of Ference equals the one Schmidt 2019 prints | 0.44 (0.31 to 0.64) | 0.44 (0.31 to 0.64) | Schmidt 2019, Discussion | PASS |
| Lotta's own table gives the value that Schmidt 2019 quotes from it | 0.60 (0.48 to 0.75), from 0.774 per allele and -0.497 per allele | 0.6 (0.48 to 0.75) | Lotta 2016, Table 2; Schmidt 2019 | PASS |

## Tests

Result of the test run made by this script: **89 passed**. A test feeds a function an input whose answer was worked out by hand or taken from a published value. The plan asks for at least the tests below; the script checked that each one exists.

| Test the plan asks for | File | Test |
|-|-|-|
| p-value function, easy case: z = 1.96 must give -log10 p = 1.30 | tests/test_stats.py | test_pvalue_easy_case |
| p-value function, real case: the UK Biobank row of rs11591147 must give 375.81 | tests/test_stats.py | test_pvalue_real_case_from_uk_biobank |
| Lambda of one million z values of pure chance must be between 0.99 and 1.01 | tests/test_stats.py | test_lambda_of_pure_chance_is_one |
| Harmonising: switching the effect allele flips the sign of beta and turns f into 1 - f | tests/test_harmonise.py | test_switching_flips_sign_and_frequency |
| Harmonising: switching twice gives back the original | tests/test_harmonise.py | test_switching_twice_gives_back_the_original |
| Grouping by distance: six made-up variants on two chromosomes give the loci worked out by hand | tests/test_loci.py | test_grouping_six_variants |

## Second review

The code, config.yaml and the result tables were reviewed a second time from scratch, without the notes and without the plan. The review looked for three classic errors (a flipped effect allele, mixed genome builds, mixed units) and recomputed the main numbers with fresh code from the raw rows. None of the three was found, and the recomputed effects, ratios, confidence intervals and conversions agree with the result tables. The review did find weaknesses elsewhere, in the table of loci and in how strict some checks are. Each finding is listed in NOTES.md (section "Second review") with what was changed because of it. Among the changes: the safeguard rows are no longer counted as checks, check 3 also judges the largest difference, and the table of loci flags a lead variant that is the same test as a variant deCODE excludes. Such a review is a check for mistakes in the code and the numbers, not an expert's judgement of the method.

## What could not be confirmed

- The Methods of the deCODE paper (Ferkingstad et al. 2021) have not been read: the article is not open access. Three of its rules could be read off its own Supplementary Table 2 and are in the information rows of step 6 (how it calls a signal cis, what "adj." means, how wide its region for this protein is). They are not confirmed from the paper's text. One point is fully open: whether the paper's test statistics were adjusted, which could explain why lambda is slightly below 1.
- The LDL reduction in the FOURIER trial that the conversion per mmol/L uses. The trial's abstract does not print it. The information row "FOURIER per 1 mmol/L if the LDL reduction is read from the medians of its abstract" shows what changes with the abstract's own numbers.
- The size of 1 SD of LDL in mmol/L among the people of the LDL file. The LDL study adjusted LDL for age, sex and ancestry and then inverse-normalised it (its Methods), so its effects are in SD of adjusted LDL, and no table gives that SD in mmol/L. The main result uses the SD of LDL in UK Biobank (Richardson et al. 2020); the other sizes are shown beside it.
- Why the protein file lacks some variants that deCODE's own lists contain. Where they lie is in results/tables/step2_missing_regions.csv.
- How strongly the signals near PCSK9 are correlated with each other in Icelanders. Step 7 could only ask a public panel without Icelanders, and it returned a value for few pairs (information row of step 7).
