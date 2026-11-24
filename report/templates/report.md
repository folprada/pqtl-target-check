---
title: "deCODE's public pQTL data recover the genetic case for PCSK9 inhibition"
author: "{author}"
date: "{date}"
---

<!-- Made by src/make_report.py from report/templates/report.md and the tables in results/tables. Do not edit by hand. -->

Repository: {repository}

## Summary

Does deCODE's public protein data, on its own, recover the genetic case for blocking {gene}? {result_sentence} The practical reading: use genetic evidence to decide the direction of an effect and to rank targets, not to predict the size of the effect in a short trial.

<img src="../results/figures/fig4_forest.png" width="82%" alt="Forest plot: our genetic estimate next to published studies and drug trials">

Per 1 mmol/L lower LDL the genetic odds ratio is {main_or} (95% CI {main_ci_low} to {main_ci_high}). Published genetic estimates are {ference_or}, {schmidt_or} and {lotta_or}. Drug trials of about two years give {trials_or} (pooled) and {fourier_hr} (FOURIER, a hazard ratio). The direction agrees everywhere. The size differs as expected between a lifetime of lower {gene} and two years of treatment in patients who already have the disease. Both F-statistics of the instrument are far above 10 ({f_statistics}).

## Target card: the outcome

{target_card}

## Data and method

{gene} is a positive control. A drug that blocks it, evolocumab, is on the market and a large trial has shown what blocking does, so every result here can be compared with a published number. The analysis takes deCODE's public association file for {gene} in blood (SomaScan aptamer {seqid}), removes the variants that deCODE lists for exclusion ({rows_raw} rows become {rows_qc}), recomputes each p-value from beta and its standard error, and groups the significant rows into loci by distance ({window_mb} Mb). The strongest variant is then looked up in public data on LDL cholesterol and on coronary artery disease, and the effects are divided by each other (Mendelian randomization with one variant, the Wald ratio). Every effect is per copy of the {allele} allele of {rsid}. One command, `make all`, runs everything.

{datasets_table}

## Results

**Genome-wide.** {sig_rows} rows of the file, at {sig_positions} positions, pass the paper's significance line (p below {p_threshold}). Grouped by distance they form {n_loci} loci. Lambda, which measures inflation of the test statistics, is {lambda_all}. Left: all chromosomes. Right: the region of the gene.

<img src="../results/figures/fig1_manhattan.png" width="51%" alt="Manhattan plot"> <img src="../results/figures/fig3_regional.png" width="36%" alt="Regional plot of the PCSK9 gene">

**The signal at the gene.** {cis_sentence_1} {cis_sentence_2}

**Loci, the one at the gene first.** Positions are {build_pcsk9}; beta is in SD of the {gene} level per copy of the effect allele.

{loci_table}

"trans (same chromosome)" marks loci on the gene's chromosome but more than {window_mb} Mb from its start. These {n_trans_same} are probably far copies of signals at the gene, which grouping by distance cannot tell apart. The paper, which could use the correlations between variants in Icelanders, has {n_same_lead} of our {n_loci} lead variants as its own. The lead of locus 2 is the same test as a variant on deCODE's excluded list; it is kept because deCODE's annotation file, which leaves out the excluded variants, keeps it.

## Checks

{plan_passed} of the {plan_total} checks fixed in the plan before the analysis pass; {plan_not_done_text}. The filled-in table is in `VERIFICATION.md`. The pipeline makes {pipeline_checks} checks while it runs and stops at the first failure, and {tests} tests with hand-checked answers cover the functions. The code and the result tables were then reviewed a second time from scratch, without the notes: none of the three classic errors (flipped effect allele, mixed genome builds, mixed units) was found, and what was found is listed in `NOTES.md`.

## Limits

1. **One variant.** Mendelian randomization assumes that the variant affects heart disease only through {gene}. For a variant inside the gene this is reasonable, but with one variant it cannot be tested.
2. **A missense variant.** It could change how the measuring reagent binds, a risk the paper's own Supplementary Note describes. Three measuring methods agree in direction, and the main result is scaled by LDL, not by the protein level.
3. **Loci by distance.** No conditional analysis or fine-mapping: the correlations between variants in Icelanders are not public. The count of loci is not a count of independent signals.
4. **Shared people.** deCODE and UK Biobank are in the coronary disease data and UK Biobank is in the LDL data, so the confidence interval is somewhat too narrow.
5. **Different populations.** Protein data from Iceland, outcome data mostly from other Europeans; the variant is assumed to act the same in both.
6. **Relative units.** Protein and LDL effects are in SD. The size of 1 SD of LDL ({sd_main}) is an assumption; with the other sizes tried the odds ratio is {sens_min} to {sens_max}.
7. **Unlike outcomes, open points.** The studies compared count different outcomes (coronary artery disease, heart attack, cardiovascular events, a combined trial end point). Points that could not be confirmed are listed at the end of `VERIFICATION.md`.

## What I would do next

- With deCODE's internal data: conditional analysis and fine-mapping, to separate several signals at one gene.
- Run all 4,907 protein files through the same code and produce a target card for each.
- Add the Olink data as an automatic second-method check, as in deCODE's 2023 paper.
