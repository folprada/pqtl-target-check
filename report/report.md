---
title: "deCODE's public pQTL data recover the genetic case for PCSK9 inhibition"
author: "Adam Folprecht"
date: "24 November 2026"
---

<!-- Made by src/make_report.py from report/templates/report.md and the tables in results/tables. Do not edit by hand. -->

Repository: the link will be added when the repository is public

## Summary

Does deCODE's public protein data, on its own, recover the genetic case for blocking PCSK9? In deCODE's data, the T allele of rs11591147 lowers PCSK9 in blood by 0.89 SD. The same allele lowers LDL cholesterol by 0.43 SD and the odds of coronary disease by 22%. Scaled to 1 mmol/L lower LDL, that is an odds ratio of 0.51 (95% CI 0.46 to 0.58). Published genetic studies give 0.44 to 0.60, and the FOURIER drug trial gives a hazard ratio of 0.89 after 2.2 years. The practical reading: use genetic evidence to decide the direction of an effect and to rank targets, not to predict the size of the effect in a short trial.

<img src="../results/figures/fig4_forest.png" width="82%" alt="Forest plot: our genetic estimate next to published studies and drug trials">

Per 1 mmol/L lower LDL the genetic odds ratio is 0.51 (95% CI 0.46 to 0.58). Published genetic estimates are 0.44, 0.53 and 0.60. Drug trials of about two years give 0.90 (pooled) and 0.89 (FOURIER, a hazard ratio). The direction agrees everywhere. The size differs as expected between a lifetime of lower PCSK9 and two years of treatment in patients who already have the disease. Both F-statistics of the instrument are far above 10 (529 and 6389).

## Target card: the outcome

| Line of evidence | Result | From |
|-|-|-|
| The variant lowers the protein | T allele of rs11591147 (R46L): 0.89 SD lower PCSK9, -log10 p = 116.4 | deCODE protein file (35,363 people) |
| Other measuring methods agree | Antibodies (Olink): -1.15 SD. Mostly immunoassays: -0.29 on a log scale. Same direction in all three | UK Biobank; Pott 2022 |
| The same allele lowers the marker the drug acts on | LDL cholesterol: 0.43 SD lower | LDL study, Graham 2021 (1,224,401 people) |
| The same allele lowers disease risk | Coronary artery disease: odds ratio 0.78 per allele | CAD study, Aragam 2022 (137,383 cases) |
| Size of the effect | Odds ratio 0.51 (95% CI 0.46 to 0.58) per 1 mmol/L lower LDL; 0.48 to 0.56 with other sizes for 1 SD of LDL | Step 9 |
| Agreement with the drug trials | Same direction. Larger per mmol/L (0.51 against 0.89 in FOURIER after 2.2 years), as expected for lifelong exposure | Sabatine 2017 (FOURIER) |
| Possible risk | Type 2 diabetes: not analysed here. Published for PCSK9 variants: odds ratio 1.29 (1.11 to 1.50) per 1 mmol/L lower LDL | Schmidt 2019 |

## Data and method

PCSK9 is a positive control. A drug that blocks it, evolocumab, is on the market and a large trial has shown what blocking does, so every result here can be compared with a published number. The analysis takes deCODE's public association file for PCSK9 in blood (SomaScan aptamer 5231_79), removes the variants that deCODE lists for exclusion (30,831,555 rows become 27,133,666), recomputes each p-value from beta and its standard error, and groups the significant rows into loci by distance (1 Mb). The strongest variant is then looked up in public data on LDL cholesterol and on coronary artery disease, and the effects are divided by each other (Mendelian randomization with one variant, the Wald ratio). Every effect is per copy of the T allele of rs11591147. One command, `make all`, runs everything.

| Data | People behind this variant | Genome build | Frequency of T | Effect of one T allele |
|-|-|-|-|-|
| GWAS of PCSK9 level in blood, deCODE (Ferkingstad 2021) | 35,363 | GRCh38 | 1.2% | -0.89 SD of the PCSK9 level |
| GWAS of LDL cholesterol, European ancestry, GLGC (Graham 2021) | 1,224,401 | GRCh37 | 1.6% | -0.43 SD of LDL |
| GWAS of coronary artery disease, European ancestry (Aragam 2022) | 993,122 (137,383 cases) | GRCh37 | 1.5% | odds ratio 0.78 |

## Results

**Genome-wide.** 743 rows of the file, at 688 positions, pass the paper's significance line (p below 1.8 × 10⁻⁹). Grouped by distance they form 15 loci. Lambda, which measures inflation of the test statistics, is 0.99. Left: all chromosomes. Right: the region of the gene.

<img src="../results/figures/fig1_manhattan.png" width="51%" alt="Manhattan plot"> <img src="../results/figures/fig3_regional.png" width="36%" alt="Regional plot of the PCSK9 gene">

**The signal at the gene.** The strongest association with the PCSK9 level in the whole genome is rs11591147 (R46L), which lies inside the PCSK9 gene, 529 DNA letters after its start in the gene catalogue used (gencodeV50): each T allele goes with a PCSK9 level that is 0.89 SD lower (−log10 p = 116.4, frequency of the T allele 1.2%). Ensembl's Variant Effect Predictor classifies this allele as a missense variant of PCSK9 that changes amino acid 46 of the protein from R to L.

**Loci, the one at the gene first.** Positions are GRCh38; beta is in SD of the PCSK9 level per copy of the effect allele.

| Locus | Lead variant | Position | Effect allele | Beta | -log10 p | Label | Nearest gene | Significant rows |
|-|-|-|-|-|-|-|-|-|
| 1 | rs11591147 | chr1:55,039,974 | T | -0.89 | 116.4 | cis | PCSK9 | 310 |
| 2 | no rsID | chr1:53,805,966 | C | 0.91 | 75.2 | trans (same chromosome) | NDC1 | 2 |
| 3 | rs547260049 | chr1:56,133,368 | G | -0.75 | 67.5 | trans (same chromosome) | PLPP3 | 31 |
| 4 | rs5792239 | chr11:61,846,953 | ACTT... (15 letters) | 0.07 | 18.0 | trans | FADS2 | 99 |
| 5 | rs755007935 | chr19:13,024,346 | G | 1.88 | 16.7 | trans | NFIX | 3 |
| 6 | no rsID | chr2:21,049,893 | GAAA... (38 letters) | 0.07 | 15.1 | trans | APOB | 112 |
| 7 | rs756497099 | chr19:10,968,159 | C | 1.81 | 14.7 | trans | SMARCA4 | 4 |
| 8 | rs762458273 | chr1:57,884,125 | A | -1.09 | 13.3 | trans (same chromosome) | DAB1 | 37 |
| 9 | rs150641967 | chr19:19,259,531 | T | -0.11 | 12.3 | trans | HAPLN4 | 18 |
| 10 | rs775125414 | chr1:60,571,934 | T | -0.68 | 9.8 | trans (same chromosome) | NFIA | 6 |
| 11 | rs758099668 | chr10:63,263,952 | ATAC... (58 letters) | 0.05 | 9.7 | trans | JMJD1C | 112 |
| 12 | rs10555326 | chr8:125,492,119 | GTCA... (32 letters) | -0.05 | 9.3 | trans | TRIB1 | 1 |
| 13 | rs760375943 | chr1:58,984,616 | T | -0.73 | 9.1 | trans (same chromosome) | JUN | 2 |
| 14 | rs4665972 | chr2:27,375,230 | C | -0.05 | 9.0 | trans | SNX17 | 4 |
| 15 | rs752926850 | chr1:51,499,030 | G | -1.72 | 8.9 | trans (same chromosome) | EPS15 | 2 |

"trans (same chromosome)" marks loci on the gene's chromosome but more than 1 Mb from its start. These 6 are probably far copies of signals at the gene, which grouping by distance cannot tell apart. The paper, which could use the correlations between variants in Icelanders, has 8 of our 15 lead variants as its own. The lead of locus 2 is the same test as a variant on deCODE's excluded list; it is kept because deCODE's annotation file, which leaves out the excluded variants, keeps it.

## Checks

13 of the 14 checks fixed in the plan before the analysis pass; not passed or not done yet: check 14 (Tests on GitHub's Linux machine, NOT DONE). The filled-in table is in `VERIFICATION.md`. The pipeline makes 69 checks while it runs and stops at the first failure, and 87 tests with hand-checked answers cover the functions. The code and the result tables were then reviewed a second time from scratch, without the notes: none of the three classic errors (flipped effect allele, mixed genome builds, mixed units) was found, and what was found is listed in `NOTES.md`.

## Limits

1. **One variant.** Mendelian randomization assumes that the variant affects heart disease only through PCSK9. For a variant inside the gene this is reasonable, but with one variant it cannot be tested.
2. **A missense variant.** It could change how the measuring reagent binds, a risk the paper's own Supplementary Note describes. Three measuring methods agree in direction, and the main result is scaled by LDL, not by the protein level.
3. **Loci by distance.** No conditional analysis or fine-mapping: the correlations between variants in Icelanders are not public. The count of loci is not a count of independent signals.
4. **Shared people.** deCODE and UK Biobank are in the coronary disease data and UK Biobank is in the LDL data, so the confidence interval is somewhat too narrow.
5. **Different populations.** Protein data from Iceland, outcome data mostly from other Europeans; the variant is assumed to act the same in both.
6. **Relative units.** Protein and LDL effects are in SD. The size of 1 SD of LDL (0.87 mmol/L) is an assumption; with the other sizes tried the odds ratio is 0.48 to 0.56.
7. **Unlike outcomes, open points.** The studies compared count different outcomes (coronary artery disease, heart attack, cardiovascular events, a combined trial end point). Points that could not be confirmed are listed at the end of `VERIFICATION.md`.

## What I would do next

- With deCODE's internal data: conditional analysis and fine-mapping, to separate several signals at one gene.
- Run all 4,907 protein files through the same code and produce a target card for each.
- Add the Olink data as an automatic second-method check, as in deCODE's 2023 paper.
