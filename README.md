<!-- Made by src/make_report.py from report/templates/readme.md and the tables in results/tables. Do not edit by hand. -->

# PCSK9 as a positive control: the genetic evidence, re-derived from deCODE's public pQTL data

**Question.** Does deCODE's public protein data, on its own, recover the genetic case for blocking PCSK9?

**Answer.** Yes, in direction and in rough size. In deCODE's data, the T allele of rs11591147 lowers PCSK9 in blood by 0.89 SD. The same allele lowers LDL cholesterol by 0.43 SD and the odds of coronary disease by 22%. Scaled to 1 mmol/L lower LDL, that is an odds ratio of 0.51 (95% CI 0.46 to 0.58). Published genetic studies give 0.44 to 0.60, and the FOURIER drug trial gives a hazard ratio of 0.89 after 2.2 years.

PCSK9 is a protein in blood that raises LDL cholesterol. A drug that blocks it, evolocumab, is on the market, and a large trial has shown what blocking it does. That makes PCSK9 a positive control: the right answer is known in advance, so a method can be tested on it. This repository is such a test. It reproduces published results and contains no new finding.

The two-page report is in [report/report.md](report/report.md).

![Forest plot: our genetic estimate next to published studies and drug trials](results/figures/fig4_forest.png)

## Target card

| Line of evidence | Result | From |
|-|-|-|
| The variant lowers the protein | T allele of rs11591147 (R46L): 0.89 SD lower PCSK9, -log10 p = 116.4 | deCODE protein file (35,363 people) |
| Other measuring methods agree | Antibodies (Olink): -1.15 SD. Mostly immunoassays: -0.29 on a log scale. Same direction in all three | UK Biobank; Pott 2022 |
| The same allele lowers the marker the drug acts on | LDL cholesterol: 0.43 SD lower | LDL study, Graham 2021 (1,224,401 people) |
| The same allele lowers disease risk | Coronary artery disease: odds ratio 0.78 per allele | CAD study, Aragam 2022 (137,383 cases) |
| Size of the effect | Odds ratio 0.51 (95% CI 0.46 to 0.58) per 1 mmol/L lower LDL; 0.48 to 0.56 with other sizes for 1 SD of LDL | Step 9 |
| Agreement with the drug trials | Same direction. Larger per mmol/L (0.51 against 0.89 in FOURIER after 2.2 years), as expected for lifelong exposure | Sabatine 2017 (FOURIER) |
| Possible risk | Type 2 diabetes: not analysed here. Published for PCSK9 variants: odds ratio 1.29 (1.11 to 1.50) per 1 mmol/L lower LDL | Schmidt 2019 |

All effects are per copy of the T allele of rs11591147. Positions are GRCh38 in deCODE's files and GRCh37 in the LDL and coronary disease files.

## How to run it

```bash
git clone https://github.com/folprada/pqtl-target-check
cd pqtl-target-check
pip install -r requirements.txt
# put the raw files listed in data/MANIFEST.md into data/raw
make all
```

`make all` runs steps 1 to 9, then the tests, then writes `VERIFICATION.md`, this file and the report (the last step needs `pandoc`). It stops at the first check that fails. On a desktop PC it takes about four minutes and needs about 8 GB of memory and 15 GB of disk. `make test` runs the tests alone.

## Data

**No data is included in this repository.** The analysis needs these public files in `data/raw`. Their sizes and SHA-256 checksums are in [data/MANIFEST.md](data/MANIFEST.md).

| File | Where it comes from |
|-|-|
| `5231_79_PCSK9_PCSK9.txt.gz` | https://download.decode.is/form/folder/proteomics (folder page, linked as "list" under "Ferkingstad, E. et al." on https://www.decode.com/summarydata/) |
| `assocvariants.annotated.txt.gz` | https://download.decode.is/form/2021/assocvariants.annotated.txt.gz (direct link) |
| `assocvariants.excluded.txt.gz` | https://download.decode.is/form/2021/assocvariants.excluded.txt.gz (direct link) |
| `proteomics_readme.txt` | https://download.decode.is/form/2021/proteomics_readme.txt (direct link) |
| `41588_2021_978_MOESM4_ESM.xlsx` | https://link.springer.com/10.1038/s41588-021-00978-w (paper page, section "Supplementary information", Supplementary Tables) |
| `LDL_INV_EUR_HRC_1KGP3_others_ALL.meta.singlevar.results.gz` | https://csg.sph.umich.edu/willer/public/glgc-lipids2021/ (results page, folder results/ancestry_specific) |
| `README(GLGC).txt` | https://csg.sph.umich.edu/willer/public/glgc-lipids2021/results/ancestry_specific/README (direct link, saved under a different file name) |
| `GCST90132314_buildGRCh37.tsv` | https://www.ebi.ac.uk/gwas/ (GWAS Catalog, study GCST90132314) |
| `READMEEU.txt` | https://www.ebi.ac.uk/gwas/ (GWAS Catalog, study GCST90132314, readme, saved under a different file name) |
| `md5sum.txt` | https://www.ebi.ac.uk/gwas/ (GWAS Catalog, study GCST90132314, official MD5 checksums) |

deCODE's files are downloaded through a form on its website. Its terms allow use for scientific purposes only and forbid redistributing the downloaded files. This repository contains none of them, only results derived from them. The one larger cut-out the pipeline makes (the significant rows with their loci) stays in `data/`, which is not published.

## Checks

14 of the 14 checks that were fixed before the analysis pass; none is open. Each line compares a value from this analysis with a source outside it. "The plan" in these files is the project plan, written before the analysis started; it is not part of this repository. Details, and everything that could not be confirmed, are in [VERIFICATION.md](VERIFICATION.md).

| # | Check | Expected | Our value | Checked against | Result |
|-|-|-|-|-|-|
| 1 | Rows in the protein file | About 27 million | 27133666 | The paper: 27.2 million variants tested | PASS |
| 2 | Position of rs11591147 | Chromosome 1, 55,039,974 | 1:55039974 (and 1 more in VERIFICATION.md) | UK Biobank record (GRCh38) | PASS |
| 3 | Our -log10 p against the file's | Correlation above 0.99 | correlation 1.000000 (and 1 more in VERIFICATION.md) | The file itself | PASS |
| 4 | Lambda | About 0.98 to 1.10 | 0.9865 | Rule of thumb | PASS |
| 5 | Significance threshold | 1.8 x 10^-9 = 0.05 / 27.2 million | 1.8e-09 | The paper | PASS |
| 6 | A cis locus at PCSK9, with rs11591147 strongly associated | Yes | 1 cis locus/loci, lead rs11591147 (and 1 more in VERIFICATION.md) | Independent study on the same file | PASS |
| 7 | Lead variants, beta and p for SeqId 5231_79 | Same as published | rs11591147 (chr1:55039974) (and 9 more in VERIFICATION.md) | The paper's Supplementary Tables | PASS |
| 8 | Direction of the T allele on PCSK9 | Negative | -0.8924 SD (SomaScan aptamer, deCODE) | UK Biobank: -1.15 SD. Lab tests: -0.29 | PASS |
| 9 | Frequency of T in all three files | 1 to 2% | pcsk9 0.01208; ldl 0.0163; cad 0.0154 | UK Biobank: 1.8% | PASS |
| 10 | T allele on LDL | Lower, about -0.34 mmol/L (about -0.4 SD) | -0.433696 per allele (SD of LDL per copy of the effect allele) | UCL study (Schmidt 2019) | PASS |
| 11 | T allele on coronary disease | Lower, odds ratio near 0.8 | odds ratio 0.778 per allele (beta -0.25133779) (and 1 more in VERIFICATION.md) | The plan's conversion of the UCL result | PASS |
| 12 | Odds ratio per 1 mmol/L lower LDL | Near 0.4 to 0.6 | 0.51 (95% CI 0.46 to 0.58) (and 1 more in VERIFICATION.md) | Ference 2016: 0.44. UCL (Schmidt 2019): 0.53 | PASS |
| 13 | F-statistics | Far above 10 | 529 and 6389 | Rule of thumb | PASS |
| 14 | Tests on GitHub's Linux machine | Green badge | run 1 of 2026-11-24, commit ec627a1: success | GitHub Actions | PASS |

Behind these stand 70 checks that the pipeline makes while it runs, and 89 tests with hand-checked answers. Problems met on the way, and how each was found, are in [NOTES.md](NOTES.md).

## How the code is organised

| Step | Script | What it does |
|-|-|-|
| 1 | `src/01a` to `01d` | Checksums of the raw files, position of the variant on both genome builds, a first look at every file |
| 2 | `src/02a`, `02b` | Converts the five big tables to Parquet with declared column types |
| 3 | `src/03_qc.py` | Removes the variants deCODE lists for exclusion, adds allele frequencies, recomputes p-values |
| 4 | `src/04_genome_wide.py` | Lambda, QQ plot, Manhattan plot |
| 5 | `src/05_loci.py` | Groups significant rows into loci; cis or trans; nearest gene |
| 6 | `src/06_verify_pqtl.py` | Compares with the paper's supplementary table and with two other measuring methods |
| 7 | `src/07_cis_region.py` | The region of the gene: plot, effect of the variant on the protein, correlations |
| 8 | `src/08_harmonise.py` | The same variant in the LDL and coronary disease files, counted for the same allele |
| 9 | `src/09_mr.py` | Mendelian randomization and the forest plot |
| | `src/make_verification.py`, `src/make_report.py` | Write `VERIFICATION.md`, this file and the report from the result tables |

Settings and every number taken from a publication are in `config.yaml`, each with its source. Result tables are in `results/tables`, figures in `results/figures`.

## System

Ubuntu 26.04 under WSL 2 on Windows 11, Python 3.12. Package versions are pinned in `requirements.txt`. [![tests](https://github.com/folprada/pqtl-target-check/actions/workflows/tests.yml/badge.svg)](https://github.com/folprada/pqtl-target-check/actions/workflows/tests.yml) GitHub runs the tests on its own Linux machine after every upload.

## Limits

1. One variant: the main assumption of Mendelian randomization cannot be tested.
2. A missense variant, which could change how the measuring reagent binds (the paper's Supplementary Note describes this risk). Three measuring methods agree in direction, and the main result is scaled by LDL.
3. Loci are grouped by distance. Without the correlations between variants in Icelanders there is no conditional analysis and no fine-mapping.
4. Some people are in more than one data set, so the confidence interval is somewhat too narrow.
5. The protein data are Icelandic, the outcome data mostly other Europeans.
6. Protein and LDL effects are in SD. The size of 1 SD of LDL in mmol/L is an assumption; with the sizes tried the main odds ratio is 0.48 to 0.56.
7. The studies compared in the forest plot count different outcomes.

## Sources

- Protein data: Ferkingstad et al. 2021, Nature Genetics, [doi 10.1038/s41588-021-00978-w](https://doi.org/10.1038/s41588-021-00978-w); files from [deCODE's summary data page](https://www.decode.com/summarydata/)
- LDL cholesterol: Graham et al. 2021, Nature, [doi 10.1038/s41586-021-04064-3](https://doi.org/10.1038/s41586-021-04064-3)
- Coronary artery disease: Aragam et al. 2022, GWAS Catalog study [GCST90132314](https://www.ebi.ac.uk/gwas/studies/GCST90132314)
- Other measuring methods: Sun et al. 2023, Nature, [doi 10.1038/s41586-023-06592-6](https://doi.org/10.1038/s41586-023-06592-6); Pott et al. 2022, Human Molecular Genetics, [doi 10.1093/hmg/ddab279](https://doi.org/10.1093/hmg/ddab279)
- Published estimates: Schmidt et al. 2019, [doi 10.1186/s12872-019-1187-z](https://doi.org/10.1186/s12872-019-1187-z); Ference et al. 2016, [PubMed 27959767](https://pubmed.ncbi.nlm.nih.gov/27959767/); Lotta et al. 2016, [PubMed 27701660](https://pubmed.ncbi.nlm.nih.gov/27701660/)
- Drug trial: Sabatine et al. 2017 (FOURIER), [PubMed 28304224](https://pubmed.ncbi.nlm.nih.gov/28304224/)
- Size of 1 SD of LDL: Richardson et al. 2020, PLOS Medicine, [doi 10.1371/journal.pmed.1003062](https://doi.org/10.1371/journal.pmed.1003062)

## Licence

The code is under the MIT licence, see `LICENSE`. The data belong to their providers and are not part of this repository.

## AI help

Code written with AI coding assistants. I designed the analysis, reviewed and tested every step, and can explain each line.
