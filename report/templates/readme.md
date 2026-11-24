<!-- Made by src/make_report.py from report/templates/readme.md and the tables in results/tables. Do not edit by hand. -->

# PCSK9 as a positive control: the genetic evidence, re-derived from deCODE's public pQTL data

**Question.** Does deCODE's public protein data, on its own, recover the genetic case for blocking {gene}?

**Answer.** Yes, in direction and in rough size. {result_sentence}

{gene} is a protein in blood that raises LDL cholesterol. A drug that blocks it, evolocumab, is on the market, and a large trial has shown what blocking it does. That makes {gene} a positive control: the right answer is known in advance, so a method can be tested on it. This repository is such a test. It reproduces published results and contains no new finding.

The two-page report is in [report/report.md](report/report.md).

![Forest plot: our genetic estimate next to published studies and drug trials](results/figures/fig4_forest.png)

## Target card

{target_card}

All effects are per copy of the {allele} allele of {rsid}. Positions are {build_pcsk9} in deCODE's files and {build_ldl} in the LDL and coronary disease files.

## How to run it

```bash
git clone {clone_address}
cd pqtl-target-check
pip install -r requirements.txt
# put the raw files listed in data/MANIFEST.md into data/raw
make all
```

`make all` runs steps 1 to 9, then the tests, then writes `VERIFICATION.md`, this file and the report (the last step needs `pandoc`). It stops at the first check that fails. On a desktop PC it takes about four minutes and needs about 8 GB of memory and 15 GB of disk. `make test` runs the tests alone.

## Data

**No data is included in this repository.** The analysis needs these public files in `data/raw`. Their sizes and SHA-256 checksums are in [data/MANIFEST.md](data/MANIFEST.md).

{data_table}

deCODE's files are downloaded through a form on its website. Its terms allow use for scientific purposes only and forbid redistributing the downloaded files. This repository contains none of them, only results derived from them. The one larger cut-out the pipeline makes (the significant rows with their loci) stays in `data/`, which is not published.

## Checks

{plan_passed} of the {plan_total} checks that were fixed before the analysis pass; {plan_not_done_text}. Each line compares a value from this analysis with a source outside it. "The plan" in these files is the project plan, written before the analysis started; it is not part of this repository. Details, and everything that could not be confirmed, are in [VERIFICATION.md](VERIFICATION.md).

{verification_table}

Behind these stand {pipeline_checks} checks that the pipeline makes while it runs, and {tests} tests with hand-checked answers. Problems met on the way, and how each was found, are in [NOTES.md](NOTES.md).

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

Ubuntu 26.04 under WSL 2 on Windows 11, Python 3.12. Package versions are pinned in `requirements.txt`. The test badge of an automatic run on GitHub will be added here.

## Limits

1. One variant: the main assumption of Mendelian randomization cannot be tested.
2. A missense variant, which could change how the measuring reagent binds (the paper's Supplementary Note describes this risk). Three measuring methods agree in direction, and the main result is scaled by LDL.
3. Loci are grouped by distance. Without the correlations between variants in Icelanders there is no conditional analysis and no fine-mapping.
4. Some people are in more than one data set, so the confidence interval is somewhat too narrow.
5. The protein data are Icelandic, the outcome data mostly other Europeans.
6. Protein and LDL effects are in SD. The size of 1 SD of LDL in mmol/L is an assumption; with the sizes tried the main odds ratio is {sens_min} to {sens_max}.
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

{licence_text}

## AI help

{ai_statement}
