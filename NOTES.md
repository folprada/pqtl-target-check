# NOTES

Problems and surprises met during the project, and how each one was found.
Newest step last.

"The plan" and "the guide" both mean the project plan. It was written before
the analysis started and is not part of this repository.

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

## Step 2, convert to Parquet (16 Nov 2026)

17. **The failed row count of item 10 is explained.** Found by
    `src/02b_row_count_diagnosis.py`, which counts how the variant names of the
    three deCODE tables overlap (`results/tables/step2_row_count_diagnosis.csv`).
    3,697,889 rows of the protein file are on deCODE's excluded list. Without
    them 27,133,666 rows remain, which is 0.24% below the paper's rounded
    "27.2 million". So the guide compared the wrong thing: the raw file holds
    the excluded variants, the paper's number does not. The Step 1 check is
    still recorded as FAIL. The right check (rows after exclusion) belongs in
    Step 3.
18. **One variant is listed twice.** `chr9:67179691:A:G` has two identical rows
    in the protein file and two in the excluded list. Found by comparing the
    number of rows with the number of different names. It is on the excluded
    list, so it disappears in Step 3, where "no name appears twice" is checked.
19. **One row of the protein file is in neither deCODE list:**
    `chr18:19870993:C:G`. It is not excluded, and the annotation file has no
    effect allele frequency for it. Step 3 must keep it visible in its log.
20. **The three deCODE tables do not cover exactly the same variants.** 45,063
    variants of the annotation file are not in the PCSK9 file (mostly on
    chromosomes 16 and 9), and 27,321 entries of the excluded list are not in
    it either. Reason not known.
21. **DuckDB changes two kinds of values without a word.** Converting the text
    `7977.5` to a whole number gives 7978, and converting `5.18e-1390` to a
    decimal gives 0. Found by testing the installed DuckDB on a tiny made-up
    file before writing the conversion. The conversion now stops with an error
    in both cases, and two tests cover it. This mattered: the CAD column
    `cases` holds decimals in 126,290 rows, so it is stored as a decimal, and
    the LDL columns `pvalue` (974 rows) and `pvalue_GC` (680 rows) underflow,
    so they are stored as text.
22. **DuckDB 2.0 behaves differently from older versions in Python.** A query
    result no longer has `fetchone()`. Found by the same test. All scripts use
    `con.execute(...).fetchall()`.
23. **The column `rsids` of the protein file can hold several rsIDs separated
    by commas** (1,143,838 rows, for example `rs1000003127,rs756643414`).
    Searching it with "equals rs..." would miss such rows.
24. **Chromosome X exists only in the deCODE files.** The LDL and CAD files
    hold chromosomes 1 to 22. The excluded list has no X either. The LDL file
    also contains copy-number variants with alleles written like `<CN0>`.
25. **`make all` stops in Step 1** as long as the row-count check of item 10
    is recorded there as FAIL. How to record it was still to be decided.

## The row count, investigated (18 Nov 2026)

The question: could we have messed something up, is the file correct, and what
would deCODE do? What was checked, and what came out:

26. **The protein file is intact and is the file deCODE made.**
    - It is one single gzip stream, created on 10 Aug 2021, and it passes the
      gzip test, which compares a checksum over the whole content. So every
      row we read is a row deCODE wrote. A damaged download cannot produce a
      valid file with rows missing in the middle.
    - The rows are in order (chromosomes chr1, chr10, ... chrX; positions never
      go down) and the last row is at the end of chromosome X.
    - The paper's own table (Supplementary Table 2) lists rs11591147 for PCSK9
      with alleles T/G, MAF 1.21%, beta -0.89, -log10 p 116.4. Our file's row
      says T/G, 0.01208, -0.8924, 116.39957.
    - deCODE's readme says it in words: the summary statistics files contain
      variants that "should be excluded", listed in the excluded file, and the
      annotation file "does not include these variants". The annotation file
      has 27,178,728 rows, which is the paper's "27.2 million".
    - An independent pipeline (Open Targets) reads the same files; its public
      description drops rows with a missing beta, SE or p-value and does not
      mention the excluded list.
    Conclusion: 30,831,555 rows is how the file is published. The guide's
    check compared a raw file with a number counted after exclusion. Step 1
    now reports the raw count as information, and Step 3 makes the check after
    exclusion: 27,133,666 rows against 27.2 million, PASS.
27. **The protein file has three holes.** Found while answering item 26, by
    asking where the listed variants sit that the file lacks
    (`results/tables/step2_missing_regions.csv`). 72,384 variants that deCODE
    lists (annotation file or excluded list) are not in the PCSK9 file, and
    66,618 of them lie in three places: chromosome 1 from 143.18 to 143.96 Mb,
    chromosome 9 from 60.5 to 63.9 Mb, chromosome 16 from 46.4 to 49.35 Mb.
    Each hole begins exactly where the variants start again after the large
    empty stretch around the centromere, on the three chromosomes where that
    stretch is longest. Because of item 26 this is not a download error. The
    cause is not known, and with one protein file we cannot tell whether every
    protein file has the same holes (to check in Step 10 with a second protein).
    Effect on this project: none of the 15 PCSK9 associations in the paper's
    table lies in a hole, and within 1 Mb of rs11591147 only 3 of 21,881 listed
    variants are absent. Must be stated in the report's limits.
28. **An outside server was down and stopped the pipeline.** On 18 Nov the
    Ensembl server for GRCh38 did not answer and `make all` failed in step 1b.
    Found in the error message (time-out) and confirmed with a direct request.
    The lookup script now uses its saved answer (with date and web address)
    and asks Ensembl again only with `--refresh`.
29. **Parquet file sizes change a little from run to run**, because DuckDB
    writes with several processor cores at once. Found with `git diff` after a
    second run. Sizes and timings are now printed, not saved, so the saved
    tables come out the same on every run.

## Step 3, quality control (18 Nov 2026)

30. **Our p-values reproduce deCODE's exactly.** -log10 p computed from Beta
    and SE has correlation 1.000000 with the file's column, the largest
    difference is 0.0079, and all 27,133,666 rows agree within 0.01. So the
    file's p-value is the plain two-sided normal p-value of Beta / SE. The
    constant factor that the plan warned about does not show. If deCODE
    adjusted its statistics for relatedness, the adjustment is already inside
    SE and cannot be seen from the file. To look up in the paper's Methods.
31. **The two deCODE files agree on every variant.** For all 27,133,665 rows
    with a match, the annotation file names the same effect allele as the
    protein file, and the smaller of (f, 1 - f) equals ImpMAF (largest
    difference 0.00001, the last printed digit).
32. **The paper's full text could not be read** (the article is not open
    access). The Methods questions stay open: definition of cis, adjustment
    of the statistics, variant filters.
33. **Supplementary Table 2 lists 15 associations for PCSK9** (8 cis, 7 trans)
    and gives beta and -log10 p twice, as "adj." and "unadj.". Their meaning
    must be read from the table before Step 6 compares numbers.

## Step 4, the genome-wide picture (18 Nov 2026)

34. **Lambda is slightly below 1, not above.** All variants 0.9865; common
    1.0108, low 0.9766, rare 0.9760 (`results/tables/lambda.csv`). The check
    (all variants between 0.98 and 1.10) passes. The low and rare classes on
    their own lie just under 0.98. A value under 1 means the test statistics
    of the bulk are a little smaller than pure chance would give, so the file
    is slightly cautious, not inflated. A possible reason is that deCODE
    divided its statistics by a correction factor for relatedness. That would
    fit item 30 (the correction would sit inside SE). Not confirmed: the
    paper's Methods must be read for it.
35. **The two rarer classes were not part of the check.** The range 0.98 to
    1.10 was fixed for all variants before lambda was computed. The per-class
    values are reported as information, and two of them are outside that
    range by about 0.004. Stated here so that it is not hidden.
36. **The strongest variant in the whole file is rs11591147 itself**
    (-log10 p 116.4). 743 variants pass the significance line, on six
    chromosomes: 1, 2, 8, 10, 11 and 19. These are the same six chromosomes
    on which the paper lists PCSK9 associations (formal comparison: Step 6).
37. **On chromosome 1 the significant variants spread over 9 Mb** (51.5 to
    60.6 Mb), far wider than the 1 Mb on each side of the gene. Grouping by
    distance in Step 5 will therefore cut this one region into several
    "loci". The paper's own table also calls a variant 1.17 Mb from the gene
    start "cis", so its rule cannot be simply "within 1 Mb". To be settled
    in Step 5 with the paper's Methods.
38. **A rare variant reaches -log10 p 99.7** (QQ plot, class "rare"). It sits
    in the chromosome 1 tower. To look at in Step 7.
39. **No tool was available to test the figure colours for colour-blind
    readers** (the test script needs the program `node`, which is not
    installed). Step 4 uses a single blue in two shades, so no two colours
    have to be told apart. To revisit for the forest plot of Step 9.

## Step 5, find the signals (18 Nov 2026)

40. **Ensembl's server for GRCh38 was still unreachable**, so the gene
    look-ups use the web service of the UCSC Genome Browser instead. It serves
    GENCODE (version 50), which is the gene catalogue Ensembl publishes, so
    the gene positions are the same data by another door. The plan names
    Ensembl; this is a deviation and is stated in `src/genes.py`. Answers are
    saved in `results/tables/step5_gene_position.csv` and
    `step5_nearest_genes.csv` and reused.
41. **Grouping by distance gives 15 loci, the paper lists 15 associations,
    and they are not the same 15.** Ours: 1 cis locus (lead rs11591147), 8
    loci on other chromosomes, and 6 more on chromosome 1 that the 1 Mb rule
    labels "trans". The paper: 8 signals inside one cis region and 7 trans
    loci. All 8 lead positions we share with the paper are identical (the
    cis lead and the 7 trans leads). Formal comparison: Step 6.
42. **Six "trans" loci on chromosome 1 are probably not separate signals.**
    Their lead variants sit 1.1 to 5.5 Mb from the gene start (both sides),
    all are rare (frequency 0.03% to 1%) and have large effects (0.7 to 1.7
    SD). The likely reading: rare variants on the same long inherited stretch
    of DNA as a PCSK9 variant, so they copy its signal from far away. This
    cannot be proven here, because the correlations between variants in
    Icelanders are not public. The paper, which had them, reports no such
    locus. This is the weakness of grouping by distance that the plan
    predicted, and it must be stated in the report.
43. **One locus of ours is not in the paper's list:** chr19:10,968,159
    (rs756497099, frequency 0.02%, effect +1.81 SD), inside SMARCA4 and next
    to LDLR. It lies 2.06 Mb from the paper's lead at chr19:13,024,346
    (rs755007935, frequency 0.03%, effect +1.88 SD). Two rare variants with
    nearly the same effect, 2 Mb apart: the same reading as item 42 applies.
44. **The plan's description of Supplementary Table 10 does not fit the
    table.** The guide calls it the list of non-specific loci. The table
    holds 595 different variants in pairs, and for each the number of proteins
    it is associated with, from 1 to 2,028. Being in the table does not mean
    "non-specific". `loci.csv` therefore records which table-10 variants lie
    within 1 Mb of each lead and their protein counts: GCKR region 165
    proteins, JMJD1C region 98, TRIB1 region 26, FADS region 19. The first
    two are clearly non-specific.
45. **A gene without a name came out as "nearest gene"** (ENSG00000284686 for
    locus 3). Found by reading the first version of `loci.csv`. Genes without
    an official name are now skipped; the nearest named gene is PLPP3, which
    the paper also lists for that region.
46. **rs58255540 does not pass the significance line in our file**
    (-log10 p 6.78). It is one of the four variants the independent study
    names. The paper lists it as a cis signal only after adjusting for the
    other signals (its table gives 10.52 adjusted, 6.94 unadjusted). The other
    three (rs11591147, rs472495, rs505151) are significant and lie in locus 1.
47. **The lead variant of locus 2 is written `chr1:53805966:C:C`** in the
    protein file: effect allele and other allele are both C. This is the
    error deCODE's readme describes for variants with more than two alleles.
    The annotation file has the corrected other allele `!`, and `loci.csv`
    uses that.

## Step 6, check against three outside sources (18 Nov 2026)

48. **Every one of the paper's 15 associations for PCSK9 is in our file with
    the same numbers.** Same sign for the same allele in 15 of 15, beta within
    0.02 in 15 of 15, -log10 p within 5% in 15 of 15, MAF within 0.02
    percentage points in 15 of 15 (`results/tables/step6_paper_comparison.csv`).
    The largest difference in -log10 p is for rs58255540: 6.78 against the
    paper's 6.94, which is 2.3%. The paper's 7 trans lead variants are all
    lead variants of our loci.
49. **The paper gives two versions of each number, "adj." and "unadj.".** Our
    values are closer to "unadj." in 15 of 15 rows, so that is the version
    that matches the public file. "adj." is presumably the value after
    adjusting for the other signals of the region. The Methods must confirm
    the wording.
50. **The tolerances were not set blind.** Two of the 15 rows had been seen
    before the tolerances (0.02 for beta, 5% for -log10 p) were written into
    config.yaml: rs11591147 and rs58255540. Stated so that the check is not
    oversold.
51. **Both outside numbers of the plan were confirmed at their sources.**
    UK Biobank (antibodies, Olink): T allele of rs11591147, beta -1.15328,
    SE 0.0277856, -log10 p 375.816, frequency 0.0176885, N 34,090. Pott 2022
    (Hum Mol Genet, Table 1): T allele, beta -0.293, frequency 0.014. The
    guide called the second study "ordinary immunoassays"; in fact one of its
    five cohorts used Olink, and its beta is on the log scale, not in SD. Only
    the direction is compared. The PMC page of that paper does not open for
    scripts; the text was read from the copy at escholarship.org.
52. **Three measuring methods agree on the direction.** T allele of
    rs11591147: -0.89 SD with aptamers (deCODE), -1.15 SD with antibodies
    (UK Biobank), -0.29 on the log scale with mostly lab immunoassays (Pott).
    This is the answer to the worry that R46L only changes how well the
    aptamer binds (an epitope effect).
53. **A matching bug, caught by an empty result.** The first run said two of
    Pott's variants were "not found" in our file. They are there: deCODE
    writes rs58542926 as `TGGAGC.../CGGAGC...` (a long tail shared by both
    alleles) where Pott writes T/C, and rs71180459 as `TGGG/TGGGG` where Pott
    writes T/TG. Found by searching the file for the rsID directly. Fixed by
    bringing a pair of alleles to its shortest form before comparing
    (`trim_shared_letters`, with tests). Lesson for Step 8: compare alleles
    only after writing them the same way.
54. **Pott's loci in our file.** Of Pott's six lead variants, three pass our
    significance line and all three have the same direction: rs11591147 and
    rs2495477 at PCSK9, and rs58542926 at TM6SF2 (in our locus 9). Two more
    have the same direction but do not pass the line (rs11206510 at PCSK9,
    -log10 p 6.24; rs673548 at APOB, 6.92; our APOB locus has another lead).
    One is not seen at all in our file: rs71180459 at 19q13.41 (-log10 p 0.31,
    opposite sign). Reported as information, not hidden.
55. **Our seven loci that the paper does not list** stay unexplained in the
    strict sense. `step6_our_loci_vs_paper.csv` gives a likely explanation for
    each, but the proof would need the correlations between variants in
    Icelanders. One detail: our locus 3 is led by rs547260049 with -log10 p
    67.5, far stronger than the paper's signal in the same window
    (rs768190892, 13.4), yet the paper does not list it. A variant that strong
    disappears only if another one explains it, which fits the reading that
    it travels with R46L (both have a frequency near 1%).

## Step 7, the cis region (18 Nov 2026)

56. **The guide's question for this step was already answered.** The plan
    asks "is the lead variant R46L, and if not, are they one signal or two?".
    The lead variant is R46L itself (rs11591147). The question about
    correlation was therefore moved to the other signals of the region.
57. **Ensembl confirms what R46L does.** Variant Effect Predictor: allele T of
    rs11591147 is a missense variant of PCSK9 that changes amino acid 46 from
    R (arginine) to L (leucine), in both transcripts that carry a protein
    change. The same variant has a third allele, A, which would change R to H;
    it does not occur in our files (item 13).
58. **The public correlation data answered for 2 of 13 pairs only.** Ensembl
    (1000 Genomes Project) returned r2 with R46L for rs472495 (0.05) and for
    rs547260049, the lead of our locus 3 (0.12), both in Finnish samples only.
    For the other pairs it returned nothing. The service does not say why:
    either the variant is too rare in the 2,504 people of that project, or
    the value is below what the service reports. Two variants have no rsID and
    cannot be asked at all. So this look-up cannot settle which of our extra
    chromosome 1 loci are copies of the R46L signal. The honest sentence is:
    the paper's conditional analysis is the evidence for several signals, and
    our data cannot add to it.
59. **The r2 of 0.12 for locus 3 fits neither of the guide's readings**
    (0.8 or more: same signal; under 0.1: separate). It comes from 99 Finns
    and a variant with about 1% frequency, so it rests on a handful of
    carriers. Recorded as "unclear". The second measure the service returns,
    D', is 1.00 for this pair (and for rs472495). D' of 1 means that one of
    the four possible combinations of the two alleles was not seen at all,
    which is what you expect if the rare allele of rs547260049 travels on
    DNA that also carries R46L, 1.1 Mb away. It supports the reading of item
    42 but does not prove it: with so few carriers a combination can be
    missing by chance.
60. **Ensembl's service was unreliable all day.** The GRCh38 address never
    answered; the GRCh37 address answered slowly and with errors in between.
    Found from the error codes (503, 500, time-outs). The helper in
    `src/ensembl.py` tries each question up to 8 times, and answers are saved.
    Both questions asked here (protein change, correlation) do not depend on
    the genome build, so using the GRCh37 address is safe. VEP's GRCh37
    position (1:55,505,647) equals the one step 1 saved, which is one more
    consistency check.
61. **A better correlation look-up exists but needs an account.** LDlink
    (US National Institutes of Health), named in the plan, reports small r2
    values too and has a European panel. Its web service needs a personal
    token, which has to be requested with an e-mail address. Not done.

## Step 8, the same variant in the cholesterol and heart-disease files (18 Nov 2026)

62. **No effect had to be flipped.** All three files count the T allele of
    rs11591147 (the CAD file writes it in lower case). The code established
    this itself, by comparing each file's alleles with the wanted allele.
    Frequency of T: 1.21% (deCODE), 1.63% (LDL file), 1.54% (CAD file).
63. **The "UCL study" of the plan is Schmidt et al. 2019** (BMC
    Cardiovascular Disorders 19:240); the guide named it after the file name
    of its PDF. Its numbers were confirmed at the source: LDL -0.34 mmol/L
    per allele of rs11591147 (95% CI -0.36 to -0.32), and an odds ratio for
    heart attack of 0.53 (0.42 to 0.68) per 1 mmol/L lower LDL from a score of
    four PCSK9 variants. The same paper quotes two results that matter for
    Step 9: 0.44 (0.31 to 0.64) from Ference, which confirms the guide's own
    conversion, and 0.60 (0.48 to 0.75) from Lotta, which used rs11591147
    alone. That last one is the closest published match to what Step 9 does.
64. **The unit of the LDL effect is not stated where it should be.** The
    GLGC readme lists the column but not its unit. The file name says "INV",
    and the paper's main text mentions inverse-normal transformation for
    related analyses, so the effect is taken as SD of LDL per allele. The
    paper's Supplementary Methods were not read. Step 9 converts SD to mmol/L
    with an assumed factor and must say so.
65. **The CAD row for this variant comes from the "Exome" meta-analysis**
    (993,122 people, 137,383 cases). deCODE is one of the studies in it (CAD
    readme), so the protein data and the CAD data share people. To state in
    the report's limits.
66. **Two more consistency checks passed on the way.** The CAD file's
    `odds_ratio` equals exp(beta) (0.77776). And -log10 p recomputed from beta
    and SE agrees with each file's own value: 116.40, 1389.29 and 27.88. So
    in the LDL and CAD files too, the p-value is the plain two-sided normal
    p-value of beta / SE.
67. **The LDL file has 47,006,483 rows; the paper's Table 1 says "47 million"
    variants for the European analysis.** A completeness check that Step 1
    could not make, because the number was not known then.
68. **Two publishers' pages do not open for scripts** (a robot check at PMC,
    a login page at Nature). The three papers were read from copies at
    escholarship.org, discovery.ucl.ac.uk and handls.nih.gov, whose text was
    extracted with a small Python package (pypdf) installed in a throw-away
    environment outside the project. It is not a requirement of the project.

## Step 9, the MR estimate (18 Nov 2026)

69. **The main result.** Per 1 mmol/L lower LDL cholesterol reached through
    PCSK9, the odds ratio of coronary artery disease is 0.51 (95% CI 0.46 to
    0.58), from the single variant rs11591147. In the unit of the LDL file it
    is 0.56 (0.51 to 0.62) per 1 SD lower LDL. Published genetic studies give
    0.44, 0.53 and 0.60 per 1 mmol/L; our interval lies inside that range.
    Both F-statistics are far above 10 (529 for PCSK9, 6,389 for LDL).
70. **The size of 1 SD of LDL in mmol/L is an assumption, and it moves the
    result.** With 0.87 mmol/L (the SD of LDL in UK Biobank, Richardson 2020)
    the odds ratio is 0.51; with 1.0 it is 0.56; with 0.78 it is 0.48. The
    value 0.78 comes from this variant itself: a published study measured its
    effect on LDL as -0.34 mmol/L per allele (Schmidt 2019), and the LDL file
    gives -0.434 SD, so 1 SD stands for 0.78 mmol/L as far as this variant
    goes. All three stay within the guide's 0.4 to 0.6. The main result uses
    0.87 because the plan fixed it before any estimate was made.
71. **The guide's sentence says published studies give "0.44 to 0.53".** With
    the study found in Step 8 that used rs11591147 alone (Lotta 2016, 0.60)
    the range is 0.44 to 0.60. The filled-in sentence uses the wider range.
72. **One number of the FOURIER conversion could not be confirmed.** The
    guide converts the trial's hazard ratio 0.85 with an LDL reduction of
    56 mg/dL. The trial's abstract confirms the hazard ratio, the 59% and
    the medians (92 to 30 mg/dL, a difference of 62), but not the 56, and the
    full text is behind a login. With 62 instead of 56 the result per
    1 mmol/L is 0.90 instead of 0.89. A pooled estimate of PCSK9 inhibitor
    trials printed in Schmidt 2019 is also 0.90, so the comparison does not
    depend on this number.
73. **The rows of the forest plot are not like for like.** Ours is coronary
    artery disease; Lotta is coronary artery disease; Schmidt is heart
    attack; Ference is a set of cardiovascular events; FOURIER is a hazard
    ratio for a combined end point in patients who already had the disease.
    The plot says so in each row's label.
74. **Why the estimate per SD of PCSK9 is the weaker one.** Per 1 SD lower
    measured PCSK9 the odds ratio is 0.75. But "1 SD of PCSK9" depends on the
    measuring method: the same allele is -0.89 SD with aptamers and -1.15 SD
    with antibodies (Step 6). Scaling by LDL avoids that, which is the
    guide's reason for making ratio 3 the main result.
75. **What the confidence interval leaves out.** The standard error treats
    the LDL estimate and the CAD estimate as coming from different people.
    They do not fully: UK Biobank is in both, and deCODE is inside the CAD
    meta-analysis (items 8 and 65). The interval also contains no uncertainty
    about the SD to mmol/L conversion.
76. **One variant means no test of the main MR assumption.** That the allele
    affects heart disease only through PCSK9 and LDL cannot be tested with a
    single instrument; the usual tests need many. For a variant that changes
    the protein itself the assumption is reasonable, and that is all that
    can be said.
77. **All of the guide's own conversions were reproduced in code**: Ference
    0.81 per 10 mg/dL gives 0.44 (0.31 to 0.64) per 1 mmol/L, which is also
    what Schmidt 2019 prints; FOURIER gives 0.89; Schmidt per allele 0.81.

## Second review, and VERIFICATION.md (18 Nov 2026)

78. **How the second review was done.** The plan asks for a second review
    that starts fresh. It began from the code, `config.yaml`, the tests and
    the result tables alone, with read-only access to the data and without
    these notes, the plan or the git history, so that it would not simply
    repeat the explanations given here. Its task: look for a flipped effect
    allele, mixed genome builds and mixed units, then for anything else that
    makes a number wrong or a check worthless, and recompute the main numbers
    with fresh code. No file was changed during the review. Each finding
    below was afterwards checked against the data or the code before it was
    written here. Limit: it is a check for mistakes in the code and the
    numbers, not an expert's judgement of the method.
79. **None of the three classic errors was found.** The evidence gathered:
    - Effect allele: the raw rows of all three files count T (frequency 1.2%
      to 1.6%). It also tested the meaning of the allele columns on variants
      whose direction is well known (for example rs7412 and rs429358 in APOE,
      rs10455872 in LPA): all had the known direction in the LDL and CAD
      files.
    - Genome build: each file is asked at the position of its own build; at
      the position of the other build the LDL and CAD files hold an unrelated
      variant. The gene coordinates are GRCh38, like deCODE's positions.
    - Units: the CAD beta equals ln(odds_ratio) across chromosome 1; the LDL
      and protein betas behave like SD units (SE times the square root of
      2Nf(1-f) is about 1.1); -log10 p from z matches all three files.
    - Its own recomputation of every number in `harmonised_effects.csv`,
      `mr_results.csv` and `step9_comparison.csv` agrees with the tables, and
      so do its own counts of QC rows, lambda, the 743 significant rows, the
      15 loci and the 15 rows compared with the paper. It re-read the
      published values in `config.yaml` at PubMed and PMC and found them as
      typed.
80. **Finding 1: the lead variant of locus 2 is the twin of a variant that
    deCODE excludes.** The protein file has two rows at chr1:53,805,966:
    `A:C` (rs995135773, beta -0.9069) and `C:C` (beta +0.9069), with the same
    SE, N and p-value. They are one test written twice: once for the rare
    allele A, once for "C against everything else". deCODE's excluded list
    names the `A:C` row. Its annotation file keeps the `C:C` row. Our QC
    removes by variant name, as the readme says, so the twin stays and, with
    -log10 p 75.2, leads locus 2. Checked in `pcsk9_raw`, `annotation_raw`,
    `excluded_raw` and `pcsk9_qc`: confirmed. It is the only significant row
    of this kind. Whether deCODE meant to exclude the twin too is not known;
    the paper lists no signal there. Without that row, locus 2 would be led
    by rs779177629 (-log10 p 9.05, a number from the review). The MR result is
    not affected. Done on 20 Nov (item 92): the row is kept, because deCODE's
    own list keeps it, and `loci.csv` flags it.
81. **Finding 2: "27,133,666 variants" and "743 significant variants" are
    rows, and some rows repeat another row.** At places where deCODE records
    more than two alleles, the row for the reference allele can be the mirror
    of the row for the other allele (opposite beta, same SE and N). The
    review counted 368,763 such rows in the QC file and 13 among the 743
    significant rows; a looser query of ours (opposite beta, same SE and N,
    p-value allowed to differ in the last digits) finds 17 pairs among the
    significant rows. So "the same test" has no sharp definition: with a very
    rare third allele the two rows are nearly, not exactly, mirrors. The
    paper's "27.2 million" counts these rows too (it equals the number of
    rows of the annotation file), so our row count check stands. Lambda
    barely moves without them (0.9853 against 0.9865, a number from the review).
    Done on 20 Nov (item 92): steps 3, 5 and 7 report rows and different
    positions side by side.
82. **Finding 3: `loci.csv` labels six chromosome 1 loci "trans" without a
    warning.** This is items 42 and 55 again; the review was done without
    these notes. The warning is in `step6_our_loci_vs_paper.csv` and in these notes
    but not in the main table. New detail from the review: our loci 5 and 7
    on chromosome 19 lie on both sides of the LDLR gene (item 43 said "next
    to LDLR"), and for locus 2 the numbers fit a copy of the R46L signal
    (expected beta about -0.89 if its rare allele always travels with R46L,
    observed -0.907). Done on 20 Nov (item 92): such loci are now labelled
    "trans (same chromosome)".
83. **Finding 4: the check "our -log10 p against the file's" could not
    notice a wrong unit.** It judges the correlation only (as the plan words
    it), and correlation ignores scale: a natural logarithm in place of log10
    would still give 1.0. The values are right: the largest difference over
    all rows is 0.0079 (`step3_pvalue_comparison.csv`), but no check judged
    it. Done on 20 Nov (item 92): step 3 has a second, judged row on the
    largest difference.
84. **Finding 5: six of the 72 checks cannot fail.** Step 4: lambda in
    Python against lambda in SQL (same z, same constant); the three frequency
    classes hold every variant (the classification has an "else"); every
    significant variant is drawn (everything above 3 is drawn). Step 5: every
    significant variant in exactly one locus, and no two leads within the
    window (both follow from the grouping rule, which the tests cover). Step
    8: the variant is found in all three files (the script stops earlier if
    not). They are safeguards against a later change of the code, not
    evidence. Done on 20 Nov (item 92): these six rows now carry the result
    SAFEGUARD and are not counted as checks.
85. **Finding 6: the tolerances of step 6 allow more than rounding.** Four
    of the paper's 15 rows differ from our file by clearly more than the last
    printed digit: rs58255540 (beta -0.1442 against -0.15; -log10 p 6.78
    against 6.94), chr1:55056870 (22.21 against 22.03), rs150641967 (12.31
    against 12.26), rs4665972 (8.98 against 9.05). A few more differ by one
    unit in the last digit (for example 18.41 against 18.42). All are in
    `step6_paper_comparison.csv`; item 50 already says the tolerances were
    not set blind. No number of ours is wrong, but "agrees with the paper"
    needs this qualification. Why the four differ is not known (possibly the
    paper's table was made from a slightly different run than the public
    file). Done on 20 Nov (item 92): step 6 has an information row, made by
    code, that counts the rows equal after rounding and names the others.
86. **Finding 7: labels in the comparison of step 9.** The FOURIER value is
    a hazard ratio but sits in a column called `odds_ratio` and on an axis
    called "Odds ratio" (the row's own text says hazard ratio). Also noted in
    the review, all known (items 70, 73, 74, 75): the outcomes differ
    between rows; the interval of 0.51 treats 1 SD = 0.87 mmol/L as exact,
    while the three assumed sizes span 0.48 to 0.56; with 0.87 the variant's
    LDL effect would be -0.377 mmol/L, outside the published -0.36 to -0.32,
    which is why the size implied by the variant (0.78) is shown too.
    Done on 20 Nov (item 92): the column is now `ratio`, with a column
    `measure` beside it, and the axis and the sentence name the hazard ratio.
87. **Finding 8: two details of the step 7 sentence.** "529 DNA letters
    after its start" uses the earliest start of any transcript in GENCODE
    V50 (55,039,445). The paper's own table gives a start of 55,039,475
    (distance 499), already an information row of step 6. And the sentence
    prints `ImpMAF` as "frequency of the allele", which is right only because
    T is the rarer allele. Done on 20 Nov (item 92): the sentence names the
    gene catalogue and prints `effectAlleleFreq`.
88. **Finding 9: the information row of step 8 about shared people names
    deCODE only.** UK Biobank is in both the LDL and the CAD data (item 75).
    The review estimated that this barely moves the standard error.
    Done on 20 Nov (item 92): step 8 has an information row on it, with the
    source (item 94).
89. **What the review did not cover** (its own list): the UK Biobank row
    in `config.yaml` at its source; FOURIER's 56 mg/dL; Lotta's 0.60 at its
    own source (seen only as quoted by Schmidt 2019); the GLGC sample size;
    most of the step 2 tables; figures 1 and 2. The pipeline was not run
    during the review, on purpose.
90. **VERIFICATION.md is written by code.** `src/make_verification.py` reads
    the check tables and, for each of the guide's fourteen checks, the rows
    that `config.yaml` names (`verification_document`). It stops if a named
    row is missing, runs the tests, and writes the file. Result: 13 of 14
    pass; check 14 (tests on GitHub) is not done because no repository
    exists. Three of the fourteen are not made as the plan words them, and
    the file says so: check 1 is made after removing the excluded variants
    (item 26), check 2 asks Ensembl instead of a UK Biobank record, checks 10
    and 11 judge the direction only.
91. **Public files cited a private one.** The check tables, `config.yaml`
    and the scripts named the plan by its file name in many places, and that
    file is kept out of the repository. Done on 24 Nov (item 107): every
    mention now reads "the plan".

## Fixes after the review (20 Nov 2026)

92. **All nine findings of the review were acted on.**
    None changed the main result or any number of step 8 or step 9.
    - New result kind SAFEGUARD (`src/checks.py`): a row in which the program
      tests its own bookkeeping. Six rows of steps 4, 5 and 8 carry it. They
      still stop the run if they break, but they are no longer counted as
      checks. The pipeline now makes 67 checks (was 72: six became
      safeguards, one was added), plus 6 safeguards and 19 information rows.
    - Step 3: a second judged row, "our -log10 p differs from the file's by
      no more than the limit in any row" (largest difference 0.0079, limit
      0.05). The limit was not set blind; `config.yaml` says how it was
      chosen: well below 0.30, the shift a one-sided p-value would cause, and
      above the 0.02 that rounding in the file can cause.
    - Step 5: `loci.csv` has the columns `n_significant_rows`,
      `n_significant_positions`, `lead_same_test_as_excluded_variant` and
      `lead_same_test_as_excluded_rsid`, and the label
      "trans (same chromosome)" for the six chromosome 1 loci beyond 1 Mb.
      The test for "same test, mirrored" is `is_same_test_mirrored` in
      `src/harmonise.py`, with tests on the two real rows.
    - Step 6: an information row counts the paper's rows that are equal to
      ours after rounding: beta 14 of 15; -log10 p 6 of 15 equal, 5 differ by
      one unit of the last digit, 4 by more.
    - Step 7: the sentence names the gene catalogue and the allele whose
      frequency it prints; the look-up of correlations uses the rsID of the
      twin for locus 2.
    - Step 8: two information rows on shared people; the first is read from
      the CAD readme by code.
    - Step 9: `step9_comparison.csv` has `ratio` and `measure` in place of
      `odds_ratio`; figure 4 and the sentence name the hazard ratio.
93. **"Variant" in our tables means a row of deCODE's file**: one allele
    tested at one position, which is also how deCODE's readme uses the word
    ("unique variant name"). The QC file has 27,133,666 rows at 23,733,445
    different positions; the 743 significant rows stand at 688 positions; in
    the cis region 311 rows stand at 295 positions. The paper's "27.2 million
    variants tested" is close to the number of rows, not of positions.
94. **The unit of the LDL effect is now confirmed** (it was open since item
    15). The Methods of Graham 2021 are readable in the open copy at PubMed
    Central (PMC8730582), fetched through the NCBI web service, which
    scripts can reach: "Residuals were generated separately in males and
    females adjusting for age, age2, principal components of ancestry [...].
    Inverse normalization was then done on the residual values." People on
    cholesterol-lowering medication had their LDL divided by 0.7 first. So
    the effect size is in SD of adjusted LDL. Two consequences: the SD of
    raw LDL in UK Biobank (0.87 mmol/L) is only a stand-in for the size of
    that SD, which stays an assumption (item 70); and the same Methods show
    that UK Biobank is part of the LDL data, and probably deCODE too ("deCode
    association software" is named among the programs the cohorts used).
    Both are now in an information row of step 8.
95. **Lotta 2016 could be read at its own source, and it holds a second
    published effect of this allele on LDL.** Open copy: PubMed Central
    PMC5386134. Its Table 2, row rs11591147 (chr1:55505647, GRCh37, T against
    G, frequency 0.02): LDL -0.497 mmol/L per allele (95% CI -0.532 to
    -0.462), odds ratio of coronary artery disease per allele 0.774 (0.692
    to 0.866). Dividing gives 0.60 (0.48 to 0.75) per 1 mmol/L, exactly what
    Schmidt 2019 quotes, so that comparison number is now confirmed at
    source. Two things follow that are NOT yet in the pipeline:
    - Per allele, Lotta's 0.774 is almost our 0.778. That is an outside
      number for the guide's check 11 ("odds ratio near 0.8"), which so far
      judges the direction only.
    - The two published effects on LDL differ: -0.34 mmol/L (Schmidt) and
      -0.497 mmol/L (Lotta). Set against our -0.434 SD they imply 1 SD =
      0.78 or 1.15 mmol/L. Step 9 shows only the first. With both, the
      assumed 0.87 lies between them, and the review's remark that 0.87
      gives an effect outside Schmidt's interval loses its edge.
    Proposed as a small addition to steps 8 and 9. Done on 21 Nov for
    the first point; the second point did not hold and was dropped (items 98
    and 99).
96. **The deCODE paper and the FOURIER paper have no open copy at PubMed
    Central** (asked NCBI by their PubMed numbers). Their full texts were not read.
97. **The twin of locus 2's lead variant has an rsID, so its correlation
    with R46L could be asked.** Ensembl returned no value in any 1000
    Genomes population for rs995135773, as for most rare variants here
    (`step7_ld_with_lead.csv`). The table no longer says "cannot be asked"
    for this row.

## Lotta's numbers, and the write-up (21 Nov 2026)

98. **Lotta 2016's own numbers are now used in two places.** Both were added when our results were already known, and
    `config.yaml` says so.
    - Step 8, a judged row: our odds ratio of coronary artery disease per T
      allele, 0.778, lies inside the 95% interval of Lotta's, 0.774 (0.692 to
      0.866). This gives the guide's check 11 ("odds ratio near 0.8") a
      judgement of size; before, only the direction was judged. It is a check
      for mistakes, not independent evidence: Lotta's coronary disease data
      (CARDIoGRAMplusC4D) also contribute to our CAD file.
    - Step 9, a judged row: dividing Lotta's two numbers gives 0.60 (0.48 to
      0.75) per 1 mmol/L, which is what Schmidt 2019 quotes. The comparison
      row for Lotta in figure 4 is therefore confirmed at its source.
99. **One part of the proposal did not hold, and was not done.** Item 95
    proposed to use Lotta's LDL effect, -0.497 "mmol/L" per allele, as a
    second way to give 1 SD of LDL a size. Before using it, its origin was
    checked: Lotta took it from the Global Lipids Genetics Consortium of
    2013, and that study analysed "inverse normal transformed trait values"
    (Willer et al. 2013, Methods, open copy PubMed Central PMC3838666), that
    is SD units. Lotta describes no conversion. So -0.497 is very probably
    an effect in SD, printed under a heading that says mmol/L, and Lotta's
    0.60 "per 1 mmol/L" is in fact per 1 SD with 1 SD read as 1 mmol/L. Its
    fair partner among our results is therefore 0.56 (1 SD = 1.0 mmol/L),
    not 0.51. Step 9 reports this in an information row. For the record:
    had the number been used as a size of 1 SD (1.15 mmol/L), our odds ratio
    would have been 0.603, a hair above the guide's band of 0.4 to 0.6.
    Lesson: a unit in a table heading is a claim to check, like any other.
    The two GLGC releases also differ for this variant: -0.497 SD in 2013
    (77,417 people) against -0.434 SD in 2021 (1,224,401 people).
100. **The write-up is made by code, like VERIFICATION.md.** The words are in
    three templates (`report/templates/`); `src/make_report.py` fills their
    gaps with values from `results/tables` and writes `README.md`,
    `report/report.md` and `report/target_card.md`. A gap without a value
    stops the run. `make report` then lets pandoc turn the report into one
    web page (`report/report.html`, not kept in git). `make all` ends with
    this step.
101. **The order of the report differs from the plan in one point.** The
    guide lists the forest plot and the target card last among the results.
    They now stand on page 1, right under the summary, because the guide
    also says a busy reader must get the result from the title, the first
    sentences and one figure. With the guide's order the report also did not
    fit on two pages at a readable figure size.
102. **The PDF.** `report/report.pdf` was printed from `report/report.html`
    with Chrome on the Windows side of this PC, run without a window
    (`chrome.exe --headless --print-to-pdf`), and its two pages were looked
    at as pictures. It is not rebuilt by `make all` (a PDF carries the time
    of printing, so it would differ on every run). It must be printed again
    after any change to the report: open `report/report.html` in a browser,
    print, "Save as PDF", A4, no headers and footers.
103. **Three lines of the write-up are the author's own statements**
    (`config.yaml`, section `report`): the address of the repository, the
    licence, and the sentence about AI help.
104. **The deCODE paper's Methods were not read.** The article has no open
    copy at PubMed Central (item 96), and the publisher's page asks for a
    login.

## Before the repository goes public (24 Nov 2026)

105. **deCODE's download terms, as shown on the download form.** Two
    matter here: "Usage of the downloaded data is for scientific purposes
    only" and "You will not redistribute the downloaded files". The
    repository holds none of the downloaded files. Reading of the terms
    (ours, not legal advice): results derived from the files, such as the 15
    lead variants, counts and figures, are not the files.
106. **One table was moved out of the public part all the same.**
    `step5_locus_members.csv` held the 743 significant rows of the protein
    file with their betas and p-values: the only table that was a plain
    cut-out of deCODE's data. It is now `data/interim/locus_members.csv`,
    which is never committed; only step 6 reads it, and `make all` rebuilds
    it. Because git keeps every earlier version, the table was also removed
    from the history before the first upload (a backup of the repository was
    made first, as a git bundle outside the project).
107. **Decisions of 24 Nov:** MIT licence for the code; public files say
    "the plan" where they named the private file; the sentence about AI help
    in the README is the author's own wording (`config.yaml`,
    `report.ai_statement`).
108. **Three of the paper's rules were read off its own table**, because the
    article is not open access (two public catalogues list no free copy, and
    the publisher's page asks for a login). Step 6 now tests each on all 28,191 rows of
    Supplementary Table 2 (`step6_paper_rules.csv`):
    - cis: "the region of the signal holds the start of the gene" gives the
      paper's label in 28,183 rows; "the variant lies within 1 Mb of the
      gene's start", our rule, in 28,062. So the paper labels by region. This
      explains the exception of item 37 (rs768190892, cis in the paper at
      1.17 Mb from the gene).
    - "adj.": equal to "unadj." in 12,554 of 14,310 rows that are the only
      signal of their region, different in 10,100 of 10,107 rows that are a
      second or later signal. So "adj." is the value after allowing for the
      other signals (conditional analysis). Why 1,756 lone signals also
      differ is not known; possibly signals of neighbouring regions count.
    - The paper's region for PCSK9 runs from its first signal minus 1 Mb to
      its last signal plus 1 Mb. Our loci 1 and 3 lie inside it.
    Still open: whether the paper's test statistics were adjusted (item 34).
    None of this is confirmed from the paper's text.
109. **The paper's free Supplementary Note names the risk of limit 2
    itself.** "A PAV can modify the protein structure and thereby alter the
    aptamer affinity, resulting in a measurement artefact", and a lower
    protein level with the alternative allele raises the likelihood of such
    an artefact. R46L is a protein-altering variant (PAV) with a lower level,
    so this applies to our variant. It is the reason for the comparison with
    two other measuring methods in step 6; the report's limit 2 now cites
    the note. The note does not hold the definitions of item 108.
110. **The repository is on GitHub, and check 14 is now a real check.** After
    the first upload GitHub ran the tests on its own Linux machine and they
    passed (run 1). `src/fetch_github_tests.py` asks GitHub for the newest
    finished run and saves the answer as `results/tables/github_tests.csv`;
    `VERIFICATION.md` reads check 14 from that table, so 14 of 14 checks
    pass. The table names the run and the version it tested. That version is
    always one behind the version that holds the table, because the table
    can only be written after the run. `make github-tests` renews it.
