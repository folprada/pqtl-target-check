"""Step 6. Check the pQTL result against three outside sources.

  1. The paper itself (Ferkingstad 2021, Supplementary Table 2): for each
     association it lists for our protein, the same variant is looked up in
     our QC file and allele, beta, -log10 p and MAF are compared.
  2. A different lab method in different people: UK Biobank, antibodies
     (Olink). Only the direction can be compared, the scales differ.
  3. Standard lab tests: Pott et al. 2022. Again the direction.

The outside numbers of 2 and 3 are in config.yaml (outside_values), each with
its source. The paper's numbers are read from the Excel file by this script.

Reads data/interim/pcsk9_qc.parquet and locus_members.csv, results/tables/loci.csv,
and the paper's Excel file. Writes, in results/tables/:
  verification_pqtl.csv         check, our value, outside value, source, result
  step6_paper_comparison.csv    the paper's associations next to our values
  step6_our_loci_vs_paper.csv   each of our loci and what the paper has there
  step6_other_methods.csv       our effect next to the other measuring methods

Run from the project folder:  python src/06_verify_pqtl.py
"""

import csv
import math

import duckdb

from common import PROJECT_DIR, load_config, read_excel_sheet
from harmonise import beta_for_allele, trim_shared_letters
from loci import cis_by_region, cis_or_trans

config = load_config()
tables_dir = PROJECT_DIR / "results/tables"
qc_path = PROJECT_DIR / "data/interim/pcsk9_qc.parquet"
raw_path = PROJECT_DIR / "data/interim/pcsk9_raw.parquet"
excel_path = PROJECT_DIR / "data/raw/41588_2021_978_MOESM4_ESM.xlsx"
gene = config["protein"]["gene"]
seqid = config["protein"]["seqid"]
rsid_of_interest = config["variant"]["rsid"]
genome_build = config["tables"]["pcsk9"]["genome_build"]
window = config["loci"]["window"]
threshold = -math.log10(config["significance"]["p_threshold"])
beta_tolerance = config["verification"]["beta_tolerance"]
p_tolerance = config["verification"]["neglog10p_relative_tolerance"]
maf_tolerance = config["verification"]["maf_percent_tolerance"]
PAPER = "Ferkingstad 2021, Supplementary Table 2"

con = duckdb.connect()
con.execute(f"CREATE VIEW qc AS SELECT * FROM read_parquet('{qc_path}')")
con.execute(f"CREATE VIEW raw AS SELECT * FROM read_parquet('{raw_path}')")


def read_csv(path):
    with open(path, encoding="utf-8") as f:
        return list(csv.DictReader(f))


def write_csv(path, rows):
    with open(path, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)
    print(f"Wrote {path} ({len(rows)} rows)")


def query_dicts(sql, params=None):
    """Run a query and return the rows as a list of dictionaries."""
    result = con.execute(sql, params)
    names = [d[0] for d in result.description]
    return [dict(zip(names, row)) for row in result.fetchall()]


checks = []


def add_check(check, our_value, outside_value, source, passed):
    """passed: True -> PASS, False -> FAIL, None -> INFO (reported, not judged)."""
    result = "INFO" if passed is None else ("PASS" if passed else "FAIL")
    checks.append({"check": check, "our_value": our_value, "outside_value": outside_value,
                   "source": source, "result": result})


our_loci = read_csv(tables_dir / "loci.csv")
members = read_csv(PROJECT_DIR / "data/interim/locus_members.csv")
locus_of_variant = {m["variant"]: int(m["locus"]) for m in members}
our_lead_names = {row["lead_variant"] for row in our_loci}

# ---------------------------------------------------------------------------
# 1. The paper's associations for our protein
# ---------------------------------------------------------------------------
header, table = read_excel_sheet(excel_path, "ST02", header_row=3)
NEEDED = ["SeqId", "variant", "chr (var.)", "pos (var.)", "region start", "region end",
          "Amin", "Amaj", "MAF (%)", "cis/ trans", "closest genes", "TSS (prot.)", "chr (prot.)",
          "beta (adj.)", "beta (unadj.)", "-Log10(P) (adj.)", "-Log10(P) (unadj.)",
          "Rank (cond. sign.)", "Count (cond. sign.)"]
missing = [name for name in NEEDED if name not in header]
if missing:
    raise SystemExit(f"STOP: columns not found in the paper's table: {missing}\nheader: {header}")
paper = [row for row in table if row["SeqId"] == seqid]
print(f"The paper's table has {len(table):,} rows, {len(paper)} of them for SeqId {seqid}")

gene_row = read_csv(tables_dir / "step5_gene_position.csv")[0]
gene_start = int(gene_row["gene_start"])

# ---------------------------------------------------------------------------
# 1a. What the paper's table shows about the paper's own rules
# ---------------------------------------------------------------------------
# The paper's Methods could not be read: the article is not open access. But
# its table has 28,191 rows for all proteins, and three of its rules can be
# read off those rows. Each is tested on every row, not on ours alone.
def to_number(value):
    """A cell of the Excel table as a number, or None if it holds no number."""
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


# Rule 1: which rows are called cis? Two candidates: "the variant lies within
# the window of the gene's start" (our rule in step 5) and "the region of the
# signal holds the gene's start".
n_with_start = n_by_distance = n_by_region = 0
for row in table:
    tss = to_number(row["TSS (prot.)"])
    if tss is None:
        continue
    n_with_start += 1
    by_distance = cis_or_trans(row["chr (var.)"], to_number(row["pos (var.)"]),
                               row["chr (prot.)"], tss, window)
    by_region = cis_by_region(row["chr (var.)"], row["chr (prot.)"], tss,
                              to_number(row["region start"]), to_number(row["region end"]))
    # Our distance rule has a third label for "same chromosome, further away".
    # The paper has two labels, so that third one counts as trans here.
    n_by_distance += row["cis/ trans"] == ("cis" if by_distance == "cis" else "trans")
    n_by_region += row["cis/ trans"] == by_region

# Rule 2: what does "adj." mean? Compare it with "unadj." separately for
# signals that are alone in their region and for second or later signals.
alone = [row for row in table if to_number(row["Count (cond. sign.)"]) == 1]
later = [row for row in table if (to_number(row["Rank (cond. sign.)"]) or 0) >= 2]


def adjusted_equals_unadjusted(row):
    return (row["beta (adj.)"] == row["beta (unadj.)"]
            and row["-Log10(P) (adj.)"] == row["-Log10(P) (unadj.)"])


n_alone_equal = sum(adjusted_equals_unadjusted(row) for row in alone)
n_later_differ = sum(not adjusted_equals_unadjusted(row) for row in later)

# Rule 3: how wide is the region of our protein? Compare its ends with the
# first and the last signal in it.
cis_rows_of_paper = [row for row in paper if row["cis/ trans"] == "cis"]
first_signal = min(int(row["pos (var.)"]) for row in cis_rows_of_paper)
last_signal = max(int(row["pos (var.)"]) for row in cis_rows_of_paper)
region_start = int(cis_rows_of_paper[0]["region start"])
region_end = int(cis_rows_of_paper[0]["region end"])
our_leads_inside = [row["locus"] for row in our_loci
                    if row["chromosome"] == cis_rows_of_paper[0]["chr (var.)"]
                    and region_start <= int(row["position"]) <= region_end]

write_csv(tables_dir / "step6_paper_rules.csv", [
    {"question": "Which rows does the paper call cis?",
     "tested_rule": f"the variant lies within {window} letters of the start of the protein's gene",
     "rows_that_fit": n_by_distance, "rows_tested": n_with_start, "genome_build": genome_build},
    {"question": "Which rows does the paper call cis?",
     "tested_rule": "the region of the signal holds the start of the protein's gene",
     "rows_that_fit": n_by_region, "rows_tested": n_with_start, "genome_build": genome_build},
    {"question": "What is adj. against unadj.?",
     "tested_rule": "adj. equals unadj. where a signal is the only one of its region",
     "rows_that_fit": n_alone_equal, "rows_tested": len(alone), "genome_build": genome_build},
    {"question": "What is adj. against unadj.?",
     "tested_rule": "adj. differs from unadj. where a signal is the second or a later one of its region",
     "rows_that_fit": n_later_differ, "rows_tested": len(later), "genome_build": genome_build},
])

comparison = []
for p in paper:
    chrom = p["chr (var.)"]
    pos = int(p["pos (var.)"])
    a_min = str(p["Amin"])
    a_maj = str(p["Amaj"])
    paper_beta = float(p["beta (unadj.)"])
    paper_beta_adj = float(p["beta (adj.)"])
    paper_p = float(p["-Log10(P) (unadj.)"])
    paper_p_adj = float(p["-Log10(P) (adj.)"])
    paper_maf = float(p["MAF (%)"])

    row = {
        "paper_variant": p["variant"],
        "chromosome": chrom,
        "position": pos,
        "genome_build": genome_build,
        "paper_cis_or_trans": p["cis/ trans"],
        "paper_rank_in_region": p["Rank (cond. sign.)"],
        "paper_minor_allele": a_min,
        "paper_major_allele": a_maj,
        "paper_maf_percent": paper_maf,
        "paper_beta_unadj": paper_beta,
        "paper_beta_adj": paper_beta_adj,
        "paper_minus_log10_p_unadj": paper_p,
        "paper_minus_log10_p_adj": paper_p_adj,
    }

    # The same variant in our QC file: same position, and our effect allele
    # is one of the paper's two alleles.
    at_position = query_dicts(
        "SELECT Name, rsids, effectAllele, otherAllele, annotOtherAllele, Beta, SE, "
        "minus_log10_pval, ImpMAF FROM qc WHERE Chrom = ? AND Pos = ?", [chrom, pos])
    ours = [v for v in at_position if v["effectAllele"] in (a_min, a_maj)]
    if len(ours) != 1:
        n_raw = con.execute("SELECT count(*) FROM raw WHERE Chrom = ? AND Pos = ?",
                            [chrom, pos]).fetchall()[0][0]
        row.update({"found_in_our_qc_file": "no",
                    "note": f"{len(at_position)} variants at this position in the QC file, "
                            f"{len(ours)} with matching alleles; {n_raw} rows in the raw file"})
        comparison.append(row)
        continue
    v = ours[0]

    # The paper gives beta per copy of the minor allele. Express it per copy
    # of our effect allele, so that both betas count the same allele.
    paper_beta_ours = beta_for_allele(paper_beta, a_min, a_maj, v["effectAllele"])
    paper_beta_adj_ours = beta_for_allele(paper_beta_adj, a_min, a_maj, v["effectAllele"])
    our_label = "cis" if chrom == gene_row["chromosome"] and abs(pos - gene_start) <= window else "trans"
    row.update({
        "found_in_our_qc_file": "yes",
        "our_variant": v["Name"],
        "our_effect_allele": v["effectAllele"],
        "our_other_allele": v["annotOtherAllele"] or v["otherAllele"],
        "our_maf_percent": round(v["ImpMAF"] * 100, 3),
        "our_beta": v["Beta"],
        "paper_beta_unadj_for_our_effect_allele": paper_beta_ours,
        "beta_difference": round(v["Beta"] - paper_beta_ours, 4),
        "our_minus_log10_p": v["minus_log10_pval"],
        "minus_log10_p_relative_difference": round((v["minus_log10_pval"] - paper_p) / paper_p, 4),
        "maf_ok": "yes" if abs(v["ImpMAF"] * 100 - paper_maf) <= maf_tolerance else "no",
        "beta_ok": "yes" if abs(v["Beta"] - paper_beta_ours) <= beta_tolerance else "no",
        "same_sign": "yes" if v["Beta"] * paper_beta_ours > 0 else "no",
        "minus_log10_p_ok": "yes" if abs(v["minus_log10_pval"] - paper_p) <= p_tolerance * paper_p else "no",
        # The paper prints 2 decimals. Is our number, rounded the same way, equal to it?
        "beta_equal_after_rounding": "yes" if abs(round(v["Beta"], 2) - paper_beta_ours) < 1e-9 else "no",
        "minus_log10_p_difference": round(v["minus_log10_pval"] - paper_p, 4),
        "minus_log10_p_equal_after_rounding":
            "yes" if abs(round(v["minus_log10_pval"], 2) - paper_p) < 1e-9 else "no",
        # Which of the paper's two versions is our value closer to?
        "closer_to": "unadj." if abs(v["minus_log10_pval"] - paper_p) <= abs(v["minus_log10_pval"] - paper_p_adj) else "adj.",
        "significant_in_our_file": "yes" if v["minus_log10_pval"] > threshold else "no",
        "in_our_locus": locus_of_variant.get(v["Name"], ""),
        "is_our_lead_variant": "yes" if v["Name"] in our_lead_names else "no",
        "our_cis_or_trans_by_1mb_rule": our_label,
        "distance_to_gene_start": pos - gene_start if chrom == gene_row["chromosome"] else "",
        "note": "",
    })
    comparison.append(row)
    print(f"{str(p['variant'])[:24]:24} {chrom}:{pos:<10} paper {paper_beta_ours:+.2f} / {paper_p:7.2f}"
          f"   ours {v['Beta']:+.4f} / {v['minus_log10_pval']:7.2f}   locus {row['in_our_locus'] or '-':>2}"
          f"   lead {row['is_our_lead_variant']}")

all_keys = list(dict.fromkeys(key for row in comparison for key in row))
comparison = [{key: row.get(key, "") for key in all_keys} for row in comparison]
write_csv(tables_dir / "step6_paper_comparison.csv", comparison)

found = [row for row in comparison if row["found_in_our_qc_file"] == "yes"]

# --- Checks on the cis lead variant.
paper_cis_lead = [row for row in comparison
                  if row["paper_cis_or_trans"] == "cis" and int(row["paper_rank_in_region"]) == 1]
our_cis = [row for row in our_loci if row["cis_or_trans"] == "cis"]
if len(paper_cis_lead) != 1 or len(our_cis) != 1:
    raise SystemExit("STOP: expected exactly one cis lead in the paper and one cis locus of ours")
lead = paper_cis_lead[0]
add_check(
    "The lead variant of our cis locus is the paper's first-ranked cis signal",
    f"{our_cis[0]['rsid']} ({our_cis[0]['chromosome']}:{our_cis[0]['position']})",
    f"{lead['paper_variant']} ({lead['chromosome']}:{lead['position']})",
    PAPER,
    lead["found_in_our_qc_file"] == "yes" and lead["our_variant"] == our_cis[0]["lead_variant"],
)
if lead["found_in_our_qc_file"] == "yes":
    add_check(
        "Cis lead variant: beta per copy of the same allele",
        f"{lead['our_beta']} per {lead['our_effect_allele']}",
        f"{lead['paper_beta_unadj_for_our_effect_allele']} per {lead['our_effect_allele']} (within {beta_tolerance})",
        PAPER, lead["beta_ok"] == "yes")
    add_check(
        "Cis lead variant: -log10 p",
        lead["our_minus_log10_p"],
        f"{lead['paper_minus_log10_p_unadj']} (within {p_tolerance:.0%})",
        PAPER, lead["minus_log10_p_ok"] == "yes")
    add_check(
        "Cis lead variant: frequency of the rarer allele, in percent",
        lead["our_maf_percent"],
        f"{lead['paper_maf_percent']} (within {maf_tolerance})",
        PAPER, lead["maf_ok"] == "yes")

# --- Checks on all of the paper's associations.
def count_yes(key):
    return sum(row[key] == "yes" for row in found)

add_check("The paper's associations are found in our QC file",
          f"{len(found)} of {len(comparison)}", f"{len(comparison)} of {len(comparison)}",
          PAPER, len(found) == len(comparison))
add_check("Beta has the same sign as in the paper (same allele)",
          f"{count_yes('same_sign')} of {len(found)}", f"{len(found)} of {len(found)}",
          PAPER, count_yes("same_sign") == len(found))
add_check(f"Beta agrees with the paper's unadjusted beta within {beta_tolerance}",
          f"{count_yes('beta_ok')} of {len(found)}", f"{len(found)} of {len(found)}",
          PAPER, count_yes("beta_ok") == len(found))
add_check(f"-log10 p agrees with the paper's unadjusted value within {p_tolerance:.0%}",
          f"{count_yes('minus_log10_p_ok')} of {len(found)}", f"{len(found)} of {len(found)}",
          PAPER, count_yes("minus_log10_p_ok") == len(found))
add_check(f"MAF agrees with the paper within {maf_tolerance} percentage points",
          f"{count_yes('maf_ok')} of {len(found)}", f"{len(found)} of {len(found)}",
          PAPER, count_yes("maf_ok") == len(found))

paper_trans = [row for row in comparison if row["paper_cis_or_trans"] == "trans"]
n_trans_lead = sum(row.get("is_our_lead_variant") == "yes" for row in paper_trans)
add_check("The paper's trans lead variants are lead variants of our loci",
          f"{n_trans_lead} of {len(paper_trans)}", f"{len(paper_trans)} of {len(paper_trans)}",
          PAPER, n_trans_lead == len(paper_trans))

# --- Reported, not judged.
# The tolerances above allow more than rounding. How many rows are equal to
# the paper's printed digits, and which differ by more than one unit of the
# last digit?
def short_name(row):
    return str(row["paper_variant"]).split(",")[0]


n_beta_equal = sum(row["beta_equal_after_rounding"] == "yes" for row in found)
n_p_equal = sum(row["minus_log10_p_equal_after_rounding"] == "yes" for row in found)
beta_not_equal = [f"{short_name(row)} ({row['our_beta']} / {row['paper_beta_unadj_for_our_effect_allele']})"
                  for row in found if row["beta_equal_after_rounding"] == "no"]
p_last_digit = [row for row in found if row["minus_log10_p_equal_after_rounding"] == "no"
                and abs(row["minus_log10_p_difference"]) <= 0.015]
p_more = [f"{short_name(row)} ({row['our_minus_log10_p']} / {row['paper_minus_log10_p_unadj']})"
          for row in found if abs(row["minus_log10_p_difference"]) > 0.015]
add_check("Rows equal to the paper after rounding our value to the paper's 2 decimals",
          f"beta: {n_beta_equal} of {len(found)}"
          + (f", not {'; '.join(beta_not_equal)}" if beta_not_equal else "")
          + f". -log10 p: {n_p_equal} of {len(found)} equal, {len(p_last_digit)} differ by one unit of the "
          f"last digit, {len(p_more)} by more: {'; '.join(p_more)}",
          "written as ours / paper's; all are inside the tolerances of the checks above",
          PAPER, None)
add_check("The paper calls a signal cis when its region holds the start of the gene",
          f"this rule gives the paper's label in {n_by_region} of {n_with_start} rows of its table; "
          f"'variant within {window // 1_000_000} Mb of the gene's start' in {n_by_distance}",
          "read off the paper's table, all proteins; the Methods were not read",
          PAPER, None)
add_check("'adj.' in the paper's table is the value after allowing for other signals",
          f"adj. equals unadj. in {n_alone_equal} of {len(alone)} rows that are the only signal of their "
          f"region, and differs in {n_later_differ} of {len(later)} rows that are a second or later signal",
          "read off the paper's table, all proteins; the Methods were not read",
          PAPER, None)
add_check(f"The paper's region for {gene}",
          f"{cis_rows_of_paper[0]['chr (var.)']}:{region_start}-{region_end}; first signal minus "
          f"{first_signal - region_start}, last signal plus {region_end - last_signal}; "
          f"lead variants of our loci inside it: {', '.join(our_leads_inside)}",
          f"our window is {window}",
          PAPER, None)
n_unadj = sum(row["closer_to"] == "unadj." for row in found)
add_check("Our -log10 p is closer to the paper's unadjusted than to its adjusted value",
          f"{n_unadj} of {len(found)} rows", "", PAPER, None)
n_same_label = sum(row["our_cis_or_trans_by_1mb_rule"] == row["paper_cis_or_trans"] for row in found)
add_check("cis/trans label by our 1 Mb rule equals the paper's label",
          f"{n_same_label} of {len(found)} rows", "", PAPER, None)
add_check(f"Start of the {gene} gene",
          f"{gene_row['chromosome']}:{gene_start} ({gene_row['annotation']})",
          f"{gene_row['chromosome']}:{paper[0]['TSS (prot.)']}",
          PAPER + ", column TSS (prot.)", None)
n_paper_cis = sum(row["paper_cis_or_trans"] == "cis" for row in comparison)
n_same_chromosome = sum(row["cis_or_trans"] == "trans (same chromosome)" for row in our_loci)
n_other_chromosome = sum(row["cis_or_trans"] == "trans" for row in our_loci)
add_check("Number of signals",
          f"{len(our_loci)} loci by distance: {len(our_cis)} cis, {n_same_chromosome} on the gene's chromosome "
          f"beyond the window, {n_other_chromosome} on other chromosomes",
          f"{len(comparison)} associations: {n_paper_cis} cis in one region, {len(paper_trans)} trans",
          PAPER, None)

# ---------------------------------------------------------------------------
# 2. Each of our loci: what does the paper have there?
# ---------------------------------------------------------------------------
EXPLANATION = {
    "same lead variant as the paper":
        "agreement",
    "the paper has a signal within the window, with another lead variant":
        "the paper separated the signals of this region by conditional analysis, "
        "we grouped by distance",
    "inside a region of the paper, no signal of the paper within the window":
        "probably the far end of the paper's signal in this region; the paper did not "
        "keep it after its conditional analysis",
    "not in the paper's list":
        "a rare variant some Mb from a stronger signal; probably carried on the same long "
        "stretch of DNA and removed by the paper's conditional analysis; cannot be proven "
        "without the correlations between variants in Icelanders",
}
our_vs_paper = []
for locus in our_loci:
    chrom = locus["chromosome"]
    pos = int(locus["position"])
    same_lead = [p for p in comparison if p.get("our_variant") == locus["lead_variant"]]
    nearby = [p for p in comparison
              if p["chromosome"] == chrom and abs(int(p["position"]) - pos) <= window]
    in_region = [p for p in paper
                 if p["chr (var.)"] == chrom and int(p["region start"]) <= pos <= int(p["region end"])]
    if same_lead:
        relation = "same lead variant as the paper"
    elif nearby:
        relation = "the paper has a signal within the window, with another lead variant"
    elif in_region:
        relation = "inside a region of the paper, no signal of the paper within the window"
    else:
        relation = "not in the paper's list"
    our_vs_paper.append({
        "locus": locus["locus"],
        "lead_variant": locus["lead_variant"],
        "rsid": locus["rsid"],
        "chromosome": chrom,
        "position": pos,
        "genome_build": genome_build,
        "effect_allele": locus["effect_allele"],
        "beta": locus["beta"],
        "minus_log10_p": locus["minus_log10_p"],
        "freq_class": locus["freq_class"],
        "cis_or_trans": locus["cis_or_trans"],
        "nearest_gene": locus["nearest_gene"],
        "relation_to_paper": relation,
        "paper_signals_within_window": "; ".join(str(p["paper_variant"]) for p in nearby),
        "likely_explanation": EXPLANATION[relation] + (
            f"; also, the lead row is the same test as {locus['lead_same_test_as_excluded_variant']} "
            f"({locus['lead_same_test_as_excluded_rsid']}), which is on deCODE's excluded list (step 5)"
            if locus["lead_same_test_as_excluded_variant"] else ""),
    })
    print(f"our locus {locus['locus']:>2} {chrom}:{pos:<10} {relation}")
write_csv(tables_dir / "step6_our_loci_vs_paper.csv", our_vs_paper)
n_same = sum(row["relation_to_paper"] == "same lead variant as the paper" for row in our_vs_paper)
add_check("Our loci whose lead variant is also a lead variant in the paper",
          f"{n_same} of {len(our_vs_paper)}; the others are listed with a likely explanation "
          f"in step6_our_loci_vs_paper.csv", "", PAPER, None)

# ---------------------------------------------------------------------------
# 3. Other measuring methods
# ---------------------------------------------------------------------------
def our_variant_by_rsid(rsid):
    """Return our QC rows whose rsids column holds this rsID."""
    return query_dicts("""
        SELECT Name, Chrom, Pos, effectAllele, otherAllele, annotOtherAllele, Beta, SE,
               minus_log10_pval, effectAlleleFreq
        FROM (SELECT unnest(string_split(rsids, ',')) AS rs, * FROM qc WHERE rsids IS NOT NULL)
        WHERE rs = ?""", [rsid])


other_rows = []
ukb = config["outside_values"]["ukb_olink"]
pott = config["outside_values"]["pott_2022"]
outside = [("UK Biobank, antibodies (Olink)", ukb["source"], ukb)] + [
    ("Pott 2022, mostly standard immunoassays", pott["source"], v) for v in pott["lead_variants"]]
for method, source, o in outside:
    row = {"method": method, "rsid": o["rsid"], "region": o.get("region", gene),
           "outside_effect_allele": o["effect_allele"], "outside_other_allele": o["other_allele"],
           "outside_beta": o["beta"], "source": source}
    # deCODE can write a variant with a long tail shared by both alleles
    # (TGGAGC / CGGAGC where the other source writes T / C). Bring our pair of
    # alleles to its shortest form before comparing.
    usable = []
    for v in our_variant_by_rsid(o["rsid"]):
        our_effect, our_other = trim_shared_letters(v["effectAllele"], v["otherAllele"])
        our_beta = beta_for_allele(v["Beta"], our_effect, our_other, o["effect_allele"])
        if our_beta is not None:
            usable.append((v, our_effect, our_other, our_beta))
    if len(usable) != 1:
        row.update({"matched_in_our_qc_file": "no"})
    else:
        v, our_effect, our_other, our_beta = usable[0]
        row.update({
            "matched_in_our_qc_file": "yes",
            "our_variant": v["Name"],
            "genome_build": genome_build,
            "our_alleles_in_shortest_form": f"{our_effect}/{our_other}",
            "our_beta_for_the_same_allele": our_beta,
            "our_minus_log10_p": v["minus_log10_pval"],
            "significant_in_our_file": "yes" if v["minus_log10_pval"] > threshold else "no",
            "in_our_locus": locus_of_variant.get(v["Name"], ""),
            "same_direction": "yes" if our_beta * o["beta"] > 0 else "no",
        })
    other_rows.append(row)
    print({k: row[k] for k in row if k != "source"})
all_keys = list(dict.fromkeys(key for row in other_rows for key in row))
other_rows = [{key: row.get(key, "") for key in all_keys} for row in other_rows]
write_csv(tables_dir / "step6_other_methods.csv", other_rows)

of_interest = [row for row in other_rows if row["rsid"] == rsid_of_interest]
our_beta_t = of_interest[0]["our_beta_for_the_same_allele"]
add_check(
    f"Direction of the T allele of {rsid_of_interest} on {gene}: negative in all three methods",
    f"{our_beta_t} SD (SomaScan aptamer, deCODE)",
    "; ".join(f"{row['outside_beta']} ({row['method']})" for row in of_interest),
    "UK Biobank file (Sun 2023) and Pott 2022, Table 1; see config.yaml",
    all(row["same_direction"] == "yes" for row in of_interest) and our_beta_t < 0,
)
pott_significant = [row for row in other_rows
                    if row["method"].startswith("Pott") and row["significant_in_our_file"] == "yes"]
add_check(
    "Pott 2022 lead variants that pass our significance line have the same direction",
    f"{sum(row['same_direction'] == 'yes' for row in pott_significant)} of {len(pott_significant)}: "
    + ", ".join(f"{row['rsid']} ({row['region']})" for row in pott_significant),
    f"{len(pott_significant)} of {len(pott_significant)}",
    "Pott 2022, Table 1",
    len(pott_significant) > 0 and all(row["same_direction"] == "yes" for row in pott_significant),
)
pott_other = [row for row in other_rows
              if row["method"].startswith("Pott") and row["significant_in_our_file"] != "yes"]
add_check(
    "Pott 2022 lead variants that do not pass our significance line",
    "; ".join(
        f"{row['rsid']} ({row['region']}): -log10 p {row['our_minus_log10_p']}, "
        f"same direction {row['same_direction']}" if row["matched_in_our_qc_file"] == "yes"
        else f"{row['rsid']} ({row['region']}): not matched in our QC file"
        for row in pott_other) or "none",
    "", "Pott 2022, Table 1", None)

write_csv(tables_dir / "verification_pqtl.csv", checks)
print()
for c in checks:
    print(f"{c['result']}  {c['check']}: ours {c['our_value']} | outside {c['outside_value']}")

n_failed = sum(c["result"] == "FAIL" for c in checks)
n_judged = sum(c["result"] != "INFO" for c in checks)
if n_failed:
    raise SystemExit(f"\nSTOP: {n_failed} of {n_judged} checks failed.")
print(f"\nAll {n_judged} checks passed ({len(checks) - n_judged} more rows are information).")
