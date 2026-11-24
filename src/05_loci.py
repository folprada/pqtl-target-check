"""Step 5. Find the signals: turn the significant variants into a list of loci.

  1. keep the variants with -log10 p above the significance line,
  2. group them by distance into loci (src/loci.py),
  3. label each locus cis or trans from the position of the protein's gene,
  4. add the nearest protein-coding gene (with an official name) of each lead variant,
  5. note which loci hold a variant of the paper's Supplementary Table 10,
  6. flag a lead variant that is the same test as a variant deCODE excludes.

A word on counting: one row of deCODE's file is one allele tested at one
position. A position with several alleles has several rows, and two of them
can state the same test (src/harmonise.py, is_same_test_mirrored). This step
therefore counts rows and, next to them, different positions.

Reads data/interim/pcsk9_qc.parquet (step 3), pcsk9_raw.parquet and
excluded_raw.parquet (step 2), and the paper's Excel file.
Writes, in results/tables/:
  loci.csv                    one row per locus (the result of this step)
  step5_gene_position.csv     where the protein's gene sits (saved answer of UCSC)
  step5_nearest_genes.csv     nearest gene per lead variant (saved answers of UCSC)
  step5_named_variants.csv    the four variants named by an independent study
  step5_summary.csv           counts
  step5_checks.csv            check, our value, outside value, result

Writes also data/interim/locus_members.csv: every significant row with the
locus it belongs to, for step 6. It is a cut-out of deCODE's file, so it stays
in data/, which is never published (deCODE's terms: no redistribution of the
downloaded files).

Gene look-ups are saved. To ask the database again: python src/05_loci.py --refresh
Run from the project folder:  python src/05_loci.py
"""

import csv
import math
import sys
from datetime import date

import duckdb
import openpyxl

from checks import result_text
from common import PROJECT_DIR, load_config
from genes import gene_position, genes_in_region, read_table, write_table
from harmonise import is_same_test_mirrored
from loci import cis_or_trans, gene_start_position, group_by_distance, nearest_genes

config = load_config()
tables_dir = PROJECT_DIR / "results/tables"
qc_path = PROJECT_DIR / "data/interim/pcsk9_qc.parquet"
raw_path = PROJECT_DIR / "data/interim/pcsk9_raw.parquet"
excluded_path = PROJECT_DIR / "data/interim/excluded_raw.parquet"
gene = config["protein"]["gene"]
seqid = config["protein"]["seqid"]
rsid_of_interest = config["variant"]["rsid"]
genome_build = config["tables"]["pcsk9"]["genome_build"]
window = config["loci"]["window"]
threshold = -math.log10(config["significance"]["p_threshold"])
refresh = "--refresh" in sys.argv

con = duckdb.connect()
con.execute(f"CREATE VIEW qc AS SELECT * FROM read_parquet('{qc_path}')")
con.execute(f"CREATE VIEW raw AS SELECT * FROM read_parquet('{raw_path}')")
con.execute(f"CREATE VIEW excluded AS SELECT * FROM read_parquet('{excluded_path}')")

checks = []


def add_check(check, our_value, outside_value, source, passed, safeguard=False):
    """passed: True -> PASS, False -> FAIL, None -> INFO (reported, not judged).
    safeguard=True: a test of the program's own bookkeeping (src/checks.py)."""
    checks.append({
        "check": check,
        "our_value": our_value,
        "outside_value": outside_value,
        "source": source,
        "result": result_text(passed, safeguard),
    })


# ---------------------------------------------------------------------------
# 1. The significant rows
# ---------------------------------------------------------------------------
n_qc = con.execute("SELECT count(*) FROM qc").fetchall()[0][0]
result = con.execute(f"""
    SELECT Chrom AS chrom, Pos AS pos, Name AS name, rsids,
           effectAllele, otherAllele, annotOtherAllele, effectAlleleFreq, ImpMAF,
           Beta, SE, N, minus_log10_pval AS neglog10p, freq_class
    FROM qc
    WHERE minus_log10_pval > {threshold}
""")
column_names = [d[0] for d in result.description]
variants = [dict(zip(column_names, row)) for row in result.fetchall()]
n_positions = len({(v["chrom"], v["pos"]) for v in variants})
print(f"{n_qc:,} rows in the QC file")
print(f"{len(variants):,} rows with -log10 p above {threshold:.4f}, at {n_positions:,} different positions")

# The threshold itself: 0.05 divided by the number of tests, as in the paper.
p_from_paper = 0.05 / config["checks"]["paper_variants_tested"]
add_check(
    "Significance threshold equals 0.05 / number of variants tested (2 digits)",
    f"{config['significance']['p_threshold']:.1e}",
    f"{p_from_paper:.1e}",
    "Ferkingstad 2021: 0.05 / 27.2 million",
    f"{config['significance']['p_threshold']:.1e}" == f"{p_from_paper:.1e}",
)

# ---------------------------------------------------------------------------
# 2. Group by distance
# ---------------------------------------------------------------------------
loci = group_by_distance(variants, window)
print(f"{len(loci)} loci after grouping within {window:,} DNA letters of each lead variant")

n_members = sum(len(locus["members"]) for locus in loci)
add_check(
    "Every significant row belongs to exactly one locus",
    n_members,
    len(variants),
    "number of significant rows",
    n_members == len(variants),
    safeguard=True,      # follows from the grouping rule, which the tests cover
)
leads = [locus["lead"] for locus in loci]
n_close_pairs = sum(
    1
    for i, a in enumerate(leads) for b in leads[i + 1:]
    if a["chrom"] == b["chrom"] and abs(a["pos"] - b["pos"]) <= window
)
add_check(
    "No two lead variants lie within the window of each other",
    f"{n_close_pairs} pairs",
    "0 pairs",
    "the grouping rule",
    n_close_pairs == 0,
    safeguard=True,      # follows from the grouping rule, which the tests cover
)

# ---------------------------------------------------------------------------
# 3. Where is the protein's gene? (saved answer, or ask UCSC)
# ---------------------------------------------------------------------------
gene_table_path = tables_dir / "step5_gene_position.csv"
saved = [row for row in read_table(gene_table_path)
         if row["gene"] == gene and row["genome_build"] == genome_build]
if saved and not refresh:
    gene_row = saved[0]
    print(f"Using the saved position of {gene} (retrieved {gene_row['retrieved']})")
else:
    gene_row = gene_position(gene, genome_build)
    gene_row["gene_start"] = gene_start_position(gene_row["start"], gene_row["end"],
                                                 gene_row["strand"])
    write_table(gene_table_path, [gene_row])
    print(f"Asked UCSC for the position of {gene}, saved in {gene_table_path}")
gene_chrom = gene_row["chromosome"]
gene_start = int(gene_row["gene_start"])
print(f"{gene}: {gene_chrom}:{gene_row['start']}-{gene_row['end']}, strand {gene_row['strand']}, "
      f"start of the gene {gene_start:,} ({gene_row['annotation']})")

# ---------------------------------------------------------------------------
# 4. Nearest protein-coding gene of each lead variant (saved, or ask UCSC)
# ---------------------------------------------------------------------------
nearest_table_path = tables_dir / "step5_nearest_genes.csv"
saved_nearest = {} if refresh else {
    (row["chromosome"], int(row["position"])): row for row in read_table(nearest_table_path)
}
nearest = {}
for lead in leads:
    key = (lead["chrom"], lead["pos"])
    if key in saved_nearest:
        nearest[key] = saved_nearest[key]
        continue
    # Look in a region around the variant. If it holds no protein-coding gene,
    # double the region and look again.
    reach = window
    while True:
        genes_found, annotation, url = genes_in_region(
            lead["chrom"], lead["pos"] - reach, lead["pos"] + reach, genome_build)
        # A gene without an official name is listed under its catalogue
        # number (ENSG...). Such genes are skipped: a name like
        # ENSG00000284686 tells a reader nothing.
        named_genes = [g for g in genes_found if not g["gene"].startswith("ENSG")]
        names, distance = nearest_genes(lead["pos"], named_genes)
        if names or reach >= 16 * window:
            break
        reach = reach * 2
    nearest[key] = {
        "chromosome": lead["chrom"],
        "position": lead["pos"],
        "nearest_gene": "/".join(names),
        "distance_to_nearest_gene": distance,
        "gene_type": "protein_coding, with an official name",
        "genome_build": genome_build,
        "annotation": annotation,
        "source": url,
        "retrieved": date.today().isoformat(),
    }
    print(f"Asked UCSC: nearest gene of {lead['chrom']}:{lead['pos']} is {'/'.join(names)}")
# Save only the look-ups this run needs, in a fixed order.
write_table(nearest_table_path, [nearest[key] for key in sorted(nearest)])

# ---------------------------------------------------------------------------
# 5. The paper's Supplementary Table 10
# ---------------------------------------------------------------------------
# The plan calls this table the list of "non-specific" loci, where one variant
# changes the measured level of many proteins. The table holds pairs of such
# variants. For each one it gives a name and the number of proteins it is
# associated with. Layout (checked by printing the sheet): the header is in
# row 4; columns 1 to 4 describe the first variant of a pair, 6 to 9 the second.
workbook = openpyxl.load_workbook(PROJECT_DIR / "data/raw/41588_2021_978_MOESM4_ESM.xlsx",
                                  read_only=True)
sheet_rows = list(workbook["ST10"].iter_rows(values_only=True))
header = [str(x).replace("\n", " ") if x is not None else "" for x in sheet_rows[3]]
if header[:4] != ["pQTL_ID", "rs-name", "Closest genes", "Number of associated proteins"] \
        or header[5:9] != header[:4]:
    raise SystemExit(f"STOP: Supplementary Table 10 has an unexpected header: {header}")
st10 = {}          # variant name -> number of associated proteins
for row in sheet_rows[4:]:
    for first in (0, 5):
        if row[first] is not None:
            st10[str(row[first + 1])] = int(row[first + 3])
print(f"Supplementary Table 10: {len(st10)} different variants")

# Where are these variants? Names like chr10:125998742 carry their position.
# The others are rsIDs and are looked up in our QC file. Its column rsids can
# hold several rsIDs separated by commas, so it is split first.
st10_positions = {}
for name in st10:
    if name.startswith("chr") and ":" in name:
        chrom, pos = name.split(":")[:2]
        st10_positions[name] = (chrom, int(pos))
rs_names = sorted({rs for name in st10 if name not in st10_positions for rs in name.split(",")})
found = con.execute("""
    SELECT rs, Chrom, Pos
    FROM (SELECT unnest(string_split(rsids, ',')) AS rs, Chrom, Pos FROM qc WHERE rsids IS NOT NULL)
    WHERE rs IN (SELECT unnest(?))
""", [rs_names]).fetchall()
position_of_rs = {rs: (chrom, pos) for rs, chrom, pos in found}
for name in st10:
    if name not in st10_positions:
        for rs in name.split(","):
            if rs in position_of_rs:
                st10_positions[name] = position_of_rs[rs]
n_st10_located = len(st10_positions)
print(f"  {n_st10_located} of them located, {len(st10) - n_st10_located} not found in our QC file")

# ---------------------------------------------------------------------------
# 6. Is a lead variant the same test as a variant that deCODE excludes?
# ---------------------------------------------------------------------------
# Step 3 removed the rows whose Name is on deCODE's excluded list, as the
# readme says. But one test can stand in the file under two names (see the
# top of this file). If only one of the two names is on the list, the other
# row stays. For each lead variant, look in the raw protein file for an
# excluded row at the same position that is its mirror.
excluded_twin = {}       # name of the lead variant -> its excluded twin
for lead in leads:
    candidates = con.execute("""
        SELECT Name, rsids, Beta, SE, N
        FROM raw
        WHERE Chrom = ? AND Pos = ? AND Name <> ?
          AND Name IN (SELECT Name FROM excluded)
    """, [lead["chrom"], lead["pos"], lead["name"]]).fetchall()
    for name, rsids, beta, se, n in candidates:
        if is_same_test_mirrored(lead["Beta"], lead["SE"], lead["N"], beta, se, n):
            excluded_twin[lead["name"]] = {"name": name, "rsid": (rsids or "").split(",")[0]}
            print(f"lead variant {lead['name']} is the same test as {name} ({rsids}), which is excluded")

# ---------------------------------------------------------------------------
# 7. Put the table of loci together
# ---------------------------------------------------------------------------
locus_rows = []
for number, locus in enumerate(loci, start=1):
    lead = locus["lead"]
    members = locus["members"]
    label = cis_or_trans(lead["chrom"], lead["pos"], gene_chrom, gene_start, window)
    twin = excluded_twin.get(lead["name"], {"name": "", "rsid": ""})
    near = nearest[(lead["chrom"], lead["pos"])]
    st10_here = sorted(
        (name for name, (chrom, pos) in st10_positions.items()
         if chrom == lead["chrom"] and abs(pos - lead["pos"]) <= window),
        key=lambda name: -st10[name],
    )
    locus_rows.append({
        "locus": number,
        "lead_variant": lead["name"],
        "rsid": lead["rsids"] or "",
        "chromosome": lead["chrom"],
        "position": lead["pos"],
        "genome_build": genome_build,
        "effect_allele": lead["effectAllele"],
        # deCODE corrected the other allele in its annotation file ('!' means
        # "any allele that is not the effect allele"). Use that where it exists.
        "other_allele": lead["annotOtherAllele"] or lead["otherAllele"],
        "effect_allele_freq": lead["effectAlleleFreq"],
        "freq_class": lead["freq_class"],
        "beta": lead["Beta"],
        "se": lead["SE"],
        "minus_log10_p": lead["neglog10p"],
        "cis_or_trans": label,
        "on_gene_chromosome": "yes" if lead["chrom"] == gene_chrom else "no",
        "distance_to_gene_start": lead["pos"] - gene_start if lead["chrom"] == gene_chrom else "",
        "nearest_gene": near["nearest_gene"],
        "distance_to_nearest_gene": near["distance_to_nearest_gene"],
        "n_significant_rows": len(members),
        "n_significant_positions": len({v["pos"] for v in members}),
        "first_significant_position": min(v["pos"] for v in members),
        "last_significant_position": max(v["pos"] for v in members),
        # Filled if the lead row is the mirror of a row on deCODE's excluded list.
        "lead_same_test_as_excluded_variant": twin["name"],
        "lead_same_test_as_excluded_rsid": twin["rsid"],
        "paper_ST10_variants_in_window": "; ".join(f"{name} ({st10[name]} proteins)"
                                                    for name in st10_here),
        "protein": f"{gene} ({seqid})",
    })
    print(f"locus {number:>2}: {lead['chrom']}:{lead['pos']:<10} {(lead['rsids'] or lead['name'])[:28]:28} "
          f"-log10 p {lead['neglog10p']:7.2f}  {label:23}  {near['nearest_gene']:10} "
          f"{len(members):>3} rows")
write_table(tables_dir / "loci.csv", locus_rows)
print(f"Wrote {tables_dir / 'loci.csv'} ({len(locus_rows)} rows)")

# Which significant row belongs to which locus (used by later steps).
member_rows = []
for number, locus in enumerate(loci, start=1):
    for v in sorted(locus["members"], key=lambda v: (v["pos"], v["name"])):
        member_rows.append({
            "locus": number,
            "variant": v["name"],
            "rsid": v["rsids"] or "",
            "chromosome": v["chrom"],
            "position": v["pos"],
            "genome_build": genome_build,
            "effect_allele": v["effectAllele"],
            "beta": v["Beta"],
            "minus_log10_p": v["neglog10p"],
            "is_lead_variant": "yes" if v["name"] == locus["lead"]["name"] else "no",
        })
members_path = PROJECT_DIR / "data/interim/locus_members.csv"
write_table(members_path, member_rows)
print(f"Wrote {members_path} ({len(member_rows)} rows)")

# ---------------------------------------------------------------------------
# 8. Checks and small tables
# ---------------------------------------------------------------------------
cis_rows = [row for row in locus_rows if row["cis_or_trans"] == "cis"]
add_check(
    f"There is a cis locus at {gene}",
    f"{len(cis_rows)} cis locus/loci, lead {cis_rows[0]['rsid'] if cis_rows else 'none'}",
    "at least 1",
    "the plan, verification check 6",
    len(cis_rows) >= 1,
)

# The variant of interest, and the others an independent study names
# (the plan, step 5). Reported as found; only the first one is a check.
named = [rsid_of_interest] + [rs for rs in config["loci"]["named_by_independent_study"]
                              if rs != rsid_of_interest]
found_named = con.execute("""
    SELECT rs, Name, Chrom, Pos, effectAllele, Beta, SE, minus_log10_pval
    FROM (SELECT unnest(string_split(rsids, ',')) AS rs, * FROM qc WHERE rsids IS NOT NULL)
    WHERE rs IN (SELECT unnest(?))
""", [named]).fetchall()
named_rows = []
for rs in named:
    matches = [row for row in found_named if row[0] == rs]
    if not matches:
        named_rows.append({"rsid": rs, "found_in_qc_file": "no"})
        continue
    for _, name, chrom, pos, effect_allele, beta, se, value in matches:
        in_locus = [row["locus"] for row, locus in zip(locus_rows, loci)
                    if any(v["name"] == name for v in locus["members"])]
        named_rows.append({
            "rsid": rs,
            "found_in_qc_file": "yes",
            "variant": name,
            "chromosome": chrom,
            "position": pos,
            "genome_build": genome_build,
            "effect_allele": effect_allele,
            "beta": beta,
            "se": se,
            "minus_log10_p": value,
            "above_significance_line": "yes" if value > threshold else "no",
            "in_locus": in_locus[0] if in_locus else "",
            "is_lead_variant": "yes" if any(r["lead_variant"] == name for r in locus_rows) else "no",
        })
all_keys = list(dict.fromkeys(key for row in named_rows for key in row))
write_table(tables_dir / "step5_named_variants.csv",
            [{key: row.get(key, "") for key in all_keys} for row in named_rows])
for row in named_rows:
    print("named variant:", row)

of_interest = [row for row in named_rows if row["rsid"] == rsid_of_interest]
add_check(
    f"{rsid_of_interest} is strongly associated (above the significance line)",
    f"-log10 p {of_interest[0].get('minus_log10_p', 'not found')}",
    f"above {threshold:.2f}",
    "the plan, verification check 6",
    of_interest[0].get("above_significance_line") == "yes",
)

# --- Reported, not judged.
add_check(
    "Significant rows, and the different positions they stand for",
    f"{len(variants)} rows at {n_positions} positions",
    "a position with several alleles has several rows, and two rows can state one test",
    "the QC file itself",
    None,
)
# For a locus whose lead row is the twin of an excluded variant: what would
# lead the locus without that row?
twin_texts = []
for row, locus in zip(locus_rows, loci):
    if not row["lead_same_test_as_excluded_variant"]:
        continue
    rest = [v for v in locus["members"] if v["pos"] != locus["lead"]["pos"]]
    text = (f"locus {row['locus']}: {row['lead_variant']} (-log10 p {row['minus_log10_p']}) is the mirror of "
            f"{row['lead_same_test_as_excluded_variant']} ({row['lead_same_test_as_excluded_rsid']})")
    if rest:
        best = max(rest, key=lambda v: v["neglog10p"])
        text += (f"; strongest row of the locus at another position: "
                 f"{best['rsids'] or best['name']}, -log10 p {best['neglog10p']}")
    else:
        text += "; the locus has no significant row at another position"
    twin_texts.append(text)
add_check(
    "Lead variants that are the same test as a variant on deCODE's excluded list",
    "; ".join(twin_texts) if twin_texts else "none",
    "kept, because deCODE's annotation file (its list of variants that are not excluded) keeps the row",
    "deCODE excluded-variants file, annotation file and protein file",
    None,
)

n_trans_other = sum(row["cis_or_trans"] == "trans" for row in locus_rows)
n_trans_same = sum(row["cis_or_trans"] == "trans (same chromosome)" for row in locus_rows)
write_table(tables_dir / "step5_summary.csv", [{
    "rows_in_qc_file": n_qc,
    "significant_rows": len(variants),
    "significant_positions": n_positions,
    "loci": len(locus_rows),
    "cis_loci": len(cis_rows),
    "trans_loci_on_other_chromosomes": n_trans_other,
    "trans_loci_on_the_gene_chromosome": n_trans_same,
    "loci_led_by_the_twin_of_an_excluded_variant": len(twin_texts),
    "window": window,
    "significance_minus_log10_p": round(threshold, 4),
    "gene": gene,
    "gene_start": gene_start,
    "genome_build": genome_build,
    "paper_ST10_variants": len(st10),
    "paper_ST10_variants_located": n_st10_located,
}])

write_table(tables_dir / "step5_checks.csv", checks)
print()
for c in checks:
    print(f"{c['result']}  {c['check']}: ours {c['our_value']}, outside {c['outside_value']}")

n_failed = sum(c["result"] == "FAIL" for c in checks)
n_passed = sum(c["result"] == "PASS" for c in checks)
if n_failed:
    raise SystemExit(f"\nSTOP: {n_failed} of {len(checks)} rows failed.")
print(f"\nAll {n_passed} checks passed ({len(checks) - n_passed} more rows are safeguards or information).")
