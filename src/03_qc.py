"""Step 3. Quality control (QC) of the protein file.

What is done, in this order (the SQL is in src/qc.py):
  1. remove the variants on deCODE's excluded list,
  2. add the effect allele frequency from the annotation file,
  3. remove rows with a missing Beta or SE,
  4. label each variant common / low / rare (nothing is filtered by frequency),
  5. recompute -log10 p from Beta and SE and store it next to the file's value.

The number of rows is logged before and after every operation.

Writes data/interim/pcsk9_qc.parquet and, in results/tables/:
  qc_log.csv                    rows before and after each operation
  step3_frequency_classes.csv   rows per frequency class
  step3_pvalue_comparison.csv   our -log10 p against the file's
  step3_checks.csv              check, our value, outside value, result

Needs the Parquet files of step 2a.
Run from the project folder:  python src/03_qc.py
"""

import csv

import duckdb

from checks import result_text
from common import PROJECT_DIR, load_config
from qc import QC_STEPS, count_rows, create_qc_views, write_with_recomputed_pvalue

config = load_config()
interim_dir = PROJECT_DIR / "data/interim"
tables_dir = PROJECT_DIR / "results/tables"
genome_build = config["tables"]["pcsk9"]["genome_build"]
out_path = interim_dir / "pcsk9_qc.parquet"

con = duckdb.connect()
con.execute("SET memory_limit = '8GB'")
con.execute(f"SET temp_directory = '{interim_dir / 'duckdb_tmp'}'")


def one_value(sql):
    """Run a query that returns a single value and return that value."""
    return con.execute(sql).fetchall()[0][0]


def write_csv(path, rows):
    with open(path, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)
    print(f"Wrote {path} ({len(rows)} rows)")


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


# --- Operations 1 to 4: build the views and log the rows of each.
create_qc_views(
    con,
    protein_path=interim_dir / "pcsk9_raw.parquet",
    annotation_path=interim_dir / "annotation_raw.parquet",
    excluded_path=interim_dir / "excluded_raw.parquet",
    genome_build=genome_build,
)

log_rows = []
rows_before = None
for view, description in QC_STEPS:
    rows_after = count_rows(con, view)
    if rows_before is None:
        rows_before = rows_after          # the first line is the starting point
    print(f"{rows_after:>12,}  rows after: {description}  (removed {rows_before - rows_after:,})")
    log_rows.append({
        "operation": description,
        "rows_before": rows_before,
        "rows_removed": rows_before - rows_after,
        "rows_after": rows_after,
        "genome_build": genome_build,
    })
    rows_before = rows_after
rows = {view: log["rows_after"] for (view, _), log in zip(QC_STEPS, log_rows)}

# --- Operation 5: recompute the p-value and write the result.
# ORDER BY makes the file identical on every run.
n_written = write_with_recomputed_pvalue(
    con, "SELECT * FROM qc4_classified ORDER BY Chrom, Pos, Name", out_path
)
print(f"{n_written:>12,}  rows written to {out_path}")
log_rows.append({
    "operation": "recompute -log10 p and write pcsk9_qc.parquet (rows must not change)",
    "rows_before": rows_before,
    "rows_removed": rows_before - n_written,
    "rows_after": n_written,
    "genome_build": genome_build,
})
write_csv(tables_dir / "qc_log.csv", log_rows)

# From here on every number is read back from the file just written.
con.execute(f"CREATE VIEW qc AS SELECT * FROM read_parquet('{out_path}')")
n_qc = count_rows(con, "qc")

# --- Check 1: rows after exclusion against the paper's number of variants.
n_paper = config["checks"]["paper_variants_tested"]
tolerance = config["checks"]["row_count_tolerance"]
add_check(
    "Rows of the protein file after removing excluded variants",
    rows["qc1_not_excluded"],
    f"{n_paper} (within {tolerance:.0%})",
    "Ferkingstad 2021: 27.2 million variants tested",
    abs(rows["qc1_not_excluded"] - n_paper) <= tolerance * n_paper,
)

# --- Check 2: a left join must not change the number of rows.
add_check(
    "Rows unchanged by the join with the annotation file",
    rows["qc2_with_frequency"],
    rows["qc1_not_excluded"],
    "rows before the join",
    rows["qc2_with_frequency"] == rows["qc1_not_excluded"],
)

# --- Check 3: the file on disk holds exactly the rows of the last operation.
add_check(
    "Rows in pcsk9_qc.parquet",
    n_qc,
    rows["qc4_classified"],
    "rows after the last QC operation",
    n_qc == rows["qc4_classified"] == n_written,
)

# --- Check 4: no variant name appears twice.
n_names = one_value("SELECT count(DISTINCT Name) FROM qc")
add_check(
    "No variant Name appears twice",
    f"{n_qc - n_names} repeated",
    "0 repeated",
    "the QC file itself",
    n_names == n_qc,
)

# --- Check 5: every SE is above 0 (z = Beta / SE needs that).
n_bad_se = one_value("SELECT count(*) FROM qc WHERE NOT (SE > 0)")
add_check("Every SE is above 0", f"{n_bad_se} rows not above 0", "0 rows",
          "the QC file itself", n_bad_se == 0)

# --- Check 6: both deCODE files count the same allele. Only then is the
# frequency of the annotation file the frequency of our effect allele.
n_matched = one_value("SELECT count(*) FROM qc WHERE effectAlleleFreq IS NOT NULL")
n_no_match = n_qc - n_matched
n_other_allele = one_value(
    "SELECT count(*) FROM qc WHERE effectAlleleFreq IS NOT NULL AND annotEffectAllele <> effectAllele"
)
print(f"{n_no_match:>12,}  rows without a match in the annotation file (kept, frequency empty)")
add_check(
    "Effect allele is the same in the protein file and the annotation file",
    f"{n_other_allele} of {n_matched} matched rows differ",
    "0 differ",
    "deCODE annotation file",
    n_other_allele == 0,
)

# --- Check 7: frequency between 0 and 1.
n_out_of_range = one_value(
    "SELECT count(*) FROM qc WHERE effectAlleleFreq < 0 OR effectAlleleFreq > 1"
)
add_check("Effect allele frequency is between 0 and 1", f"{n_out_of_range} rows outside",
          "0 rows", "deCODE annotation file", n_out_of_range == 0)

# --- Check 8: the smaller of (f, 1 - f) equals the file's ImpMAF.
maf_tolerance = config["checks"]["maf_tolerance"]
n_maf_differs, max_maf_difference = con.execute(f"""
    SELECT count(*) FILTER (WHERE abs(least(effectAlleleFreq, 1 - effectAlleleFreq) - ImpMAF) > {maf_tolerance}),
           max(abs(least(effectAlleleFreq, 1 - effectAlleleFreq) - ImpMAF))
    FROM qc WHERE effectAlleleFreq IS NOT NULL
""").fetchall()[0]
add_check(
    "Smaller of (f, 1 - f) from the annotation file matches ImpMAF of the protein file",
    f"{n_maf_differs} of {n_matched} rows differ by more than {maf_tolerance}; largest difference {max_maf_difference:.6f}",
    "0 rows differ",
    "deCODE annotation file against protein file",
    n_maf_differs == 0,
)

# --- Check 9: our own -log10 p against the file's.
min_correlation = config["checks"]["min_pvalue_correlation"]
(correlation, largest_difference, n_close, median_ratio) = con.execute("""
    SELECT corr(calc_minus_log10_pval, minus_log10_pval),
           max(abs(calc_minus_log10_pval - minus_log10_pval)),
           count(*) FILTER (WHERE abs(calc_minus_log10_pval - minus_log10_pval) <= 0.01),
           median(calc_minus_log10_pval / minus_log10_pval) FILTER (WHERE minus_log10_pval >= 1)
    FROM qc
""").fetchall()[0]
add_check(
    "Our -log10 p (from Beta and SE) correlates with the file's minus_log10_pval",
    f"correlation {correlation:.6f}",
    f"above {min_correlation}",
    "the protein file itself",
    correlation > min_correlation,
)
# Correlation ignores scale: a wrong unit (natural logarithm, one-sided p)
# would still correlate perfectly. The largest difference would show it.
max_difference = config["checks"]["max_pvalue_difference"]
add_check(
    "Our -log10 p differs from the file's minus_log10_pval by no more than the limit in any row",
    f"largest difference {largest_difference:.4f}",
    f"at most {max_difference}",
    "the protein file itself",
    largest_difference <= max_difference,
)
# --- Reported, not judged: one row is one allele tested at one position.
n_positions = one_value("SELECT count(*) FROM (SELECT DISTINCT Chrom, Pos FROM qc)")
paper_million = config["checks"]["paper_variants_tested"] / 1_000_000
add_check(
    "Rows of the QC file, and the different positions they stand for",
    f"{n_qc} rows at {n_positions} positions",
    f"a position with several alleles has several rows; the paper's {paper_million:.1f} million "
    "variants tested is close to the number of rows, not of positions",
    "the QC file itself; Ferkingstad 2021",
    None,
)
write_csv(tables_dir / "step3_pvalue_comparison.csv", [{
    "rows": n_qc,
    "correlation": round(correlation, 6),
    "largest_absolute_difference": round(largest_difference, 4),
    "rows_within_0.01": n_close,
    "share_within_0.01": round(n_close / n_qc, 6),
    "median_ratio_ours_to_file_where_file_at_least_1": round(median_ratio, 6),
    "effect_allele_column": "effectAllele",
    "genome_build": genome_build,
}])

# --- Rows per frequency class (a look, not a check).
class_rows = []
for freq_class, n, smallest, largest in con.execute("""
    SELECT freq_class, count(*), min(ImpMAF), max(ImpMAF)
    FROM qc GROUP BY freq_class ORDER BY min(ImpMAF) DESC
""").fetchall():
    class_rows.append({
        "freq_class": freq_class,
        "rows": n,
        "share": round(n / n_qc, 4),
        "smallest_ImpMAF": smallest,
        "largest_ImpMAF": largest,
        "genome_build": genome_build,
    })
    print(f"{n:>12,}  {freq_class}")
write_csv(tables_dir / "step3_frequency_classes.csv", class_rows)

write_csv(tables_dir / "step3_checks.csv", checks)
print()
for c in checks:
    print(f"{c['result']}  {c['check']}: ours {c['our_value']}, outside {c['outside_value']}")

n_failed = sum(c["result"] == "FAIL" for c in checks)
n_passed = sum(c["result"] == "PASS" for c in checks)
if n_failed:
    raise SystemExit(f"\nSTOP: {n_failed} of {len(checks)} rows failed.")
print(f"\nAll {n_passed} checks passed ({len(checks) - n_passed} more rows are safeguards or information).")
