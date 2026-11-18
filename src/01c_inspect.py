"""Step 1c. Look into each of the five big tables before any analysis.

For every table this script
  1. compares the real header with the column names in config.yaml,
  2. counts the data rows,
  3. finds the rows of the variant rs11591147 (by rsID and by position).

It then runs the Step 1 checks and writes four small tables:
  results/tables/step1_file_summary.csv   one row per table
  results/tables/step1_variant_rows.csv   the rows found for the variant
  results/tables/step1_checks.csv         check, our value, outside value, result
and stops with an error if any check fails.

The row count is done by plain line reading on purpose. Step 2 converts the
files with DuckDB, and its row count is then checked against this one, which
was made in a different way.

Needs results/tables/step1_ensembl_positions.csv (made by step 1b).
Run from the project folder:  python src/01c_inspect.py
"""

import csv
import time

from common import PROJECT_DIR, load_config, scan_table

config = load_config()
rsid = config["variant"]["rsid"]
tables_dir = PROJECT_DIR / "results/tables"

# --- The outside source: where Ensembl puts the variant on each genome build.
ensembl = {}
with open(tables_dir / "step1_ensembl_positions.csv", encoding="utf-8") as f:
    for row in csv.DictReader(f):
        if row["genome_build"] in ensembl:
            raise SystemExit(f"STOP: Ensembl gives two places on {row['genome_build']}")
        ensembl[row["genome_build"]] = row

# --- Read every table once.
summary_rows = []
variant_rows = []
scans = {}
for name, table in config["tables"].items():
    build = table["genome_build"]
    chromosome = ensembl[build]["chromosome"]
    position = int(ensembl[build]["position"])
    print(f"\n=== {name}: {table['path']} ({build})")
    start = time.time()
    scan = scan_table(
        PROJECT_DIR / table["path"],
        rsid=rsid,
        chromosome=chromosome,
        position=position,
        col_chrom=table["col_chrom"],
        col_pos=table["col_pos"],
        col_rsid=table["col_rsid"],
    )
    scans[name] = scan
    print(f"read in {time.time() - start:.0f} seconds")
    print("header:", scan["header"])
    for fields in scan["first_rows"]:
        print("row:   ", fields)
    print(f"data rows: {scan['n_rows']:,}")
    print(f"rows with a wrong number of fields: {scan['n_wrong_width']:,}")
    print(f"rows found for {rsid} or chr{chromosome}:{position}: {len(scan['matches'])}")

    # Rule 1: never guess a column name. The file decides, not config.yaml.
    header_ok = scan["header"] == table["columns"]
    if not header_ok:
        raise SystemExit(
            f"STOP: header of {name} differs from config.yaml.\n"
            f"file:   {scan['header']}\nconfig: {table['columns']}"
        )

    summary_rows.append({
        "table": name,
        "file": table["path"],
        "genome_build": build,
        "effect_allele_column": table["col_effect_allele"],
        "n_columns": len(scan["header"]),
        "n_data_rows": scan["n_rows"],
        "n_rows_wrong_field_count": scan["n_wrong_width"],
        "header_equals_config": header_ok,
        "windows_line_ends": scan["has_windows_ends"],
        "n_rows_found_for_variant": len(scan["matches"]),
    })

    for how, row in scan["matches"]:
        print("found:", how, row)

        # Optional columns: not every table has them.
        def value(key):
            column = table.get(key)
            return row[column].strip() if column else ""

        variant_rows.append({
            "table": name,
            "genome_build": build,
            "matched_by": how,
            "chromosome": value("col_chrom"),
            "position": value("col_pos"),
            "rsid": value("col_rsid"),
            "effect_allele": value("col_effect_allele"),
            "other_allele": value("col_other_allele"),
            "effect_allele_freq": value("col_effect_allele_freq"),
            "beta": value("col_beta"),
            "se": value("col_se"),
            "beta_units": " ".join(table.get("beta_units", "").split()),
            "full_row": "; ".join(f"{k}={v.strip()}" for k, v in row.items()),
        })


def write_csv(path, rows):
    with open(path, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)
    print(f"Wrote {path} ({len(rows)} rows)")


print()
write_csv(tables_dir / "step1_file_summary.csv", summary_rows)
write_csv(tables_dir / "step1_variant_rows.csv", variant_rows)

# --- The checks. Each one compares our value with a value from outside.
checks = []


def add_check(check, our_value, outside_value, source, passed):
    checks.append({
        "check": check,
        "our_value": our_value,
        "outside_value": outside_value,
        "source": source,
        "result": "PASS" if passed else "FAIL",
    })


# Not a check: the row count of the protein file against the paper.
# The raw file holds 30.8 million rows, the paper tested 27.2 million variants.
# The raw file still contains the variants of deCODE's excluded list (step 2b
# counts them), so the two numbers cannot be compared here. The comparison is
# made in step 3, after the excluded variants are removed. See NOTES.md,
# items 10, 17 and 26.
n_paper = config["checks"]["paper_variants_tested"]
n_pcsk9 = scans["pcsk9"]["n_rows"]
print(f"For information: {n_pcsk9:,} rows in the raw protein file, "
      f"{n_paper:,} variants tested in the paper. Compared in step 3.")

# Check B: the positions written in the plan equal Ensembl's.
for build, key in [("GRCh38", "guide_position_grch38"), ("GRCh37", "guide_position_grch37")]:
    add_check(
        f"Position of {rsid} in the plan, {build}",
        f"1:{config['variant'][key]}",
        f"{ensembl[build]['chromosome']}:{ensembl[build]['position']}",
        f"Ensembl {build}",
        ensembl[build]["chromosome"] == "1"
        and config["variant"][key] == int(ensembl[build]["position"]),
    )

# Check C: in every table with an rsID column, the rsID is found, and always at
# Ensembl's position for that table's genome build. This confirms the build.
# The excluded list is handled in check E: the variant should not be there.
for name, table in config["tables"].items():
    if table["col_rsid"] is None or name == "excluded":
        continue
    build = table["genome_build"]
    hows = [how for how, row in scans[name]["matches"] if how != "position only"]
    add_check(
        f"{rsid} in table {name}: found by rsID, at Ensembl's {build} position",
        f"{len(hows)} rows by rsID, {hows.count('rsid and position')} of them at the position",
        f"{ensembl[build]['chromosome']}:{ensembl[build]['position']}",
        f"Ensembl {build}",
        len(hows) >= 1 and all(how == "rsid and position" for how in hows),
    )

# Check D: the CAD table has no rsIDs. There must be a row at Ensembl's GRCh37
# position whose two alleles are among the alleles Ensembl lists.
ensembl_alleles = set(ensembl["GRCh37"]["alleles"].split("/"))
cad = config["tables"]["cad"]
cad_alleles = [
    {row[cad["col_effect_allele"]].upper(), row[cad["col_other_allele"]].upper()}
    for how, row in scans["cad"]["matches"]
]
add_check(
    "CAD table: a row at Ensembl's GRCh37 position with Ensembl's alleles",
    "; ".join("/".join(sorted(a)) for a in cad_alleles) or "no row",
    f"alleles among {ensembl['GRCh37']['alleles']}",
    "Ensembl GRCh37",
    len(cad_alleles) >= 1 and all(a <= ensembl_alleles for a in cad_alleles),
)

# Check E: the variant must not be in deCODE's list of variants to drop.
n_excluded = len(scans["excluded"]["matches"])
add_check(
    f"{rsid} is not in deCODE's excluded list",
    f"{n_excluded} rows",
    "0 rows",
    "deCODE excluded-variants file",
    n_excluded == 0,
)

# Check F: every data row has as many fields as the header.
n_wrong = sum(scan["n_wrong_width"] for scan in scans.values())
add_check(
    "Rows with a wrong number of fields, all five tables",
    n_wrong,
    0,
    "the files themselves",
    n_wrong == 0,
)

write_csv(tables_dir / "step1_checks.csv", checks)
print()
for c in checks:
    print(f"{c['result']}  {c['check']}: ours {c['our_value']}, outside {c['outside_value']}")

n_failed = sum(c["result"] == "FAIL" for c in checks)
if n_failed:
    raise SystemExit(f"\nSTOP: {n_failed} of {len(checks)} checks failed.")
print(f"\nAll {len(checks)} checks passed.")
