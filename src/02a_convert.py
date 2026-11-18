"""Step 2a. Convert the five big text tables to Parquet, with declared types.

Parquet is a compressed, column-based file format. A query on a Parquet file
takes seconds where the same query on the raw text takes minutes.

Nothing is filtered here: every raw row becomes one Parquet row. The column
types come from config.yaml (column_types). A value that does not fit its
declared type stops the run, so no value is changed silently.

After the conversion the script checks its own work:
  A. each Parquet file has as many rows as step 1 counted in the raw file,
  B. each column has the declared type,
  C. the rows of rs11591147 hold the same values as the raw rows saved in step 1.

Writes data/interim/<table>_raw.parquet and, in results/tables/:
  step2_conversion_log.csv   rows in and out
  step2_columns.csv          type and number of empty values per column
  step2_chromosomes.csv      rows per chromosome
  step2_checks.csv           check, our value, outside value, result

Needs the step 1 tables in results/tables.
Run from the project folder:  python src/02a_convert.py
"""

import csv
import time

import duckdb

from common import PROJECT_DIR, convert_table, load_config

config = load_config()
interim_dir = PROJECT_DIR / "data/interim"
tables_dir = PROJECT_DIR / "results/tables"

# The type names of config.yaml and what DuckDB calls them.
DUCKDB_TYPE = {
    "text": "VARCHAR",
    "text_or_missing": "VARCHAR",
    "integer": "BIGINT",
    "decimal": "DOUBLE",
}

con = duckdb.connect()
# Use at most 8 GB of memory (Linux sees 15 GB) and put overflow on disk.
con.execute("SET memory_limit = '8GB'")
con.execute(f"SET temp_directory = '{interim_dir / 'duckdb_tmp'}'")


def query(sql, params=None):
    """Run a query and return all result rows as a list of tuples."""
    return con.execute(sql, params).fetchall()


def write_csv(path, rows):
    with open(path, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)
    print(f"Wrote {path} ({len(rows)} rows)")


# Row counts of the raw files, counted in step 1 by plain line reading.
step1_rows = {}
with open(tables_dir / "step1_file_summary.csv", encoding="utf-8") as f:
    for row in csv.DictReader(f):
        step1_rows[row["table"]] = int(row["n_data_rows"])

log_rows = []
column_rows = []
chromosome_rows = []
checks = []


def add_check(check, our_value, outside_value, source, passed):
    checks.append({
        "check": check,
        "our_value": our_value,
        "outside_value": outside_value,
        "source": source,
        "result": "PASS" if passed else "FAIL",
    })


for name, table in config["tables"].items():
    raw_path = PROJECT_DIR / table["path"]
    parquet_path = interim_dir / f"{name}_raw.parquet"
    column_types = table["column_types"]
    print(f"\n=== {name}: {table['path']} -> {parquet_path.name}")

    # The declared types must cover exactly the columns checked in step 1.
    if list(column_types) != table["columns"]:
        raise SystemExit(f"STOP: column_types of {name} do not match its columns in config.yaml")

    # --- Convert.
    start = time.time()
    n_written = convert_table(con, raw_path, parquet_path, column_types,
                              table.get("missing_text", []))
    seconds = time.time() - start

    # --- Check A: the row count, read back from the Parquet file.
    n_parquet = query(f"SELECT count(*) FROM read_parquet('{parquet_path}')")[0][0]
    print(f"rows in raw file (step 1): {step1_rows[name]:,}")
    print(f"rows in Parquet file:      {n_parquet:,}   ({seconds:.0f} seconds)")
    add_check(
        f"Rows in {parquet_path.name}",
        n_parquet,
        step1_rows[name],
        "line count of the raw file, step 1",
        n_parquet == step1_rows[name] and n_written == step1_rows[name],
    )
    log_rows.append({
        "table": name,
        "genome_build": table["genome_build"],
        "effect_allele_column": table["col_effect_allele"],
        "raw_file": table["path"],
        "parquet_file": f"data/interim/{parquet_path.name}",
        "rows_raw_step1": step1_rows[name],
        "rows_parquet": n_parquet,
        "raw_bytes": raw_path.stat().st_size,
    })
    # The size of the Parquet file and the time are only printed, not saved:
    # they differ a little from run to run, and a saved table should come out
    # the same every time.
    print(f"Parquet file size: {parquet_path.stat().st_size:,} bytes")

    # --- Check B: the types DuckDB reports for the Parquet file.
    described = query(f"DESCRIBE SELECT * FROM read_parquet('{parquet_path}')")
    parquet_types = {row[0]: row[1] for row in described}
    wrong_types = []
    for column, declared in column_types.items():
        name_sql = f'"{column}"'
        # count(*) counts rows, count(column) counts rows where it is not empty.
        n_empty = query(
            f"SELECT count(*) - count({name_sql}) FROM read_parquet('{parquet_path}')"
        )[0][0]
        if parquet_types[column] != DUCKDB_TYPE[declared]:
            wrong_types.append(column)
        column_rows.append({
            "table": name,
            "column": column,
            "declared_type": declared,
            "parquet_type": parquet_types[column],
            "n_rows": n_parquet,
            "n_empty": n_empty,
        })
        print(f"  {column:24} {declared:16} {parquet_types[column]:8} empty: {n_empty:,}")
    add_check(
        f"Column types in {parquet_path.name}",
        f"{len(column_types) - len(wrong_types)} of {len(column_types)} as declared",
        "all as declared",
        "config.yaml",
        not wrong_types,
    )

    # --- Rows per chromosome (a look, not a check).
    chrom_sql = f'"{table["col_chrom"]}"'
    for chromosome, n in query(
        f"SELECT {chrom_sql}, count(*) FROM read_parquet('{parquet_path}') "
        f"GROUP BY {chrom_sql} ORDER BY count(*) DESC"
    ):
        chromosome_rows.append({"table": name, "genome_build": table["genome_build"],
                                "chromosome": chromosome, "n_rows": n})

# --- Check C: the rows of the variant. Step 1 saved the raw text of the main
# columns. The Parquet file must hold exactly one row for each, with the same
# values. Text is compared as text, numbers as numbers.
COLUMNS_TO_COMPARE = [
    # (column in step1_variant_rows.csv, key in config.yaml)
    ("rsid", "col_rsid"),
    ("effect_allele_freq", "col_effect_allele_freq"),
    ("beta", "col_beta"),
    ("se", "col_se"),
]
with open(tables_dir / "step1_variant_rows.csv", encoding="utf-8") as f:
    step1_variant_rows = list(csv.DictReader(f))

for raw in step1_variant_rows:
    name = raw["table"]
    table = config["tables"][name]
    parquet_path = interim_dir / f"{name}_raw.parquet"
    found = con.execute(
        f"""SELECT * FROM read_parquet('{parquet_path}')
            WHERE "{table['col_chrom']}" = ?
              AND "{table['col_pos']}" = ?
              AND "{table['col_effect_allele']}" = ?
              AND "{table['col_other_allele']}" = ?""",
        [raw["chromosome"], int(raw["position"]), raw["effect_allele"], raw["other_allele"]],
    )
    column_names = [d[0] for d in found.description]
    rows = found.fetchall()

    differences = []
    if len(rows) != 1:
        differences.append(f"{len(rows)} rows found")
    else:
        row = dict(zip(column_names, rows[0]))
        for step1_column, key in COLUMNS_TO_COMPARE:
            column = table.get(key)
            if not column:
                continue
            raw_text = raw[step1_column]
            value = row[column]
            if table["column_types"][column] == "decimal":
                same = float(raw_text) == value
            else:
                same = raw_text == value
            print(f"  {name}.{column}: raw text {raw_text!r}, Parquet {value!r}")
            if not same:
                differences.append(f"{column}: raw {raw_text!r}, Parquet {value!r}")
    add_check(
        f"Row of {config['variant']['rsid']} in {parquet_path.name} equals the raw row",
        "; ".join(differences) or "1 row, all compared values equal",
        "1 row, all compared values equal",
        "raw row saved in step 1 (step1_variant_rows.csv)",
        not differences,
    )

print()
write_csv(tables_dir / "step2_conversion_log.csv", log_rows)
write_csv(tables_dir / "step2_columns.csv", column_rows)
write_csv(tables_dir / "step2_chromosomes.csv", chromosome_rows)
write_csv(tables_dir / "step2_checks.csv", checks)
print()
for c in checks:
    print(f"{c['result']}  {c['check']}: ours {c['our_value']}, outside {c['outside_value']}")

n_failed = sum(c["result"] == "FAIL" for c in checks)
if n_failed:
    raise SystemExit(f"\nSTOP: {n_failed} of {len(checks)} checks failed.")
print(f"\nAll {len(checks)} checks passed.")
