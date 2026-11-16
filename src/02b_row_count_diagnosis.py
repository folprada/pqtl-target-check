"""Step 2b. Why does the protein file have 30.8 million rows and not 27.2 million?

Step 1 found more rows in the protein file than the paper tested variants.
The suspicion: the file still holds the variants of deCODE's excluded list.
This script counts how the variant names (column Name) of the three deCODE
tables overlap. It only counts. Nothing is removed; that is step 3.

Writes results/tables/step2_row_count_diagnosis.csv.

Needs the Parquet files of step 2a.
Run from the project folder:  python src/02b_row_count_diagnosis.py
"""

import csv

import duckdb

from common import PROJECT_DIR, load_config

config = load_config()
interim_dir = PROJECT_DIR / "data/interim"

con = duckdb.connect()
con.execute("SET memory_limit = '8GB'")
con.execute(f"SET temp_directory = '{interim_dir / 'duckdb_tmp'}'")

# Give the three Parquet files short names for the queries below.
for name in ["pcsk9", "annotation", "excluded"]:
    con.execute(
        f"CREATE VIEW {name} AS SELECT * FROM read_parquet('{interim_dir / (name + '_raw.parquet')}')"
    )

# Each line: (what is counted, the query). "Name IN (SELECT Name FROM x)" keeps
# a row if its Name occurs in table x. It never multiplies rows, unlike a join.
QUESTIONS = [
    ("protein file: rows",
     "SELECT count(*) FROM pcsk9"),
    ("protein file: different Names",
     "SELECT count(DISTINCT Name) FROM pcsk9"),
    ("excluded list: rows",
     "SELECT count(*) FROM excluded"),
    ("excluded list: different Names",
     "SELECT count(DISTINCT Name) FROM excluded"),
    ("annotation file: rows",
     "SELECT count(*) FROM annotation"),
    ("annotation file: different Names",
     "SELECT count(DISTINCT Name) FROM annotation"),
    ("protein file rows whose Name is in the excluded list",
     "SELECT count(*) FROM pcsk9 WHERE Name IN (SELECT Name FROM excluded)"),
    ("protein file rows whose Name is NOT in the excluded list",
     "SELECT count(*) FROM pcsk9 WHERE Name NOT IN (SELECT Name FROM excluded)"),
    ("excluded list rows whose Name is NOT in the protein file",
     "SELECT count(*) FROM excluded WHERE Name NOT IN (SELECT Name FROM pcsk9)"),
    ("annotation rows whose Name is in the excluded list",
     "SELECT count(*) FROM annotation WHERE Name IN (SELECT Name FROM excluded)"),
    ("annotation rows whose Name is NOT in the protein file",
     "SELECT count(*) FROM annotation WHERE Name NOT IN (SELECT Name FROM pcsk9)"),
    ("protein file rows that are in neither the excluded list nor the annotation file",
     "SELECT count(*) FROM pcsk9 WHERE Name NOT IN (SELECT Name FROM excluded) "
     "AND Name NOT IN (SELECT Name FROM annotation)"),
    ("protein file rows not in the excluded list and in the annotation file",
     "SELECT count(*) FROM pcsk9 WHERE Name NOT IN (SELECT Name FROM excluded) "
     "AND Name IN (SELECT Name FROM annotation)"),
]

rows = []
for what, sql in QUESTIONS:
    n = con.execute(sql).fetchall()[0][0]
    print(f"{n:>12,}  {what}")
    rows.append({"count": n, "what": what, "genome_build": "GRCh38", "query": sql})

paper = config["checks"]["paper_variants_tested"]
print(f"{paper:>12,}  variants tested according to the paper (config.yaml)")
rows.append({"count": paper, "what": "variants tested according to the paper",
             "genome_build": "GRCh38", "query": "config.yaml, Ferkingstad 2021"})

out_path = PROJECT_DIR / "results/tables/step2_row_count_diagnosis.csv"
with open(out_path, "w", newline="", encoding="utf-8") as f:
    writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    writer.writeheader()
    writer.writerows(rows)
print(f"Wrote {out_path} ({len(rows)} rows)")
