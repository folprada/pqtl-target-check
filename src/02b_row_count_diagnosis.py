"""Step 2b. Why does the protein file have 30.8 million rows and not 27.2 million?

Step 1 found more rows in the protein file than the paper tested variants.
The suspicion: the file still holds the variants of deCODE's excluded list.
This script counts how the variant names (column Name) of the three deCODE
tables overlap. It only counts. Nothing is removed; that is step 3.

It also asks where in the genome the protein file lacks variants that deCODE
lists (in the annotation file or the excluded list), and whether the region
around rs11591147 is affected.

Writes results/tables/step2_row_count_diagnosis.csv   the counts
       results/tables/step2_missing_regions.csv       stretches of 1 Mb where more
                                                      than half of the listed
                                                      variants are absent

Needs the Parquet files of step 2a and the Ensembl position of step 1b.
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

# --- Where are the listed variants that the protein file lacks?
# "listed" = every variant deCODE names, in the annotation file or the excluded
# list. UNION (without ALL) drops rows that are exactly the same.
con.execute("""
    CREATE VIEW listed AS
    SELECT Chrom, Pos, Name FROM annotation
    UNION
    SELECT Chrom, Pos, Name FROM excluded
""")
con.execute("CREATE TABLE absent AS SELECT * FROM listed WHERE Name NOT IN (SELECT Name FROM pcsk9)")

# Cut the genome into stretches of 1 Mb (one million positions). Pos // 1000000
# is the whole-number division: positions 46,000,000 to 46,999,999 give 46.
con.execute("""
    CREATE TABLE stretches AS
    SELECT l.Chrom, l.Pos // 1000000 AS mb,
           count(*) AS n_listed,
           count(a.Name) AS n_absent
    FROM listed l LEFT JOIN absent a ON l.Name = a.Name
    GROUP BY l.Chrom, l.Pos // 1000000
""")

# The window of 1 Mb on each side of the variant, at its Ensembl position.
with open(PROJECT_DIR / "results/tables/step1_ensembl_positions.csv", encoding="utf-8") as f:
    grch38 = [row for row in csv.DictReader(f) if row["genome_build"] == "GRCh38"][0]
chrom = "chr" + grch38["chromosome"]
start = int(grch38["position"]) - 1_000_000
end = int(grch38["position"]) + 1_000_000
rsid = config["variant"]["rsid"]

MORE_QUESTIONS = [
    ("variants listed by deCODE (annotation file or excluded list)",
     "SELECT count(*) FROM listed"),
    ("listed variants that the protein file lacks",
     "SELECT count(*) FROM absent"),
    ("of these, in 1-Mb stretches where more than half of the listed variants are absent",
     "SELECT coalesce(sum(n_absent), 0) FROM stretches WHERE n_absent > n_listed / 2.0"),
    ("number of such 1-Mb stretches",
     "SELECT count(*) FROM stretches WHERE n_absent > n_listed / 2.0"),
    (f"listed variants within 1 Mb of {rsid} ({chrom}:{start}-{end})",
     f"SELECT count(*) FROM listed WHERE Chrom = '{chrom}' AND Pos BETWEEN {start} AND {end}"),
    (f"of these, absent from the protein file",
     f"SELECT count(*) FROM absent WHERE Chrom = '{chrom}' AND Pos BETWEEN {start} AND {end}"),
]
print()
for what, sql in MORE_QUESTIONS:
    n = con.execute(sql).fetchall()[0][0]
    print(f"{n:>12,}  {what}")
    rows.append({"count": n, "what": what, "genome_build": "GRCh38", "query": sql})


def write_csv(path, rows):
    with open(path, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)
    print(f"Wrote {path} ({len(rows)} rows)")


write_csv(PROJECT_DIR / "results/tables/step2_row_count_diagnosis.csv", rows)

# The stretches where more than half is absent, with their neighbours in view:
# the first and last absent position tell where each hole begins and ends.
region_rows = []
for chromosome, mb, n_listed, n_absent, first_absent, last_absent in con.execute("""
    SELECT s.Chrom, s.mb, s.n_listed, s.n_absent, min(a.Pos), max(a.Pos)
    FROM stretches s JOIN absent a ON a.Chrom = s.Chrom AND a.Pos // 1000000 = s.mb
    WHERE s.n_absent > s.n_listed / 2.0
    GROUP BY s.Chrom, s.mb, s.n_listed, s.n_absent
    ORDER BY s.Chrom, s.mb
""").fetchall():
    region_rows.append({
        "genome_build": "GRCh38",
        "chromosome": chromosome,
        "stretch_from": mb * 1_000_000,
        "stretch_to": mb * 1_000_000 + 999_999,
        "n_listed": n_listed,
        "n_absent": n_absent,
        "percent_absent": round(100 * n_absent / n_listed, 1),
        "first_absent_position": first_absent,
        "last_absent_position": last_absent,
    })
    print(region_rows[-1])
write_csv(PROJECT_DIR / "results/tables/step2_missing_regions.csv", region_rows)
