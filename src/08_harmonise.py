"""Step 8. The effect of one allele on three traits, counted the same way.

The variant of interest (rs11591147) is looked up in three files:
  - the PCSK9 protein file (deCODE, GRCh38), by rsID,
  - the LDL cholesterol file (GLGC, GRCh37), by rsID,
  - the coronary artery disease file (Aragam 2022, GRCh37), by position,
    because that file has no rsID column.
All three effects are then expressed per copy of the same allele (T). This
is called harmonising. If a file counts the other allele, the sign of beta
flips and the frequency f becomes 1 - f.

Reads the Parquet files of steps 2 and 3 and step1_ensembl_positions.csv.
Writes, in results/tables/:
  harmonised_effects.csv   one row per trait, all per copy of the same allele
  step8_checks.csv         check, our value, outside value, source, result

Run from the project folder:  python src/08_harmonise.py
"""

import csv
import math

import duckdb

from checks import result_text
from common import PROJECT_DIR, load_config, normalise_chromosome
from harmonise import harmonise_to_allele, is_strand_ambiguous, trim_shared_letters
from stats import neglog10_p_from_z

config = load_config()
tables_dir = PROJECT_DIR / "results/tables"
interim_dir = PROJECT_DIR / "data/interim"
rsid = config["variant"]["rsid"]
wanted = config["variant"]["effect_allele"]
gene = config["protein"]["gene"]
outside = config["outside_values"]

con = duckdb.connect()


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
    result = con.execute(sql, params)
    names = [d[0] for d in result.description]
    return [dict(zip(names, row)) for row in result.fetchall()]


checks = []


def add_check(check, our_value, outside_value, source, passed, safeguard=False):
    """passed: True -> PASS, False -> FAIL, None -> INFO (reported, not judged).
    safeguard=True: a test of the program's own bookkeeping (src/checks.py)."""
    checks.append({"check": check, "our_value": our_value, "outside_value": outside_value,
                   "source": source, "result": result_text(passed, safeguard)})


# Where Ensembl puts the variant on each genome build (saved in step 1).
ensembl = {row["genome_build"]: row for row in read_csv(tables_dir / "step1_ensembl_positions.csv")}

# The three sources. "table" is the key in config.yaml, where the column names
# of each file are listed (and were compared with the real headers in step 1).
SOURCES = [
    # (trait, key in config.yaml, Parquet file, column with the sample size)
    (f"{gene} protein level", "pcsk9", "pcsk9_qc.parquet", "N"),
    ("LDL cholesterol", "ldl", "ldl_raw.parquet", "N"),
    ("coronary artery disease", "cad", "cad_raw.parquet", "n"),
]

rows = []
allele_pairs = {}
for trait, key, parquet_file, n_column in SOURCES:
    table = config["tables"][key]
    build = table["genome_build"]
    chromosome = ensembl[build]["chromosome"]
    position = int(ensembl[build]["position"])
    path = interim_dir / parquet_file
    print(f"\n=== {trait}: {parquet_file} ({build})")

    # Every row at the variant's position. The chromosome is written chr1 in
    # the deCODE file and 1 in the others, so it is compared without "chr".
    at_position = [
        row for row in query_dicts(
            f'SELECT * FROM read_parquet(\'{path}\') WHERE "{table["col_pos"]}" = ?', [position])
        if normalise_chromosome(row[table["col_chrom"]]) == chromosome
    ]
    print(f"rows at {chromosome}:{position}: {len(at_position)}")

    # Keep the rows that describe the wanted allele.
    usable = []
    for row in at_position:
        frequency_column = table.get("col_effect_allele_freq", "effectAlleleFreq")
        result = harmonise_to_allele(
            beta=row[table["col_beta"]],
            freq=row[frequency_column],
            effect_allele=row[table["col_effect_allele"]],
            other_allele=row[table["col_other_allele"]],
            wanted_allele=wanted,
        )
        if result is not None:
            usable.append((row, result))
    if len(usable) != 1:
        raise SystemExit(f"STOP: expected one row with allele {wanted} in {parquet_file}, "
                         f"found {len(usable)}")
    row, result = usable[0]

    file_effect = row[table["col_effect_allele"]]
    file_other = row[table["col_other_allele"]]
    effect_short, other_short = trim_shared_letters(file_effect.upper(), file_other.upper())
    other_allele = other_short if effect_short == wanted else effect_short
    allele_pairs[key] = {wanted, other_allele}
    file_rsid = row[table["col_rsid"]] if table["col_rsid"] else ""

    beta = result["beta"]
    se = row[table["col_se"]]
    z = beta / se
    # The file's own -log10 p. The CAD file has only the p-value itself.
    if key == "pcsk9":
        file_neglog10p = row["minus_log10_pval"]
    elif key == "ldl":
        file_neglog10p = row["pvalue_neg_log10"]
    else:
        file_neglog10p = -math.log10(row["p_value"])

    out = {
        "trait": trait,
        "source_table": key,
        "source_file": table["path"],
        "genome_build": build,
        "chromosome": chromosome,
        "position": position,
        "rsid": rsid,
        "found_by": "rsID and position" if rsid in (file_rsid or "").split(",") else "position (file has no rsID column)",
        "effect_allele": wanted,
        "other_allele": other_allele,
        "effect_allele_freq": round(result["freq"], 6),
        "beta": beta,
        "se": se,
        "beta_units": " ".join(table["beta_units"].split()),
        "z": round(z, 4),
        "minus_log10_p_file": round(file_neglog10p, 4),
        "minus_log10_p_from_beta_and_se": round(float(neglog10_p_from_z(z)), 4),
        "n": row[n_column],
        "flipped_from_file": "yes" if result["flipped"] else "no",
        "file_effect_allele": file_effect,
        "file_other_allele": file_other,
        "odds_ratio": round(math.exp(beta), 6) if key == "cad" else "",
        "odds_ratio_in_file": row["odds_ratio"] if key == "cad" else "",
        "cases": row["cases"] if key == "cad" else "",
        "meta_analysis": row["meta_analysis"] if key == "cad" else "",
    }
    rows.append(out)
    print(f"file: effect allele {file_effect}, other {file_other}, beta {row[table['col_beta']]}, "
          f"frequency {row[frequency_column]}")
    print(f"per {wanted} allele: beta {beta}, SE {se}, frequency {out['effect_allele_freq']}, "
          f"flipped: {out['flipped_from_file']}")

write_csv(tables_dir / "harmonised_effects.csv", rows)
by_key = {row["source_table"]: row for row in rows}

# ---------------------------------------------------------------------------
# Checks
# ---------------------------------------------------------------------------
add_check(
    "The variant is found in all three files, at Ensembl's position for each build",
    "; ".join(f"{r['source_table']} {r['chromosome']}:{r['position']} ({r['genome_build']}, {r['found_by']})"
              for r in rows),
    "; ".join(f"{b} {e['chromosome']}:{e['position']}" for b, e in sorted(ensembl.items())),
    "Ensembl (step1_ensembl_positions.csv)",
    len(rows) == 3,
    safeguard=True,      # the script has already stopped if a file had no such row
)
pairs = {key: "/".join(sorted(pair)) for key, pair in allele_pairs.items()}
add_check(
    "All three files describe the same two alleles",
    "; ".join(f"{key} {pair}" for key, pair in pairs.items()),
    "the same pair in each",
    "the files themselves",
    len(set(pairs.values())) == 1,
)
first_pair = sorted(allele_pairs["pcsk9"])
add_check(
    "The two alleles are not a pair whose strand can be confused (A/T or C/G)",
    "/".join(first_pair),
    "not A/T, not C/G",
    "rule for comparing files (the plan, step 8)",
    not is_strand_ambiguous(first_pair[0], first_pair[1]),
)
freq_min = config["checks"]["allele_freq_min"]
freq_max = config["checks"]["allele_freq_max"]
add_check(
    f"Frequency of the {wanted} allele in all three files",
    "; ".join(f"{r['source_table']} {r['effect_allele_freq']}" for r in rows),
    f"between {freq_min} and {freq_max}",
    "the plan (about 1 to 2%; UK Biobank: "
    f"{outside['ukb_olink']['effect_allele_freq']})",
    all(freq_min <= r["effect_allele_freq"] <= freq_max for r in rows),
)
add_check(
    f"The {wanted} allele lowers {gene}",
    f"{by_key['pcsk9']['beta']} SD per allele",
    "negative",
    "step 6 (three measuring methods)",
    by_key["pcsk9"]["beta"] < 0,
)
schmidt = outside["schmidt_2019"]
add_check(
    f"The {wanted} allele lowers LDL cholesterol",
    f"{by_key['ldl']['beta']} per allele ({by_key['ldl']['beta_units'].split(' (')[0]})",
    f"negative; published {schmidt['ldl_mmol_per_allele']} mmol/L per allele "
    f"(95% CI {schmidt['ldl_mmol_per_allele_ci'][0]} to {schmidt['ldl_mmol_per_allele_ci'][1]})",
    "Schmidt 2019 (the UCL study of the plan)",
    by_key["ldl"]["beta"] < 0,
)
# The plan's rough guide for the odds ratio per allele: the published odds
# ratio per 1 mmol/L lower LDL, raised to the power of the mmol/L one allele
# lowers LDL by. Redone here so that the number is not typed by hand.
guide_odds_ratio = schmidt["mi_odds_ratio_per_mmol_lower_ldl"] ** abs(schmidt["ldl_mmol_per_allele"])
add_check(
    f"The {wanted} allele lowers the risk of coronary artery disease",
    f"odds ratio {by_key['cad']['odds_ratio']:.3f} per allele (beta {by_key['cad']['beta']})",
    f"below 1; rough guide {guide_odds_ratio:.2f} = {schmidt['mi_odds_ratio_per_mmol_lower_ldl']} "
    f"to the power {abs(schmidt['ldl_mmol_per_allele'])}",
    "Schmidt 2019, converted as in the plan",
    by_key["cad"]["beta"] < 0,
)
# The size, against a published odds ratio per allele of the same variant.
# Added on 21 Nov 2026, when both numbers were known (config.yaml, lotta_2016).
lotta = outside["lotta_2016"]
lotta_low, lotta_high = lotta["cad_odds_ratio_per_allele_ci"]
add_check(
    f"Odds ratio of coronary artery disease per {wanted} allele lies inside the 95% interval "
    "of a published one",
    f"{by_key['cad']['odds_ratio']:.3f}",
    f"{lotta['cad_odds_ratio_per_allele']} (95% CI {lotta_low} to {lotta_high})",
    "Lotta 2016, Table 2 (CARDIoGRAMplusC4D data, which also contribute to our CAD file)",
    lotta_low <= by_key["cad"]["odds_ratio"] <= lotta_high,
)
add_check(
    "CAD file: the odds ratio column equals exp(beta)",
    f"exp(beta) = {by_key['cad']['odds_ratio']}",
    f"odds_ratio = {by_key['cad']['odds_ratio_in_file']}",
    "the CAD file itself",
    abs(by_key["cad"]["odds_ratio"] - by_key["cad"]["odds_ratio_in_file"]) < 1e-5,
)
p_tolerance = config["checks"]["neglog10p_relative_tolerance"]
add_check(
    f"-log10 p recomputed from beta and SE agrees with each file's own value within {p_tolerance:.0%}",
    "; ".join(f"{r['source_table']} {r['minus_log10_p_from_beta_and_se']}" for r in rows),
    "; ".join(f"{r['source_table']} {r['minus_log10_p_file']}" for r in rows),
    "the three files themselves",
    all(abs(r["minus_log10_p_from_beta_and_se"] - r["minus_log10_p_file"])
        <= p_tolerance * r["minus_log10_p_file"] for r in rows),
)

# --- Reported, not judged.
add_check(
    "Was any effect flipped to count the wanted allele?",
    "; ".join(f"{r['source_table']}: file counts {r['file_effect_allele']}, flipped {r['flipped_from_file']}"
              for r in rows),
    "", "the files themselves", None)
add_check(
    "People behind each estimate for this variant",
    "; ".join(f"{r['source_table']} {int(r['n']):,}" for r in rows)
    + f"; CAD cases {int(round(by_key['cad']['cases'])):,}",
    f"LDL file, all Europeans: {outside['glgc_2021']['european_sample_size']:,}",
    "the files; Graham 2021, Table 1", None)
# The CAD readme lists the studies of each meta-analysis on one line, for
# example:  'Exome' (n=11): UK Biobank, CARDIoGRAMplusC4D-Exome, ...
meta_analysis = by_key["cad"]["meta_analysis"]
cad_readme = (PROJECT_DIR / "data/raw/READMEEU.txt").read_text(encoding="utf-8")
study_lines = [line for line in cad_readme.splitlines() if line.startswith(f"'{meta_analysis}'")]
if len(study_lines) != 1:
    raise SystemExit(f"STOP: the CAD readme has {len(study_lines)} lines for the meta-analysis "
                     f"'{meta_analysis}', expected 1")
studies = [name.strip() for name in study_lines[0].split(":", 1)[1].split(",")]
in_both = [name for name in ("deCODE", "UK Biobank") if name in studies]
add_check(
    "Which CAD meta-analysis the row for this variant comes from",
    f"{meta_analysis} ({len(studies)} studies; among them: {', '.join(in_both) if in_both else 'neither deCODE nor UK Biobank'})",
    "deCODE measured the protein, so the protein data and the CAD data share people",
    "CAD readme (READMEEU.txt)", None)
add_check(
    "People shared between the LDL data and the CAD data",
    f"UK Biobank is {'one' if 'UK Biobank' in studies else 'not one'} of the studies of the CAD meta-analysis "
    f"'{meta_analysis}'",
    " ".join(outside["glgc_2021"]["shared_people"].split()),
    "CAD readme (READMEEU.txt); Graham 2021, Methods (PubMed Central PMC8730582)", None)
ldl_rows = con.execute(f"SELECT count(*) FROM read_parquet('{interim_dir / 'ldl_raw.parquet'}')").fetchall()[0][0]
add_check(
    "Rows in the LDL file",
    f"{ldl_rows:,}",
    f"{outside['glgc_2021']['european_variants']} variants in the European analysis",
    "Graham 2021, Table 1", None)

write_csv(tables_dir / "step8_checks.csv", checks)
print()
for c in checks:
    print(f"{c['result']}  {c['check']}: ours {c['our_value']} | outside {c['outside_value']}")
n_failed = sum(c["result"] == "FAIL" for c in checks)
n_passed = sum(c["result"] == "PASS" for c in checks)
if n_failed:
    raise SystemExit(f"\nSTOP: {n_failed} of {len(checks)} rows failed.")
print(f"\nAll {n_passed} checks passed ({len(checks) - n_passed} more rows are safeguards or information).")
