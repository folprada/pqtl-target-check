"""Write the documents a reader opens first:

  README.md                the front page of the repository
  report/report.md         the two-page report
  report/target_card.md    the target card on its own

The words are in three templates in report/templates/. This script fills
their gaps, written {like_this}, with values that it reads from the tables in
results/tables and from config.yaml. It computes nothing new about the data.
A gap for which the script has no value stops the run.

Run from the project folder, after src/make_verification.py:
    python src/make_report.py
"""

import csv

from checks import markdown_table
from common import PROJECT_DIR, load_config
from report_text import one_row, paragraphs_without_comments, power_of_ten_text, shorten_allele

config = load_config()
tables_dir = PROJECT_DIR / "results/tables"
templates_dir = PROJECT_DIR / "report/templates"
gene = config["protein"]["gene"]
rsid = config["variant"]["rsid"]
settings = config["report"]


def read_csv(name):
    with open(tables_dir / name, encoding="utf-8") as f:
        return list(csv.DictReader(f))


def whole(value):
    """A whole number with commas: 1224401 or "1224401.0" -> "1,224,401"."""
    return f"{int(float(value)):,}"


def fixed(value, decimals=2):
    """A number with a fixed number of decimals: "0.5137" -> "0.51"."""
    return f"{float(value):.{decimals}f}"


# ---------------------------------------------------------------------------
# 1. Read the result tables
# ---------------------------------------------------------------------------
effects = {row["source_table"]: row for row in read_csv("harmonised_effects.csv")}
mr = read_csv("mr_results.csv")
comparison = read_csv("step9_comparison.csv")
loci = read_csv("loci.csv")
loci_summary = read_csv("step5_summary.csv")[0]
our_loci_vs_paper = read_csv("step6_our_loci_vs_paper.csv")
other_methods = [row for row in read_csv("step6_other_methods.csv") if row["rsid"] == rsid]
qc_log = read_csv("qc_log.csv")
lambda_all = one_row(read_csv("lambda.csv"), "group", "all")
plan = read_csv("verification_summary.csv")
counts = read_csv("verification_counts.csv")[0]
f_statistics = one_row(read_csv("step9_checks.csv"), "check",
                       "F-statistic of the instrument for PCSK9 and for LDL")
result_sentence = paragraphs_without_comments(
    (tables_dir / "step9_sentence.md").read_text(encoding="utf-8"))[0]
cis_sentences = paragraphs_without_comments(
    (tables_dir / "step7_sentences.md").read_text(encoding="utf-8"))

# The estimates per 1 mmol/L lower LDL: the main one and the other sizes of 1 SD.
main = one_row(mr, "note", "main result per mmol/L", starts_with=True)
per_mmol = [float(row["odds_ratio"]) for row in mr if row["per"] == "1 mmol/L lower LDL"]
# The comparison rows of the forest plot.
lotta = one_row(comparison, "label", "Lotta 2016", starts_with=True)
schmidt = one_row(comparison, "label", "Schmidt 2019", starts_with=True)
ference = one_row(comparison, "label", "Ference 2016", starts_with=True)
trials = one_row(comparison, "label", "PCSK9 inhibitor trials", starts_with=True)
fourier = one_row(comparison, "label", "FOURIER 2017", starts_with=True)
# The other two ways of measuring the protein.
olink = one_row(other_methods, "method", "UK Biobank", starts_with=True)
immunoassays = one_row(other_methods, "method", "Pott 2022", starts_with=True)
diabetes = config["outside_values"]["schmidt_2019"]

# ---------------------------------------------------------------------------
# 2. The tables inside the documents
# ---------------------------------------------------------------------------
# The three data sets. Each row states its effect allele and its genome build.
effect_text = {
    "pcsk9": f"{fixed(effects['pcsk9']['beta'])} SD of the {gene} level",
    "ldl": f"{fixed(effects['ldl']['beta'])} SD of LDL",
    "cad": f"odds ratio {fixed(effects['cad']['odds_ratio'])}",
}
datasets_rows = []
for key in ("pcsk9", "ldl", "cad"):
    row = effects[key]
    people = whole(row["n"])
    if row["cases"]:
        people += f" ({whole(row['cases'])} cases)"
    datasets_rows.append([config["tables"][key]["what"], people, row["genome_build"],
                          f"{float(row['effect_allele_freq']) * 100:.1f}%", effect_text[key]])
datasets_table = markdown_table(
    ["Data", "People behind this variant", "Genome build",
     f"Frequency of {effects['pcsk9']['effect_allele']}", f"Effect of one {effects['pcsk9']['effect_allele']} allele"],
    datasets_rows)

# The loci, the one at the gene first, then by strength.
loci_rows = []
for row in sorted(loci, key=lambda row: (row["cis_or_trans"] != "cis", int(row["locus"]))):
    loci_rows.append([
        row["locus"],
        row["rsid"].split(",")[0] or "no rsID",
        f"{row['chromosome']}:{whole(row['position'])}",
        shorten_allele(row["effect_allele"]),
        fixed(row["beta"]),
        fixed(row["minus_log10_p"], 1),
        row["cis_or_trans"],
        row["nearest_gene"],
        row["n_significant_rows"],
    ])
loci_table = markdown_table(
    ["Locus", "Lead variant", "Position", "Effect allele", "Beta", "-log10 p", "Label",
     "Nearest gene", "Significant rows"],
    loci_rows)

# The fourteen checks of the plan.
verification_table = markdown_table(
    ["#", "Check", "Expected", "Our value", "Checked against", "Result"],
    [[row["number"], row["check"], row["expected"],
      row["our_value"] + (f" (and {row['further_rows']} more in VERIFICATION.md)"
                          if int(row["further_rows"]) else ""),
      row["checked_against"], row["result"]] for row in plan])
open_checks = [row for row in plan if row["result"] != "PASS"]
if open_checks:
    plan_not_done_text = "not passed or not done yet: " + "; ".join(
        f"check {row['number']} ({row['check']}, {row['result']})" for row in open_checks)
else:
    plan_not_done_text = "none is open"

# The raw files a reader needs.
data_table = markdown_table(
    ["File", "Where it comes from"],
    [[f"`{entry['path'].split('/')[-1]}`", f"{entry['source']} ({entry['source_note']})"]
     for entry in config["raw_files"]])

# ---------------------------------------------------------------------------
# 3. The values for the gaps of the templates
# ---------------------------------------------------------------------------
if settings["repository_url"]:
    url = settings["repository_url"]
    repository = f"<{url}>"
    clone_address = url
    # The badge is a small picture that GitHub keeps up to date: green if the
    # last test run passed.
    test_badge = (f"[![tests]({url}/actions/workflows/tests.yml/badge.svg)]"
                  f"({url}/actions/workflows/tests.yml) "
                  "GitHub runs the tests on its own Linux machine after every upload.")
else:
    repository = "the link will be added when the repository is public"
    clone_address = "<address of this repository>"
    test_badge = "The tests will also run on GitHub once the repository exists."
if settings["licence"]:
    licence_text = (f"The code is under the {settings['licence']} licence, see `LICENSE`. "
                    "The data belong to their providers and are not part of this repository.")
else:
    licence_text = ("No licence has been chosen yet. "
                    "The data belong to their providers and are not part of this repository.")

values = {
    "author": settings["author"],
    "date": settings["date"],
    "repository": repository,
    "clone_address": clone_address,
    "licence_text": licence_text,
    "test_badge": test_badge,
    "ai_statement": " ".join(settings["ai_statement"].split()),
    "gene": gene,
    "seqid": config["protein"]["seqid"],
    "rsid": rsid,
    "alias": config["variant"]["alias"],
    "allele": effects["pcsk9"]["effect_allele"],
    "build_pcsk9": effects["pcsk9"]["genome_build"],
    "build_ldl": effects["ldl"]["genome_build"],
    "result_sentence": result_sentence,
    "cis_sentence_1": cis_sentences[0],
    "cis_sentence_2": cis_sentences[1],
    # quality control and loci
    "rows_raw": whole(qc_log[0]["rows_before"]),
    "rows_qc": whole(qc_log[-1]["rows_after"]),
    "window_mb": f"{config['loci']['window'] / 1_000_000:.0f}",
    "p_threshold": power_of_ten_text(config["significance"]["p_threshold"]),
    "sig_rows": whole(loci_summary["significant_rows"]),
    "sig_positions": whole(loci_summary["significant_positions"]),
    "n_loci": loci_summary["loci"],
    "n_trans_same": loci_summary["trans_loci_on_the_gene_chromosome"],
    "n_same_lead": str(sum(row["relation_to_paper"] == "same lead variant as the paper"
                           for row in our_loci_vs_paper)),
    "lambda_all": fixed(lambda_all["lambda"]),
    # the three effects of one allele
    "pcsk9_sd": fixed(abs(float(effects["pcsk9"]["beta"]))),
    "pcsk9_neglog10p": fixed(effects["pcsk9"]["minus_log10_p_file"], 1),
    "pcsk9_n": whole(effects["pcsk9"]["n"]),
    "ldl_sd": fixed(abs(float(effects["ldl"]["beta"]))),
    "ldl_n": whole(effects["ldl"]["n"]),
    "cad_or_allele": fixed(effects["cad"]["odds_ratio"]),
    "cad_cases": whole(effects["cad"]["cases"]),
    "ukb_beta": fixed(olink["outside_beta"]),
    "pott_beta": fixed(immunoassays["outside_beta"]),
    # Mendelian randomization
    "main_or": fixed(main["odds_ratio"]),
    "main_ci_low": fixed(main["odds_ratio_ci_low"]),
    "main_ci_high": fixed(main["odds_ratio_ci_high"]),
    "sens_min": fixed(min(per_mmol)),
    "sens_max": fixed(max(per_mmol)),
    "sd_main": f"{config['mr']['mmol_l_per_sd_main']} mmol/L",
    "f_statistics": f_statistics["our_value"],
    "lotta_or": fixed(lotta["ratio"]),
    "schmidt_or": fixed(schmidt["ratio"]),
    "ference_or": fixed(ference["ratio"]),
    "trials_or": fixed(trials["ratio"]),
    "fourier_hr": fixed(fourier["ratio"]),
    "fourier_years": str(config["outside_values"]["fourier_2017"]["follow_up_years"]),
    "t2dm_or": fixed(diabetes["t2dm_odds_ratio_per_mmol_lower_ldl"]),
    "t2dm_ci_low": fixed(diabetes["t2dm_odds_ratio_per_mmol_lower_ldl_ci"][0]),
    "t2dm_ci_high": fixed(diabetes["t2dm_odds_ratio_per_mmol_lower_ldl_ci"][1]),
    # checks
    "plan_total": counts["plan_checks"],
    "plan_passed": counts["plan_checks_passed"],
    "plan_not_done_text": plan_not_done_text,
    "pipeline_checks": counts["pipeline_checks"],
    "tests": counts["tests"].split()[0],
    # tables
    "datasets_table": datasets_table,
    "loci_table": loci_table,
    "verification_table": verification_table,
    "data_table": data_table,
}

# ---------------------------------------------------------------------------
# 4. Fill the templates and write the documents
# ---------------------------------------------------------------------------
def fill(template_name):
    """Read a template and put the values into its gaps."""
    template = (templates_dir / template_name).read_text(encoding="utf-8")
    try:
        return template.format_map(values)
    except KeyError as missing:
        raise SystemExit(f"STOP: the template {template_name} has a gap {missing} "
                         "for which src/make_report.py has no value")


# The target card first: the two other documents contain it.
values["target_card"] = fill("target_card.md").strip()
card_note = (f"All effects are per copy of the {values['allele']} allele of {rsid}. Positions are "
             f"{values['build_pcsk9']} in deCODE's files and {values['build_ldl']} in the LDL and "
             "coronary disease files.")
documents = {
    PROJECT_DIR / "report/target_card.md":
        "<!-- Made by src/make_report.py from report/templates/target_card.md and the tables in "
        "results/tables. Do not edit by hand. -->\n\n"
        f"# Target card: {gene}\n\n{values['target_card']}\n\n{card_note}\n",
    PROJECT_DIR / "report/report.md": fill("report.md"),
    PROJECT_DIR / "README.md": fill("readme.md"),
}
for path, text in documents.items():
    path.write_text(text, encoding="utf-8")
    print(f"Wrote {path}")
