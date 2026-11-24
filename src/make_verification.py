"""Write VERIFICATION.md: the fourteen checks of the project plan, filled in.

This script computes nothing new about the data. Every result it writes is
read from a check table in results/tables that one of the steps 1 to 9 wrote.
It does four things:
  1. reads the check tables,
  2. finds, for each of the fourteen checks, the rows that config.yaml names
     (verification_document), and stops if a named row does not exist,
  3. runs the tests and notes how many passed,
  4. writes VERIFICATION.md in the project folder, and two small tables with
     the same results for the report (verification_summary.csv, one row per
     check of the plan, and verification_counts.csv).

Run from the project folder, after steps 1 to 9:  python src/make_verification.py
"""

import csv
import subprocess
import sys

from checks import count_results, markdown_table, overall_result
from common import PROJECT_DIR, load_config

config = load_config()
document = config["verification_document"]
tables_dir = PROJECT_DIR / "results/tables"
output_path = PROJECT_DIR / "VERIFICATION.md"


def read_csv(path):
    with open(path, encoding="utf-8") as f:
        return list(csv.DictReader(f))


def write_csv(path, rows):
    with open(path, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)
    print(f"Wrote {path} ({len(rows)} rows)")


def link(table):
    """A Markdown link to a file in results/tables."""
    return f"[{table}](results/tables/{table})"


def step_name(step):
    """ "step 3" for a step of the analysis; the plain name for anything else."""
    return f"step {step}" if str(step).isdigit() else str(step)


def one_line(text):
    """A note from config.yaml as one line (YAML may end it with a line break)."""
    return " ".join(text.split())


# ---------------------------------------------------------------------------
# 1. Read the check tables
# ---------------------------------------------------------------------------
check_tables = {}     # file name -> its rows
step_of_table = {}    # file name -> number of the step that wrote it
for entry in document["check_tables"]:
    check_tables[entry["table"]] = read_csv(tables_dir / entry["table"])
    step_of_table[entry["table"]] = entry["step"]


def find_row(table, check_text):
    """The one row of a check table with this text in the column "check"."""
    matches = [row for row in check_tables[table] if row["check"] == check_text]
    if len(matches) != 1:
        raise SystemExit(f"STOP: {table} has {len(matches)} rows with the check "
                         f"'{check_text}', expected exactly 1. "
                         "Correct verification_document in config.yaml.")
    return matches[0]


# ---------------------------------------------------------------------------
# 2. Run the tests
# ---------------------------------------------------------------------------
# "-q" makes pytest end with one short line, for example "62 passed in 3.41s".
tests = subprocess.run([sys.executable, "-m", "pytest", "-q"], cwd=PROJECT_DIR,
                       capture_output=True, text=True)
if tests.returncode != 0:
    print(tests.stdout)
    raise SystemExit("STOP: the tests do not pass. VERIFICATION.md was not written.")
last_line = tests.stdout.strip().splitlines()[-1]
tests_summary = last_line.split(" in ")[0]        # drop the run time: "62 passed"
print(f"Tests: {tests_summary}")

for entry in document["required_tests"]:
    test_file = (PROJECT_DIR / entry["file"]).read_text(encoding="utf-8")
    if f"def {entry['test']}(" not in test_file:
        raise SystemExit(f"STOP: {entry['file']} has no test named {entry['test']}")

# ---------------------------------------------------------------------------
# 3. The fourteen checks
# ---------------------------------------------------------------------------
fourteen = []
for entry in document["fourteen_checks"]:
    rows = [dict(find_row(table, text), table=table) for table, text in entry["rows"]]
    result = overall_result([row["result"] for row in rows])
    # The value shown in the short table: that of the first row named.
    if rows:
        value = rows[0]["our_value"]
    else:
        value = entry["value_without_rows"].format(tests=tests_summary)
    fourteen.append({"entry": entry, "rows": rows, "result": result, "value": value,
                     "further_rows": max(len(rows) - 1, 0)})

n_pass = sum(item["result"] == "PASS" for item in fourteen)
failed = [str(item["entry"]["number"]) for item in fourteen if item["result"] == "FAIL"]
not_done = [str(item["entry"]["number"]) for item in fourteen if item["result"] == "NOT DONE"]
headline = f"{n_pass} of {len(fourteen)} checks pass."
if failed:
    headline += f" {len(failed)} failed: number {', '.join(failed)}."
if not_done:
    headline += f" {len(not_done)} not done yet: number {', '.join(not_done)}."
print(headline)

# All rows of all check tables, counted by result.
total = {"PASS": 0, "FAIL": 0, "INFO": 0, "SAFEGUARD": 0}
for entry in document["check_tables"]:
    counts = count_results([row["result"] for row in check_tables[entry["table"]]])
    for name in total:
        total[name] += counts[name]

# The same results as small tables, for src/make_report.py.
write_csv(tables_dir / "verification_summary.csv", [
    {"number": item["entry"]["number"], "check": item["entry"]["check"],
     "expected": item["entry"]["expected"], "our_value": item["value"],
     "further_rows": item["further_rows"],
     "checked_against": item["entry"]["checked_against"], "result": item["result"]}
    for item in fourteen])
write_csv(tables_dir / "verification_counts.csv", [{
    "plan_checks": len(fourteen),
    "plan_checks_passed": n_pass,
    "plan_checks_failed": len(failed),
    "plan_checks_not_done": len(not_done),
    "pipeline_checks": total["PASS"] + total["FAIL"],
    "pipeline_checks_passed": total["PASS"],
    "pipeline_checks_failed": total["FAIL"],
    "safeguard_rows": total["SAFEGUARD"],
    "information_rows": total["INFO"],
    "tests": tests_summary,
}])

# ---------------------------------------------------------------------------
# 4. Write the document
# ---------------------------------------------------------------------------
allele = config["variant"]["effect_allele"]
rsid = config["variant"]["rsid"]
builds = {name: table["genome_build"] for name, table in config["tables"].items()}
CHECK_COLUMNS = ["Check", "Our value", "Outside value", "Source", "Result"]

parts = []
parts.append(
    "<!-- Made by src/make_verification.py from the check tables in results/tables. "
    "Do not edit by hand. -->")
parts.append("# Verification")
parts.append(
    "Can the numbers of this project be trusted? This file lists fourteen checks that were "
    "fixed in the project plan before the analysis started. Each one compares a value from "
    "this analysis with a source outside it: deCODE's own paper, other studies, or a rule of "
    "thumb.")
parts.append("\n".join([
    "How to read it:",
    "",
    "- Every value is copied by code from a check table in `results/tables`. The step scripts "
    "write those tables when the pipeline runs. Only the explanations in words were typed.",
    "- PASS or FAIL is decided by the step script, with limits set in `config.yaml`. "
    "A FAIL stops the pipeline. INFO marks a value that is reported, not judged.",
    "- SAFEGUARD marks a row in which the program tested its own bookkeeping, for example that "
    "every significant row ended up in exactly one locus. As the code stands such a row cannot "
    "fail, so it is not counted as a check. It would stop the pipeline if a later change broke "
    "the bookkeeping.",
    f"- Every effect is per copy of the {allele} allele of {rsid}. Positions are {builds['pcsk9']} "
    f"in deCODE's files, {builds['ldl']} in the LDL file and {builds['cad']} in the "
    "heart-disease file.",
    "- \"The plan\" in a row means the project plan, written before the analysis started. "
    "It is not part of this repository.",
]))

parts.append("## Result")
parts.append(f"**{headline}**")
parts.append(markdown_table(
    ["#", "Check", "Expected", "Our value", "Checked against", "Result"],
    [[item["entry"]["number"], item["entry"]["check"], item["entry"]["expected"],
      item["value"] + (f" (and {item['further_rows']} more, see below)" if item["further_rows"] else ""),
      item["entry"]["checked_against"], item["result"]] for item in fourteen]))

# All checks the pipeline makes, counted per step.
step_rows = []
for entry in document["check_tables"]:
    counts = count_results([row["result"] for row in check_tables[entry["table"]]])
    step_rows.append([entry["step"], entry["what"], link(entry["table"]),
                      counts["PASS"] + counts["FAIL"], counts["PASS"], counts["FAIL"],
                      counts["SAFEGUARD"], counts["INFO"]])
step_rows.append(["", "All steps", "", total["PASS"] + total["FAIL"], total["PASS"], total["FAIL"],
                  total["SAFEGUARD"], total["INFO"]])
parts.append("## Every check the pipeline makes")
parts.append(
    f"The fourteen checks are a selection. While it runs, the pipeline makes "
    f"{total['PASS'] + total['FAIL']} checks in all: {total['PASS']} pass and {total['FAIL']} fail. "
    f"{total['SAFEGUARD']} more rows are safeguards and {total['INFO']} are information. "
    "Many of the checks compare one stage of the pipeline with another: a row count before and "
    "after an operation, or a value before and after conversion. They guard against slips in "
    "the code. They are not outside evidence; that is the job of the fourteen checks above.")
parts.append(markdown_table(
    ["Step", "What the step does", "Check table", "Checks", "Pass", "Fail", "Safeguards",
     "Information rows"],
    step_rows))

parts.append("## How to repeat this")
parts.append("\n".join([
    "From the project folder, with the raw files listed in `data/MANIFEST.md` in `data/raw`:",
    "",
    "```bash",
    "make all            # steps 1 to 9, then this file; stops at the first failed check",
    "make test           # the tests alone",
    "make verification   # this file alone, from the check tables that exist",
    "```",
]))

parts.append("## The fourteen checks, one by one")
for item in fourteen:
    entry = item["entry"]
    parts.append(f"### {entry['number']}. {entry['check']}")
    lines = [f"- Expected: {entry['expected']}",
             f"- Checked against: {entry['checked_against']}",
             f"- Result: **{item['result']}**"]
    tables_used = sorted({row["table"] for row in item["rows"]})
    if tables_used:
        lines.append("- Made in: " + ", ".join(
            f"{step_name(step_of_table[table])} ({link(table)})" for table in tables_used))
    parts.append("\n".join(lines))
    if item["rows"]:
        parts.append(markdown_table(
            CHECK_COLUMNS,
            [[row["check"], row["our_value"], row["outside_value"], row["source"], row["result"]]
             for row in item["rows"]]))
    else:
        parts.append(item["value"])
    if "note" in entry:
        parts.append(one_line(entry["note"]))
    if "also_show" in entry:
        table = entry["also_show"]["table"]
        columns = entry["also_show"]["columns"]
        parts.append(f"From {link(table)}:")
        parts.append(markdown_table(columns, [[row[column] for column in columns]
                                              for row in read_csv(tables_dir / table)]))

parts.append("## Information rows")
parts.append(
    "Values that the step scripts report without judging them. They are listed here because "
    "several of them limit what the checks above can claim.")
parts.append(markdown_table(
    ["Step", "What", "Our value", "Outside value", "Source"],
    [[entry["step"], row["check"], row["our_value"], row["outside_value"], row["source"]]
     for entry in document["check_tables"]
     for row in check_tables[entry["table"]] if row["result"] == "INFO"]))

parts.append("## Safeguard rows")
parts.append(
    "Rows in which the program tested its own bookkeeping. They held, and as the code stands "
    "they cannot fail, so they are listed here and not counted as checks.")
parts.append(markdown_table(
    ["Step", "What", "Our value", "Compared with"],
    [[entry["step"], row["check"], row["our_value"], row["outside_value"]]
     for entry in document["check_tables"]
     for row in check_tables[entry["table"]] if row["result"] == "SAFEGUARD"]))

parts.append("## The plan's three conversions, redone in code")
parts.append(
    "The plan converts three published numbers to the units of this analysis. "
    "`src/09_mr.py` redoes each conversion and compares. The converted values, with the "
    f"formula used, are in {link('step9_comparison.csv')}.")
parts.append(markdown_table(
    CHECK_COLUMNS,
    [[row["check"], row["our_value"], row["outside_value"], row["source"], row["result"]]
     for row in (find_row(table, text) for table, text in document["conversion_rows"])]))

parts.append("## Tests")
parts.append(
    f"Result of the test run made by this script: **{tests_summary}**. A test feeds a function an "
    "input whose answer was worked out by hand or taken from a published value. The plan asks "
    "for at least the tests below; the script checked that each one exists.")
parts.append(markdown_table(
    ["Test the plan asks for", "File", "Test"],
    [[entry["what"], entry["file"], entry["test"]] for entry in document["required_tests"]]))

parts.append("## Second review")
parts.append(one_line(document["review"]))

parts.append("## What could not be confirmed")
parts.append("\n".join("- " + one_line(text) for text in document["not_confirmed"]))

output_path.write_text("\n\n".join(parts) + "\n", encoding="utf-8")
print(f"Wrote {output_path}")

if failed:
    raise SystemExit(f"STOP: {len(failed)} of the fourteen checks failed.")
