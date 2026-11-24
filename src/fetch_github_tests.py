"""Ask GitHub how the last automatic test run ended, and save the answer.

After every upload GitHub runs the tests on its own Linux machine
(.github/workflows/tests.yml). This script asks for the newest finished run
on the main branch and writes it as a check table:
    results/tables/github_tests.csv
src/make_verification.py reads that table for check 14. The answer is saved,
like the answers of Ensembl and UCSC, so `make all` needs neither the
internet nor a GitHub login. Run this script again after an upload to renew
it.

It uses GitHub's command-line tool `gh`, which must be logged in.
Run from the project folder:  python src/fetch_github_tests.py
"""

import csv
import json
import subprocess

from checks import github_run_row
from common import PROJECT_DIR

WORKFLOW = "tests.yml"
table_path = PROJECT_DIR / "results/tables/github_tests.csv"

answer = subprocess.run(
    ["gh", "run", "list", "--workflow", WORKFLOW, "--branch", "main", "--status", "completed",
     "--limit", "1", "--json", "number,conclusion,headSha,url,createdAt"],
    cwd=PROJECT_DIR, capture_output=True, text=True)
if answer.returncode != 0:
    raise SystemExit(f"STOP: GitHub did not answer: {answer.stderr.strip()}")
runs = json.loads(answer.stdout)
if not runs:
    raise SystemExit("STOP: GitHub knows no finished run of the tests on the main branch")

row = github_run_row(runs[0])
with open(table_path, "w", newline="", encoding="utf-8") as f:
    writer = csv.DictWriter(f, fieldnames=list(row.keys()))
    writer.writeheader()
    writer.writerow(row)
print(f"{row['result']}  {row['check']}: {row['our_value']}")
print(f"Wrote {table_path}")
if row["result"] != "PASS":
    raise SystemExit("STOP: the last test run on GitHub did not succeed.")
