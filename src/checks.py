"""Helpers for reading the check tables and for writing Markdown tables.

A check table is a file such as results/tables/step3_checks.csv. Each row is
one check, and its column "result" holds one of four texts:
  PASS       the check was judged and passed
  FAIL       the check was judged and failed
  INFO       a value that is reported, not judged
  SAFEGUARD  the program tested its own bookkeeping and it held. As the code
             stands such a row cannot fail, so it is no evidence and is not
             counted as a check. It is there to stop the run if a later
             change of the code breaks the bookkeeping.
"""

KNOWN_RESULTS = ("PASS", "FAIL", "INFO", "SAFEGUARD")


def result_text(passed, safeguard=False):
    """The text for the column "result" of a check table.

    passed: True or False for a judged row, None for a row that is only
    reported. safeguard=True marks a row that tests the program's own
    bookkeeping: it is written as SAFEGUARD when it holds, and as FAIL like
    any other row when it does not.
    """
    if passed is None:
        return "INFO"
    if not passed:
        return "FAIL"
    if safeguard:
        return "SAFEGUARD"
    return "PASS"


def github_run_row(run):
    """One row of a check table from GitHub's answer about a test run.

    `run` is a dictionary with the keys "number", "conclusion", "headSha",
    "url" and "createdAt", as GitHub's command-line tool returns them. The
    check passes only if GitHub's conclusion is "success".
    """
    return {
        "check": "The tests pass on GitHub's Linux machine",
        "our_value": (f"run {run['number']} of {run['createdAt'][:10]}, "
                      f"commit {run['headSha'][:7]}: {run['conclusion']}"),
        "outside_value": "success",
        "source": f"GitHub Actions, {run['url']}",
        "result": result_text(run["conclusion"] == "success"),
    }


def count_results(results):
    """Count how often each result occurs.

    results: a list of texts, for example ["PASS", "PASS", "INFO"].
    Returns a dictionary, here {"PASS": 2, "FAIL": 0, "INFO": 1, "SAFEGUARD": 0}.
    A text that is not one of the four known results raises an error, so that
    a new or misspelled result cannot be counted as a pass by accident.
    """
    counts = {name: 0 for name in KNOWN_RESULTS}
    for result in results:
        if result not in counts:
            raise ValueError(f"unknown result '{result}', expected one of {KNOWN_RESULTS}")
        counts[result] += 1
    return counts


def overall_result(results):
    """One result for a check that is answered by several rows.

    FAIL      if any row failed
    NOT DONE  if no row passed a judgement (no rows at all, or only
              information and safeguard rows)
    PASS      if at least one row passed and none failed
    """
    counts = count_results(results)
    if counts["FAIL"] > 0:
        return "FAIL"
    if counts["PASS"] == 0:
        return "NOT DONE"
    return "PASS"


def markdown_cell(value):
    """Text of one table cell. A "|" would end the cell, so it is escaped."""
    return str(value).replace("|", "\\|").replace("\n", " ")


def markdown_table(header, rows):
    """Return a table in Markdown as one text.

    header: list of column names. rows: list of rows, each a list with one
    value per column. A row with the wrong number of values raises an error.
    """
    lines = ["| " + " | ".join(markdown_cell(name) for name in header) + " |",
             "|" + "-|" * len(header)]
    for row in rows:
        if len(row) != len(header):
            raise ValueError(f"row has {len(row)} values, the header has {len(header)}: {row}")
        lines.append("| " + " | ".join(markdown_cell(value) for value in row) + " |")
    return "\n".join(lines)
