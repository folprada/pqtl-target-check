"""Helpers for reading the check tables and for writing Markdown tables.

A check table is a file such as results/tables/step3_checks.csv. Each row is
one check, and its column "result" holds one of three texts:
  PASS   the check was judged and passed
  FAIL   the check was judged and failed
  INFO   a value that is reported, not judged
"""

KNOWN_RESULTS = ("PASS", "FAIL", "INFO")


def count_results(results):
    """Count how often each result occurs.

    results: a list of texts, for example ["PASS", "PASS", "INFO"].
    Returns a dictionary, here {"PASS": 2, "FAIL": 0, "INFO": 1}.
    A text other than PASS, FAIL or INFO raises an error, so that a new or
    misspelled result cannot be counted as a pass by accident.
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
    NOT DONE  if no row was judged (no rows at all, or information only)
    PASS      if at least one row was judged and none failed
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
