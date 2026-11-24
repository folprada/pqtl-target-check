"""Tests for src/checks.py, worked out by hand."""

import pytest

from checks import (count_results, github_run_row, markdown_cell, markdown_table, overall_result,
                    result_text)


def test_result_text_of_a_judged_row():
    assert result_text(True) == "PASS"
    assert result_text(False) == "FAIL"


def test_result_text_of_a_reported_row():
    assert result_text(None) == "INFO"


def test_result_text_of_a_safeguard():
    # A safeguard that holds is not a PASS. One that breaks is a FAIL.
    assert result_text(True, safeguard=True) == "SAFEGUARD"
    assert result_text(False, safeguard=True) == "FAIL"


def test_count_results():
    # Two passes, one failure, one information row, one safeguard.
    assert count_results(["PASS", "INFO", "FAIL", "PASS", "SAFEGUARD"]) == {
        "PASS": 2, "FAIL": 1, "INFO": 1, "SAFEGUARD": 1}


def test_count_of_nothing():
    assert count_results([]) == {"PASS": 0, "FAIL": 0, "INFO": 0, "SAFEGUARD": 0}


def test_count_refuses_an_unknown_result():
    # "pass" in lower case is not a result the step scripts write.
    with pytest.raises(ValueError):
        count_results(["PASS", "pass"])


def test_overall_pass_needs_every_judged_row_to_pass():
    assert overall_result(["PASS", "PASS"]) == "PASS"
    assert overall_result(["PASS", "INFO"]) == "PASS"


def test_overall_one_failure_is_enough():
    assert overall_result(["PASS", "FAIL", "PASS"]) == "FAIL"


def test_overall_without_a_judged_row_is_not_done():
    assert overall_result([]) == "NOT DONE"
    assert overall_result(["INFO"]) == "NOT DONE"
    assert overall_result(["SAFEGUARD", "INFO"]) == "NOT DONE"


def test_markdown_cell_escapes_the_column_sign():
    assert markdown_cell("a|b") == "a\\|b"
    assert markdown_cell(0.5) == "0.5"


def test_markdown_table():
    table = markdown_table(["check", "result"], [["rows", "PASS"], ["lambda", "FAIL"]])
    assert table == ("| check | result |\n"
                     "|-|-|\n"
                     "| rows | PASS |\n"
                     "| lambda | FAIL |")


def test_markdown_table_refuses_a_row_of_the_wrong_length():
    with pytest.raises(ValueError):
        markdown_table(["check", "result"], [["rows"]])


RUN = {"number": 7, "conclusion": "success", "headSha": "0123456789abcdef", "createdAt": "2026-11-24T14:56:07Z",
       "url": "https://github.com/someone/project/actions/runs/1"}


def test_github_run_that_succeeded():
    row = github_run_row(RUN)
    assert row["result"] == "PASS"
    assert row["our_value"] == "run 7 of 2026-11-24, commit 0123456: success"


def test_github_run_that_failed_is_a_fail():
    row = github_run_row(dict(RUN, conclusion="failure"))
    assert row["result"] == "FAIL"
    assert row["our_value"].endswith("failure")
