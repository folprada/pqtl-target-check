"""Tests for src/report_text.py, worked out by hand."""

import pytest

from report_text import one_row, paragraphs_without_comments, power_of_ten_text, shorten_allele


def test_power_of_ten_of_the_significance_threshold():
    assert power_of_ten_text(1.8e-9) == "1.8 × 10⁻⁹"


def test_power_of_ten_rounds_to_two_digits():
    # 0.05 / 27.2 million = 1.838e-9
    assert power_of_ten_text(0.05 / 27_200_000) == "1.8 × 10⁻⁹"
    assert power_of_ten_text(5e-8) == "5.0 × 10⁻⁸"


def test_power_of_ten_with_two_digits_in_the_exponent():
    assert power_of_ten_text(4.99e-278) == "5.0 × 10⁻²⁷⁸"


def test_short_alleles_stay_as_they_are():
    assert shorten_allele("T") == "T"
    assert shorten_allele("TGACA") == "TGACA"
    assert shorten_allele("!") == "!"


def test_long_alleles_are_shortened():
    assert shorten_allele("ACTTTTTTTTTTTTT") == "ACTT... (15 letters)"


ROWS = [
    {"label": "Lotta 2016: one variant", "ratio": "0.6"},
    {"label": "Schmidt 2019: 4 variants", "ratio": "0.53"},
    {"label": "Schmidt 2019: trials", "ratio": "0.9"},
]


def test_one_row_by_exact_value():
    assert one_row(ROWS, "ratio", "0.53")["label"] == "Schmidt 2019: 4 variants"


def test_one_row_by_the_start_of_a_value():
    assert one_row(ROWS, "label", "Lotta 2016", starts_with=True)["ratio"] == "0.6"


def test_one_row_refuses_no_row_and_several_rows():
    with pytest.raises(ValueError):
        one_row(ROWS, "label", "Ference 2016", starts_with=True)      # none
    with pytest.raises(ValueError):
        one_row(ROWS, "label", "Schmidt 2019", starts_with=True)      # two


def test_paragraphs_without_comments():
    text = "<!-- made by a script -->\n\nFirst sentence.\n\nSecond sentence.\n"
    assert paragraphs_without_comments(text) == ["First sentence.", "Second sentence."]
