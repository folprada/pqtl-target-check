"""Tests for src/common.py. Every expected value below was worked out by hand
or comes from a public reference, not from running the code."""

import gzip

from common import file_checksum, normalise_chromosome, scan_table

# A made-up table in the layout of the deCODE protein file: 5 data rows.
# The variant rs111 sits at chr1:500. Row 4 is a second allele at the same
# place without an rsID. Row 5 has the same position on another chromosome.
TABLE = (
    "Chrom\tPos\tName\trsids\teffectAllele\totherAllele\n"
    "chr1\t100\tchr1:100:A:G\trs1\tA\tG\n"
    "chr1\t500\tchr1:500:G:T\trs111\tT\tG\n"
    "chr1\t5000\tchr1:5000:C:T\trs1110\tC\tT\n"
    "chr1\t500\tchr1:500:G:A\tNA\tA\tG\n"
    "chr2\t500\tchr2:500:C:G\trs7\tC\tG\n"
)


def scan(path):
    return scan_table(path, rsid="rs111", chromosome="1", position=500,
                      col_chrom="Chrom", col_pos="Pos", col_rsid="rsids")


def test_checksum_of_abc(tmp_path):
    # The SHA-256 of the three letters "abc" is a published test value
    # (NIST FIPS 180 example).
    path = tmp_path / "abc.txt"
    path.write_bytes(b"abc")
    assert file_checksum(path) == (
        "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
    )


def test_normalise_chromosome():
    assert normalise_chromosome("chr1") == "1"
    assert normalise_chromosome("1") == "1"
    assert normalise_chromosome("chrX") == "X"
    assert normalise_chromosome(" 22 ") == "22"


def test_scan_counts_rows_and_finds_variant(tmp_path):
    path = tmp_path / "table.txt"
    path.write_text(TABLE)
    result = scan(path)

    assert result["header"] == ["Chrom", "Pos", "Name", "rsids", "effectAllele", "otherAllele"]
    assert result["n_rows"] == 5            # 6 lines minus the header
    assert result["n_wrong_width"] == 0
    assert result["has_windows_ends"] is False
    assert len(result["first_rows"]) == 3

    # Row 2 matches by rsID and position, row 4 by position only.
    # rs1110 (contains the text rs111), position 5000 (contains 500) and
    # chr2:500 must not match.
    assert [how for how, row in result["matches"]] == ["rsid and position", "position only"]
    assert result["matches"][0][1]["Name"] == "chr1:500:G:T"
    assert result["matches"][1][1]["Name"] == "chr1:500:G:A"


def test_scan_gives_same_result_for_gzip_file(tmp_path):
    plain = tmp_path / "table.txt"
    plain.write_text(TABLE)
    packed = tmp_path / "table.txt.gz"
    with gzip.open(packed, "wt") as f:
        f.write(TABLE)
    assert scan(packed) == scan(plain)


def test_scan_reports_broken_row_and_padded_position(tmp_path):
    # Row 1 has a position padded with spaces (as in the LDL file) and a
    # chromosome without "chr". Row 2 lacks one field.
    path = tmp_path / "table.txt"
    path.write_text(
        "rsID\tCHROM\tPOS\n"
        "rs111\t1\t    500\n"
        "rs5\t1\n"
    )
    result = scan_table(path, rsid="rs111", chromosome="1", position=500,
                        col_chrom="CHROM", col_pos="POS", col_rsid="rsID")
    assert result["n_rows"] == 2
    assert result["n_wrong_width"] == 1
    assert [how for how, row in result["matches"]] == ["rsid and position"]


def test_scan_without_rsid_column(tmp_path):
    # The CAD file has no rsID column: rows can only match by position.
    path = tmp_path / "table.txt"
    path.write_text(
        "chromosome\tbase_pair_location\teffect_allele\n"
        "1\t500\tt\n"
        "1\t501\ta\n"
    )
    result = scan_table(path, rsid="rs111", chromosome="1", position=500,
                        col_chrom="chromosome", col_pos="base_pair_location")
    assert [how for how, row in result["matches"]] == ["position only"]


# ---------------------------------------------------------------------------
# Step 2: conversion to Parquet
# ---------------------------------------------------------------------------

import duckdb
import pytest

from common import convert_table

# A made-up table with every quirk met in the real files:
#   - a missing rsID written as NA
#   - a position padded with spaces
#   - chromosome X, which must stay text
#   - numbers without a leading zero (.5 and -.25)
#   - a p-value too small for a decimal number (5.18e-1390)
#   - an allele that contains a quotation mark (must stay an ordinary character)
QUIRKY = (
    "rsID\tCHROM\tPOS\tALT\tBETA\tP\tN\n"
    "rs1\t1\t    10177\tA\t.5\t5.18e-1390\t100\n"
    "NA\tX\t 55505647\t\"T\t-.25\t0.05\t7977\n"
)
QUIRKY_TYPES = {
    "rsID": "text_or_missing",
    "CHROM": "text",
    "POS": "integer",
    "ALT": "text",
    "BETA": "decimal",
    "P": "text",
    "N": "integer",
}


def convert(tmp_path, text, column_types, missing_text=("NA",)):
    """Write `text` to a file, convert it, return the rows of the Parquet file."""
    raw = tmp_path / "raw.txt"
    raw.write_text(text)
    out = tmp_path / "out.parquet"
    con = duckdb.connect()
    n = convert_table(con, raw, out, column_types, list(missing_text))
    rows = con.execute(f"SELECT * FROM read_parquet('{out}')").fetchall()
    types = [r[1] for r in con.execute(f"DESCRIBE SELECT * FROM read_parquet('{out}')").fetchall()]
    return n, rows, types


def test_convert_handles_every_quirk(tmp_path):
    n, rows, types = convert(tmp_path, QUIRKY, QUIRKY_TYPES)
    assert n == 2
    assert types == ["VARCHAR", "VARCHAR", "BIGINT", "VARCHAR", "DOUBLE", "VARCHAR", "BIGINT"]
    # Row order is kept. None is Python's word for an empty (NULL) value.
    assert rows == [
        ("rs1", "1", 10177, "A", 0.5, "5.18e-1390", 100),
        (None, "X", 55505647, '"T', -0.25, "0.05", 7977),
    ]


def test_convert_stops_on_number_with_decimals_in_integer_column(tmp_path):
    # Without the guard, 7977.5 would be rounded to 7978 without a word.
    text = "N\n100\n7977.5\n"
    with pytest.raises(duckdb.Error, match="not a whole number"):
        convert(tmp_path, text, {"N": "integer"})


def test_convert_stops_on_underflow_in_decimal_column(tmp_path):
    # Without the guard, 5.18e-1390 would become 0 without a word.
    text = "P\n0.05\n5.18e-1390\n"
    with pytest.raises(duckdb.Error, match="too small"):
        convert(tmp_path, text, {"P": "decimal"})


def test_convert_keeps_a_true_zero(tmp_path):
    # 0.0 is a real zero, not an underflow, and must pass.
    n, rows, types = convert(tmp_path, "F\n0.0\n0\n1e-5\n", {"F": "decimal"})
    assert rows == [(0.0,), (0.0,), (0.00001,)]


def test_convert_stops_on_text_in_decimal_column(tmp_path):
    with pytest.raises(duckdb.Error):
        convert(tmp_path, "BETA\n0.1\nabc\n", {"BETA": "decimal"})


def test_convert_turns_missing_marker_into_empty_number(tmp_path):
    n, rows, types = convert(tmp_path, "BETA\tN\n0.1\tNA\nNA\t5\n",
                             {"BETA": "decimal", "N": "integer"})
    assert rows == [(0.1, None), (None, 5)]
