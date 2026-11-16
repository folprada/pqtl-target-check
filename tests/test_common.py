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
