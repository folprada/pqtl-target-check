"""Test of the QC operations (src/qc.py) on a made-up table.

The expected result below was worked out by hand:

  protein file, 6 rows        what must happen
  v1  Beta 0.5   SE 0.25      kept, common (ImpMAF 0.30), z = 2
  v2  Beta -0.2  SE 0.10      on the excluded list -> removed in operation 1
  v3  Beta 0.1   SE 0.10      kept, low (ImpMAF 0.02), z = 1
  v4  Beta empty SE 0.10      Beta missing -> removed in operation 3
  v5  Beta 0.3   SE 0.10      kept, rare (ImpMAF 0.004), no annotation -> frequency empty
  v6  Beta 0.0   SE 0.20      kept, common (ImpMAF exactly 0.05), z = 0

  rows: 6 -> 5 (excluded) -> 5 (join) -> 4 (missing Beta) -> 4
"""

import duckdb
import pytest

from qc import QC_STEPS, count_rows, create_qc_views, write_with_recomputed_pvalue


@pytest.fixture
def con(tmp_path):
    """A DuckDB connection with the QC views built on three small Parquet files."""
    con = duckdb.connect()
    con.execute(f"""
        COPY (SELECT * FROM (VALUES
            ('chr1', 100, 'v1', 'A', 'G', CAST(0.5 AS DOUBLE),  CAST(0.25 AS DOUBLE), CAST(0.30 AS DOUBLE)),
            ('chr1', 200, 'v2', 'C', 'T', -0.2,  0.10, 0.10),
            ('chr1', 300, 'v3', 'T', 'T', 0.1,   0.10, 0.02),
            ('chr2', 100, 'v4', 'G', 'A', NULL,  0.10, 0.20),
            ('chr2', 200, 'v5', 'A', 'C', 0.3,   0.10, 0.004),
            ('chr2', 300, 'v6', 'C', 'G', 0.0,   0.20, 0.05)
        ) t(Chrom, Pos, Name, effectAllele, otherAllele, Beta, SE, ImpMAF))
        TO '{tmp_path / "protein.parquet"}' (FORMAT parquet)
    """)
    # The annotation file has no row for v5, and writes '!' for v3.
    con.execute(f"""
        COPY (SELECT * FROM (VALUES
            ('v1', 'A', 'G', CAST(0.70 AS DOUBLE)),
            ('v3', 'T', '!', 0.02),
            ('v4', 'G', 'A', 0.20),
            ('v6', 'C', 'G', 0.95)
        ) t(Name, effectAllele, otherAllele, effectAlleleFreq))
        TO '{tmp_path / "annotation.parquet"}' (FORMAT parquet)
    """)
    con.execute(f"""
        COPY (SELECT * FROM (VALUES ('v2'), ('v9')) t(Name))
        TO '{tmp_path / "excluded.parquet"}' (FORMAT parquet)
    """)
    create_qc_views(con, tmp_path / "protein.parquet", tmp_path / "annotation.parquet",
                    tmp_path / "excluded.parquet", genome_build="GRCh38")
    return con


def test_rows_after_each_operation(con):
    rows = [count_rows(con, view) for view, description in QC_STEPS]
    assert rows == [6, 5, 5, 4, 4]


def test_result_table(con):
    result = con.execute("""
        SELECT Name, effectAlleleFreq, annotOtherAllele, freq_class, genome_build
        FROM qc4_classified ORDER BY Name
    """).fetchall()
    assert result == [
        ("v1", 0.70, "G", "common", "GRCh38"),
        ("v3", 0.02, "!", "low", "GRCh38"),
        ("v5", None, None, "rare", "GRCh38"),     # no annotation: kept, frequency empty
        ("v6", 0.95, "G", "common", "GRCh38"),    # ImpMAF exactly 0.05 counts as common
    ]


def test_written_file_has_z_and_recomputed_pvalue(con, tmp_path):
    out = tmp_path / "qc.parquet"
    # batch_size=3 forces more than one batch for the 4 rows.
    n = write_with_recomputed_pvalue(con, "SELECT * FROM qc4_classified ORDER BY Name",
                                     out, batch_size=3)
    assert n == 4
    result = duckdb.connect().execute(
        f"SELECT Name, z, calc_minus_log10_pval FROM read_parquet('{out}') ORDER BY Name"
    ).fetchall()
    names = [row[0] for row in result]
    z = [row[1] for row in result]
    neglog10p = [row[2] for row in result]
    assert names == ["v1", "v3", "v5", "v6"]
    assert z == pytest.approx([2.0, 1.0, 3.0, 0.0])
    # Two-sided p for z = 2, 1, 3, 0 from a normal table: 0.0455, 0.3173, 0.0027, 1.
    # -log10 of these: 1.342, 0.499, 2.569, 0.
    assert neglog10p == pytest.approx([1.342, 0.499, 2.569, 0.0], abs=0.001)
