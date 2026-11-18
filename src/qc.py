"""The quality-control (QC) operations of step 3, as functions, so that the
tests can run them on a small made-up table.

All column names used here (Name, Beta, SE, effectAllele, otherAllele,
effectAlleleFreq, ImpMAF) are the real header names of the deCODE files.
Step 1 compares them with the files and stops if they differ.
"""

import pyarrow as pa
import pyarrow.parquet as pq

from stats import neglog10_p_from_z

# The QC operations in order: (name of the view, what it does).
# A view is a saved query. Each view is built on the one before it.
QC_STEPS = [
    ("qc0_raw", "protein file as converted in step 2"),
    ("qc1_not_excluded", "remove variants on deCODE's excluded list"),
    ("qc2_with_frequency", "add effect allele frequency from the annotation file (rows must not change)"),
    ("qc3_complete", "remove rows with a missing Beta or SE"),
    ("qc4_classified", "add frequency class and genome build (rows must not change)"),
]


def create_qc_views(con, protein_path, annotation_path, excluded_path, genome_build):
    """Create the views named in QC_STEPS on the DuckDB connection `con`."""
    con.execute(f"CREATE VIEW qc0_raw AS SELECT * FROM read_parquet('{protein_path}')")
    con.execute(f"CREATE VIEW annotation AS SELECT * FROM read_parquet('{annotation_path}')")
    con.execute(f"CREATE VIEW excluded AS SELECT * FROM read_parquet('{excluded_path}')")

    # 1. Anti-join: keep the rows of the protein file whose Name has no match
    #    in the excluded list.
    con.execute("""
        CREATE VIEW qc1_not_excluded AS
        SELECT p.*
        FROM qc0_raw p
        WHERE NOT EXISTS (SELECT 1 FROM excluded e WHERE e.Name = p.Name)
    """)

    # 2. Left join: every row is kept. Rows without a match in the annotation
    #    file get empty (NULL) values in the three new columns.
    #    The annotation file repeats the two alleles. We take them along:
    #    its effect allele to check that both files count the same allele,
    #    its other allele because deCODE corrected it there ('!' = any allele
    #    that is not the effect allele).
    con.execute("""
        CREATE VIEW qc2_with_frequency AS
        SELECT p.*,
               a.effectAllele     AS annotEffectAllele,
               a.otherAllele      AS annotOtherAllele,
               a.effectAlleleFreq AS effectAlleleFreq
        FROM qc1_not_excluded p
        LEFT JOIN annotation a ON a.Name = p.Name
    """)

    # 3. Without Beta or SE there is no effect to work with.
    con.execute("""
        CREATE VIEW qc3_complete AS
        SELECT * FROM qc2_with_frequency
        WHERE Beta IS NOT NULL AND SE IS NOT NULL
    """)

    # 4. Nothing is filtered by frequency. Each variant only gets a label.
    #    ImpMAF is the frequency of the rarer allele and exists in every row.
    con.execute(f"""
        CREATE VIEW qc4_classified AS
        SELECT *,
               CASE WHEN ImpMAF >= 0.05 THEN 'common'
                    WHEN ImpMAF >= 0.01 THEN 'low'
                    ELSE 'rare' END AS freq_class,
               '{genome_build}' AS genome_build
        FROM qc3_complete
    """)


def count_rows(con, view):
    """Return the number of rows of a view or table."""
    return con.execute(f"SELECT count(*) FROM {view}").fetchall()[0][0]


def write_with_recomputed_pvalue(con, query, parquet_path, batch_size=1_000_000):
    """Run `query`, add z and our own -log10 p to every row, write Parquet.

    The rows travel from DuckDB to Python in batches of `batch_size`, so the
    whole table is never in memory at once. Two columns are added:
      z                       Beta / SE
      calc_minus_log10_pval   -log10 p computed from z by neglog10_p_from_z
    Returns the number of rows written.
    """
    reader = con.sql(query).to_arrow_reader(batch_size)
    writer = None
    n_written = 0
    for batch in reader:
        beta = batch.column("Beta").to_numpy(zero_copy_only=False)
        se = batch.column("SE").to_numpy(zero_copy_only=False)
        z = beta / se
        batch = batch.append_column("z", pa.array(z))
        batch = batch.append_column("calc_minus_log10_pval", pa.array(neglog10_p_from_z(z)))
        if writer is None:
            writer = pq.ParquetWriter(parquet_path, batch.schema)
        writer.write_batch(batch)
        n_written += batch.num_rows
    if writer is not None:
        writer.close()
    return n_written
