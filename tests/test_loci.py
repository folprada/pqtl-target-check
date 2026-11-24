"""Tests for src/loci.py and the gene summary in src/genes.py.
All expected results were worked out by hand."""

import pytest

from genes import summarise_transcripts
from loci import cis_by_region, cis_or_trans, gene_start_position, group_by_distance, nearest_genes


def variant(chrom, pos, neglog10p):
    return {"chrom": chrom, "pos": pos, "name": f"{chrom}:{pos}", "neglog10p": neglog10p}


# Six made-up variants on two chromosomes, window 1,000,000:
#
#   chrA   1,000,000  p 50   strongest of all        -> lead of locus 1
#   chrA   1,500,000  p 30   0.5 Mb from locus 1     -> member of locus 1
#   chrA   2,100,000  p 20   1.1 Mb from the lead    -> NOT in locus 1; lead of locus 3
#   chrA   3,100,000  p 10   exactly 1.0 Mb from 2,100,000 -> member of locus 3
#   chrB   1,200,000  p 40   other chromosome        -> lead of locus 2
#   chrB   5,000,000  p  9   far away                -> lead of locus 4
SIX = [
    variant("chrA", 1_500_000, 30),
    variant("chrB", 5_000_000, 9),
    variant("chrA", 1_000_000, 50),
    variant("chrA", 3_100_000, 10),
    variant("chrB", 1_200_000, 40),
    variant("chrA", 2_100_000, 20),
]


def test_grouping_six_variants():
    loci = group_by_distance(SIX, window=1_000_000)
    leads = [locus["lead"]["name"] for locus in loci]
    members = [sorted(v["name"] for v in locus["members"]) for locus in loci]
    assert leads == ["chrA:1000000", "chrB:1200000", "chrA:2100000", "chrB:5000000"]
    assert members == [
        ["chrA:1000000", "chrA:1500000"],
        ["chrB:1200000"],
        ["chrA:2100000", "chrA:3100000"],     # exactly at the window's edge counts as inside
        ["chrB:5000000"],
    ]


def test_grouping_uses_every_variant_once():
    loci = group_by_distance(SIX, window=1_000_000)
    assert sum(len(locus["members"]) for locus in loci) == 6


def test_grouping_does_not_depend_on_input_order():
    forwards = group_by_distance(SIX, window=1_000_000)
    backwards = group_by_distance(list(reversed(SIX)), window=1_000_000)
    assert [l["lead"]["name"] for l in forwards] == [l["lead"]["name"] for l in backwards]


def test_grouping_with_a_wider_window_merges_the_neighbours():
    # With 1.2 Mb the variant at 2,100,000 falls into locus 1. The one at
    # 3,100,000 is 2.1 Mb from the lead and still starts its own locus.
    loci = group_by_distance(SIX, window=1_200_000)
    assert [locus["lead"]["name"] for locus in loci] == [
        "chrA:1000000", "chrB:1200000", "chrA:3100000", "chrB:5000000"]
    assert len(loci[0]["members"]) == 3


def test_grouping_of_nothing():
    assert group_by_distance([], window=1_000_000) == []


def test_gene_start_depends_on_the_strand():
    assert gene_start_position(100, 900, "+") == 100
    assert gene_start_position(100, 900, "-") == 900
    with pytest.raises(ValueError):
        gene_start_position(100, 900, "?")


def test_cis_or_trans():
    # Gene starts at chr1:5,000,000, window 1,000,000.
    assert cis_or_trans("chr1", 5_000_500, "chr1", 5_000_000, 1_000_000) == "cis"
    assert cis_or_trans("chr1", 4_000_000, "chr1", 5_000_000, 1_000_000) == "cis"     # exactly 1 Mb
    # 1 letter too far: trans by the rule, but on the gene's chromosome
    assert cis_or_trans("chr1", 6_000_001, "chr1", 5_000_000, 1_000_000) == "trans (same chromosome)"
    assert cis_or_trans("chr1", 1_000_000, "chr1", 5_000_000, 1_000_000) == "trans (same chromosome)"
    assert cis_or_trans("chr2", 5_000_000, "chr1", 5_000_000, 1_000_000) == "trans"   # other chromosome


GENES = [
    {"gene": "AAA", "gene_type": "protein_coding", "start": 100, "end": 200},
    {"gene": "NONCODING", "gene_type": "lncRNA", "start": 240, "end": 260},
    {"gene": "BBB", "gene_type": "protein_coding", "start": 300, "end": 400},
    {"gene": "CCC", "gene_type": "protein_coding", "start": 350, "end": 500},
]


def test_cis_by_region():
    # Gene starts at chr1:5,000,000. A region from 4,000,000 to 7,200,000 holds it.
    assert cis_by_region("chr1", "chr1", 5_000_000, 4_000_000, 7_200_000) == "cis"
    # A region that ends before the gene starts does not.
    assert cis_by_region("chr1", "chr1", 5_000_000, 1_000_000, 4_999_999) == "trans"
    # The gene's start exactly at the edge of the region counts as inside.
    assert cis_by_region("chr1", "chr1", 5_000_000, 5_000_000, 6_000_000) == "cis"
    # Another chromosome is never cis, whatever the numbers say.
    assert cis_by_region("chr2", "chr1", 5_000_000, 4_000_000, 7_200_000) == "trans"


def test_nearest_gene_inside_a_gene():
    assert nearest_genes(150, GENES) == (["AAA"], 0)


def test_nearest_gene_between_two_genes_ignores_other_gene_types():
    # 250 lies inside NONCODING, which is not protein-coding and is ignored.
    # Distance to AAA's end is 50, to BBB's start 50: a tie, both are named.
    assert nearest_genes(250, GENES) == (["AAA", "BBB"], 50)
    assert nearest_genes(270, GENES) == (["BBB"], 30)


def test_nearest_gene_inside_two_overlapping_genes():
    assert nearest_genes(360, GENES) == (["BBB", "CCC"], 0)


def test_nearest_gene_when_there_is_none():
    assert nearest_genes(250, [GENES[1]]) == ([], None)


def test_transcripts_are_merged_into_genes():
    # Two transcripts of gene G: UCSC starts 99 and 149 (counted from 0),
    # ends 300 and 500. The gene spans 100 to 500 in the usual numbering.
    items = [
        {"geneName": "G", "geneType": "protein_coding", "chromStart": 149, "chromEnd": 500, "strand": "-"},
        {"geneName": "G", "geneType": "protein_coding", "chromStart": 99, "chromEnd": 300, "strand": "-"},
        {"geneName": "H", "geneType": "lncRNA", "chromStart": 599, "chromEnd": 700, "strand": "+"},
    ]
    assert summarise_transcripts(items) == [
        {"gene": "G", "gene_type": "protein_coding", "start": 100, "end": 500, "strand": "-"},
        {"gene": "H", "gene_type": "lncRNA", "start": 600, "end": 700, "strand": "+"},
    ]
