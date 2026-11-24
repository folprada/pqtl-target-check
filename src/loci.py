"""Turning a list of significant variants into loci (regions with a signal).

Each function has a hand-checked test in tests/test_loci.py.
"""


def group_by_distance(variants, window):
    """Group significant variants into loci by distance.

    `variants` is a list of dictionaries, each with at least the keys
    "chrom", "pos", "name" and "neglog10p". `window` is a distance in DNA
    letters (1 Mb = 1,000,000).

    The method (the plan, step 5):
      1. take the most significant variant that is left: it is the lead
         variant of a new locus,
      2. put every variant that is left and lies on the same chromosome
         within `window` of the lead into this locus, and remove them,
      3. repeat until nothing is left.

    Why: neighbours of a real signal are inherited together with it (LD), so
    they are correlated copies of the signal, not extra discoveries.

    Returns a list of loci, strongest first. Each locus is a dictionary with
    "lead" (the lead variant) and "members" (all its variants, lead included).

    A known weakness, shown in the tests: a variant just outside the window of
    a lead starts a locus of its own, even if it is only the far end of the
    same signal.
    """
    # Strongest first. Ties are broken by chromosome, position and name, so
    # the result is the same on every run.
    remaining = sorted(
        variants,
        key=lambda v: (-v["neglog10p"], v["chrom"], v["pos"], v["name"]),
    )
    loci = []
    while remaining:
        lead = remaining[0]
        members = []
        others = []
        for v in remaining:
            if v["chrom"] == lead["chrom"] and abs(v["pos"] - lead["pos"]) <= window:
                members.append(v)
            else:
                others.append(v)
        loci.append({"lead": lead, "members": members})
        remaining = others
    return loci


def gene_start_position(start, end, strand):
    """Return the position where a gene starts to be read.

    A gene on the "+" strand is read from its smaller position upwards, so it
    starts at `start`. A gene on the "-" strand is read the other way round
    and starts at `end`.
    """
    if strand == "+":
        return start
    if strand == "-":
        return end
    raise ValueError(f"strand must be '+' or '-', not {strand!r}")


def cis_or_trans(chrom, pos, gene_chrom, gene_start, window):
    """Label a variant for a protein by where it lies relative to the gene.

    "cis"                      on the gene's chromosome, within `window` of
                               the gene's start.
    "trans (same chromosome)"  on the gene's chromosome, further away. By the
                               distance rule this is trans. It gets a label of
                               its own because a signal a few Mb from the gene
                               can be a far copy of the cis signal, carried on
                               the same long stretch of DNA.
    "trans"                    on another chromosome.
    """
    if chrom != gene_chrom:
        return "trans"
    if abs(pos - gene_start) <= window:
        return "cis"
    return "trans (same chromosome)"


def cis_by_region(chrom, gene_chrom, gene_start, region_start, region_end):
    """Label a signal "cis" or "trans" from its region, not from its own position.

    A region is a stretch of DNA that holds one or more signals. By this rule
    every signal of a region is cis if the region holds the start of the
    protein's gene. A signal can then be cis although it lies further from the
    gene than the usual 1 Mb, because a nearer signal of the same region
    pulled the region over the gene.
    """
    if chrom == gene_chrom and region_start <= gene_start <= region_end:
        return "cis"
    return "trans"


def nearest_genes(pos, genes, gene_type="protein_coding"):
    """Return (names, distance) of the gene(s) of one type nearest to `pos`.

    `genes` is a list of dictionaries with the keys "gene", "gene_type",
    "start" and "end", all on the chromosome of the variant. The distance is
    0 if the position lies inside the gene, otherwise the distance to the
    nearer end. If several genes are equally near (for example two genes that
    overlap the position), all are returned, sorted by name.
    Returns ([], None) if there is no gene of that type in the list.
    """
    best_distance = None
    best_names = []
    for g in genes:
        if g["gene_type"] != gene_type:
            continue
        if g["start"] <= pos <= g["end"]:
            distance = 0
        else:
            distance = min(abs(pos - g["start"]), abs(pos - g["end"]))
        if best_distance is None or distance < best_distance:
            best_distance = distance
            best_names = [g["gene"]]
        elif distance == best_distance and g["gene"] not in best_names:
            best_names.append(g["gene"])
    return sorted(best_names), best_distance
