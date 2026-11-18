"""Looking up genes in a public database, with the answers saved to a table.

Source: the web service of the UCSC Genome Browser (api.genome.ucsc.edu),
track "knownGene". On GRCh38 this track is GENCODE, the gene catalogue that
Ensembl publishes. Only gene names and positions are sent, nothing personal.

The plan names Ensembl's own web service. It could not be reached on
18 Nov 2026, so the same gene catalogue is read through UCSC instead.

Every answer is saved with its date and web address. A saved answer is used
again, so the pipeline does not depend on an outside server being reachable.
"""

import csv
import json
import time
import urllib.parse
import urllib.request
from datetime import date

UCSC_API = "https://api.genome.ucsc.edu"

# UCSC calls GRCh38 "hg38" and GRCh37 "hg19".
UCSC_GENOME = {"GRCh38": "hg38", "GRCh37": "hg19"}


def fetch_json(url):
    """Ask a web service and return its JSON answer as Python data."""
    time.sleep(1)                      # UCSC asks for at most one request per second
    with urllib.request.urlopen(url, timeout=120) as response:
        return json.load(response)


def summarise_transcripts(items):
    """Turn UCSC's list of transcripts into one entry per gene.

    A gene has several transcripts (versions of how it is read). The gene's
    span runs from the smallest start to the largest end of its transcripts.
    UCSC counts start positions from 0; adding 1 gives the usual numbering
    that starts at 1, as in the deCODE files.
    """
    genes = {}
    for item in items:
        name = item["geneName"]
        start = item["chromStart"] + 1
        end = item["chromEnd"]
        if name not in genes:
            genes[name] = {"gene": name, "gene_type": item["geneType"],
                           "start": start, "end": end, "strand": item["strand"]}
        else:
            genes[name]["start"] = min(genes[name]["start"], start)
            genes[name]["end"] = max(genes[name]["end"], end)
    return sorted(genes.values(), key=lambda g: (g["start"], g["gene"]))


_chromosome_sizes = {}     # filled on first use, one entry per genome build


def chromosome_size(chrom, genome_build):
    """Return the length of a chromosome (asked from UCSC once per run)."""
    if genome_build not in _chromosome_sizes:
        answer = fetch_json(f"{UCSC_API}/list/chromosomes?genome={UCSC_GENOME[genome_build]}")
        _chromosome_sizes[genome_build] = answer["chromosomes"]
    return _chromosome_sizes[genome_build][chrom]


def genes_in_region(chrom, start, end, genome_build):
    """Return (genes, annotation, url) for a region of one chromosome.

    `annotation` names the version of the gene catalogue, for example
    gencodeV50. A region that runs over an end of the chromosome is cut there.
    """
    start = max(start, 1)
    end = min(end, chromosome_size(chrom, genome_build))
    url = (f"{UCSC_API}/getData/track?genome={UCSC_GENOME[genome_build]};track=knownGene;"
           f"chrom={chrom};start={start - 1};end={end};maxItemsOutput=1000000")
    answer = fetch_json(url)
    if answer.get("maxItemsLimit"):
        raise SystemExit(f"STOP: UCSC cut its answer short for {url}")
    annotation = answer["bigDataUrl"].split("/")[-1].replace(".bb", "")
    return summarise_transcripts(answer["knownGene"]), annotation, url


def gene_position(symbol, genome_build):
    """Return one dictionary with the position of a gene, found by its name.

    Two questions to UCSC: where is the gene (search by its official name in
    the HGNC list), and what are its exact start, end and strand in GENCODE.
    """
    search_url = (f"{UCSC_API}/search?search={urllib.parse.quote(symbol)}"
                  f"&genome={UCSC_GENOME[genome_build]}")
    answer = fetch_json(search_url)
    places = [
        match["position"]
        for track in answer["positionMatches"] if track["trackName"] == "hgnc"
        for match in track["matches"] if match["posName"] == symbol
    ]
    if len(places) != 1:
        raise SystemExit(f"STOP: expected one place for gene {symbol}, got {places}")
    chrom, span = places[0].split(":")
    start, end = [int(x) for x in span.split("-")]

    genes, annotation, url = genes_in_region(chrom, start, end, genome_build)
    found = [g for g in genes if g["gene"] == symbol]
    if len(found) != 1:
        raise SystemExit(f"STOP: gene {symbol} not found once at {places[0]}")
    gene = found[0]
    return {
        "gene": symbol,
        "chromosome": chrom,
        "start": gene["start"],
        "end": gene["end"],
        "strand": gene["strand"],
        "gene_type": gene["gene_type"],
        "genome_build": genome_build,
        "annotation": annotation,
        "source": url,
        "retrieved": date.today().isoformat(),
    }


def read_table(path):
    """Read a saved CSV table as a list of dictionaries ([] if there is none)."""
    if not path.exists():
        return []
    with open(path, encoding="utf-8") as f:
        return list(csv.DictReader(f))


def write_table(path, rows):
    with open(path, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)
