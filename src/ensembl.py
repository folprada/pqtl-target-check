"""Questions to Ensembl's public web service, with patience.

Ensembl is the public catalogue of the human genome. Its web service has one
address for the current map (GRCh38) and one for the older map (GRCh37). Only
public variant IDs are sent.

The service is sometimes overloaded and answers with an error. Each question
is therefore tried several times, with a pause in between.
"""

import json
import time
import urllib.error
import urllib.request

SERVERS = {
    "GRCh38": "https://rest.ensembl.org",
    "GRCh37": "https://grch37.rest.ensembl.org",
}


def fetch_json(url, tries=8, pause=15):
    """Ask a web service and return its JSON answer.

    Tried up to `tries` times, `pause` seconds apart. Returns None if every
    attempt fails, so that the caller can decide what a missing answer means.
    """
    for attempt in range(1, tries + 1):
        try:
            with urllib.request.urlopen(url, timeout=90) as response:
                return json.load(response)
        except (urllib.error.URLError, TimeoutError, json.JSONDecodeError, ConnectionError) as error:
            print(f"  attempt {attempt} of {tries} failed ({error}); waiting {pause} s")
            time.sleep(pause)
    return None


def variant_effect(rsid, genome_build):
    """Return the answer of the Variant Effect Predictor (VEP) for an rsID."""
    url = f"{SERVERS[genome_build]}/vep/human/id/{rsid}?content-type=application/json"
    return fetch_json(url), url


def pairwise_ld(rsid_1, rsid_2, genome_build):
    """Return how strongly two variants are correlated, per population.

    The answer is a list with one entry per population of the 1000 Genomes
    Project in which both variants were seen: r2 (0 = independent, 1 = always
    inherited together) and D' (d_prime). "r2=0;d_prime=0" asks for every
    value, also the small ones, which the service leaves out by default.
    """
    url = (f"{SERVERS[genome_build]}/ld/human/pairwise/{rsid_1}/{rsid_2}"
           f"?content-type=application/json;r2=0;d_prime=0")
    return fetch_json(url), url
