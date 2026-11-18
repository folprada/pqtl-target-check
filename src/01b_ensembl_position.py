"""Step 1b. Ask the public Ensembl database where the variant sits on each
genome build, and save the answer as a table.

Ensembl is a public catalogue of the human genome. It has one web service for
the current map (GRCh38) and one for the older map (GRCh37). The only thing
sent to Ensembl is the public variant ID.

This table is the outside source for the position checks in step 1c.

The answer is saved with its date and web address. If the table already
exists, it is used as it is and Ensembl is not asked again, so the pipeline
does not depend on an outside server being reachable. To ask again:
python src/01b_ensembl_position.py --refresh

Run from the project folder:  python src/01b_ensembl_position.py
"""

import csv
import json
import sys
import urllib.request
from datetime import date

from common import PROJECT_DIR, load_config

out_path = PROJECT_DIR / "results/tables/step1_ensembl_positions.csv"
if out_path.exists() and "--refresh" not in sys.argv:
    with open(out_path, encoding="utf-8") as f:
        saved = list(csv.DictReader(f))
    print(f"Using the saved Ensembl answer in {out_path}:")
    for row in saved:
        print(f"  {row['rsid']} {row['genome_build']} {row['chromosome']}:{row['position']} "
              f"alleles {row['alleles']} (retrieved {row['retrieved']})")
    print("Run with --refresh to ask Ensembl again.")
    raise SystemExit(0)

SERVERS = {
    "GRCh38": "https://rest.ensembl.org",
    "GRCh37": "https://grch37.rest.ensembl.org",
}

config = load_config()
rsid = config["variant"]["rsid"]

rows = []
for build, server in SERVERS.items():
    url = f"{server}/variation/human/{rsid}?content-type=application/json"
    with urllib.request.urlopen(url, timeout=60) as response:
        answer = json.load(response)

    # "mappings" lists every place where Ensembl puts this variant.
    for m in answer["mappings"]:
        row = {
            "rsid": answer["name"],
            "genome_build": m["assembly_name"],
            "chromosome": m["seq_region_name"],
            "position": m["start"],
            "position_end": m["end"],
            "alleles": m["allele_string"],      # reference allele first
            "strand": m["strand"],
            "consequence": answer.get("most_severe_consequence", ""),
            "source": url,
            "retrieved": date.today().isoformat(),
        }
        print(row)
        if m["assembly_name"] != build:
            raise SystemExit(f"STOP: asked for {build}, got {m['assembly_name']}")
        rows.append(row)

with open(out_path, "w", newline="", encoding="utf-8") as f:
    writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    writer.writeheader()
    writer.writerows(rows)
print(f"Wrote {out_path} ({len(rows)} rows)")
