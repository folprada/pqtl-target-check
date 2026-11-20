"""Step 7. Zoom into the cis region: the signal at the protein's own gene.

  1. Regional plot: every variant from 1 Mb before the gene to 1 Mb after it,
     and an enlarged view of the gene itself.
  2. What does the lead variant do? Asked from Ensembl's Variant Effect
     Predictor (VEP).
  3. How strongly are the other signals of the region correlated with the
     lead variant? Asked from Ensembl (1000 Genomes Project). There are no
     Icelanders in that data, so the answer is an approximation.

Answers of Ensembl are saved and reused. To ask again: python src/07_cis_region.py --refresh

Reads data/interim/pcsk9_qc.parquet and tables of steps 1, 5 and 6. Writes
  results/figures/fig3_regional.png
  results/tables/step7_variant_effect.csv    VEP's answer for the lead variant
  results/tables/step7_ld_with_lead.csv      correlation of other signals with the lead
  results/tables/step7_cis_summary.csv       the numbers behind the sentences
  results/tables/step7_sentences.md          three sentences for the report
  results/tables/step7_checks.csv

Run from the project folder:  python src/07_cis_region.py
"""

import csv
import math
import sys
from datetime import date

import duckdb

from common import PROJECT_DIR, load_config
from ensembl import pairwise_ld, variant_effect
from plot_style import (AXIS, BLUE_DARK, BLUE_LIGHT, DPI, SURFACE, TEXT_SECONDARY,
                        apply_style, light_horizontal_grid, plt)

config = load_config()
tables_dir = PROJECT_DIR / "results/tables"
figures_dir = PROJECT_DIR / "results/figures"
qc_path = PROJECT_DIR / "data/interim/pcsk9_qc.parquet"
gene = config["protein"]["gene"]
rsid = config["variant"]["rsid"]
alias = config["variant"]["alias"]
genome_build = config["tables"]["pcsk9"]["genome_build"]
flank = config["loci"]["window"]
zoom_flank = config["cis_region"]["zoom_flank"]
threshold = -math.log10(config["significance"]["p_threshold"])
refresh = "--refresh" in sys.argv
# Ensembl's service for GRCh38 could not be reached on 18 Nov 2026. The two
# questions asked here do not depend on the genome build (what a variant does
# to the protein, and how two variants are correlated), so the service for
# GRCh37 is used.
ENSEMBL_BUILD = "GRCh37"

con = duckdb.connect()
con.execute(f"CREATE VIEW qc AS SELECT * FROM read_parquet('{qc_path}')")


def read_csv(path):
    if not path.exists():
        return []
    with open(path, encoding="utf-8") as f:
        return list(csv.DictReader(f))


def write_csv(path, rows):
    with open(path, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)
    print(f"Wrote {path} ({len(rows)} rows)")


def query_dicts(sql, params=None):
    result = con.execute(sql, params)
    names = [d[0] for d in result.description]
    return [dict(zip(names, row)) for row in result.fetchall()]


checks = []


def add_check(check, our_value, outside_value, source, passed):
    """passed: True -> PASS, False -> FAIL, None -> INFO (reported, not judged)."""
    result = "INFO" if passed is None else ("PASS" if passed else "FAIL")
    checks.append({"check": check, "our_value": our_value, "outside_value": outside_value,
                   "source": source, "result": result})


# ---------------------------------------------------------------------------
# 1. The region and its variants
# ---------------------------------------------------------------------------
gene_row = read_csv(tables_dir / "step5_gene_position.csv")[0]
chrom = gene_row["chromosome"]
gene_start = int(gene_row["start"])
gene_end = int(gene_row["end"])
region_start = gene_start - flank
region_end = gene_end + flank

variants = query_dicts("""
    SELECT Pos AS pos, Name AS name, rsids, effectAllele, effectAlleleFreq, Beta, SE, ImpMAF,
           minus_log10_pval AS neglog10p
    FROM qc WHERE Chrom = ? AND Pos BETWEEN ? AND ?
    ORDER BY Pos, Name
""", [chrom, region_start, region_end])
significant = [v for v in variants if v["neglog10p"] > threshold]
# One row is one allele tested at one position; a position can have several rows.
n_significant_positions = len({v["pos"] for v in significant})
print(f"Region {chrom}:{region_start:,}-{region_end:,}: {len(variants):,} rows, "
      f"{len(significant)} above the significance line, at {n_significant_positions} positions")

lead = max(variants, key=lambda v: (v["neglog10p"], v["name"]))
lead_rsids = (lead["rsids"] or "").split(",")
add_check(
    "The strongest variant of the cis region is the variant of interest",
    f"{lead['rsids'] or lead['name']} (-log10 p {lead['neglog10p']})",
    rsid,
    "config.yaml (the plan: rs11591147 = R46L)",
    rsid in lead_rsids,
)
add_check(
    f"The lead variant lies inside the {gene} gene",
    f"position {lead['pos']}, {lead['pos'] - gene_start} letters after the gene start",
    f"gene {gene_start} to {gene_end}",
    f"{gene_row['annotation']} (step5_gene_position.csv)",
    gene_start <= lead["pos"] <= gene_end,
)

# The other cis signals that the paper lists (matched to our file in step 6).
paper_rows = [row for row in read_csv(tables_dir / "step6_paper_comparison.csv")
              if row["paper_cis_or_trans"] == "cis" and row["our_variant"] != lead["name"]]
by_name = {v["name"]: v for v in variants}
paper_signals = []
for row in paper_rows:
    v = by_name.get(row["our_variant"])
    paper_signals.append({
        "name": row["our_variant"],
        "label": row["paper_variant"],
        "pos": int(row["position"]),
        "neglog10p": float(row["our_minus_log10_p"]),
        "in_region": v is not None,
    })
signals_in_region = [s for s in paper_signals if s["in_region"]]
print(f"The paper lists {len(paper_signals)} further cis signals, "
      f"{len(signals_in_region)} of them inside this region")

# ---------------------------------------------------------------------------
# 2. What does the lead variant do? (VEP, saved answer or ask Ensembl)
# ---------------------------------------------------------------------------
effect_path = tables_dir / "step7_variant_effect.csv"
effect_rows = [] if refresh else [r for r in read_csv(effect_path) if r["rsid"] == rsid]
if effect_rows:
    print(f"Using the saved VEP answer (retrieved {effect_rows[0]['retrieved']})")
else:
    answer, url = variant_effect(rsid, ENSEMBL_BUILD)
    if not answer:
        raise SystemExit("STOP: Ensembl's VEP did not answer. Try again later.")
    for entry in answer:
        for t in entry.get("transcript_consequences", []):
            effect_rows.append({
                "rsid": rsid,
                "allele": t["variant_allele"],
                "gene": t.get("gene_symbol", ""),
                "transcript": t["transcript_id"],
                "consequence": ",".join(t["consequence_terms"]),
                "amino_acids": t.get("amino_acids") or "",
                "protein_position": t.get("protein_start") or "",
                "codons": t.get("codons") or "",
                "impact": t.get("impact", ""),
                "chromosome": entry["seq_region_name"],
                "position": entry["start"],
                "genome_build": entry["assembly_name"],
                "source": url,
                "retrieved": date.today().isoformat(),
            })
    effect_rows.sort(key=lambda r: (r["allele"], r["transcript"]))
    write_csv(effect_path, effect_rows)

# The alias, for example R46L: amino acid R at position 46 becomes L.
expected_change = f"{alias[0]}/{alias[-1]}"
expected_position = alias[1:-1]
effect_allele = lead["effectAllele"]
changing = [r for r in effect_rows
            if r["allele"] == effect_allele and r["gene"] == gene and r["amino_acids"]]
as_expected = [r for r in changing
               if r["amino_acids"] == expected_change
               and str(r["protein_position"]) == expected_position
               and "missense_variant" in r["consequence"]]
for r in changing:
    print(f"VEP: allele {r['allele']}, {r['gene']} {r['transcript']}: {r['consequence']}, "
          f"amino acid {r['protein_position']} {r['amino_acids']}")
add_check(
    f"Allele {effect_allele} of {rsid} is a missense variant of {gene}: {alias}",
    f"{len(as_expected)} of {len(changing)} transcripts with a protein change say "
    f"missense, {expected_change} at position {expected_position}",
    f"{alias} (config.yaml)",
    "Ensembl Variant Effect Predictor",
    len(changing) > 0 and len(as_expected) == len(changing),
)
ensembl_positions = {r["genome_build"]: r for r in read_csv(tables_dir / "step1_ensembl_positions.csv")}
vep_build = effect_rows[0]["genome_build"]
add_check(
    f"VEP places {rsid} where step 1 found it ({vep_build})",
    f"{effect_rows[0]['chromosome']}:{effect_rows[0]['position']}",
    f"{ensembl_positions[vep_build]['chromosome']}:{ensembl_positions[vep_build]['position']}",
    "step1_ensembl_positions.csv",
    str(effect_rows[0]["position"]) == ensembl_positions[vep_build]["position"],
)

# ---------------------------------------------------------------------------
# 3. Correlation of the other signals with the lead variant (LD)
# ---------------------------------------------------------------------------
# Other signals: the paper's further cis signals, and the lead variants of our
# own loci on the same chromosome (step 5).
others = [{"name": s["name"], "what": "cis signal listed in the paper"} for s in paper_signals]
for locus in read_csv(tables_dir / "loci.csv"):
    if locus["chromosome"] == chrom and locus["lead_variant"] != lead["name"]:
        others.append({"name": locus["lead_variant"],
                       "what": f"lead variant of our locus {locus['locus']}",
                       # Step 5: this row may be the same test as a row with
                       # another name. If it has no rsID of its own, the rsID
                       # of that twin can be asked instead.
                       "twin": locus["lead_same_test_as_excluded_variant"],
                       "twin_rsid": locus["lead_same_test_as_excluded_rsid"]})
details = {v["name"]: v for v in query_dicts(
    "SELECT Name AS name, Pos AS pos, rsids, ImpMAF, minus_log10_pval AS neglog10p "
    "FROM qc WHERE Chrom = ? AND Name IN (SELECT unnest(?))", [chrom, [o["name"] for o in others]])}

r2_same = config["cis_region"]["r2_same_signal"]
r2_separate = config["cis_region"]["r2_separate_signals"]
ld_path = tables_dir / "step7_ld_with_lead.csv"
saved_ld = {} if refresh else {r["variant"]: r for r in read_csv(ld_path)}
ld_rows = []
for other in others:
    d = details[other["name"]]
    own_rsid = (d["rsids"] or "").split(",")[0]
    other_rsid = own_rsid or other.get("twin_rsid", "")
    row = {
        "lead_variant": rsid,
        "variant": other["name"],
        "rsid": other_rsid,
        "rsid_taken_from": "" if own_rsid or not other_rsid else f"{other['twin']}, the same test (step 5)",
        "what": other["what"],
        "position": d["pos"],
        "genome_build": genome_build,
        "distance_to_lead": d["pos"] - lead["pos"],
        "maf_percent_iceland": round(d["ImpMAF"] * 100, 3),
        "minus_log10_p": d["neglog10p"],
    }
    saved = saved_ld.get(other["name"])
    if saved and saved["ld_status"] != "service did not answer" and saved["rsid"] == other_rsid:
        for key in ("ld_status", "populations", "r2", "d_prime", "reading", "source", "retrieved"):
            row[key] = saved[key]
    elif not other_rsid:
        row.update({"ld_status": "no rsID, cannot be asked", "populations": "", "r2": "",
                    "d_prime": "", "reading": "not available", "source": "", "retrieved": ""})
    else:
        print(f"Asking Ensembl: correlation of {rsid} and {other_rsid}")
        answer, url = pairwise_ld(rsid, other_rsid, ENSEMBL_BUILD)
        today = date.today().isoformat()
        if answer is None:
            row.update({"ld_status": "service did not answer", "populations": "", "r2": "",
                        "d_prime": "", "reading": "not available", "source": url, "retrieved": today})
        elif not answer:
            row.update({"ld_status": "no value in any 1000 Genomes population", "populations": "",
                        "r2": "", "d_prime": "", "reading": "not available",
                        "source": url, "retrieved": today})
        else:
            answer.sort(key=lambda a: a["population_name"])
            largest_r2 = max(float(a["r2"]) for a in answer)
            if largest_r2 >= r2_same:
                reading = "same signal"
            elif largest_r2 < r2_separate:
                reading = "separate signals"
            else:
                reading = "unclear"
            row.update({
                "ld_status": "value returned",
                "populations": "; ".join(a["population_name"].split(":")[-1] for a in answer),
                "r2": "; ".join(a["r2"] for a in answer),
                "d_prime": "; ".join(a["d_prime"] for a in answer),
                "reading": reading,
                "source": url,
                "retrieved": today,
            })
    ld_rows.append(row)
    print(f"  {row['rsid'] or row['variant']:<22} {row['what']:<34} {row['ld_status']}: "
          f"r2 {row['r2']} ({row['populations']}) -> {row['reading']}")
write_csv(ld_path, ld_rows)

with_value = [r for r in ld_rows if r["ld_status"] == "value returned"]
add_check(
    "Correlation with the lead variant could be looked up",
    f"{len(with_value)} of {len(ld_rows)} other signals; "
    + "; ".join(f"{r['rsid']}: r2 {r['r2']} in {r['populations']} ({r['reading']})" for r in with_value),
    "", "Ensembl, 1000 Genomes Project phase 3 (no Icelanders: an approximation)", None)
not_answered = [r for r in ld_rows if r["ld_status"] == "service did not answer"]
if not_answered:
    add_check("Ensembl did not answer for some pairs (run again later)",
              ", ".join(r["rsid"] for r in not_answered), "", "Ensembl", None)

# ---------------------------------------------------------------------------
# 4. Figure 3: the region (top) and the gene enlarged (bottom)
# ---------------------------------------------------------------------------
apply_style()
MB = 1_000_000
zoom_start = gene_start - zoom_flank
zoom_end = gene_end + zoom_flank
lead_label = f"{rsid} ({alias})"

# Names that stand over points get a white background, so they stay readable.
LABEL_BOX = {"facecolor": SURFACE, "edgecolor": "none", "alpha": 0.85, "pad": 1.5}

fig, axes = plt.subplots(
    4, 1, figsize=(10, 7.6), layout="constrained",
    gridspec_kw={"height_ratios": [10, 1.3, 10, 1.3]},
)
ax_region, ax_region_gene, ax_zoom, ax_zoom_gene = axes
y_top = lead["neglog10p"] * 1.1


def draw_variants(ax, start, end):
    """Draw all variants between start and end, and mark the signals."""
    shown = [v for v in variants if start <= v["pos"] <= end]
    ax.scatter([v["pos"] / MB for v in shown], [v["neglog10p"] for v in shown],
               s=7, color=BLUE_LIGHT, linewidths=0, rasterized=True, zorder=2,
               label="all variants")
    marked = [s for s in signals_in_region if start <= s["pos"] <= end]
    # The white ring keeps the marked points readable where they overlap others.
    ax.scatter([s["pos"] / MB for s in marked], [s["neglog10p"] for s in marked],
               s=42, color=BLUE_DARK, edgecolors=SURFACE, linewidths=1.2, zorder=4,
               label="further cis signals listed in the paper")
    ax.scatter([lead["pos"] / MB], [lead["neglog10p"]], s=70, marker="D", color=BLUE_DARK,
               edgecolors=SURFACE, linewidths=1.2, zorder=5, label="lead variant")
    ax.axhline(threshold, color=TEXT_SECONDARY, linewidth=0.8, zorder=3)
    ax.set_xlim(start / MB, end / MB)
    ax.set_ylim(0, y_top)
    ax.set_ylabel("−log10 p")
    light_horizontal_grid(ax)
    return marked


def draw_gene(ax, start, end):
    """Draw the gene as a bar under a plot, with its name."""
    ax.set_xlim(start / MB, end / MB)
    ax.set_ylim(0, 1)
    ax.hlines(0.5, gene_start / MB, gene_end / MB, color=TEXT_SECONDARY, linewidth=6)
    arrow = "→" if gene_row["strand"] == "+" else "←"
    ax.text(gene_end / MB, 0.5, f"  {gene} {arrow}", va="center", ha="left",
            fontsize=8.5, color=TEXT_SECONDARY)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="x", length=3, width=0.8)


# --- Top: the whole region.
marked = draw_variants(ax_region, region_start, region_end)
ax_region.tick_params(labelbottom=False)
ax_region.axvspan(zoom_start / MB, zoom_end / MB, color=AXIS, alpha=0.25, linewidth=0, zorder=1)
ax_region.annotate(lead_label, xy=(lead["pos"] / MB, lead["neglog10p"]),
                   xytext=(10, 0), textcoords="offset points", va="center",
                   fontsize=8.5, color=TEXT_SECONDARY)
ax_region.text(zoom_start / MB, y_top * 0.93, "grey band: enlarged below  ", fontsize=8,
               color=TEXT_SECONDARY, va="center", ha="right")
# Name the marked signals that lie outside the enlarged view, a little above
# and to the right of the point, joined to it by a thin line.
for s in marked:
    if not zoom_start <= s["pos"] <= zoom_end:
        ax_region.annotate(s["label"], xy=(s["pos"] / MB, s["neglog10p"]),
                           xytext=(22, 30), textcoords="offset points",
                           fontsize=8, color=TEXT_SECONDARY, bbox=LABEL_BOX,
                           arrowprops={"arrowstyle": "-", "color": AXIS, "linewidth": 0.8})
ax_region.text(region_end / MB, threshold, " significance", fontsize=7.5,
               color=TEXT_SECONDARY, va="center", ha="left", clip_on=False)
ax_region.legend(loc="upper right", frameon=False, fontsize=8, handletextpad=0.4)
ax_region.set_title(
    f"{gene} protein level: the region around the {gene} gene",
    loc="left", fontsize=11, fontweight="bold", pad=20)
ax_region.text(0, 1.03,
               f"{len(variants):,} variants within {flank / MB:.0f} Mb of the gene, "
               f"{len(significant)} above the significance line. deCODE, {genome_build}.",
               transform=ax_region.transAxes, fontsize=8, color=TEXT_SECONDARY, va="bottom")
draw_gene(ax_region_gene, region_start, region_end)

# --- Bottom: the gene enlarged, with every marked signal named.
marked = draw_variants(ax_zoom, zoom_start, zoom_end)
ax_zoom.tick_params(labelbottom=False)
ax_zoom.annotate(lead_label, xy=(lead["pos"] / MB, lead["neglog10p"]),
                 xytext=(10, 0), textcoords="offset points", va="center",
                 fontsize=8.5, color=TEXT_SECONDARY)
# The names stand in one column right of the gene, each joined to its point
# by a thin line. Names are moved apart where they would touch.
label_x = (gene_end + 0.15 * zoom_flank) / MB
min_gap = y_top * 0.075
label_y = threshold + min_gap          # the lowest name stands clear of the crowded bottom
for s in sorted(marked, key=lambda s: s["neglog10p"]):
    label_y = max(s["neglog10p"], label_y)
    ax_zoom.plot([s["pos"] / MB, label_x], [s["neglog10p"], label_y],
                 color=AXIS, linewidth=0.8, zorder=3)
    ax_zoom.text(label_x, label_y, f" {s['label']}  (−log10 p {s['neglog10p']:.1f})",
                 fontsize=8, color=TEXT_SECONDARY, va="center", ha="left", bbox=LABEL_BOX,
                 zorder=6)
    label_y = label_y + min_gap
ax_zoom.set_title(f"The {gene} gene enlarged, with {zoom_flank // 1000} kb on each side",
                  loc="left", fontsize=9.5)
draw_gene(ax_zoom_gene, zoom_start, zoom_end)
ax_zoom_gene.set_xlabel(f"Position on chromosome {chrom.replace('chr', '')} (Mb, {genome_build})")

fig.savefig(figures_dir / "fig3_regional.png", dpi=DPI)
plt.close(fig)
print(f"Wrote {figures_dir / 'fig3_regional.png'}")

n_marked_region = len(signals_in_region)
add_check(
    "The paper's further cis signals inside the region are all marked in the figure",
    f"{n_marked_region} marked",
    f"{sum(region_start <= s['pos'] <= region_end for s in paper_signals)} inside the region "
    f"(of {len(paper_signals)} listed)",
    "step6_paper_comparison.csv",
    n_marked_region == sum(region_start <= s["pos"] <= region_end for s in paper_signals),
)

# ---------------------------------------------------------------------------
# 5. The numbers behind the sentences, and the sentences
# ---------------------------------------------------------------------------
separate = [r for r in with_value if r["reading"] == "separate signals"]
summary = {
    "gene": gene,
    "chromosome": chrom,
    "gene_start": gene_start,
    "gene_end": gene_end,
    "region_start": region_start,
    "region_end": region_end,
    "genome_build": genome_build,
    "variants_in_region": len(variants),
    "significant_variants_in_region": len(significant),
    "significant_positions_in_region": n_significant_positions,
    "lead_variant": lead["name"],
    "lead_rsid": rsid,
    "lead_effect_allele": effect_allele,
    "lead_beta": lead["Beta"],
    "lead_se": lead["SE"],
    "lead_minus_log10_p": lead["neglog10p"],
    "lead_maf_percent": round(lead["ImpMAF"] * 100, 3),
    "lead_effect_allele_freq_percent": round(lead["effectAlleleFreq"] * 100, 3),
    "lead_letters_after_gene_start": lead["pos"] - gene_start,
    "gene_annotation": gene_row["annotation"],
    "vep_consequence": as_expected[0]["consequence"] if as_expected else "",
    "vep_amino_acid_change": f"{expected_change} at position {expected_position}" if as_expected else "",
    "paper_further_cis_signals": len(paper_signals),
    "paper_further_cis_signals_in_region": n_marked_region,
    "ld_pairs_with_a_value": len(with_value),
    "ld_pairs_read_as_separate": len(separate),
}
write_csv(tables_dir / "step7_cis_summary.csv", [summary])

sentences = [
    f"The strongest association with the {gene} level in the whole genome is {rsid} ({alias}), "
    f"which lies inside the {gene} gene, {summary['lead_letters_after_gene_start']} DNA letters "
    f"after its start in the gene catalogue used ({summary['gene_annotation']}): each "
    f"{effect_allele} allele goes with a {gene} level that is "
    f"{abs(lead['Beta']):.2f} SD {'lower' if lead['Beta'] < 0 else 'higher'} "
    f"(−log10 p = {lead['neglog10p']:.1f}, frequency of the {effect_allele} allele "
    f"{summary['lead_effect_allele_freq_percent']:.1f}%).",

    f"Ensembl's Variant Effect Predictor classifies this allele as a missense variant of {gene} "
    f"that changes amino acid {expected_position} of the protein from {alias[0]} to {alias[-1]}.",

    f"Within {flank / MB:.0f} Mb of the gene, {len(significant)} rows of deCODE's file, at "
    f"{n_significant_positions} positions, pass the significance line, "
    f"and the paper's conditional analysis finds {len(paper_signals)} further signals near the gene, "
    f"so the region holds more than one signal; grouping by distance cannot separate them, and "
    f"public reference data (1000 Genomes, no Icelanders) gave a correlation with {alias} for only "
    f"{len(with_value)} of the {len(ld_rows)} other signals looked up "
    f"(r2 {' and '.join(f'{float(r['r2'].split('; ')[0]):.2f}' for r in with_value)}, "
    f"in {', '.join(sorted({r['populations'] for r in with_value}))} samples).",
]
(tables_dir / "step7_sentences.md").write_text(
    "<!-- Made by src/07_cis_region.py from results/tables/step7_cis_summary.csv. Do not edit by hand. -->\n\n"
    + "\n\n".join(sentences) + "\n", encoding="utf-8")
for s in sentences:
    print("SENTENCE:", s)

write_csv(tables_dir / "step7_checks.csv", checks)
print()
for c in checks:
    print(f"{c['result']}  {c['check']}: ours {c['our_value']} | outside {c['outside_value']}")
n_failed = sum(c["result"] == "FAIL" for c in checks)
n_judged = sum(c["result"] != "INFO" for c in checks)
if n_failed:
    raise SystemExit(f"\nSTOP: {n_failed} of {n_judged} checks failed.")
print(f"\nAll {n_judged} checks passed ({len(checks) - n_judged} more rows are information).")
