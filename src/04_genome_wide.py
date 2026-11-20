"""Step 4. The genome-wide picture: lambda, a QQ plot and a Manhattan plot.

  lambda          one number that says whether the bulk of the test statistics
                  looks like pure chance (about 1.0 is healthy)
  QQ plot         the observed -log10 p values against what chance would give
  Manhattan plot  every variant along the genome (x) against -log10 p (y)

Reads data/interim/pcsk9_qc.parquet (step 3). Writes
  results/tables/lambda.csv
  results/tables/step4_plot_summary.csv
  results/tables/step4_checks.csv
  results/figures/fig1_manhattan.png
  results/figures/fig2_qq.png

Run from the project folder:  python src/04_genome_wide.py
"""

import csv
import math

import duckdb
import numpy as np

from checks import result_text
from common import PROJECT_DIR, load_config
from plot_style import (BLUE, BLUE_DARK, BLUE_LIGHT, AXIS, DPI, TEXT_SECONDARY,
                        apply_style, light_horizontal_grid, plt)
from stats import CHI2_MEDIAN, chromosome_offsets, genomic_lambda, qq_points

config = load_config()
tables_dir = PROJECT_DIR / "results/tables"
figures_dir = PROJECT_DIR / "results/figures"
qc_path = PROJECT_DIR / "data/interim/pcsk9_qc.parquet"
gene = config["protein"]["gene"]
seqid = config["protein"]["seqid"]
genome_build = config["tables"]["pcsk9"]["genome_build"]

# The order of the chromosomes on the x axis. In the files they are text and
# sort as chr1, chr10, chr11, ..., so the order is written out here.
CHROMOSOMES = [f"chr{i}" for i in range(1, 23)] + ["chrX"]

con = duckdb.connect()
con.execute("SET memory_limit = '8GB'")
con.execute(f"CREATE VIEW qc AS SELECT * FROM read_parquet('{qc_path}')")


def write_csv(path, rows):
    with open(path, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)
    print(f"Wrote {path} ({len(rows)} rows)")


checks = []


def add_check(check, our_value, outside_value, source, passed, safeguard=False):
    """passed: True -> PASS, False -> FAIL, None -> INFO (reported, not judged).
    safeguard=True: a test of the program's own bookkeeping (src/checks.py)."""
    checks.append({
        "check": check,
        "our_value": our_value,
        "outside_value": outside_value,
        "source": source,
        "result": result_text(passed, safeguard),
    })


n_qc = con.execute("SELECT count(*) FROM qc").fetchall()[0][0]

# ---------------------------------------------------------------------------
# 1. Lambda and the QQ points, for all variants and per frequency class
# ---------------------------------------------------------------------------
GROUPS = [
    # (label, SQL condition, title in the figure)
    ("all", "TRUE", "All variants"),
    ("common", "freq_class = 'common'", "Common (MAF 5% or more)"),
    ("low", "freq_class = 'low'", "Low (MAF 1 to 5%)"),
    ("rare", "freq_class = 'rare'", "Rare (MAF under 1%)"),
]
qq_cut = config["plots"]["qq_y_axis_cut"]

lambda_rows = []
qq = {}
for label, condition, title in GROUPS:
    # Only two columns of numbers are loaded, never the whole table.
    arrays = con.execute(
        f"SELECT z, minus_log10_pval FROM qc WHERE {condition}"
    ).fetchnumpy()
    z = arrays["z"]
    observed = arrays["minus_log10_pval"]

    lam = genomic_lambda(z)
    # The same number a second way, by SQL inside DuckDB, as a cross-check.
    lam_sql = con.execute(
        f"SELECT median(z * z) FROM qc WHERE {condition}"
    ).fetchall()[0][0] / CHI2_MEDIAN

    expected_points, observed_points = qq_points(observed)
    qq[label] = {
        "title": title,
        "expected": expected_points,
        "observed": observed_points,
        "n": len(observed),
        "n_above_cut": int((observed > qq_cut).sum()),
        "largest": float(observed.max()),
        "lambda": lam,
    }
    lambda_rows.append({
        "group": label,
        "n_variants": len(z),
        "median_z_squared": round(float(np.median(z ** 2)), 6),
        "lambda": round(lam, 4),
        "lambda_by_sql": round(lam_sql, 4),
        "protein": f"{gene} ({seqid})",
        "genome_build": genome_build,
    })
    print(f"{label:7} n = {len(z):>10,}   lambda = {lam:.4f}   (by SQL {lam_sql:.4f})")
    del arrays, z, observed
write_csv(tables_dir / "lambda.csv", lambda_rows)

lambda_all = lambda_rows[0]["lambda"]
lambda_min = config["checks"]["lambda_min"]
lambda_max = config["checks"]["lambda_max"]
add_check(
    "Lambda of all variants",
    lambda_all,
    f"between {lambda_min} and {lambda_max}",
    "rule of thumb (the plan)",
    lambda_min <= lambda_all <= lambda_max,
)
add_check(
    "Lambda computed in Python equals lambda computed by SQL, all four groups",
    "; ".join(f"{r['group']} {r['lambda']} / {r['lambda_by_sql']}" for r in lambda_rows),
    "equal to 4 decimals",
    "two separate calculations on the same file",
    all(r["lambda"] == r["lambda_by_sql"] for r in lambda_rows),
    safeguard=True,      # the same numbers and the same constant, computed twice
)
n_in_classes = sum(r["n_variants"] for r in lambda_rows[1:])
add_check(
    "The three frequency classes together hold every variant",
    n_in_classes,
    n_qc,
    "rows in pcsk9_qc.parquet",
    n_in_classes == n_qc == lambda_rows[0]["n_variants"],
    safeguard=True,      # every row gets one of the three classes in step 3
)

# ---------------------------------------------------------------------------
# 2. Figure 2: QQ plots, one small panel per group
# ---------------------------------------------------------------------------
apply_style()
# layout="constrained" lets matplotlib arrange titles and labels without overlap.
fig, axes = plt.subplots(1, 4, figsize=(10, 3.3), sharex=True, sharey=True,
                         layout="constrained")
x_max = max(q["expected"].max() for q in qq.values()) * 1.04
for ax, (label, _, _) in zip(axes, GROUPS):
    q = qq[label]
    # The diagonal: where the points lie if there is no more signal than chance.
    ax.plot([0, x_max], [0, x_max], color=AXIS, linewidth=1, zorder=1)
    shown = q["observed"] <= qq_cut
    ax.scatter(q["expected"][shown], q["observed"][shown], s=7, color=BLUE,
               linewidths=0, zorder=2, rasterized=True)
    ax.set_title(f"{q['title']}\nλ = {q['lambda']:.3f},  n = {q['n']:,}",
                 fontsize=9, loc="left")
    ax.text(0.04, 0.96,
            f"{q['n_above_cut']:,} points above {qq_cut}\n(largest {q['largest']:.1f})",
            transform=ax.transAxes, va="top", ha="left", fontsize=7.5,
            color=TEXT_SECONDARY)
    ax.set_xlim(0, x_max)
    ax.set_ylim(0, qq_cut)
    ax.set_yticks(range(0, qq_cut + 1, 5))
    light_horizontal_grid(ax)
fig.supxlabel("Expected by chance, −log10 p", fontsize=9, color=TEXT_SECONDARY)
axes[0].set_ylabel("Observed −log10 p")
axes[0].text(x_max * 0.97, x_max * 0.80, "chance", fontsize=7.5, color=TEXT_SECONDARY,
             ha="right", va="top")
fig.suptitle(f"{gene} protein level: observed p-values against chance (QQ plot)",
             x=0.01, ha="left", fontsize=11, fontweight="bold")
fig.savefig(figures_dir / "fig2_qq.png", dpi=DPI)
plt.close(fig)
print(f"Wrote {figures_dir / 'fig2_qq.png'}")

# ---------------------------------------------------------------------------
# 3. Figure 1: Manhattan plot
# ---------------------------------------------------------------------------
keep_above = config["plots"]["manhattan_keep_all_above"]
sample_fraction = config["plots"]["manhattan_sample_fraction"]
threshold = -math.log10(config["significance"]["p_threshold"])
rng = np.random.default_rng(config["plots"]["random_seed"])

# Length of each chromosome = the largest position seen on it.
largest_position = dict(con.execute("SELECT Chrom, max(Pos) FROM qc GROUP BY Chrom").fetchall())
if set(largest_position) != set(CHROMOSOMES):
    raise SystemExit(f"STOP: unexpected chromosome names: {sorted(largest_position)}")
lengths = {chrom: largest_position[chrom] for chrom in CHROMOSOMES}
offsets = chromosome_offsets(lengths)

fig, ax = plt.subplots(figsize=(10, 4))
n_drawn = 0
n_drawn_significant = 0
for i, chrom in enumerate(CHROMOSOMES):
    # ORDER BY fixes the order of the rows, so that the random choice below
    # picks the same points on every run.
    arrays = con.execute(
        "SELECT Pos, minus_log10_pval FROM qc WHERE Chrom = ? ORDER BY Pos, Name", [chrom]
    ).fetchnumpy()
    position = arrays["Pos"]
    value = arrays["minus_log10_pval"]
    # Keep every strong point, and a random share of the many weak ones.
    keep = (value > keep_above) | (rng.random(len(value)) < sample_fraction)
    n_drawn += int(keep.sum())
    n_drawn_significant += int((value[keep] > threshold).sum())
    ax.scatter(offsets[chrom] + position[keep], value[keep], s=2.5,
               color=BLUE_DARK if i % 2 == 0 else BLUE_LIGHT,
               linewidths=0, rasterized=True, zorder=2)

# The significance line.
total_length = sum(lengths.values())
ax.axhline(threshold, color=TEXT_SECONDARY, linewidth=0.8, zorder=3)
# Write the threshold as 1.8 × 10^-9: split the number into its two parts.
mantissa, exponent = f"{config['significance']['p_threshold']:.1e}".split("e")
ax.text(total_length, threshold, f" p = {mantissa} × 10$^{{{int(exponent)}}}$",
        fontsize=7.5, color=TEXT_SECONDARY, va="center", ha="left", clip_on=False)

# Name the strongest variant, read from the file.
top_chrom, top_pos, top_rsids, top_name, top_value = con.execute(
    "SELECT Chrom, Pos, rsids, Name, minus_log10_pval FROM qc "
    "ORDER BY minus_log10_pval DESC, Name LIMIT 1"
).fetchall()[0]
top_label = top_rsids if top_rsids else top_name
ax.annotate(f"{top_label}  (−log10 p = {top_value:.1f})",
            xy=(offsets[top_chrom] + top_pos, top_value),
            xytext=(8, -2), textcoords="offset points",
            fontsize=8, color=TEXT_SECONDARY, va="center")

# x axis: one label per chromosome, at its middle. The smallest chromosomes
# are too narrow for every label, so one is left out.
SKIP_LABELS = {"chr21"}
ax.set_xticks([offsets[c] + lengths[c] / 2 for c in CHROMOSOMES if c not in SKIP_LABELS])
ax.set_xticklabels([c.replace("chr", "") for c in CHROMOSOMES if c not in SKIP_LABELS])
ax.tick_params(axis="x", length=0)
ax.set_xlim(0, total_length)
ax.set_ylim(0, top_value * 1.08)
light_horizontal_grid(ax)
ax.set_xlabel(f"Chromosome ({genome_build})")
ax.set_ylabel("−log10 p")
ax.set_title(f"{gene} protein level in blood: {n_qc:,} variants across the genome",
             loc="left", fontsize=11, fontweight="bold", pad=22)
ax.text(0, 1.025,
        f"deCODE, SomaScan {seqid}. Drawn: every variant with −log10 p above {keep_above} "
        f"and a random {sample_fraction:.0%} of the others ({n_drawn:,} points).",
        transform=ax.transAxes, fontsize=8, color=TEXT_SECONDARY, va="bottom")
fig.tight_layout()
fig.savefig(figures_dir / "fig1_manhattan.png", dpi=DPI)
plt.close(fig)
print(f"Wrote {figures_dir / 'fig1_manhattan.png'}")

# ---------------------------------------------------------------------------
# 4. Numbers behind the figures, and the last check
# ---------------------------------------------------------------------------
n_significant = con.execute(
    f"SELECT count(*) FROM qc WHERE minus_log10_pval > {threshold}"
).fetchall()[0][0]
n_strong = con.execute(
    f"SELECT count(*) FROM qc WHERE minus_log10_pval > {keep_above}"
).fetchall()[0][0]
add_check(
    "Every variant above the significance line is drawn in the Manhattan plot",
    n_drawn_significant,
    n_significant,
    "count in pcsk9_qc.parquet",
    n_drawn_significant == n_significant,
    safeguard=True,      # every row above manhattan_keep_all_above is drawn
)
write_csv(tables_dir / "step4_plot_summary.csv", [{
    "variants_in_qc_file": n_qc,
    "significance_p_threshold": config["significance"]["p_threshold"],
    "significance_minus_log10_p": round(threshold, 4),
    "variants_above_significance": n_significant,
    f"variants_above_{keep_above}": n_strong,
    "points_drawn_in_manhattan": n_drawn,
    "strongest_variant": top_label,
    "strongest_variant_name": top_name,
    "strongest_minus_log10_pval": top_value,
    "qq_y_axis_cut": qq_cut,
    "qq_points_above_cut_all_variants": qq["all"]["n_above_cut"],
    "random_seed": config["plots"]["random_seed"],
    "genome_build": genome_build,
}])

write_csv(tables_dir / "step4_checks.csv", checks)
print()
for c in checks:
    print(f"{c['result']}  {c['check']}: ours {c['our_value']}, outside {c['outside_value']}")

n_failed = sum(c["result"] == "FAIL" for c in checks)
n_passed = sum(c["result"] == "PASS" for c in checks)
if n_failed:
    raise SystemExit(f"\nSTOP: {n_failed} of {len(checks)} rows failed.")
print(f"\nAll {n_passed} checks passed ({len(checks) - n_passed} more rows are safeguards or information).")
