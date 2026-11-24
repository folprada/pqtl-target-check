"""Step 9. The Mendelian randomization (MR) estimate: the outcome of the project.

People receive the T allele of rs11591147 by chance at conception. Carriers
live their whole life with less PCSK9. Step 8 gave the effect of one T allele
on three things: PCSK9, LDL cholesterol and coronary artery disease (CAD).
Dividing one effect by another (the Wald ratio) turns them into statements
such as "per 1 SD lower LDL, reached through PCSK9, the odds of CAD are ...".

Three ratios:
  1. LDL per 1 SD lower PCSK9
  2. CAD per 1 SD lower PCSK9
  3. CAD per 1 SD lower LDL          <- the main result (the plan explains why)
The main result is also given per 1 mmol/L lower LDL. That needs an assumed
size of 1 SD of LDL in mmol/L (config.yaml, mr).

Reads results/tables/harmonised_effects.csv (step 8). Writes
  results/tables/mr_results.csv         our estimates
  results/tables/step9_comparison.csv   ours next to published studies and the drug trials
  results/tables/step9_sentence.md      the sentence of the plan, filled in
  results/tables/step9_checks.csv
  results/figures/fig4_forest.png

Run from the project folder:  python src/09_mr.py
"""

import csv
import math

from common import PROJECT_DIR, load_config
from plot_style import (AXIS, BLUE_DARK, BLUE_LIGHT, DPI, GRID, TEXT, TEXT_SECONDARY,
                        apply_style, plt)
from stats import confidence_interval, f_statistic, wald_ratio

config = load_config()
tables_dir = PROJECT_DIR / "results/tables"
figures_dir = PROJECT_DIR / "results/figures"
gene = config["protein"]["gene"]
rsid = config["variant"]["rsid"]
alias = config["variant"]["alias"]
outside = config["outside_values"]
mg_per_mmol = config["mr"]["mg_dl_per_mmol_l"]


def read_csv(path):
    with open(path, encoding="utf-8") as f:
        return list(csv.DictReader(f))


def write_csv(path, rows):
    with open(path, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)
    print(f"Wrote {path} ({len(rows)} rows)")


checks = []


def add_check(check, our_value, outside_value, source, passed):
    """passed: True -> PASS, False -> FAIL, None -> INFO (reported, not judged)."""
    result = "INFO" if passed is None else ("PASS" if passed else "FAIL")
    checks.append({"check": check, "our_value": our_value, "outside_value": outside_value,
                   "source": source, "result": result})


# ---------------------------------------------------------------------------
# 1. The three effects of one T allele (from step 8)
# ---------------------------------------------------------------------------
effects = {row["source_table"]: row for row in read_csv(tables_dir / "harmonised_effects.csv")}
allele = effects["pcsk9"]["effect_allele"]
if len({row["effect_allele"] for row in effects.values()}) != 1:
    raise SystemExit("STOP: the three effects do not count the same allele")
beta = {key: float(row["beta"]) for key, row in effects.items()}
se = {key: float(row["se"]) for key, row in effects.items()}
builds = "; ".join(f"{key} {row['genome_build']}" for key, row in effects.items())
for key in effects:
    print(f"{key:6} per {allele} allele: beta {beta[key]:+.6f}, SE {se[key]:.6f}")

# How strong is the instrument?
f_pcsk9 = f_statistic(beta["pcsk9"], se["pcsk9"])
f_ldl = f_statistic(beta["ldl"], se["ldl"])
print(f"F-statistic of the instrument: for {gene} {f_pcsk9:.0f}, for LDL {f_ldl:.0f}")

# ---------------------------------------------------------------------------
# 2. The Wald ratios
# ---------------------------------------------------------------------------
results = []


def add_result(name, exposure, outcome, per, scale, is_odds, note):
    """Compute one Wald ratio and add it to the results.

    The ratio outcome / exposure is the change in the outcome per 1 unit
    HIGHER exposure. We report it per `scale` units LOWER exposure, because
    the drug lowers PCSK9 and LDL: that is the ratio times -scale.
    For CAD the outcome is a log odds, so exp() gives an odds ratio.
    """
    ratio, ratio_se = wald_ratio(beta[outcome], se[outcome], beta[exposure], se[exposure])
    estimate = -scale * ratio
    estimate_se = scale * ratio_se
    low, high = confidence_interval(estimate, estimate_se)
    row = {
        "estimate": name,
        "exposure": exposure,
        "outcome": outcome,
        "per": per,
        "value": round(estimate, 6),
        "se": round(estimate_se, 6),
        "ci_low": round(low, 6),
        "ci_high": round(high, 6),
        "value_is": "log odds" if is_odds else "SD of the outcome",
        "odds_ratio": round(math.exp(estimate), 4) if is_odds else "",
        "odds_ratio_ci_low": round(math.exp(low), 4) if is_odds else "",
        "odds_ratio_ci_high": round(math.exp(high), 4) if is_odds else "",
        "instrument": rsid,
        "effect_allele": allele,
        "genome_builds_of_sources": builds,
        "note": note,
    }
    results.append(row)
    shown = (f"odds ratio {row['odds_ratio']:.3f} ({row['odds_ratio_ci_low']:.3f} to "
             f"{row['odds_ratio_ci_high']:.3f})" if is_odds
             else f"{estimate:+.3f} SD ({low:+.3f} to {high:+.3f})")
    print(f"{name}: {shown}")
    return row


add_result("1. LDL per 1 SD lower PCSK9", "pcsk9", "ldl", f"1 SD lower {gene}", 1.0, False, "")
add_result("2. CAD per 1 SD lower PCSK9", "pcsk9", "cad", f"1 SD lower {gene}", 1.0, True, "")
per_sd = add_result("3. CAD per 1 SD lower LDL", "ldl", "cad", "1 SD lower LDL", 1.0, True,
                    "main result, in the unit of the LDL file")

# The main result per 1 mmol/L lower LDL. If 1 SD is s mmol/L, then 1 mmol/L
# is 1/s SD, so the estimate is multiplied by 1/s.
sd_main = config["mr"]["mmol_l_per_sd_main"]
main = add_result(f"3a. CAD per 1 mmol/L lower LDL (1 SD = {sd_main} mmol/L)", "ldl", "cad",
                  "1 mmol/L lower LDL", 1 / sd_main, True,
                  "main result per mmol/L; 1 SD of LDL in UK Biobank (Richardson 2020)")
sensitivity = []
for sd_other in config["mr"]["mmol_l_per_sd_other"]:
    sensitivity.append(add_result(
        f"3b. CAD per 1 mmol/L lower LDL (1 SD = {sd_other} mmol/L)", "ldl", "cad",
        "1 mmol/L lower LDL", 1 / sd_other, True, "sensitivity: another size of 1 SD (the plan)"))
# A third size, from this variant itself: a published study measured its
# effect on LDL in mmol/L, our file gives it in SD. Their quotient is the
# mmol/L that 1 SD stands for, as far as this variant is concerned.
schmidt = outside["schmidt_2019"]
sd_implied = schmidt["ldl_mmol_per_allele"] / beta["ldl"]
sensitivity.append(add_result(
    f"3c. CAD per 1 mmol/L lower LDL (1 SD = {sd_implied:.2f} mmol/L)", "ldl", "cad",
    "1 mmol/L lower LDL", 1 / sd_implied, True,
    f"sensitivity: 1 SD implied by the published effect of this allele on LDL, "
    f"{schmidt['ldl_mmol_per_allele']} mmol/L (Schmidt 2019), against our {beta['ldl']:.4f} SD"))
write_csv(tables_dir / "mr_results.csv", results)

# ---------------------------------------------------------------------------
# 3. Published numbers, each brought to "per 1 mmol/L lower LDL" in code
# ---------------------------------------------------------------------------
def to_power(values, power):
    """Raise an odds ratio and its interval to a power (scaling on the log scale)."""
    return [v ** power for v in values]


ference = outside["ference_2016"]
fourier = outside["fourier_2017"]
guide = outside["guide_conversions"]
lotta = outside["lotta_2016"]

# Ference: per 10 mg/dL. 1 mmol/L is 38.67 mg/dL, so 3.867 steps of 10 mg/dL.
ference_mmol = to_power([ference["odds_ratio_per_10_mg_dl_lower_ldl"]]
                        + ference["odds_ratio_per_10_mg_dl_lower_ldl_ci"], mg_per_mmol / 10)
# FOURIER: hazard ratio for an LDL reduction of 56 mg/dL = 1.45 mmol/L.
fourier_mmol_reduction = fourier["ldl_reduction_mg_dl_guide"] / mg_per_mmol
fourier_mmol = to_power([fourier["hazard_ratio_primary_end_point"]]
                        + fourier["hazard_ratio_primary_end_point_ci"], 1 / fourier_mmol_reduction)
# The same with the reduction read from the medians in the trial's abstract.
fourier_median_reduction = (fourier["ldl_median_baseline_mg_dl"]
                            - fourier["ldl_median_on_treatment_mg_dl"]) / mg_per_mmol
fourier_mmol_medians = to_power([fourier["hazard_ratio_primary_end_point"]], 1 / fourier_median_reduction)
# Schmidt per allele (the plan's rough guide for step 8).
schmidt_per_allele = schmidt["mi_odds_ratio_per_mmol_lower_ldl"] ** abs(schmidt["ldl_mmol_per_allele"])

# Lotta: odds ratio per allele, and an LDL effect per allele that the paper
# prints as mmol/L. Dividing on the log scale gives "per 1 mmol/L lower LDL".
lotta_mmol = to_power([lotta["cad_odds_ratio_per_allele"]] + lotta["cad_odds_ratio_per_allele_ci"],
                      1 / abs(lotta["ldl_per_allele_as_printed"]))

print(f"Ference per 1 mmol/L: {ference_mmol[0]:.2f} ({ference_mmol[1]:.2f} to {ference_mmol[2]:.2f})")
print(f"Lotta per 1 mmol/L: {lotta_mmol[0]:.2f} ({lotta_mmol[1]:.2f} to {lotta_mmol[2]:.2f})")
print(f"FOURIER per 1 mmol/L: {fourier_mmol[0]:.2f} ({fourier_mmol[1]:.2f} to {fourier_mmol[2]:.2f}); "
      f"with the medians of the abstract: {fourier_mmol_medians[0]:.2f}")
print(f"Schmidt per allele: {schmidt_per_allele:.2f}")

# "measure" says what kind of ratio a row holds. The drug trial reports a
# hazard ratio (the same idea as an odds ratio, measured over the time of the
# trial); every other row is an odds ratio.
comparison = [
    {"label": f"This analysis: {rsid} ({alias}) alone", "kind": "ours",
     "detail": f"coronary artery disease; 1 SD of LDL = {sd_main} mmol/L",
     "measure": "odds ratio", "ratio": main["odds_ratio"], "ci_low": main["odds_ratio_ci_low"],
     "ci_high": main["odds_ratio_ci_high"], "source": "mr_results.csv", "conversion": ""},
]
for row in sensitivity:
    comparison.append({
        "label": "same, " + row["estimate"].split("(")[1].rstrip(")"), "kind": "ours, sensitivity",
        "detail": "coronary artery disease",
        "measure": "odds ratio", "ratio": row["odds_ratio"], "ci_low": row["odds_ratio_ci_low"],
        "ci_high": row["odds_ratio_ci_high"], "source": "mr_results.csv", "conversion": ""})
comparison += [
    {"label": f"Lotta 2016: {rsid} alone", "kind": "genetics",
     "detail": "coronary artery disease; quoted by Schmidt 2019, redone from Lotta's table",
     "measure": "odds ratio", "ratio": schmidt["quoted_lotta_rs11591147_mi_odds_ratio"],
     "ci_low": schmidt["quoted_lotta_rs11591147_mi_odds_ratio_ci"][0],
     "ci_high": schmidt["quoted_lotta_rs11591147_mi_odds_ratio_ci"][1],
     "source": schmidt["source"], "conversion": ""},
    {"label": "Schmidt 2019: 4 PCSK9 variants", "kind": "genetics",
     "detail": "heart attack",
     "measure": "odds ratio", "ratio": schmidt["mi_odds_ratio_per_mmol_lower_ldl"],
     "ci_low": schmidt["mi_odds_ratio_per_mmol_lower_ldl_ci"][0],
     "ci_high": schmidt["mi_odds_ratio_per_mmol_lower_ldl_ci"][1],
     "source": schmidt["source"], "conversion": ""},
    {"label": "Ference 2016: 7 PCSK9 variants", "kind": "genetics",
     "detail": "cardiovascular events",
     "measure": "odds ratio", "ratio": round(ference_mmol[0], 4), "ci_low": round(ference_mmol[1], 4),
     "ci_high": round(ference_mmol[2], 4), "source": ference["source"],
     "conversion": f"{ference['odds_ratio_per_10_mg_dl_lower_ldl']} per 10 mg/dL, "
                   f"to the power {mg_per_mmol / 10:.3f}"},
    {"label": "PCSK9 inhibitor trials, pooled", "kind": "drug trials",
     "detail": "heart attack; Schmidt 2019",
     "measure": "odds ratio", "ratio": schmidt["trials_mi_odds_ratio_per_mmol_lower_ldl"],
     "ci_low": schmidt["trials_mi_odds_ratio_per_mmol_lower_ldl_ci"][0],
     "ci_high": schmidt["trials_mi_odds_ratio_per_mmol_lower_ldl_ci"][1],
     "source": schmidt["source"], "conversion": ""},
    {"label": "FOURIER 2017: evolocumab", "kind": "drug trials",
     "detail": f"main end point, hazard ratio, {fourier['follow_up_years']} years",
     "measure": "hazard ratio", "ratio": round(fourier_mmol[0], 4), "ci_low": round(fourier_mmol[1], 4),
     "ci_high": round(fourier_mmol[2], 4), "source": fourier["source"],
     "conversion": f"{fourier['hazard_ratio_primary_end_point']} for "
                   f"{fourier['ldl_reduction_mg_dl_guide']} mg/dL = {fourier_mmol_reduction:.2f} mmol/L, "
                   f"to the power {1 / fourier_mmol_reduction:.3f}"},
]
for row in comparison:
    row["per"] = "1 mmol/L lower LDL"
write_csv(tables_dir / "step9_comparison.csv", comparison)

# ---------------------------------------------------------------------------
# 4. Checks
# ---------------------------------------------------------------------------
min_f = config["checks"]["min_f_statistic"]
add_check("F-statistic of the instrument for PCSK9 and for LDL",
          f"{f_pcsk9:.0f} and {f_ldl:.0f}", f"far above {min_f}", "rule of thumb (the plan)",
          f_pcsk9 > min_f and f_ldl > min_f)
or_min = config["checks"]["mr_odds_ratio_min"]
or_max = config["checks"]["mr_odds_ratio_max"]
genetic = [row for row in comparison if row["kind"] == "genetics"]
add_check(
    "Odds ratio of coronary artery disease per 1 mmol/L lower LDL, through PCSK9",
    f"{main['odds_ratio']:.2f} (95% CI {main['odds_ratio_ci_low']:.2f} to {main['odds_ratio_ci_high']:.2f})",
    f"near {or_min} to {or_max}; published: "
    + ", ".join(f"{row['ratio']:.2f} ({row['label'].split(':')[0]})" for row in genetic),
    "the plan; Lotta 2016, Schmidt 2019, Ference 2016",
    or_min <= main["odds_ratio"] <= or_max,
)
add_check(
    "The same with the other sizes of 1 SD of LDL",
    "; ".join(f"{row['odds_ratio']:.2f} ({row['estimate'].split('(')[1].rstrip(')')})"
              for row in sensitivity),
    f"near {or_min} to {or_max}", "the plan",
    all(or_min <= row["odds_ratio"] <= or_max for row in sensitivity),
)
add_check(
    "Lower PCSK9 goes with lower LDL and with lower risk, in all three ratios",
    "; ".join(f"{row['estimate'][:2]} {row['value']:+.3f}" for row in results[:3]),
    "all negative", "the direction the drug trial showed",
    all(row["value"] < 0 for row in results[:3]),
)
add_check(
    "The plan's three conversions, redone in code",
    f"Ference {ference_mmol[0]:.2f} ({ference_mmol[1]:.2f} to {ference_mmol[2]:.2f}); "
    f"FOURIER {fourier_mmol[0]:.2f}; Schmidt per allele {schmidt_per_allele:.2f}",
    f"Ference {guide['ference_per_mmol']} ({guide['ference_per_mmol_ci'][0]} to "
    f"{guide['ference_per_mmol_ci'][1]}); FOURIER {guide['fourier_per_mmol']}; "
    f"Schmidt per allele {guide['schmidt_per_allele']}",
    "the plan, section on conversions",
    [round(v, 2) for v in ference_mmol] == [guide["ference_per_mmol"]] + guide["ference_per_mmol_ci"]
    and round(fourier_mmol[0], 2) == guide["fourier_per_mmol"]
    and round(schmidt_per_allele, 2) == guide["schmidt_per_allele"],
)
add_check(
    "Our conversion of Ference equals the one Schmidt 2019 prints",
    f"{ference_mmol[0]:.2f} ({ference_mmol[1]:.2f} to {ference_mmol[2]:.2f})",
    f"{schmidt['quoted_ference_mi_odds_ratio']} ({schmidt['quoted_ference_mi_odds_ratio_ci'][0]} to "
    f"{schmidt['quoted_ference_mi_odds_ratio_ci'][1]})",
    "Schmidt 2019, Discussion",
    [round(v, 2) for v in ference_mmol]
    == [schmidt["quoted_ference_mi_odds_ratio"]] + schmidt["quoted_ference_mi_odds_ratio_ci"],
)
add_check(
    "Lotta's own table gives the value that Schmidt 2019 quotes from it",
    f"{lotta_mmol[0]:.2f} ({lotta_mmol[1]:.2f} to {lotta_mmol[2]:.2f}), from "
    f"{lotta['cad_odds_ratio_per_allele']} per allele and {lotta['ldl_per_allele_as_printed']} per allele",
    f"{schmidt['quoted_lotta_rs11591147_mi_odds_ratio']} "
    f"({schmidt['quoted_lotta_rs11591147_mi_odds_ratio_ci'][0]} to "
    f"{schmidt['quoted_lotta_rs11591147_mi_odds_ratio_ci'][1]})",
    "Lotta 2016, Table 2; Schmidt 2019",
    [round(v, 2) for v in lotta_mmol]
    == [schmidt["quoted_lotta_rs11591147_mi_odds_ratio"]] + schmidt["quoted_lotta_rs11591147_mi_odds_ratio_ci"],
)
# --- Reported, not judged.
one_sd_is_one = [row for row in sensitivity if "1 SD = 1.0 mmol/L" in row["estimate"]]
add_check(
    "Lotta's LDL effect is probably in SD of LDL, printed as mmol/L",
    f"{lotta['ldl_per_allele_as_printed']} per allele in Lotta's table; ours {beta['ldl']:.4f} SD per allele"
    + (f"; our odds ratio if 1 SD = 1.0 mmol/L: {one_sd_is_one[0]['odds_ratio']:.2f}" if one_sd_is_one else ""),
    "Lotta took it from the lipid study of 2013, which analysed inverse normal transformed LDL (SD units) "
    f"and states no conversion; so Lotta's {lotta_mmol[0]:.2f} is best compared with our result for "
    "1 SD = 1.0 mmol/L, and its LDL effect is not used to give 1 SD a size",
    "Lotta 2016, Table 2 and Methods; Willer 2013, Methods", None)
trial = [row for row in comparison if row["kind"] == "drug trials"]
add_check(
    "Genetics against the drug trials, per 1 mmol/L lower LDL",
    f"{main['odds_ratio']:.2f}",
    "; ".join(f"{row['ratio']:.2f} ({row['label']}, {row['measure']})" for row in trial),
    "Schmidt 2019; FOURIER 2017", None)
add_check(
    "FOURIER per 1 mmol/L if the LDL reduction is read from the medians of its abstract",
    f"{fourier_mmol_medians[0]:.2f} (reduction {fourier_median_reduction * mg_per_mmol:.0f} mg/dL)",
    f"{fourier_mmol[0]:.2f} with the plan's {fourier['ldl_reduction_mg_dl_guide']} mg/dL, "
    "which could not be confirmed",
    "FOURIER 2017, abstract", None)
add_check(
    "Size of 1 SD of LDL implied by this variant",
    f"{sd_implied:.2f} mmol/L (= {schmidt['ldl_mmol_per_allele']} mmol/L / {beta['ldl']:.4f} SD)",
    f"{sd_main} mmol/L assumed for the main result",
    "Schmidt 2019 against the LDL file; Richardson 2020", None)

# ---------------------------------------------------------------------------
# 5. The sentence of the plan, filled in from the tables
# ---------------------------------------------------------------------------
odds_ratio_per_allele = math.exp(beta["cad"])
genetic_values = sorted(row["ratio"] for row in genetic)
sentence = (
    f"In deCODE's data, the {allele} allele of {rsid} lowers {gene} in blood by "
    f"{abs(beta['pcsk9']):.2f} SD. The same allele lowers LDL cholesterol by "
    f"{abs(beta['ldl']):.2f} SD and the odds of coronary disease by "
    f"{(1 - odds_ratio_per_allele) * 100:.0f}%. Scaled to 1 mmol/L lower LDL, that is an odds "
    f"ratio of {main['odds_ratio']:.2f} (95% CI {main['odds_ratio_ci_low']:.2f} to "
    f"{main['odds_ratio_ci_high']:.2f}). Published genetic studies give "
    f"{genetic_values[0]:.2f} to {genetic_values[-1]:.2f}, and the FOURIER drug trial gives a "
    f"hazard ratio of {fourier_mmol[0]:.2f} after {fourier['follow_up_years']} years."
)
(tables_dir / "step9_sentence.md").write_text(
    "<!-- Made by src/09_mr.py from results/tables/mr_results.csv and step9_comparison.csv. "
    "Do not edit by hand. -->\n\n" + sentence + "\n", encoding="utf-8")
print("\nSENTENCE:", sentence)

# ---------------------------------------------------------------------------
# 6. Figure 4: forest plot
# ---------------------------------------------------------------------------
# One row per estimate: a marker for the estimate, a bar for its 95%
# confidence interval. Our result in blue, published results in grey.
apply_style()
GROUPS = [
    ("Genetics, this analysis (a lifetime of lower PCSK9)", ["ours", "ours, sensitivity"]),
    ("Genetics, published studies", ["genetics"]),
    ("Drug trials (about 2 years of treatment)", ["drug trials"]),
]
STYLE = {
    "ours": {"color": BLUE_DARK, "marker": "D", "size": 8},
    "ours, sensitivity": {"color": BLUE_LIGHT, "marker": "D", "size": 6},
    "genetics": {"color": TEXT_SECONDARY, "marker": "o", "size": 6},
    "drug trials": {"color": TEXT_SECONDARY, "marker": "s", "size": 6},
}
fig, ax = plt.subplots(figsize=(10, 5.2), layout="constrained")
y = 0
ticks, tick_labels = [], []
x_text = 1.22
for heading, kinds in GROUPS:
    ax.text(0.0, y, heading, transform=ax.get_yaxis_transform(), fontsize=8.5,
            color=TEXT, fontweight="bold", va="center", ha="right")
    y += 1
    for row in comparison:
        if row["kind"] not in kinds:
            continue
        style = STYLE[row["kind"]]
        ax.plot([row["ci_low"], row["ci_high"]], [y, y], color=style["color"], linewidth=2,
                solid_capstyle="round", zorder=2)
        ax.plot([row["ratio"]], [y], marker=style["marker"], markersize=style["size"],
                color=style["color"], markeredgecolor="white", markeredgewidth=1.2, zorder=3)
        ax.text(x_text, y, f"{row['ratio']:.2f}  ({row['ci_low']:.2f} to {row['ci_high']:.2f})",
                fontsize=8.5, color=TEXT_SECONDARY, va="center", ha="left")
        ticks.append(y)
        tick_labels.append(f"{row['label']}\n{row['detail']}")
        y += 1
    y += 0.4
ax.axvline(1.0, color=AXIS, linewidth=1, zorder=1)
ax.text(1.0, -0.75, "no effect", fontsize=8, color=TEXT_SECONDARY, ha="center", va="center")
ax.set_xscale("log")
ax.set_xlim(0.28, 1.2)
ax.set_xticks([0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0])
ax.set_xticklabels(["0.3", "0.4", "0.5", "0.6", "0.7", "0.8", "0.9", "1.0"])
ax.xaxis.set_minor_formatter(plt.NullFormatter())
ax.set_ylim(y - 0.6, -1.2)
ax.set_yticks(ticks)
ax.set_yticklabels(tick_labels, fontsize=8)
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
ax.xaxis.grid(True, color=GRID, linewidth=0.8)
ax.set_axisbelow(True)
ax.set_xlabel("Odds ratio (FOURIER: hazard ratio) per 1 mmol/L lower LDL cholesterol, log scale")
ax.set_title(f"Lower LDL through {gene}: genetic estimate against published studies and the drug trials",
             loc="left", fontsize=11, fontweight="bold", pad=24, x=-0.55)
ax.text(-0.55, 1.025,
        "Marker: estimate. Bar and numbers at the right: 95% confidence interval. "
        "Left of 1.0 means lower risk of coronary disease.",
        transform=ax.transAxes, fontsize=8, color=TEXT_SECONDARY, va="bottom")
fig.savefig(figures_dir / "fig4_forest.png", dpi=DPI)
plt.close(fig)
print(f"Wrote {figures_dir / 'fig4_forest.png'}")

write_csv(tables_dir / "step9_checks.csv", checks)
print()
for c in checks:
    print(f"{c['result']}  {c['check']}: ours {c['our_value']} | outside {c['outside_value']}")
n_failed = sum(c["result"] == "FAIL" for c in checks)
n_judged = sum(c["result"] != "INFO" for c in checks)
if n_failed:
    raise SystemExit(f"\nSTOP: {n_failed} of {n_judged} checks failed.")
print(f"\nAll {n_judged} checks passed ({len(checks) - n_judged} more rows are information).")
