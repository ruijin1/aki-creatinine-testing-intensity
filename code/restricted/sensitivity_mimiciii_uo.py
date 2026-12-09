# -*- coding: utf-8 -*-
"""
Novelty batch 2 (v2):
  D. Urine-output sensitivity in MIMIC-IV (creatinine vs creatinine + urine output)
  E. Same-patient natural experiment in MIMIC-III (admission-level creatinine,
     same patient as neonate vs later NICU infant readmission)

Inputs (ASCII temp dir):
  /d/aki_tmp/mimiciv_uo_stage.csv       stay_id, uo_stage
  /d/aki_tmp/m3_nicu_stays2.csv         subject_id, icustay_id, hadm_id, first_careunit, admission_age, intime, outtime
  /d/aki_tmp/m3_nicu_creat2.csv         hadm_id, charttime, creat
  package 03-数据与代码/mimiciv_testing_intensity.csv
"""
import os, json
import numpy as np
import pandas as pd
import statsmodels.api as sm
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import wilcoxon, binomtest

# ---------------------------------------------------------------------------
# Packaged for Supplementary Data 1. Paths are resolved by common.py; the
# analysis code below is unchanged from the version used for the manuscript.
# ---------------------------------------------------------------------------
# REQUIRES RESTRICTED INPUTS -- see docs/restricted_analyses.md.
# Section D needs a urine-output stage file derived from the raw MIMIC-IV
# kdigo_uo view; section E needs MIMIC-III NICU extracts. Neither can be
# redistributed. Paths below assume those files are placed in RESTRICTED.
RESTRICTED = os.environ.get("AKI_RESTRICTED_DIR", "./restricted_inputs")
DATA = RESTRICTED
FIG = os.path.join(RESTRICTED, "figures")
OUT = os.path.join(RESTRICTED, "output")
TMP = RESTRICTED
os.makedirs(OUT, exist_ok=True)

def stratum(n):
    if n <= 1: return "1"
    if n == 2: return "2"
    if n <= 4: return "3-4"
    if n <= 7: return "5-7"
    return ">=8"

strata = ["2", "3-4", "5-7", ">=8"]
res = {}

# ============================================================================
# D. Urine-output sensitivity (MIMIC-IV)
# ============================================================================
miv = pd.read_csv(os.path.join(DATA, "mimiciv_testing_intensity.csv"))
uo = pd.read_csv(os.path.join(TMP, "mimiciv_uo_stage.csv"))
d = miv.merge(uo, on="stay_id", how="left")
d["uo_stage"] = d["uo_stage"].fillna(0).astype(int)
d["combined_stage"] = np.maximum(d["aki_stage_creat"].fillna(0).astype(int), d["uo_stage"])
d["aki_creat"] = (d["aki_stage_creat"].fillna(0).astype(int) >= 1).astype(int)
d["aki_combined"] = (d["combined_stage"] >= 1).astype(int)
d["stratum"] = d["n_cr"].apply(stratum)

n_all = len(d)
creat_n, creat_pct = int(d["aki_creat"].sum()), 100 * d["aki_creat"].mean()
comb_n, comb_pct = int(d["aki_combined"].sum()), 100 * d["aki_combined"].mean()

by_stratum = []
for s in ["1"] + strata:
    ss = d[d["stratum"] == s]
    by_stratum.append({"stratum": s, "n": int(len(ss)),
                       "creat_pct": 100 * ss["aki_creat"].mean(),
                       "combined_pct": 100 * ss["aki_combined"].mean(),
                       "gain_pp": 100 * (ss["aki_combined"].mean() - ss["aki_creat"].mean())})

def slope_strata(df, col):
    """Same estimator as batch 1: four strata, mean n_cr, WLS weights = n."""
    rows = []
    for s in strata:
        ss = df[df["stratum"] == s]
        rows.append((ss["n_cr"].mean(), len(ss), ss[col].sum()))
    x = np.array([r[0] for r in rows], float)
    n = np.array([r[1] for r in rows], float)
    p = np.array([r[2] for r in rows], float) / n
    m = sm.WLS(p, sm.add_constant(x), weights=n).fit()
    return float(m.params[1] * 100), float(m.bse[1] * 100)

slope_creat, se_creat = slope_strata(d, "aki_creat")
slope_comb, se_comb = slope_strata(d, "aki_combined")

res["D"] = {
    "n": n_all,
    "creatinine_only": {"n_aki": creat_n, "pct": creat_pct},
    "creatinine_plus_uo": {"n_aki": comb_n, "pct": comb_pct},
    "absolute_gain_pp": comb_pct - creat_pct,
    "relative_gain_pct": 100 * (comb_pct - creat_pct) / creat_pct,
    "uo_stage_distribution": {int(k): int(v) for k, v in d["uo_stage"].value_counts().sort_index().items()},
    "by_stratum": by_stratum,
    "slope_creat_pp_per_test": slope_creat, "se_creat": se_creat,
    "slope_combined_pp_per_test": slope_comb, "se_combined": se_comb,
    "n_with_uo_recorded": int(d["stay_id"].isin(uo["stay_id"]).sum()),
}

# ============================================================================
# E. Same-patient natural experiment (MIMIC-III, admission-level)
# ============================================================================
stays = pd.read_csv(os.path.join(TMP, "m3_nicu_stays2.csv"))
creat = pd.read_csv(os.path.join(TMP, "m3_nicu_creat2.csv"))
stays["age_days"] = stays["admission_age"].astype(float) * 365.25
stays["intime"] = pd.to_datetime(stays["intime"])

def aki_stage_paper(g):
    g = g.sort_values("charttime")
    v = g["creat"].values.astype(float)
    t = pd.to_datetime(g["charttime"]).values
    stage = 0
    for i in range(1, len(v)):
        dt = (t[i] - t[i - 1]) / np.timedelta64(1, "h")
        prev, cur = v[i - 1], v[i]
        if prev <= 0:
            continue
        ratio, delta = cur / prev, cur - prev
        s = 0
        if (delta >= 0.3 and dt <= 48) or (ratio >= 1.5 and dt <= 24 * 7):
            s = 1
        if ratio >= 2.0 and dt <= 24 * 7:
            s = max(s, 2)
        if (ratio >= 3.0 and dt <= 24 * 7) or (cur >= 4.0 and s >= 1):
            s = max(s, 3)
        stage = max(stage, s)
    return stage

per = creat.groupby("hadm_id").apply(
    lambda g: pd.Series({"n_cr": len(g), "aki_stage": aki_stage_paper(g)})).reset_index()
st = stays.merge(per, on="hadm_id", how="left").fillna({"n_cr": 0, "aki_stage": 0})
st["aki"] = (st["aki_stage"] >= 1).astype(int)
st["group"] = np.where(st["age_days"] < 28, "neonate",
                np.where(st["age_days"] < 365, "infant", "older"))

ctx = st[st["group"].isin(["neonate", "infant"])].groupby("group").agg(
    stays=("icustay_id", "size"),
    tested=("n_cr", lambda x: int((x > 0).sum())),
    median_ncr=("n_cr", "median"),
    aki=("aki", "sum")).reset_index()
ctx["coverage_pct"] = 100 * ctx["tested"] / ctx["stays"]
ctx["aki_pct_tested"] = 100 * ctx["aki"] / ctx["tested"].replace(0, np.nan)

pair_rows = []
for sid, g in st[st["group"].isin(["neonate", "infant"])].sort_values("intime").groupby("subject_id"):
    neo, inf = g[g["group"] == "neonate"], g[g["group"] == "infant"]
    if len(neo) == 0 or len(inf) == 0:
        continue
    a = neo.sort_values("intime").iloc[0]
    b = inf.sort_values("intime").iloc[0]
    if a["hadm_id"] == b["hadm_id"]:
        continue
    pair_rows.append({"subject_id": sid, "age_neo_d": a["age_days"], "n_cr_neo": a["n_cr"],
                      "aki_neo": a["aki"], "age_inf_d": b["age_days"], "n_cr_inf": b["n_cr"],
                      "aki_inf": b["aki"]})
pairs = pd.DataFrame(pair_rows)

if len(pairs):
    diff = pairs["n_cr_inf"] - pairs["n_cr_neo"]
    try:
        w_p = float(wilcoxon(pairs["n_cr_inf"], pairs["n_cr_neo"]).pvalue)
    except Exception:
        w_p = np.nan
    b = int(((pairs["aki_neo"] == 0) & (pairs["aki_inf"] == 1)).sum())
    c = int(((pairs["aki_neo"] == 1) & (pairs["aki_inf"] == 0)).sum())
    mc_p = float(binomtest(b, b + c, 0.5).pvalue) if (b + c) > 0 else np.nan
    sub2 = pairs[(pairs["n_cr_neo"] >= 2) | (pairs["n_cr_inf"] >= 2)]
    res["E"] = {
        "n_pairs": int(len(pairs)),
        "median_ncr_neonate": float(pairs["n_cr_neo"].median()),
        "median_ncr_infant": float(pairs["n_cr_inf"].median()),
        "mean_ncr_neonate": float(pairs["n_cr_neo"].mean()),
        "mean_ncr_infant": float(pairs["n_cr_inf"].mean()),
        "n_decreased": int((diff < 0).sum()), "n_increased": int((diff > 0).sum()),
        "n_tie": int((diff == 0).sum()),
        "wilcoxon_p": w_p,
        "aki_neonate_n": int(pairs["aki_neo"].sum()),
        "aki_infant_n": int(pairs["aki_inf"].sum()),
        "n_neonate_ge2": int((pairs["n_cr_neo"] >= 2).sum()),
        "n_infant_ge2": int((pairs["n_cr_inf"] >= 2).sum()),
        "discordant_b": b, "discordant_c": c, "mcnemar_p": mc_p,
        "context": ctx.to_dict(orient="records"),
    }
else:
    res["E"] = {"n_pairs": 0}

pairs.to_csv(os.path.join(OUT, "novelty_batch2_pairs.csv"), index=False)

# ============================================================================
# Figure 8
# ============================================================================
plt.rcParams.update({
    "font.family": "Arial", "font.size": 8,
    "axes.linewidth": 0.6, "axes.spines.top": False, "axes.spines.right": False,
    "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    "legend.frameon": False, "figure.dpi": 150,
})
BLUE, GREY = "#0072B2", "#8C8C8C"
cm = 1 / 2.54

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(17 * cm, 7 * cm))

xs = np.arange(len(strata)); w = 0.36
cr = [next(r["creat_pct"] for r in by_stratum if r["stratum"] == s) for s in strata]
co = [next(r["combined_pct"] for r in by_stratum if r["stratum"] == s) for s in strata]
ax1.bar(xs - w/2, cr, w, color=GREY, edgecolor="black", linewidth=0.5,
        label="Creatinine only", zorder=3)
ax1.bar(xs + w/2, co, w, color=BLUE, edgecolor="black", linewidth=0.5,
        label="Creatinine + urine output", zorder=3)
for i in range(len(strata)):
    ax1.text(i - w/2, cr[i] + 1.2, f"{cr[i]:.0f}", ha="center", va="bottom", fontsize=6.5)
    ax1.text(i + w/2, co[i] + 1.2, f"{co[i]:.0f}", ha="center", va="bottom", fontsize=6.5)
ax1.set_xticks(xs); ax1.set_xticklabels(["2", "3-4", "5-7", ">=8"], fontsize=7.5)
ax1.set_xlabel("Creatinine measurements", fontsize=8)
ax1.set_ylabel("Measured AKI incidence (%)", fontsize=8)
ax1.set_ylim(0, max(co) * 1.22)
ax1.legend(loc="upper left", fontsize=6.5, handlelength=1.6)
ax1.set_title("A  Adding urine output (MIMIC-IV)", fontsize=9, loc="left", pad=6)

if len(pairs):
    rng = np.random.default_rng(7)
    jitter = rng.uniform(-0.04, 0.04, len(pairs))
    for (_, r), j in zip(pairs.iterrows(), jitter):
        ax2.plot([0 + j, 1 + j], [r["n_cr_neo"], r["n_cr_inf"]], color=GREY, lw=0.6, alpha=0.6)
    ax2.plot([0, 1], [pairs["n_cr_neo"].median(), pairs["n_cr_inf"].median()],
             color=BLUE, lw=2.2, marker="o", ms=5, markeredgecolor="black",
             markeredgewidth=0.4, label="Median")
    ax2.set_xticks([0, 1])
    ax2.set_xticklabels(["Neonatal\nadmission", "Later infant\nadmission"], fontsize=7.5)
    ax2.set_ylabel("Creatinine measurements", fontsize=8)
    ax2.set_xlim(-0.2, 1.2)
    ax2.set_ylim(0, max(pairs["n_cr_neo"].max(), pairs["n_cr_inf"].max()) * 1.15)
    ax2.legend(loc="upper right", fontsize=7, handlelength=1.6)
    ax2.set_title(f"B  Same patient, two admissions (n={len(pairs)})", fontsize=9,
                  loc="left", pad=6)

fig.tight_layout(pad=0.6)

fig.savefig(os.path.join(FIG, "Figure6_uo_and_samepatient.png"), dpi=600, bbox_inches="tight")
fig.savefig(os.path.join(FIG, "Figure6_uo_and_samepatient.tiff"), dpi=600, bbox_inches="tight",
            pil_kwargs={"compression": "tiff_lzw"})
plt.close(fig)
if len(pairs):
    print("F8 title A:", ax1.get_title())
    print("F8 title B:", ax2.get_title())

# ============================================================================
# Persist
# ============================================================================
with open(os.path.join(OUT, "novelty_batch2_results.json"), "w", encoding="utf-8") as f:
    json.dump(res, f, indent=2, ensure_ascii=False)

lines = ["# Novelty batch 2 - results (v2)\n"]
lines.append("## D. Urine-output sensitivity (MIMIC-IV)\n")
lines.append(f"- Cohort: {n_all} stays; urine-output stage available for {res['D']['n_with_uo_recorded']} stays")
lines.append(f"- Creatinine only: {creat_n} AKI ({creat_pct:.1f}%)")
lines.append(f"- Creatinine + urine output: {comb_n} AKI ({comb_pct:.1f}%)")
lines.append(f"- Absolute gain: **{comb_pct-creat_pct:+.1f} pp** (relative {100*(comb_pct-creat_pct)/creat_pct:+.0f}%)")
lines.append(f"- UO stage distribution: {res['D']['uo_stage_distribution']}")
lines.append("")
lines.append("| Testing stratum | n | Creatinine only % | +Urine output % | Gain (pp) |")
lines.append("|---|---|---|---|---|")
for r in by_stratum:
    lines.append(f"| {r['stratum']} | {r['n']} | {r['creat_pct']:.1f} | {r['combined_pct']:.1f} | {r['gain_pp']:+.1f} |")
lines.append("")
lines.append(f"- Slope (same estimator as batch 1): creatinine only {slope_creat:.2f} pp/test (SE {se_creat:.2f}); +UO {slope_comb:.2f} pp/test (SE {se_comb:.2f})")
lines.append("")
lines.append("## E. Same-patient natural experiment (MIMIC-III NICU, admission-level)\n")
if res["E"]["n_pairs"]:
    e = res["E"]
    lines.append(f"- Paired patients with both a neonatal and a later infant NICU admission: **{e['n_pairs']}**")
    lines.append(f"- Median creatinine measurements: neonatal {e['median_ncr_neonate']:.0f} -> later infant {e['median_ncr_infant']:.0f}")
    lines.append(f"- Mean: {e['mean_ncr_neonate']:.2f} -> {e['mean_ncr_infant']:.2f}")
    lines.append(f"- Direction: decreased in {e['n_decreased']}, increased in {e['n_increased']}, tie in {e['n_tie']} (Wilcoxon P = {e['wilcoxon_p']:.4g})")
    lines.append(f"- Admissions with >=2 measurements: neonatal {e['n_neonate_ge2']}/{e['n_pairs']}; later infant {e['n_infant_ge2']}/{e['n_pairs']}")
    lines.append(f"- AKI: neonatal {e['aki_neonate_n']}/{e['n_pairs']} -> later infant {e['aki_infant_n']}/{e['n_pairs']}")
    lines.append("")
    lines.append("| Group | NICU stays | With creatinine | Coverage % | Median n_cr | AKI % among tested |")
    lines.append("|---|---|---|---|---|---|")
    for r in e["context"]:
        lines.append(f"| {r['group']} | {r['stays']} | {r['tested']} | {r['coverage_pct']:.1f} | {r['median_ncr']:.0f} | {r['aki_pct_tested']:.1f} |")
else:
    lines.append("- No eligible pairs found.")
lines.append("")

with open(os.path.join(OUT, "novelty_batch2_results.md"), "w", encoding="utf-8") as f:
    f.write("\n".join(lines))

print("\n".join(lines))
print("\nFigure 8:", os.path.join(FIG, "Figure6_uo_and_samepatient.png"))
