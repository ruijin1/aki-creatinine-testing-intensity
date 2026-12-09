# -*- coding: utf-8 -*-
"""
Novelty batch 1: A (variance decomposition + AUC), B (direct standardisation),
F (random-effects meta-analysis of testing-intensity slope), G (E-value).

All inputs are the derived per-admission datasets already shipped with the
submission package. Outputs are written to 02-图表/ and 04-投稿材料/.
"""
import os, json
import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
from sklearn.metrics import roc_auc_score
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ---------------------------------------------------------------------------
# Packaged for Supplementary Data 1. Paths are resolved by common.py; the
# analysis code below is unchanged from the version used for the manuscript.
# ---------------------------------------------------------------------------
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import DATA, FIGURES as FIG, OUTPUT as OUT
os.makedirs(OUT, exist_ok=True)

rng = np.random.default_rng(20261020)

# ----------------------------------------------------------------------------
# Load
# ----------------------------------------------------------------------------
pic = pd.read_csv(os.path.join(DATA, "pic_derived_admissions.csv"))
pic = pic[pic["n_cr"] >= 1].copy()
pic["aki"] = (pic["aki_stage"] >= 1).astype(int)
pic["age_band"] = np.where(pic["age_days"] < 28, "neonate",
                    np.where(pic["age_days"] < 365, "infant", "child"))
pic["age_band"] = pd.Categorical(pic["age_band"], ["neonate", "infant", "child"], ordered=True)
pic["icu"] = pic["first_careunit"].astype("category")
pic["male"] = (pic["gender"].astype(str).str.upper().str[0] == "M").astype(int)


def stratum(n):
    if n <= 1:   return "1"
    if n == 2:   return "2"
    if n <= 4:   return "3-4"
    if n <= 7:   return "5-7"
    return ">=8"

pic["stratum"] = pic["n_cr"].apply(stratum)

COHORT = pic[pic["n_cr"] >= 2].copy()   # non-tautological cohort
N_ALL, N_COHORT = len(pic), len(COHORT)
res = {}
res["cohort"] = {"n_all_measurement": int(N_ALL), "n_ge2": int(N_COHORT),
                 "aki_all": int(pic["aki"].sum()), "aki_ge2": int(COHORT["aki"].sum())}

# ----------------------------------------------------------------------------
# A. Discrimination and variance decomposition (within n_cr >= 2)
# ----------------------------------------------------------------------------
y = COHORT["aki"].values
auc_test = roc_auc_score(y, COHORT["n_cr"].values)

# bootstrap CI for AUC
boot = []
idx = np.arange(len(COHORT))
for _ in range(2000):
    b = rng.choice(idx, len(idx), replace=True)
    if y[b].min() == y[b].max():
        continue
    boot.append(roc_auc_score(y[b], COHORT["n_cr"].values[b]))
auc_ci = (float(np.percentile(boot, 2.5)), float(np.percentile(boot, 97.5)))

# nested logit models
d = COHORT.copy()
m_null = smf.logit("aki ~ 1", data=d).fit(disp=0)
m_test = smf.logit("aki ~ n_cr", data=d).fit(disp=0)
m_case = smf.logit("aki ~ C(age_band) + male + C(icu)", data=d).fit(disp=0)
m_full = smf.logit("aki ~ n_cr + C(age_band) + male + C(icu)", data=d).fit(disp=0)

def mcf(m):
    return 1 - m.llf / m_null.llf

r2 = {"null": 0.0, "testing_only": mcf(m_test), "case_mix_only": mcf(m_case), "full": mcf(m_full)}
inc_testing = r2["full"] - r2["case_mix_only"]
inc_case = r2["full"] - r2["testing_only"]
share_testing = inc_testing / r2["full"] if r2["full"] > 0 else np.nan
lr_stat = 2 * (m_full.llf - m_case.llf)
from scipy.stats import chi2
lr_p = chi2.sf(max(lr_stat, 0), df=1)

# incremental discrimination (AUC)
def auc_of(model):
    return roc_auc_score(d["aki"].values, model.predict(d))
auc_case, auc_full = auc_of(m_case), auc_of(m_full)

res["A"] = {
    "auc_testing_only": float(auc_test), "auc_testing_ci": auc_ci,
    "auc_case_mix": float(auc_case), "auc_full": float(auc_full),
    "delta_auc_testing_over_case": float(auc_full - auc_case),
    "mcfadden": {k: float(v) for k, v in r2.items()},
    "incremental_r2_testing": float(inc_testing),
    "incremental_r2_case": float(inc_case),
    "share_of_explained_variance_testing": float(share_testing),
    "lr_test_testing_added": {"chi2": float(lr_stat), "df": 1, "p": float(lr_p)},
    "or_per_test_in_cohort": float(np.exp(m_test.params["n_cr"])),
    "or_per_test_ci": [float(np.exp(m_test.conf_int().loc["n_cr", 0])),
                       float(np.exp(m_test.conf_int().loc["n_cr", 1]))],
}

# ----------------------------------------------------------------------------
# B. Direct standardisation to a common testing-intensity distribution
#    B1: cross-database (PIC vs MIMIC-IV) standardised to a pooled reference
#    B2: within-PIC age-band and unit-level standardisation
# ----------------------------------------------------------------------------
strata = ["2", "3-4", "5-7", ">=8"]

miv_all = pd.read_csv(os.path.join(DATA, "mimiciv_testing_intensity.csv"))
miv_all = miv_all[miv_all["n_cr"] >= 1].copy()
miv_all["stratum"] = miv_all["n_cr"].apply(stratum)
miv_ge2 = miv_all[miv_all["n_cr"] >= 2].copy()

def stratum_profile(df):
    out = {}
    for s in strata:
        ss = df[df["stratum"] == s]
        out[s] = {"n": len(ss), "rate": float(ss["aki"].mean()) if len(ss) else np.nan}
    return out

pic_prof = stratum_profile(COHORT)
miv_prof = stratum_profile(miv_ge2)

# pooled reference distribution (PIC + MIMIC-IV, >=2 tests)
pool_n = np.array([pic_prof[s]["n"] + miv_prof[s]["n"] for s in strata], float)
ref_w = pool_n / pool_n.sum()

def std_rate(prof):
    return float(np.nansum(ref_w * np.array([prof[s]["rate"] for s in strata])))

pic_crude, miv_crude = COHORT["aki"].mean(), miv_ge2["aki"].mean()
pic_std, miv_std = std_rate(pic_prof), std_rate(miv_prof)
crude_gap = 100 * (miv_crude - pic_crude)
std_gap = 100 * (miv_std - pic_std)

# B2: within-PIC standardisation uses PIC's own testing distribution
pic_ref_w = np.array([pic_prof[s]["n"] for s in strata], float)
pic_ref_w = pic_ref_w / pic_ref_w.sum()

def standardise(sub):
    tab = {}
    for s in strata:
        ss = sub[sub["stratum"] == s]
        tab[s] = float(ss["aki"].mean()) if len(ss) else np.nan
    crude = float(sub["aki"].mean())
    std = float(np.nansum(pic_ref_w * np.array([tab[s] for s in strata])))
    return crude, std

std_rows = []
for g in ["neonate", "infant", "child"]:
    sub = COHORT[COHORT["age_band"] == g]
    c, s = standardise(sub)
    std_rows.append({"group": g, "n": len(sub), "crude_pct": 100 * c,
                     "standardised_pct": 100 * s, "change_pp": 100 * (s - c)})
for g in COHORT["icu"].cat.categories:
    sub = COHORT[COHORT["icu"] == g]
    c, s = standardise(sub)
    std_rows.append({"group": "ICU:" + g, "n": len(sub), "crude_pct": 100 * c,
                     "standardised_pct": 100 * s, "change_pp": 100 * (s - c)})
std_df = pd.DataFrame(std_rows)
cr = std_df.set_index("group")

res["B"] = {
    "reference_weights_pooled": {s: float(w) for s, w in zip(strata, ref_w)},
    "pic": {"n": int(len(COHORT)), "crude_pct": 100 * float(pic_crude),
            "standardised_pct": 100 * pic_std,
            "stratum_rates": {s: 100 * pic_prof[s]["rate"] for s in strata}},
    "mimiciv": {"n": int(len(miv_ge2)), "crude_pct": 100 * float(miv_crude),
                "standardised_pct": 100 * miv_std,
                "stratum_rates": {s: 100 * miv_prof[s]["rate"] for s in strata}},
    "crude_gap_pp": float(crude_gap),
    "standardised_gap_pp": float(std_gap),
    "gap_reduction_pct": float(100 * (crude_gap - std_gap) / crude_gap),
    "rows": std_df.to_dict(orient="records"),
    "age_gradient_crude_pp": float(cr.loc["child", "crude_pct"] - cr.loc["neonate", "crude_pct"]),
    "age_gradient_standardised_pp": float(cr.loc["child", "standardised_pct"] - cr.loc["neonate", "standardised_pct"]),
}

# ----------------------------------------------------------------------------
# F. Random-effects meta-analysis of incidence slope (pp per additional test)
# ----------------------------------------------------------------------------
def slope_wls(x, n, events):
    x = np.asarray(x, float); n = np.asarray(n, float); p = np.asarray(events, float) / n
    X = sm.add_constant(x)
    w = n  # frequency-weighted; large strata dominate
    m = sm.WLS(p, X, weights=w).fit()
    return float(m.params[1] * 100), float(m.bse[1] * 100)   # pp per test

studies = []
# PIC (actual mean n_cr per stratum)
for s in strata:
    ss = COHORT[COHORT["stratum"] == s]
    studies.append({"db": "PIC", "s": s, "x": ss["n_cr"].mean(), "n": len(ss), "e": ss["aki"].sum()})

# MIMIC-IV
miv = pd.read_csv(os.path.join(DATA, "mimiciv_testing_intensity.csv"))
miv = miv[miv["n_cr"] >= 1].copy()
miv["stratum"] = miv["n_cr"].apply(stratum)
for s in strata:
    ss = miv[miv["stratum"] == s]
    studies.append({"db": "MIMIC-IV", "s": s, "x": ss["n_cr"].mean(), "n": len(ss), "e": ss["aki"].sum()})

# MIMIC-III adult ICU (grouped, from Table 10); x = stratum midpoint
m3_adult = [("2", 2.0, 2146, 0.048), ("3-4", 3.5, 7272, 0.093),
            ("5-7", 6.0, 11902, 0.174), (">=8", 8.0, 27107, 0.436)]
for s, x, n, p in m3_adult:
    studies.append({"db": "MIMIC-III adult", "s": s, "x": x, "n": n, "e": p * n})
# MIMIC-III NICU (grouped)
m3_nicu = [("2", 2.0, 147, 0.027), ("3-4", 3.5, 134, 0.097),
           ("5-7", 6.0, 77, 0.260), (">=8", 8.0, 56, 0.482)]
for s, x, n, p in m3_nicu:
    studies.append({"db": "MIMIC-III NICU", "s": s, "x": x, "n": n, "e": p * n})

st = pd.DataFrame(studies)
slopes = []
for db, g in st.groupby("db"):
    b, se = slope_wls(g["x"], g["n"], g["e"])
    slopes.append({"db": db, "slope_pp_per_test": b, "se": se})
sl = pd.DataFrame(slopes)

# DerSimonian-Laird random effects over the three routine-care databases
main = sl[sl["db"].isin(["PIC", "MIMIC-IV", "MIMIC-III adult"])].reset_index(drop=True)
yi = main["slope_pp_per_test"].values; vi = main["se"].values ** 2
wi = 1 / vi
ybar = np.sum(wi * yi) / np.sum(wi)
Q = np.sum(wi * (yi - ybar) ** 2); df = len(yi) - 1
C = np.sum(wi) - np.sum(wi ** 2) / np.sum(wi)
tau2 = max(0.0, (Q - df) / C)
ws = 1 / (vi + tau2)
pooled = np.sum(ws * yi) / np.sum(ws); pooled_se = np.sqrt(1 / np.sum(ws))
I2 = max(0.0, (Q - df) / Q) if Q > 0 else 0.0
from scipy.stats import norm
pooled_ci = (pooled - 1.96 * pooled_se, pooled + 1.96 * pooled_se)

res["F"] = {"studies": sl.to_dict(orient="records"),
            "pooled_slope_pp_per_test": float(pooled),
            "pooled_ci": [float(pooled_ci[0]), float(pooled_ci[1])],
            "tau2": float(tau2), "I2": float(I2 * 100), "Q": float(Q), "k": int(len(yi))}

# ----------------------------------------------------------------------------
# G. E-value for the AKI-mortality association
# ----------------------------------------------------------------------------
def evalue(orv):
    return orv + np.sqrt(orv * (orv - 1)) if orv > 1 else 1.0

ev = []
for label, orv, lo, hi in [("all screened (>=1 test)", 3.26, 2.34, 4.53),
                           (">=2 tests", 4.69, 3.30, 6.65),
                           (">=3 tests", 4.63, 3.16, 6.79)]:
    ev.append({"stratum": label, "aOR": orv, "ci": [lo, hi],
               "evalue_point": float(evalue(orv)),
               "evalue_ci_bound": float(evalue(lo))})
res["G"] = ev

# ----------------------------------------------------------------------------
# Figure 7: (A) cross-database crude vs standardised; (B) unit-level shift
#   Styled to match Figures 1-6 (Arial, blue/grey palette, black-edged bars,
#   LZW-compressed TIFF). The gap reduction is carried in the panel-A title
#   rather than as two overlapping floating annotations.
# ----------------------------------------------------------------------------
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

# Panel A
xs = np.arange(2); w = 0.34
crude_v = [100 * pic_crude, 100 * miv_crude]
std_v = [100 * pic_std, 100 * miv_std]
ax1.bar(xs - w / 2, crude_v, w, color=GREY, edgecolor="black", linewidth=0.5,
        label="Crude (observed)", zorder=3)
ax1.bar(xs + w / 2, std_v, w, color=BLUE, edgecolor="black", linewidth=0.5,
        label="Standardised", zorder=3)
for i in range(2):
    ax1.text(i - w / 2, crude_v[i] + 0.8, f"{crude_v[i]:.1f}", ha="center", va="bottom", fontsize=7)
    ax1.text(i + w / 2, std_v[i] + 0.8, f"{std_v[i]:.1f}", ha="center", va="bottom", fontsize=7)
ax1.set_xticks(xs); ax1.set_xticklabels(["PIC\n(children, China)", "MIMIC-IV\n(adults, US)"], fontsize=7.5)
ax1.set_ylabel("Measured AKI incidence (%)", fontsize=8)
ax1.set_ylim(0, max(max(crude_v), max(std_v)) * 1.28)
ax1.legend(loc="upper left", fontsize=7, handlelength=1.6)
ax1.set_title(f"A  Standardisation shrinks the cross-database\ngap from {crude_gap:.1f} to {std_gap:.1f} pp (\u2212{res['B']['gap_reduction_pct']:.0f}%)",
              fontsize=9, loc="left", pad=6)

# Panel B
units = ["NICU", "PICU", "CICU", "SICU", "General ICU"]
crude_u = [cr.loc["ICU:" + u, "crude_pct"] for u in units]
std_u = [cr.loc["ICU:" + u, "standardised_pct"] for u in units]
xu = np.arange(len(units))
ax2.bar(xu - w / 2, crude_u, w, color=GREY, edgecolor="black", linewidth=0.5, zorder=3)
ax2.bar(xu + w / 2, std_u, w, color=BLUE, edgecolor="black", linewidth=0.5, zorder=3)
for i in range(len(units)):
    ax2.text(i - w / 2, crude_u[i] + 0.8, f"{crude_u[i]:.0f}", ha="center", va="bottom", fontsize=6.5)
    ax2.text(i + w / 2, std_u[i] + 0.8, f"{std_u[i]:.0f}", ha="center", va="bottom", fontsize=6.5)
ax2.set_xticks(xu); ax2.set_xticklabels(["NICU", "PICU", "CICU", "SICU", "Gen ICU"], fontsize=6.8)
ax2.set_ylabel("Measured AKI incidence (%)", fontsize=8)
ax2.set_ylim(0, max(max(crude_u), max(std_u)) * 1.22)
ax2.set_title("B  By unit of care (PIC)", fontsize=9, loc="left", pad=6)

fig.tight_layout(pad=0.6)

fig.savefig(os.path.join(FIG, "Figure5_standardised_incidence.png"), dpi=600, bbox_inches="tight")
fig.savefig(os.path.join(FIG, "Figure5_standardised_incidence.tiff"), dpi=600, bbox_inches="tight",
            pil_kwargs={"compression": "tiff_lzw"})
plt.close(fig)
print("F7 title A:", ax1.get_title().replace("\n", " / "))
print("F7 title B:", ax2.get_title())

# ----------------------------------------------------------------------------
# Persist
# ----------------------------------------------------------------------------
with open(os.path.join(OUT, "novelty_batch1_results.json"), "w", encoding="utf-8") as f:
    json.dump(res, f, indent=2, ensure_ascii=False)

# human-readable
lines = []
lines.append("# Novelty batch 1 - results\n")
lines.append(f"Cohort: {N_ALL} admissions with >=1 measurement; {N_COHORT} with >=2 (non-tautological analysis set).\n")
lines.append("## A. Discrimination and variance decomposition (within >=2 tests)\n")
lines.append(f"- AUC of testing count alone: **{auc_test:.3f}** (bootstrap 95% CI {auc_ci[0]:.3f}-{auc_ci[1]:.3f})")
lines.append(f"- AUC, case-mix only: {auc_case:.3f}; case-mix + testing: {auc_full:.3f}; delta AUC = {auc_full-auc_case:+.3f}")
lines.append(f"- McFadden pseudo-R2: testing only {r2['testing_only']:.4f}; case-mix only {r2['case_mix_only']:.4f}; full {r2['full']:.4f}")
lines.append(f"- Incremental R2 from testing beyond case-mix: {inc_testing:.4f} ({100*share_testing:.1f}% of explained variance)")
lines.append(f"- LR test (testing added to case-mix): chi2={lr_stat:.1f}, df=1, P={lr_p:.2e}")
lines.append(f"- OR per additional test: {res['A']['or_per_test_in_cohort']:.3f} (95% CI {res['A']['or_per_test_ci'][0]:.3f}-{res['A']['or_per_test_ci'][1]:.3f})\n")
lines.append("## B. Direct standardisation (pooled reference: PIC + MIMIC-IV)\n")
lines.append(f"- Reference testing distribution: { {k: round(v,3) for k,v in res['B']['reference_weights_pooled'].items()} }")
lines.append(f"- PIC: crude {res['B']['pic']['crude_pct']:.1f}% -> standardised {res['B']['pic']['standardised_pct']:.1f}% (n={res['B']['pic']['n']})")
lines.append(f"- MIMIC-IV: crude {res['B']['mimiciv']['crude_pct']:.1f}% -> standardised {res['B']['mimiciv']['standardised_pct']:.1f}% (n={res['B']['mimiciv']['n']})")
lines.append(f"- Cross-database gap: **{res['B']['crude_gap_pp']:.1f} pp crude -> {res['B']['standardised_gap_pp']:.1f} pp standardised** ({res['B']['gap_reduction_pct']:.0f}% of the gap removed)")
lines.append("")
lines.append("Within-PIC standardisation (secondary):")
lines.append("")
lines.append("| Group | n | Crude % | Standardised % | Change (pp) |")
lines.append("|---|---|---|---|---|")
for r in res["B"]["rows"]:
    lines.append(f"| {r['group']} | {r['n']} | {r['crude_pct']:.1f} | {r['standardised_pct']:.1f} | {r['change_pp']:+.1f} |")
lines.append("")
lines.append(f"- Age gradient (child - neonate) within PIC: crude {res['B']['age_gradient_crude_pp']:+.1f} pp -> standardised {res['B']['age_gradient_standardised_pp']:+.1f} pp (not removed by testing standardisation alone)")
lines.append("")
lines.append("## F. Random-effects meta-analysis (incidence slope, pp per additional test)\n")
lines.append("| Database | Slope (pp/test) | SE |")
lines.append("|---|---|---|")
for r in res["F"]["studies"]:
    lines.append(f"| {r['db']} | {r['slope_pp_per_test']:.2f} | {r['se']:.2f} |")
lines.append("")
lines.append(f"- Pooled (3 routine-care databases): **{pooled:.2f} pp per additional test** (95% CI {pooled_ci[0]:.2f}-{pooled_ci[1]:.2f}); I2={100*I2:.0f}%, tau2={tau2:.2f}, Q={Q:.1f}, k={len(yi)}\n")
lines.append("## G. E-value (AKI stage 3 vs no AKI, mortality)\n")
lines.append("| Stratum | aOR (95% CI) | E-value (point) | E-value (CI bound) |")
lines.append("|---|---|---|---|")
for r in ev:
    lines.append(f"| {r['stratum']} | {r['aOR']:.2f} ({r['ci'][0]:.2f}-{r['ci'][1]:.2f}) | {r['evalue_point']:.2f} | {r['evalue_ci_bound']:.2f} |")
lines.append("")

with open(os.path.join(OUT, "novelty_batch1_results.md"), "w", encoding="utf-8") as f:
    f.write("\n".join(lines))

std_df.to_csv(os.path.join(OUT, "novelty_batch1_standardisation.csv"), index=False)
print("\n".join(lines))
print("\nFigure 7 written:", os.path.join(FIG, "Figure5_standardised_incidence.png"))
