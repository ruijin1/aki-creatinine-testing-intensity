"""Rebuild every summary table from the released per-admission dataset.

Writes to output/. Compare against tables/ to confirm the shipped tables
are reproducible: run_all.py does this diff for you.
"""
import os
import json
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.formula.api as smf

# ---------------------------------------------------------------------------
# Packaged for Supplementary Data 1. Paths are resolved by common.py; the
# analysis code below is unchanged from the version used for the manuscript.
# ---------------------------------------------------------------------------
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import PIC as SRC, OUTPUT as OUT
os.makedirs(OUT, exist_ok=True)

df = pd.read_csv(SRC, encoding="utf-8-sig")
df.columns = [c.strip() for c in df.columns]
df = df[df["aki_stage"] >= 0].copy()
df["aki"] = (df["aki_stage"] >= 1).astype(int)
df["age_group"] = np.select([df["age_days"] < 28, df["age_days"] < 365.25],
                            ["<28 d", "28 d-1 y"], default="1-18 y")
df["male"] = (df["gender"].str.strip() == "M").astype(int)
df["unit"] = df["first_careunit"].str.strip()
df["stage_lbl"] = df["aki_stage"].map({0: "No AKI", 1: "Stage 1", 2: "Stage 2", 3: "Stage 3"})
df["ncr_bin"] = pd.cut(df["n_cr"], [0, 1, 2, 4, 7, 10 ** 6],
                       labels=["1", "2", "3-4", "5-7", "\u22658"])

R = {}   # results store


def fmt_cont(s):
    s = s.dropna()
    if len(s) == 0:
        return "NA"
    return f"{s.median():,.1f} ({s.quantile(.25):,.1f}-{s.quantile(.75):,.1f})"


def p_cont(a, b):
    a, b = a.dropna(), b.dropna()
    if len(a) < 5 or len(b) < 5:
        return "NA"
    p = stats.mannwhitneyu(a, b, alternative="two-sided").pvalue
    return "<0.001" if p < 0.001 else f"{p:.3f}"


def p_cat(t):
    t = np.array(t)
    chi2, p, dof, exp = stats.chi2_contingency(t, correction=False)
    if (exp < 5).any():
        p = stats.fisher_exact(t)[1]
    return "<0.001" if p < 0.001 else f"{p:.3f}"


# ============ Table 1: baseline ============
aki = df[df.aki == 1]
no = df[df.aki == 0]
rows = [("N", f"{len(aki):,}", f"{len(no):,}", "")]
rows.append(("Age, months, median (IQR)", fmt_cont(aki.age_days / 30.4375),
             fmt_cont(no.age_days / 30.4375), p_cont(aki.age_days, no.age_days)))
for g in ["<28 d", "28 d-1 y", "1-18 y"]:
    a, b = int((aki.age_group == g).sum()), int((no.age_group == g).sum())
    rows.append((f"  {g}, n (%)", f"{a:,} ({100*a/len(aki):.1f})", f"{b:,} ({100*b/len(no):.1f})", ""))
rows.append(("  Age group, P", "", "",
             p_cat([[int((aki.age_group == g).sum()) for g in ["<28 d", "28 d-1 y", "1-18 y"]],
                    [int((no.age_group == g).sum()) for g in ["<28 d", "28 d-1 y", "1-18 y"]]])))
a, b = int(aki.male.sum()), int(no.male.sum())
rows.append(("Male, n (%)", f"{a:,} ({100*a/len(aki):.1f})", f"{b:,} ({100*b/len(no):.1f})",
             p_cat([[a, len(aki) - a], [b, len(no) - b]])))
units = ["NICU", "PICU", "CICU", "SICU", "General ICU"]
for u in units:
    a, b = int((aki.unit == u).sum()), int((no.unit == u).sum())
    rows.append((f"  {u}, n (%)", f"{a:,} ({100*a/len(aki):.1f})", f"{b:,} ({100*b/len(no):.1f})", ""))
rows.append(("  ICU type, P", "", "", p_cat([[int((aki.unit == u).sum()) for u in units],
                                              [int((no.unit == u).sum()) for u in units]])))
# creatinine testing intensity distribution
for lb in ["1", "2", "3-4", "5-7", "\u22658"]:
    a, b = int((aki.ncr_bin == lb).sum()), int((no.ncr_bin == lb).sum())
    rows.append((f"  Creatinine tests = {lb}, n (%)", f"{a:,} ({100*a/len(aki):.1f})",
                 f"{b:,} ({100*b/len(no):.1f})", ""))
rows.append(("  Testing intensity, P", "", "", p_cat([[int((aki.ncr_bin == lb).sum()) for lb in ["1", "2", "3-4", "5-7", "\u22658"]],
                                                       [int((no.ncr_bin == lb).sum()) for lb in ["1", "2", "3-4", "5-7", "\u22658"]]])))
rows.append(("Creatinine tests, n, median (IQR)", fmt_cont(aki.n_cr), fmt_cont(no.n_cr), p_cont(aki.n_cr, no.n_cr)))
rows.append(("First creatinine, \u03bcmol/L, median (IQR)", fmt_cont(aki.cr_first), fmt_cont(no.cr_first), p_cont(aki.cr_first, no.cr_first)))
rows.append(("Peak creatinine, \u03bcmol/L, median (IQR)", fmt_cont(aki.cr_peak), fmt_cont(no.cr_peak), p_cont(aki.cr_peak, no.cr_peak)))
rows.append(("ICU length of stay, days, median (IQR)", fmt_cont(aki.los_days), fmt_cont(no.los_days), p_cont(aki.los_days, no.los_days)))
a, b = int(aki.died.sum()), int(no.died.sum())
rows.append(("Hospital mortality, n (%)", f"{a:,} ({100*a/len(aki):.1f})", f"{b:,} ({100*b/len(no):.1f})",
             p_cat([[a, len(aki) - a], [b, len(no) - b]])))
t1 = pd.DataFrame(rows, columns=["Variable", f"AKI (n={len(aki):,})", f"No AKI (n={len(no):,})", "P value"])
t1.to_csv(os.path.join(OUT, "Table1_baseline.csv"), index=False, encoding="utf-8-sig")

# ============ Table 2: AKI detection by creatinine testing intensity (CORE) ============
rows2 = []
for lb in ["1", "2", "3-4", "5-7", "\u22658"]:
    sub = df[df.ncr_bin == lb]
    a = sub[sub.aki_stage >= 1]
    rows2.append((f"{lb}", f"{len(sub):,}", f"{a.shape[0]:,}",
                  f"{100*a.shape[0]/len(sub):.1f}",
                  f"{int(sub.died.sum()):,} ({100*sub.died.mean():.1f})",
                  "NA" if len(a) == 0 else f"{int(a.died.sum()):,} ({100*a.died.mean():.1f})",
                  fmt_cont(sub.age_days / 30.4375)))
t2 = pd.DataFrame(rows2, columns=["Creatinine tests, n", "Admissions", "AKI, n", "AKI detected, %",
                                  "Overall mortality, n (%)", "Mortality among AKI, n (%)",
                                  "Age, months, median (IQR)"])
# Cochran-Armitage across testing strata (only strata where AKI is ascertainable, >=2)
sub = df[df.n_cr >= 2].copy()
sub["score"] = np.select([sub.n_cr == 2, sub.n_cr <= 4, sub.n_cr <= 7], [2, 3, 4], default=5)
cnt = np.array([[int(((sub.score == k) & (sub.aki == 1)).sum()),
                 int(((sub.score == k) & (sub.aki == 0)).sum())] for k in [2, 3, 4, 5]])
sc = np.array([2, 3, 4, 5]); n = cnt.sum(1); r = cnt[:, 0]; N = n.sum(); pb = r.sum() / N
z = np.sum(sc * (r - n * pb)) / np.sqrt(pb * (1 - pb) * (np.sum(n * sc ** 2) - np.sum(n * sc) ** 2 / N))
p_trend_detect = 2 * (1 - stats.norm.cdf(abs(z)))
t2.loc[len(t2)] = ["P for trend (tests \u22652)", "", "", f"{p_trend_detect:.1e}", "", "", ""]
t2.to_csv(os.path.join(OUT, "Table2_testing_intensity.csv"), index=False, encoding="utf-8-sig")
R["p_trend_detection"] = float(p_trend_detect)

# ============ Table 3: stage outcomes + regression ============
rows3 = []
for st, nm in [(0, "No AKI"), (1, "Stage 1"), (2, "Stage 2"), (3, "Stage 3")]:
    sub = df[df.aki_stage == st]
    rows3.append((nm, f"{len(sub):,}", fmt_cont(sub.age_days / 30.4375), fmt_cont(sub.cr_first),
                  fmt_cont(sub.cr_peak), fmt_cont(sub.los_days),
                  f"{int(sub.died.sum()):,} ({100*sub.died.mean():.1f})",
                  f"{sub.n_cr.median():,.0f} ({sub.n_cr.quantile(.25):,.0f}-{sub.n_cr.quantile(.75):,.0f})"))
t3 = pd.DataFrame(rows3, columns=["AKI stage", "N", "Age, months, median (IQR)", "First creatinine, \u03bcmol/L",
                                  "Peak creatinine, \u03bcmol/L", "ICU LOS, days",
                                  "Hospital mortality, n (%)", "Creatinine tests, median (IQR)"])
cnt = np.array([[int(((df.aki_stage == k) & (df.died == 1)).sum()), int(((df.aki_stage == k) & (df.died == 0)).sum())] for k in [0, 1, 2, 3]])
sc = np.array([0, 1, 2, 3]); n = cnt.sum(1); r = cnt[:, 0]; N = n.sum(); pb = r.sum() / N
z = np.sum(sc * (r - n * pb)) / np.sqrt(pb * (1 - pb) * (np.sum(n * sc ** 2) - np.sum(n * sc) ** 2 / N))
p_trend_mort = 2 * (1 - stats.norm.cdf(abs(z)))
t3.loc[len(t3)] = ["P for trend", "", "", "", "", "", f"{p_trend_mort:.1e}", ""]
t3.to_csv(os.path.join(OUT, "Table3_stage_outcomes.csv"), index=False, encoding="utf-8-sig")
R["p_trend_mortality"] = float(p_trend_mort)

# ============ Table 4: mortality regression across ascertainment strata ============
formula_tpl = ("died ~ C(stage_lbl, Treatment('No AKI')) + C(age_group, Treatment('<28 d')) "
               "+ male + C(unit, Treatment('NICU'))")
strata = [("All screened (tests \u22651)", df),
          ("Tests \u22652", df[df.n_cr >= 2]),
          ("Tests \u22653", df[df.n_cr >= 3])]
rows4 = []
models = {}
for label, dsub in strata:
    m = smf.logit(formula_tpl, data=dsub).fit(disp=0)
    models[label] = m
    rows4.append((label, f"{int(m.nobs):,}", "", "", ""))
    for st in ["Stage 1", "Stage 2", "Stage 3"]:
        t = f"C(stage_lbl, Treatment('No AKI'))[T.{st}]"
        ci = m.conf_int().loc[t]
        rows4.append((f"  {st} (vs no AKI)",
                      f"{np.exp(m.params[t]):.2f} ({np.exp(ci[0]):.2f}-{np.exp(ci[1]):.2f})",
                      "<0.001" if m.pvalues[t] < 0.001 else f"{m.pvalues[t]:.3f}", "", ""))
t4 = pd.DataFrame(rows4, columns=["Ascertainment stratum", "Adjusted OR (95% CI)", "P", "", ""]).iloc[:, :3]
t4.to_csv(os.path.join(OUT, "Table4_regression_strata.csv"), index=False, encoding="utf-8-sig")

# ============ Table 5: age effect under different specifications ============
specs = [
    ("All screened, age only", "aki ~ C(age_group, Treatment('<28 d'))", df),
    ("All screened, + ICU type", "aki ~ C(age_group, Treatment('<28 d')) + C(unit, Treatment('NICU'))", df),
    ("Tests \u22652, age only", "aki ~ C(age_group, Treatment('<28 d'))", df[df.n_cr >= 2]),
    ("Tests \u22652, + testing count", "aki ~ C(age_group, Treatment('<28 d')) + n_cr", df[df.n_cr >= 2]),
    ("Tests \u22652, + testing count + ICU type",
     "aki ~ C(age_group, Treatment('<28 d')) + n_cr + C(unit, Treatment('NICU'))", df[df.n_cr >= 2]),
]
rows5 = []
for label, f, dsub in specs:
    m = smf.logit(f, data=dsub).fit(disp=0)
    cells = [label, f"{int(m.nobs):,}"]
    for g in ["28 d-1 y", "1-18 y"]:
        t = f"C(age_group, Treatment('<28 d'))[T.{g}]"
        ci = m.conf_int().loc[t]
        cells.append(f"{np.exp(m.params[t]):.2f} ({np.exp(ci[0]):.2f}-{np.exp(ci[1]):.2f})")
        cells.append("<0.001" if m.pvalues[t] < 0.001 else f"{m.pvalues[t]:.3f}")
    rows5.append(tuple(cells))
t5 = pd.DataFrame(rows5, columns=["Model", "N", "Infant OR (95% CI)", "P",
                                  "Child OR (95% CI)", "P"])
t5.to_csv(os.path.join(OUT, "Table5_age_sensitivity.csv"), index=False, encoding="utf-8-sig")

# ============ Table S1: diagnosis ============
top = df.primary_dx_en.value_counts().head(10).index.tolist()
rows6 = []
for dx in top:
    a, b = int((aki.primary_dx_en == dx).sum()), int((no.primary_dx_en == dx).sum())
    rows6.append((dx, f"{a:,} ({100*a/len(aki):.1f})", f"{b:,} ({100*b/len(no):.1f})",
                  p_cat([[a, len(aki) - a], [b, len(no) - b]])))
ts1 = pd.DataFrame(rows6, columns=["Primary discharge diagnosis", f"AKI (n={len(aki):,})",
                                   f"No AKI (n={len(no):,})", "P value"])
ts1.to_csv(os.path.join(OUT, "TableS1_diagnosis.csv"), index=False, encoding="utf-8-sig")

# ============ incidence under alternative denominators ============
R["n_all"] = int(len(df))
R["aki_all"] = int(df.aki.sum())
R["inc_all"] = round(100 * df.aki.mean(), 1)
R["n_ge2"] = int((df.n_cr >= 2).sum())
R["aki_ge2"] = int(df[df.n_cr >= 2].aki.sum())
R["inc_ge2"] = round(100 * df[df.n_cr >= 2].aki.mean(), 1)
R["n_ge3"] = int((df.n_cr >= 3).sum())
R["aki_ge3"] = int(df[df.n_cr >= 3].aki.sum())
R["inc_ge3"] = round(100 * df[df.n_cr >= 3].aki.mean(), 1)
R["n_only1"] = int((df.n_cr == 1).sum())
R["mort_only1"] = round(100 * df[df.n_cr == 1].died.mean(), 1)
R["inc_by_bin"] = {lb: round(100 * df[df.ncr_bin == lb].aki.mean(), 1) for lb in ["1", "2", "3-4", "5-7", "\u22658"]}
R["age_rates_all"] = {g: round(100 * df[df.age_group == g].aki.mean(), 1) for g in ["<28 d", "28 d-1 y", "1-18 y"]}
R["age_rates_ge2"] = {g: round(100 * df[(df.age_group == g) & (df.n_cr >= 2)].aki.mean(), 1) for g in ["<28 d", "28 d-1 y", "1-18 y"]}
R["pct_ge2_by_age"] = {g: round(100 * (df[df.age_group == g].n_cr >= 2).mean(), 1) for g in ["<28 d", "28 d-1 y", "1-18 y"]}
R["aki_mort_by_age_ge2"] = {g: round(100 * df[(df.age_group == g) & (df.aki_stage >= 1) & (df.n_cr >= 2)].died.mean(), 1)
                            for g in ["<28 d", "28 d-1 y", "1-18 y"]}
R["stage_mort"] = {k: round(100 * df[df.aki_stage == k].died.mean(), 1) for k in [0, 1, 2, 3]}
R["stage_los"] = {k: float(df[df.aki_stage == k].los_days.median()) for k in [0, 1, 2, 3]}

with open(os.path.join(OUT, "results_v2.json"), "w", encoding="utf-8") as f:
    json.dump(R, f, ensure_ascii=False, indent=2)

print("=== Table 2 (CORE) ===")
print(t2.to_string(index=False))
print("\n=== Table 4 (regression across strata) ===")
print(t4.to_string(index=False))
print("\n=== Table 5 (age sensitivity) ===")
print(t5.to_string(index=False))
print("\n=== key numbers ===")
for k in ["inc_all", "inc_ge2", "inc_ge3", "mort_only1", "p_trend_detection", "p_trend_mortality"]:
    print(f"  {k}: {R[k]}")
print("  inc_by_bin:", R["inc_by_bin"])
print("  age_rates_all:", R["age_rates_all"], "| age_rates_ge2:", R["age_rates_ge2"])
print("  pct_ge2_by_age:", R["pct_ge2_by_age"])
print("  aki_mort_by_age_ge2:", R["aki_mort_by_age_ge2"])
print("  stage_mort:", R["stage_mort"], "| stage_los:", R["stage_los"])
