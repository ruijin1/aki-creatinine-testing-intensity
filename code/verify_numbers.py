"""Verify every headline number in the manuscript against the released datasets.

Run this first. It must print "failures: 0" on the shipped data; any failure
means the released derived datasets and the manuscript have diverged.
"""
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf

# ---------------------------------------------------------------------------
# Packaged for Supplementary Data 1. Paths are resolved by common.py; the
# analysis code below is unchanged from the version used for the manuscript.
# ---------------------------------------------------------------------------
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import PIC, M4, M4_REG as M4R

fails = []
checks = []


def chk(label, actual, expected, tol=0.051):
    ok = (abs(actual - expected) <= tol) if isinstance(expected, (int, float)) else (actual == expected)
    checks.append((label, actual, expected, ok))
    if not ok:
        fails.append((label, actual, expected))


# ---------- PIC ----------
d = pd.read_csv(PIC, encoding="utf-8-sig"); d.columns = [c.strip() for c in d.columns]
s = d[d.aki_stage >= 0].copy()
s["aki"] = (s.aki_stage >= 1).astype(int)
s["age_group"] = np.select([s.age_days < 28, s.age_days < 365.25], ["neo", "inf"], default="child")
s["male"] = (s.gender.str.strip() == "M").astype(int)
s["unit"] = s.first_careunit.str.strip()
s["stage_lbl"] = s.aki_stage.map({0: "No AKI", 1: "Stage 1", 2: "Stage 2", 3: "Stage 3"})

chk("PIC total eligible", len(d), 13449)
chk("PIC screened", len(s), 12279)
chk("PIC screened pct", round(100 * len(s) / len(d), 1), 91.3)
chk("PIC neonates", int((s.age_group == "neo").sum()), 2739)
chk("PIC infants", int((s.age_group == "inf").sum()), 4090)
chk("PIC children", int((s.age_group == "child").sum()), 5450)
chk("PIC neonate pct", round(100 * (s.age_group == "neo").mean(), 1), 22.3)
chk("PIC AKI n", int(s.aki.sum()), 2047)
chk("PIC AKI pct", round(100 * s.aki.mean(), 1), 16.7)
chk("PIC no-AKI n", int((s.aki_stage == 0).sum()), 10232)
chk("PIC stage1", int((s.aki_stage == 1).sum()), 1216)
chk("PIC stage2", int((s.aki_stage == 2).sum()), 560)
chk("PIC stage3", int((s.aki_stage == 3).sum()), 271)

# testing strata
for lo, hi, lab, n_exp, pct_exp in [(1, 1, "1", 2338, 19.0), (2, 2, "2", 3021, 24.6),
                                    (3, 4, "3-4", 4040, 32.9), (5, 7, "5-7", 1807, 14.7),
                                    (8, 10 ** 9, ">=8", 1073, 8.7)]:
    sub = s[(s.n_cr >= lo) & (s.n_cr <= hi)]
    chk(f"PIC n_cr={lab} n", len(sub), n_exp)
    chk(f"PIC n_cr={lab} pct", round(100 * len(sub) / len(s), 1), pct_exp)

# detection gradient
grad = {}
for lo, hi, lab in [(1, 1, "1"), (2, 2, "2"), (3, 4, "3-4"), (5, 7, "5-7"), (8, 10 ** 9, ">=8")]:
    sub = s[(s.n_cr >= lo) & (s.n_cr <= hi)]
    grad[lab] = round(100 * sub.aki.mean(), 1)
chk("PIC gradient 1", grad["1"], 0.0)
chk("PIC gradient 2", grad["2"], 6.5)
chk("PIC gradient 3-4", grad["3-4"], 20.7)
chk("PIC gradient 5-7", grad["5-7"], 27.6)
chk("PIC gradient >=8", grad[">=8"], 48.0)
chk("PIC sevenfold", round(grad[">=8"] / grad["2"], 1), 7.4)

# ascertainment rules
chk("PIC >=2 n", int((s.n_cr >= 2).sum()), 9941)
chk("PIC >=2 pct", round(100 * s[s.n_cr >= 2].aki.mean(), 1), 20.6)
chk("PIC >=2 count pct", round(100 * (s.n_cr >= 2).mean(), 1), 81.0)
chk("PIC >=3 n", int((s.n_cr >= 3).sum()), 6920)
chk("PIC >=3 aki n", int(s[(s.n_cr >= 3) & (s.aki == 1)].shape[0]), 1850)
chk("PIC >=3 pct", round(100 * s[s.n_cr >= 3].aki.mean(), 1), 26.7)
chk("PIC rule range factor", round(26.7 / 16.7, 1), 1.6)
chk("PIC rule diff pp", round(20.6 - 16.7, 1), 3.9)

# single-measurement mortality
for lo, hi, lab, exp in [(1, 1, "1", 10.0), (2, 2, "2", 3.8), (3, 4, "3-4", 3.5), (5, 7, "5-7", 4.5), (8, 10 ** 9, ">=8", 12.3)]:
    sub = s[(s.n_cr >= lo) & (s.n_cr <= hi)]
    chk(f"PIC mortality n_cr={lab}", round(100 * sub.died.mean(), 1), exp)

# age-specific
for g, aki_exp, cov_exp in [("neo", 7.0, 74.6), ("inf", 19.2, 82.1), ("child", 19.6, 83.3)]:
    sub = s[s.age_group == g]
    chk(f"PIC AKI pct {g}", round(100 * sub.aki.mean(), 1), aki_exp)
    chk(f"PIC >=2 coverage {g}", round(100 * (sub.n_cr >= 2).mean(), 1), cov_exp)
for g, exp in [("neo", 9.5), ("inf", 23.3), ("child", 23.6)]:
    sub = s[(s.age_group == g) & (s.n_cr >= 2)]
    chk(f"PIC AKI pct {g} (>=2)", round(100 * sub.aki.mean(), 1), exp)

# stage outcomes
for k, m_exp in [(0, 4.6), (1, 9.8), (2, 11.6), (3, 19.2)]:
    chk(f"PIC stage{k} mortality", round(100 * s[s.aki_stage == k].died.mean(), 1), m_exp)
for k, l_exp in [(0, 2.5), (1, 3.7), (2, 4.8), (3, 6.7)]:
    chk(f"PIC stage{k} LOS", round(s[s.aki_stage == k].los_days.median(), 1), l_exp)
for k, e in [(0, "2 (2-4)"), (1, "4 (3-6)"), (2, "5 (4-8)"), (3, "6 (3-12)")]:
    sub = s[s.aki_stage == k]
    got = f"{sub.n_cr.median():.0f} ({sub.n_cr.quantile(.25):.0f}-{sub.n_cr.quantile(.75):.0f})"
    chk(f"PIC stage{k} n_cr", got, e)

# mortality counts
chk("PIC AKI deaths", int(s[s.aki == 1].died.sum()), 236)
chk("PIC non-AKI deaths", int(s[s.aki == 0].died.sum()), 466)
chk("PIC AKI mortality pct", round(100 * s[s.aki == 1].died.mean(), 1), 11.5)
chk("PIC total deaths", int(s.died.sum()), 702)

# neonatal case fatality among AKI
for g, exp in [("neo", 21.8), ("inf", 10.6), ("child", 10.4)]:
    sub = s[(s.age_group == g) & (s.aki == 1) & (s.n_cr >= 2)]
    chk(f"PIC AKI mortality {g} (>=2)", round(100 * sub.died.mean(), 1), exp)

# ---------- regressions ----------
FORM = "died ~ C(stage_lbl, Treatment('No AKI')) + C(age_group, Treatment('neo')) + male + C(unit, Treatment('NICU'))"
for label, dsub, exp in [("all", s, (2.57, 3.07, 3.26)),
                         (">=2", s[s.n_cr >= 2], (3.69, 4.42, 4.69)),
                         (">=3", s[s.n_cr >= 3], (3.36, 4.45, 4.63))]:
    m = smf.logit(FORM, data=dsub).fit(disp=0)
    for i, st in enumerate(["Stage 1", "Stage 2", "Stage 3"]):
        t = f"C(stage_lbl, Treatment('No AKI'))[T.{st}]"
        chk(f"PIC aOR {st} ({label})", round(np.exp(m.params[t]), 2), exp[i], tol=0.011)

# age sensitivity
d2 = s.copy()
specs = [
    ("age only", "aki ~ C(age_group, Treatment('neo'))", s, (3.13, 3.22)),
    ("+ICU", "aki ~ C(age_group, Treatment('neo')) + C(unit, Treatment('NICU'))", s, (0.79, 0.70)),
    (">=2 age only", "aki ~ C(age_group, Treatment('neo'))", s[s.n_cr >= 2], (2.92, 2.95)),
    (">=2 +count", "aki ~ C(age_group, Treatment('neo')) + n_cr", s[s.n_cr >= 2], (3.67, 3.78)),
    (">=2 +count+ICU", "aki ~ C(age_group, Treatment('neo')) + n_cr + C(unit, Treatment('NICU'))",
     s[s.n_cr >= 2], (1.21, 1.06)),
]
for label, f, dsub, exp in specs:
    m = smf.logit(f, data=dsub).fit(disp=0)
    for i, g in enumerate(["inf", "child"]):
        t = f"C(age_group, Treatment('neo'))[T.{g}]"
        chk(f"PIC age OR {g} ({label})", round(np.exp(m.params[t]), 2), exp[i], tol=0.011)

# ---------- MIMIC-IV ----------
m4 = pd.read_csv(M4, encoding="utf-8-sig"); m4.columns = [c.strip() for c in m4.columns]
chk("MIMIC-IV stays", len(m4), 94458)
chk("MIMIC-IV AKI n", int(m4.aki.sum()), 31462)
chk("MIMIC-IV AKI pct", round(100 * m4.aki.mean(), 1), 33.3)
chk("MIMIC-IV >=2 pct", round(100 * (m4.n_cr >= 2).mean(), 1), 95.9)
chk("MIMIC-IV >=2 AKI pct", round(100 * m4[m4.n_cr >= 2].aki.mean(), 1), 34.7)
chk("MIMIC-IV rule diff pp", round(34.7 - 33.3, 1), 1.4)
m4["bin"] = np.select([m4.n_cr == 1, m4.n_cr == 2, m4.n_cr <= 4, m4.n_cr <= 7], ["1", "2", "3-4", "5-7"], default=">=8")
for lab, n_exp, pct_exp in [("1", 3909, 0.0), ("2", 12463, 4.2), ("3-4", 23470, 13.7),
                            ("5-7", 19996, 29.6), (">=8", 34620, 63.0)]:
    sub = m4[m4.bin == lab]
    chk(f"MIMIC-IV n {lab}", len(sub), n_exp)
    chk(f"MIMIC-IV AKI pct {lab}", round(100 * sub.aki.mean(), 1), pct_exp)

m4r = pd.read_csv(M4R, encoding="utf-8-sig"); m4r.columns = [c.strip() for c in m4r.columns]
m4r = m4r.dropna(subset=["aki_stage", "died", "anchor_age"]).copy()
m4r["stage_lbl"] = m4r.aki_stage.astype(int).map({0: "No AKI", 1: "Stage 1", 2: "Stage 2", 3: "Stage 3"})
m4r["male"] = (m4r.gender.str.strip() == "M").astype(int)
m4r["age_c"] = m4r.anchor_age.clip(upper=90)
chk("MIMIC-IV regression N", len(m4r), 94458)
chk("MIMIC-IV deaths", int(m4r.died.sum()), 11350)
chk("MIMIC-IV mortality pct", round(100 * m4r.died.mean(), 1), 12.0)
for k, exp in [(0, 6.5), (1, 17.5), (2, 29.6), (3, 34.6)]:
    chk(f"MIMIC-IV stage{k} mortality", round(100 * m4r[m4r.aki_stage == k].died.mean(), 1), exp)
F4 = "died ~ C(stage_lbl, Treatment('No AKI')) + age_c + male"
for label, dsub, exp in [("all", m4r, (2.90, 6.15, 8.24)),
                         (">=2", m4r[m4r.n_cr >= 2], (3.18, 6.70, 8.95)),
                         (">=3", m4r[m4r.n_cr >= 3], (3.07, 6.43, 8.63))]:
    m = smf.logit(F4, data=dsub).fit(disp=0)
    for i, st in enumerate(["Stage 1", "Stage 2", "Stage 3"]):
        t = f"C(stage_lbl, Treatment('No AKI'))[T.{st}]"
        chk(f"MIMIC-IV aOR {st} ({label})", round(np.exp(m.params[t]), 2), exp[i], tol=0.011)

print(f"{'check':46s} {'actual':>16s} {'expected':>16s}  ok")
print("-" * 92)
for label, a, e, ok in checks:
    flag = "OK " if ok else "*** FAIL"
    print(f"{label:46s} {str(a):>16s} {str(e):>16s}  {flag}")
print("-" * 92)
print(f"total checks: {len(checks)}   failures: {len(fails)}")
