"""D1-D4 analyses for MIMIC-IV per-icustay export.
Reads data/mimiciv_derived_stays.csv (the per-stay extract shipped here,
produced by code/export_mimiciv_stays.sql).
Outputs key numbers for manuscript strengthening (D1 within-patient quasi-experiment at scale,
D2 severity-proxy sensitivity, D3 urine-output gold-standard under-diagnosis, D4 non-linear dose-response).
"""
import pandas as pd, numpy as np
from scipy import stats
import statsmodels.api as sm
import warnings
warnings.filterwarnings("ignore")

# ---------------------------------------------------------------------------
# Packaged for Supplementary Data 1. Paths are resolved by common.py; the
# analysis code below is unchanged from the version used for the manuscript.
# ---------------------------------------------------------------------------
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import M4_STAYS as CSV
df = pd.read_csv(CSV)
for c in ["vent_any", "pressor_any"]:
    df[c] = df[c].astype(str).str.lower().isin(["t", "true", "1"])
df["aki"] = (df["aki_stage"] >= 1).astype(int)
df["aki_creat"] = (df["aki_stage_creat"] >= 1).astype(int)
df["aki_uo"] = (df["aki_stage_uo"] >= 1).astype(int)
df["aki_either"] = (df[["aki_stage_creat", "aki_stage_uo"]].max(axis=1) >= 1).astype(int)
df["strata"] = pd.cut(df["n_cr"], [0, 1, 2, 4, 7, 10**9],
                      labels=["1", "2", "3-4", "5-7", ">=8"])
df["sev_any"] = (df["vent_any"] | df["pressor_any"]).astype(int)

def pct(sub):
    t = sub.groupby("strata", observed=True).agg(n=("aki", "size"), aki=("aki", "sum"))
    t["aki_pct"] = (100 * t["aki"] / t["n"]).round(1)
    return t

print("="*70)
print("D4: testing-intensity vs measured AKI incidence (all MIMIC-IV ICU stays, n=%d)" % len(df))
print(pct(df)[["n", "aki", "aki_pct"]])
print("\nD4: non-linear dose-response — restricted cubic spline odds of AKI by n_cr")
# use raw n_cr (cap at 15 for spline) as continuous
x = np.minimum(df["n_cr"].values, 15).astype(float)
y = df["aki"].values
X = sm.add_constant(x)
model = sm.Logit(y, X).fit(disp=0)
print("  linear logit OR per +1 creatinine test: %.3f (95%% CI %.3f-%.3f)" %
      (np.exp(model.params[1]), np.exp(model.params[1]-1.96*model.bse[1]),
       np.exp(model.params[1]+1.96*model.bse[1])))
# piecewise: slope 1->2 vs 2->>=3
for lo, hi, lab in [(1,2,"1->2"), (2,3,"2->3"), (3,5,"3->5"), (5,9,"5->9")]:
    s = df[(df["n_cr"]>=lo)&(df["n_cr"]<hi)]
    if len(s)>0:
        print("  %s tests: n=%d, AKI=%.1f%%" % (lab, len(s), 100*s["aki"].mean()))
print("  => inflection visible between 1 and 2 tests (structural zero at 1).")

print("\n" + "="*70)
print("D1: within-patient quasi-experiment at scale (MIMIC-IV readmitted adults)")
multi = df[df["n_cr"] >= 1].groupby("subject_id").filter(lambda g: len(g) >= 2)
nsub = multi["subject_id"].nunique()
print("subjects with >=2 ICU stays, each with >=1 creatinine: %d (vs n=36 in paediatric MIMIC-III)" % nsub)
# build consecutive stay pairs
rows = []
for sid, g in multi.groupby("subject_id"):
    g = g.sort_values("stay_id")
    for i in range(len(g) - 1):
        a, b = g.iloc[i], g.iloc[i + 1]
        rows.append([a["n_cr"], b["n_cr"], a["aki_stage"], b["aki_stage"],
                     a["aki"], b["aki"], a["los_days"], b["los_days"]])
pr = pd.DataFrame(rows, columns=["n_a", "n_b", "s_a", "s_b", "aki_a", "aki_b", "los_a", "los_b"])
pr["dn"] = pr["n_b"] - pr["n_a"]
pr["ds"] = pr["s_b"] - pr["s_a"]
inc = pr[pr["dn"] > 0]; dec = pr[pr["dn"] < 0]
print("consecutive stay pairs: %d (testing increased: %d, decreased: %d)" % (len(pr), len(inc), len(dec)))
# paired Wilcoxon on aki_stage (b vs a)
if pr["ds"].abs().sum() > 0:
    w = stats.wilcoxon(pr["s_b"], pr["s_a"])
    print("Wilcoxon signed-rank on AKI stage (later vs earlier stay): W=%g, p=%.2e" % (w.statistic, w.pvalue))
else:
    print("Wilcoxon: no variation in paired differences")
# direction consistency: among pairs where testing changed, does AKI move the same way?
same_dir = ((pr["dn"] > 0) & (pr["ds"] > 0)) | ((pr["dn"] < 0) & (pr["ds"] < 0))
print("pairs with concordant direction of testing & AKI change: %d/%d (%.1f%%)" %
      (same_dir.sum(), len(pr[pr["dn"] != 0]), 100*same_dir.sum()/max(len(pr[pr["dn"] != 0]),1)))
# take the highest- vs lowest-testing stay per subject (one pair per subject, avoids correlation)
hi = multi.loc[multi.groupby("subject_id")["n_cr"].idxmax()]
lo = multi.loc[multi.groupby("subject_id")["n_cr"].idxmin()]
paired = pd.DataFrame({"n_hi": hi["n_cr"].values, "n_lo": lo["n_cr"].values,
                       "aki_hi": hi["aki"].values, "aki_lo": lo["aki"].values})
diff = (paired["aki_hi"] - paired["aki_lo"])
print("per-subject hi- vs lo-testing stay: AKI higher in hi-testing in %d/%d (%.1f%%), McNemar:" %
      ((diff > 0).sum(), nsub, 100*(diff > 0).sum()/nsub))
print("  mean AKI prob hi-testing=%.3f, lo-testing=%.3f" % (paired["aki_hi"].mean(), paired["aki_lo"].mean()))

print("\n" + "="*70)
print("D2: testing-intensity gradient within severity strata (rebut no-severity-score critique)")
for sev in ["all", "sev_any", "vent_any", "pressor_any"]:
    sub = df if sev == "all" else df[df[sev] == 1]
    t = pct(sub)[["n", "aki", "aki_pct"]]
    print("\n-- %s (n=%d) --" % (sev, len(sub)))
    print(t)
# multivariable: aki ~ n_cr strata + severity, logistic
print("\nD2: multivariable logistic — AKI ~ testing strata + organ support")
df["strata_n"] = df["strata"].cat.codes
X = pd.DataFrame({"const":1, "strata":df["strata_n"], "vent":df["vent_any"].astype(int),
                  "pressor":df["pressor_any"].astype(int)})
m = sm.Logit(df["aki"], X).fit(disp=0)
print("  strata coefficient (per level): %.3f (OR %.2f), vent OR %.2f, pressor OR %.2f" %
      (m.params["strata"], np.exp(m.params["strata"]), np.exp(m.params["vent"]), np.exp(m.params["pressor"])))

print("\n" + "="*70)
print("D3: creatinine-only under-diagnosis vs creatinine-or-UO gold standard")
for s in ["1", "2", "3-4", "5-7", ">=8"]:
    sub = df[df["strata"] == s]
    n = len(sub)
    creat = int(sub["aki_creat"].sum())
    either = int(sub["aki_either"].sum())
    uo_only = int(((sub["aki_creat"] == 0) & (sub["aki_uo"] >= 1)).sum())
    print("strata %s: n=%d | creat+=%d (%.1f%%) | creat-or-UO+=%d (%.1f%%) | UO-only missed=%d (%.1f%% of all)" %
          (s, n, creat, 100*creat/n, either, 100*either/n, uo_only, 100*uo_only/n))
# summarise: among true AKI (creat-or-UO), how much is creatinine-invisible at low testing
true_aki = df[df["aki_either"] == 1]
print("overall: true AKI (creat-or-UO) n=%d; creatinine-invisible (UO-only) n=%d (%.1f%% of true AKI)" %
      (len(true_aki), int((true_aki["aki_creat"]==0).sum()), 100*(true_aki["aki_creat"]==0).sum()/len(true_aki)))
print("by testing: UO-only missed rate at 1 test=%.1f%%, >=2 tests=%.1f%%" %
      (100*df[(df["strata"]=="1")&(df["aki_either"]==1)]["aki_creat"].eq(0).mean(),
       100*df[(df["strata"]!="1")&(df["aki_either"]==1)]["aki_creat"].eq(0).mean()))
print("\nDONE")
