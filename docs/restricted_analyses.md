# Analyses that cannot be reproduced from this archive

This archive ships derived datasets, not the source databases. A few analyses in
the manuscript depend on inputs that the data-use agreements do not allow us to
redistribute. They are listed here so that a reader can see exactly what is
missing, rather than discovering it as a failed run.

For each item: what it needs, where it appears in the manuscript, and how a
credentialed reader can rebuild the input.

---

## 1. 24-hour landmark analysis

**Manuscript:** Results, "Replication in an adult cohort and sensitivity
analyses" (paragraph beginning "To address reverse causation directly").

**Needs:** every creatinine value with its timestamp, for both cohorts, so that
measurements can be split into those before and after a 24-hour landmark.

**Why not shipped:** timestamped laboratory rows are the raw PIC and MIMIC-IV
records. Aggregating them to a per-admission count (`n_cr`) is what makes
redistribution permissible; shipping the timestamps would not be.

**To rebuild:** from PIC and MIMIC-IV as a credentialed user, count creatinine
measurements in the first 24 h of ICU stay, keep stays still in ICU at 24 h, and
define the outcome as first KDIGO criterion met after the landmark.

---

## 2. Haemoglobin comparator (Table S10) and window dependence (Table S12)

**Manuscript:** Results paragraph beginning "Fourth, haemoglobin testing cannot
determine AKI status"; Tables S10 and S12.

**Needs:** haemoglobin measurement counts per admission, plus the fitted model
objects for the dissociation models.

**Why not shipped:** haemoglobin counts are held only in the restricted PIC
extract; the model objects were never exported.

**Consequence:** the estimates in Tables S10 and S12 are reported with an
explicit provenance column and are **not** recomputable from this archive. They
are the only tables in the paper for which that is true.

---

## 3. Same-patient neonatal-to-infant pair analysis

**Manuscript:** Results, "Within one hospital, surveillance follows the unit of
care" (the 36 paired admissions).

**Needs:** MIMIC-III NICU stays with admission-level creatinine series.

**Why not shipped:** MIMIC-III is distributed by PhysioNet under its own
agreement, and the NICU subset used here is not part of this release.

**Important:** this analysis is **MIMIC-III**, not PIC. Running an equivalent
query against the PIC file yields about 41 pairs with a different median, because
PIC is a different hospital with different admission structure. The discrepancy
is expected and is not an error in either dataset.

**Code:** `code/restricted/sensitivity_mimiciii_uo.py` contains the original
implementation. It expects the files below in `$AKI_RESTRICTED_DIR`:

| File | Columns |
|---|---|
| `m3_nicu_stays2.csv` | `subject_id, icustay_id, hadm_id, first_careunit, admission_age, intime, outtime` |
| `m3_nicu_creat2.csv` | `hadm_id, charttime, creat` |
| `mimiciv_uo_stage.csv` | `stay_id, uo_stage` |

---

## 4. AKIN and nadir-definition sensitivity

**Manuscript:** Results paragraph "Second, the AKIN criterion..." and the
restaging sentence that follows.

**Needs:** the full creatinine series (not just the count), because AKIN uses a
48-hour window and the nadir definition uses the lowest value in the preceding
48 h and 7 days.

**Why not shipped:** same reason as item 1.

**Note:** the derived stage under the primary definition is shipped
(`aki_stage`), so the reported incidence can be checked; only the alternative
definitions need rebuilding.

---

## 5. Length-of-stay-restricted subset

**Manuscript:** Results, "in the paediatric cohort the same contrast fell from
15.8 ... to 3.1 within stays of two to four days".

**Status:** approximately reproducible. Using `los_days >= 2` on the shipped PIC
file gives n = 6,689 against the reported 6,649, and stratum rates within 0.3
percentage points. The exact subset rule was not recorded in the analysis
scripts, so the small difference cannot be resolved from this archive.

---

## 6. Table 7 and Table 8

Shipped as CSVs and used by the manuscript, but regenerated on the restricted
side (MIMIC-IV regression extract and MIMIC-III unit comparison). `make_tables.py`
does not rebuild them; `verify_numbers.py` does re-derive the Table 7 odds ratios
from `mimiciv_derived_regression.csv`, which is why those numbers are nonetheless
verified end to end.
