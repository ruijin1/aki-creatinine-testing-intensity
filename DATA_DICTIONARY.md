# Data dictionary

All files are UTF-8 CSV with a header row. Missing values are empty fields.

---

## `data/pic_derived_admissions.csv`

Paediatric cohort (PIC database, Zhejiang, China). **One row per hospital
admission**; 13,449 rows.

| Column | Type | Description |
|---|---|---|
| `hadm_id` | int | Hospital admission identifier (de-identified) |
| `subject_id` | int | Patient identifier (de-identified) |
| `first_careunit` | str | First ICU: `NICU`, `PICU`, `CICU`, `SICU`, `General ICU` |
| `age_days` | float | Age at admission, days |
| `icu_year` | int | Calendar year after MIMIC/PIC date shifting |
| `gender` | str | `M` or `F` |
| `los_days` | float | ICU length of stay, days |
| `died` | 0/1 | Hospital mortality |
| `n_cr` | int | Number of serum creatinine measurements |
| `cr_base` | float | Baseline creatinine, μmol/L (empty when `n_cr` = 0) |
| `cr_peak` | float | Peak creatinine, μmol/L (empty when `n_cr` = 0) |
| `cr_first` | float | First creatinine, μmol/L (empty when `n_cr` = 0) |
| `aki_stage` | int | KDIGO stage by creatinine, 0–3; **−1 when `n_cr` = 0** |
| `wt_kg` | float | Body weight, kg (frequently missing) |
| `primary_dx` | str | Primary discharge diagnosis, ICD-10 code |
| `primary_dx_en` | str | Primary discharge diagnosis, English label |

**Filtering rules used throughout the paper**

- Analysis cohort: `aki_stage >= 0` (equivalently `n_cr >= 1`) → **12,279 rows**.
- Age bands: `age_days < 28` neonate; `< 365.25` infant; otherwise child.
- The single-measurement stratum cannot contain AKI by construction, because the
  creatinine criterion is relational.

---

## `data/mimiciv_testing_intensity.csv`

MIMIC-IV. **One row per ICU stay**; 94,458 rows. Creatinine counted over the
**hospital admission**.

| Column | Type | Description |
|---|---|---|
| `stay_id` | int | ICU stay identifier |
| `n_cr` | int | Creatinine measurements during the hospital admission |
| `aki_stage_creat` | int | KDIGO stage by creatinine, 0–3 |
| `aki` | 0/1 | `aki_stage_creat >= 1` |

This is the extract behind **Table 3**, **Figure 2** and **Table S4**.

---

## `data/mimiciv_derived_stays.csv`

MIMIC-IV. **One row per ICU stay**; 94,458 rows. Creatinine counted over the
**ICU stay**, and full KDIGO components are carried.

| Column | Type | Description |
|---|---|---|
| `subject_id` | int | Patient identifier |
| `hadm_id` | int | Hospital admission identifier |
| `stay_id` | int | ICU stay identifier |
| `n_cr` | int | Creatinine measurements during the ICU stay |
| `aki_stage` | int | Maximum KDIGO stage across creatinine, urine output and RRT (0–3) |
| `aki_stage_creat` | int | Stage by creatinine only |
| `aki_stage_uo` | int | Stage by urine output only |
| `aki_stage_crrt` | int | Stage contributed by continuous RRT (3 when on RRT) |
| `vent_any` | bool | Invasive ventilation at any point (`t`/`f`) |
| `pressor_any` | bool | Vasoactive infusion at any point (`t`/`f`) |
| `los_days` | float | ICU length of stay, days |
| `died` | 0/1 | Hospital mortality |

This is the extract behind **Table S4b**, the organ-support strata, the
urine-output analyses and **Figure 5**'s denominators. Derived by
`code/export_mimiciv_stays.sql` from the MIMIC-IV `kdigo_stages`, `kdigo_uo`,
`ventilation` and `vasoactive_agent` concepts (MIMIC-IV v3.1).

---

## `data/mimiciv_derived_regression.csv`

MIMIC-IV regression extract. **One row per ICU stay**; 94,458 rows.

| Column | Type | Description |
|---|---|---|
| `stay_id`, `hadm_id` | int | Identifiers |
| `n_cr` | int | Creatinine measurements |
| `aki_stage` | int | KDIGO stage by creatinine (0–3) |
| `gender` | str | `M` / `F` |
| `anchor_age` | float | Age at anchor year, capped at 90 for de-identification |
| `died` | 0/1 | Hospital mortality |
| `los` | float | Length of stay |

Used for the stage-mortality models in Table 7 and Table 2 of the supplement.

---

## `tables/*.csv`

| File | Contents |
|---|---|
| `Table1_baseline.csv` | Baseline characteristics by AKI status |
| `Table2_testing_intensity.csv` | Main Table 1 of the paper: incidence and mortality by testing stratum |
| `Table3_stage_outcomes.csv` | Outcomes by AKI stage |
| `Table4_regression_strata.csv` | Main Table 2: stage-mortality odds ratios by ascertainment stratum |
| `Table5_age_sensitivity.csv` | The five pre-specified adjustment sets |
| `Table7_mimiciv_regression.csv` | MIMIC-IV stage-mortality odds ratios |
| `Table8_within_hospital.csv` | MIMIC-III adult versus neonatal units |
| `TableS1_diagnosis.csv` | Primary discharge diagnoses by AKI status |

`make_tables.py` regenerates all except Table 7 and Table 8, which are produced
on the restricted side. `run_all.py` byte-compares the regenerated files against
these copies.

---

## Naming caveat

The file names inside `tables/` follow the internal analysis numbering, which is
**not** the numbering used in the manuscript. The mapping is given above; the
manuscript's Table 1 is `Table2_testing_intensity.csv` and its Table 2 is
`Table4_regression_strata.csv`.
