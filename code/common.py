# -*- coding: utf-8 -*-
"""Shared paths and helpers for the Supplementary Data 1 package.

Every script in this package resolves its inputs relative to the package root,
so the package can be unpacked anywhere and run without editing paths.

Layout
------
<package root>/
    data/      derived per-admission / per-stay datasets
    tables/    the published summary tables (CSV)
    code/      analysis scripts (this file lives here)
    output/    created on first run; all regenerated artefacts land here
    docs/      STROBE checklist
"""
import os

# code/ -> package root
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

DATA = os.path.join(ROOT, "data")
TABLES = os.path.join(ROOT, "tables")
OUTPUT = os.path.join(ROOT, "output")
FIGURES = os.path.join(OUTPUT, "figures")

os.makedirs(OUTPUT, exist_ok=True)
os.makedirs(FIGURES, exist_ok=True)

# ---------------------------------------------------------------- datasets
# Paediatric cohort, one row per hospital admission (n = 13,449, of which
# 12,279 have at least one creatinine and aki_stage >= 0).
PIC = os.path.join(DATA, "pic_derived_admissions.csv")

# MIMIC-IV, one row per ICU stay (n = 94,458). Creatinine is counted over the
# hospital admission; this is the extract behind Table 3 and Figure 2.
M4 = os.path.join(DATA, "mimiciv_testing_intensity.csv")

# MIMIC-IV regression extract (n = 94,458) with age, sex and mortality.
M4_REG = os.path.join(DATA, "mimiciv_derived_regression.csv")

# MIMIC-IV per-stay extract with the full KDIGO components (creatinine,
# urine output, renal replacement therapy) and organ-support flags.
# NOTE: creatinine here is counted over the ICU stay, NOT the hospital
# admission, so stratum sizes differ from M4. Do not mix the two.
M4_STAYS = os.path.join(DATA, "mimiciv_derived_stays.csv")


def band(n):
    """Testing-intensity stratum used throughout the paper."""
    if n <= 1:
        return "1"
    if n == 2:
        return "2"
    if n <= 4:
        return "3-4"
    if n <= 7:
        return "5-7"
    return ">=8"


BANDS5 = ["1", "2", "3-4", "5-7", ">=8"]
BANDS4 = ["2", "3-4", "5-7", ">=8"]
