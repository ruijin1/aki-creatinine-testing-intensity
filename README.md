# Supplementary Data 1 — derived datasets and analysis code

**Manuscript:** Creatinine testing intensity and the measured incidence of acute
kidney injury in 156,884 critically ill adults and children
**Target journal:** Scientific Reports
**Authors:** Rui Jin, Xingyu Zhang, Shouhong Yang, Lu Xu, Yan Gao
**Corresponding authors:** Rui Jin and Yan Gao, Department of Neonatal Medical Center,
Lianyungang Maternal and Child Health Hospital, Lianyungang, China
(R.J. ORCID 0009-0001-1803-3420)

This archive contains every derived dataset and every analysis script needed to
reproduce the numbers, tables and figures in the manuscript. The three source
databases (PIC, MIMIC-III, MIMIC-IV) are **not** redistributed: they remain under
their respective data-use agreements and must be obtained by the reader.

---

## Quick start

```bash
pip install -r requirements.txt
python code/run_all.py
```

`run_all.py` prints a pass/fail summary and exits non-zero if anything fails.
On the shipped data it should end with:

```
total checks: 121   failures: 0
RESULT: all checks passed.
```

Runtime is about one minute on a laptop. Nothing outside this folder is read or
written; regenerated files land in `output/`.

---

## Layout

```
.
├── data/          derived datasets (see DATA_DICTIONARY.md)
├── tables/        the eight summary tables, exactly as published
├── code/
│   ├── run_all.py                  one-command reproduction
│   ├── common.py                   path resolution shared by all scripts
│   ├── verify_numbers.py           121 assertions tying text to data
│   ├── make_tables.py              rebuilds Tables 1-5 and S1
│   ├── derived_analyses.py         organ support, severity, urine output, dose-response
│   ├── sensitivity_analyses.py     AUC, standardisation (Figure 5), meta-analysis, E-values
│   ├── export_mimiciv_stays.sql    how mimiciv_derived_stays.csv was derived
│   └── restricted/                 needs MIMIC-III / urine-output extracts; see docs
├── docs/
│   ├── STROBE_checklist.md
│   └── restricted_analyses.md      what cannot be reproduced here, and why
├── output/        created on first run
├── DATA_DICTIONARY.md
└── requirements.txt
```

---

## What is reproduced, and how exactly

| Manuscript element | Script | Status |
|---|---|---|
| All headline numbers (121 assertions) | `verify_numbers.py` | exact |
| Tables 1, 2, 3, 4, 5, S1 | `make_tables.py` | byte-identical to `tables/` |
| Table 7, Table 8 (MIMIC) | — | shipped as CSV; derived on the restricted side |
| Organ-support strata (OR 1.95 / 1.68 / 1.55) | `derived_analyses.py` | exact |
| Urine-output under-diagnosis (49.0%) | `derived_analyses.py` | exact |
| Figure 5 and its standardised values | `sensitivity_analyses.py` | exact, figure regenerated |
| Slope meta-analysis (4.17 pp, I² 53%) | `sensitivity_analyses.py` | exact |
| E-values (5.97 / 8.85 / 4.11 / 6.05) | `sensitivity_analyses.py` | exact |
| 24-hour landmark analysis | — | needs timestamped labs; see docs |
| Haemoglobin comparator (Table S10) | — | needs haemoglobin counts; see docs |
| Same-patient NICU pairs | `code/restricted/` | needs MIMIC-III; see docs |

---

## A note on the two MIMIC-IV extracts

The archive ships two MIMIC-IV extracts, and **they do not count creatinine over
the same window**. This is the single easiest way to reproduce the wrong number.

| File | Creatinine counted over | n | Use for |
|---|---|---|---|
| `mimiciv_testing_intensity.csv` | the **hospital admission** | 94,458 | Table 3, Figure 2, Table S4 |
| `mimiciv_derived_stays.csv` | the **ICU stay** | 94,458 | full KDIGO, organ support, Table S4b |

The same stay can therefore fall in different strata in the two files — for
example 3,909 stays have a single creatinine over the admission, but 16,084 have
a single creatinine over the ICU stay. Row-by-row comparison between the two is
meaningless. `common.py` documents this at the point where each file is opened.

---

## Licences

- **Data** (`data/`, `tables/`): CC BY 4.0
- **Code** (`code/`): MIT

Both are derived, de-identified research artefacts. They contain no direct
identifiers; MIMIC dates are already shifted by the source database.

---

## Citation

If you use these files, please cite the manuscript above and the archive DOI
(to be inserted on publication). Please also cite the source databases:

- PIC: Zeng X, et al. *Sci Data.* 2020;7:48.
- MIMIC-IV: Johnson AEW, et al. *Sci Data.* 2023;10:1.
- MIMIC-III: Johnson AE, et al. *Sci Data.* 2016;3:160035.

---

## Contact

Rui Jin — 449378708@njmu.edu.cn — ORCID 0009-0001-1803-3420
Yan Gao — yanggao11@163.com
