# -*- coding: utf-8 -*-
"""Run every analysis that is reproducible from the released derived data.

    python code/run_all.py

Steps
-----
1. verify_numbers.py   - 121 assertions tying the manuscript's headline numbers
                         to the released datasets. This must end in "failures: 0".
2. make_tables.py      - rebuilds Tables 1, 2, 3, 4, 5 and S1, then diffs them
                         against the published copies in tables/.
3. derived_analyses.py - D1-D4 (organ-support strata, severity adjustment,
                         urine-output under-diagnosis, dose-response).
4. sensitivity_analyses.py - AUC / variance decomposition, direct standardisation
                         (the numbers behind Figure 5), random-effects slope
                         meta-analysis, E-values.

Analyses that need the restricted source databases are described in
docs/restricted_analyses.md and are deliberately not run here.

Exit code is non-zero if any step fails or if any rebuilt table differs from the
published version.
"""
import filecmp
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)

from common import OUTPUT, TABLES  # noqa: E402

PY = sys.executable


def run(script, capture=False):
    print("=" * 74)
    print(f"RUN  {script}")
    print("=" * 74)
    path = os.path.join(HERE, script)
    if capture:
        r = subprocess.run([PY, path], cwd=HERE, capture_output=True, text=True)
        sys.stdout.write(r.stdout[-4000:])
        if r.returncode != 0:
            sys.stdout.write(r.stderr[-3000:])
    else:
        r = subprocess.run([PY, path], cwd=HERE)
    print()
    return r.returncode


def diff_tables():
    names = ["Table1_baseline", "Table2_testing_intensity", "Table3_stage_outcomes",
             "Table4_regression_strata", "Table5_age_sensitivity", "TableS1_diagnosis"]
    print("=" * 74)
    print("CHECK  rebuilt tables vs published tables")
    print("=" * 74)
    bad = 0
    for n in names:
        a = os.path.join(TABLES, n + ".csv")
        b = os.path.join(OUTPUT, n + ".csv")
        if not os.path.exists(b):
            print(f"  MISSING  {n}.csv was not rebuilt")
            bad += 1
        elif filecmp.cmp(a, b, shallow=False):
            print(f"  OK       {n}.csv identical")
        else:
            print(f"  DIFFERS  {n}.csv")
            bad += 1
    print()
    return bad


def main():
    fails = 0
    fails += run("verify_numbers.py", capture=True)
    fails += run("make_tables.py", capture=True)
    fails += diff_tables()
    fails += run("derived_analyses.py", capture=True)
    fails += run("sensitivity_analyses.py", capture=True)

    print("=" * 74)
    if fails:
        print(f"RESULT: {fails} problem(s). See the output above.")
    else:
        print("RESULT: all checks passed. Regenerated tables are in output/.")
    print("=" * 74)
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
