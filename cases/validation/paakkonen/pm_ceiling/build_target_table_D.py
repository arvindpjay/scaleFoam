#!/usr/bin/env python3
"""
Batch D's target table, written in the matrix track's own format.

The matrix track found every Reynolds-6000 point of Paakkonen 2016 Fig. 5
sitting three to four times above the test section's own Fig. 8 resistance slope at
0.20 m/s and 55 kW/m2 (1.95e-6 wet), while the 0.27 m/s column and the 2012
Fig. 9 points agree with one another.  Batch D therefore lands the
anchor-fitted pre-exponential on the 0.27, 0.33 and 0.40 m/s series and never
on a 0.20 m/s point, once without the wall-shear residence-time factor (D1) and
once with it at m = 1 (D2).

The columns are the matrix track's.  Rows carrying target id D1 report the
landing without the factor in the anchor-fitted columns; rows carrying D2
report the landing with it.  The declared columns carry the declared
calibration, activation energy 54 kJ/mol and pre-exponential 1.366, with the
factor off in every row, so the two sets are read on the same basis.

    python3 build_target_table_D.py          # writes target_table_D.csv
"""
import csv
import importlib.util
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ANCHOR = os.path.abspath(os.path.join(HERE, "..", "pm_anchor"))
MATRIX = os.path.abspath(os.path.join(HERE, "..", "pm_matrix"))
WET_FACTOR = 5.48

_spec = importlib.util.spec_from_file_location(
    "mtt", os.path.join(MATRIX, "build_target_table.py"))
mtt = importlib.util.module_from_spec(_spec)
sys.modules["mtt"] = mtt
_spec.loader.exec_module(mtt)

COLS = mtt.COLS


def commit(path):
    try:
        return subprocess.check_output(
            ["git", "-C", path, "log", "-1", "--format=%h"], text=True).strip()
    except Exception:
        return "?"


def read_results(path):
    out = {}
    if not os.path.exists(path):
        return out
    with open(path) as fh:
        for r in csv.DictReader(fh):
            out[r["case"]] = r
    return out


RES = {"ceiling": read_results(os.path.join(HERE, "results.csv")),
       "anchor": read_results(os.path.join(ANCHOR, "results.csv")),
       "matrix": read_results(os.path.join(MATRIX, "results.csv"))}
COMMIT = {"ceiling": commit(HERE), "anchor": commit(ANCHOR),
          "matrix": commit(MATRIX)}


def wet(fam, case):
    r = RES[fam].get(case)
    if not r or r.get("status") != "ok" or not r.get("rate"):
        return None
    return float(r["rate"]) * WET_FACTOR * 1e6


# target, condition, measured, bound, (declared family, case),
# (D1 family, case), (D2 family, case), source
ROWS = [
    ("D1/D2 series", "0.27 m/s, 49.3 kW/m2 (test section label 8000)", 0.90, 0.30,
     ("anchor", "d54_v027"), ("ceiling", "d1_v027"), ("ceiling", "d2_v027"),
     "Paakkonen 2016 Fig. 5, 50 kW/m2 panel"),
    ("D1/D2 series", "0.33 m/s, 49.3 kW/m2 (test section label 10000)", 0.65, 0.35,
     ("anchor", "d54_v033"), ("ceiling", "d1_v033"), ("ceiling", "d2_v033"),
     "Paakkonen 2016 Fig. 5, 50 kW/m2 panel"),
    ("D1/D2 series", "0.40 m/s, 49.3 kW/m2 (test section label 12000)", 0.40, 0.20,
     ("anchor", "d54_v040"), ("ceiling", "d1_v040"), ("ceiling", "d2_v040"),
     "Paakkonen 2016 Fig. 5, 50 kW/m2 panel"),
    ("D3 worked example",
     "0.27 m/s (worked example 0.267), 57.6 kW/m2", 5.60, 1.00,
     ("matrix", "d54_v027_q576"), ("ceiling", "d3_d1_v027_q576"),
     ("ceiling", "d3_d2_v027_q576"),
     "Paakkonen 2015 sec 4.1.2; 2012 Fig. 6/Table 1"),
    ("D3 worked example replicate",
     "0.27 m/s (worked example 0.267), 57.6 kW/m2, replicate", 3.20, None,
     ("matrix", "d54_v027_q576"), ("ceiling", "d3_d1_v027_q576"),
     ("ceiling", "d3_d2_v027_q576"),
     "Paakkonen 2012 Fig. 6, the second run at the same condition"),
    ("D3 flux", "0.27 m/s, 59.2 kW/m2 (test section label 8000)", 2.90, 0.60,
     ("ceiling", "d3_d54_v027_q592"), ("ceiling", "d3_d1_v027_q592"),
     ("ceiling", "d3_d2_v027_q592"),
     "Paakkonen 2016 Fig. 5, 59.2 kW/m2 panel, Reynolds-8000 point"),
    ("D3 flux", "0.27 m/s, 52.5 kW/m2 (test section label 8000, upper point)",
     1.80, 0.90,
     ("ceiling", "d3_d54_v027_q525"), ("ceiling", "d3_d1_v027_q525"),
     ("ceiling", "d3_d2_v027_q525"),
     "Paakkonen 2016 Fig. 5, 52.5 kW/m2 panel"),
    ("D3 flux", "0.27 m/s, 52.5 kW/m2 (test section label 8000, lower point)",
     0.95, 0.30,
     ("ceiling", "d3_d54_v027_q525"), ("ceiling", "d3_d1_v027_q525"),
     ("ceiling", "d3_d2_v027_q525"),
     "Paakkonen 2016 Fig. 5, 52.5 kW/m2 panel"),
]


def row(tid, cond, meas, bound, dec, af, label, src):
    fam_d, case_d = dec
    fam_a, case_a = af
    rd, ra = wet(fam_d, case_d), wet(fam_a, case_a)
    if bound is None:
        lo = hi = None
    else:
        lo, hi = meas - bound, meas + bound
    return dict(
        target=tid, condition=f"{cond} [{label}]",
        measured_wet_e6=f"{meas:.4f}",
        bound_e6=(f"{bound:.2f}" if bound is not None
                  else "n/a (replicate, no 95% bound reported)"),
        declared_case=case_d, declared_wet_e6=(f"{rd:.4f}" if rd else ""),
        declared_ratio=(f"{rd/meas:.4f}" if rd else ""),
        declared_inside=("n/a" if lo is None else
                         ("yes" if rd and lo <= rd <= hi else "no")),
        anchor_fitted_case=case_a,
        anchor_fitted_wet_e6=(f"{ra:.4f}" if ra else ""),
        anchor_fitted_ratio=(f"{ra/meas:.4f}" if ra else ""),
        anchor_fitted_inside=("n/a" if lo is None else
                              ("yes" if ra and lo <= ra <= hi else "no")),
        commit=COMMIT[fam_a], window="605-1205 s",
        basis="wet-layer 1e-6 kg/(m2 s)", source=src)


def main():
    out = []
    for tid, cond, meas, bound, dec, d1, d2, src in ROWS:
        out.append(row(tid + " (D1)", cond, meas, bound, dec, d1,
                       "anchor-fitted landed on the series, no shear factor",
                       src))
        out.append(row(tid + " (D2)", cond, meas, bound, dec, d2,
                       "anchor-fitted landed on the series, shear factor "
                       "m = 1, tau_ref 0.17416 Pa", src))
    p = os.path.join(HERE, "target_table_D.csv")
    with open(p, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLS)
        w.writeheader()
        for r in out:
            w.writerow(r)
    print(f"wrote {p}: {len(out)} rows")


if __name__ == "__main__":
    main()
