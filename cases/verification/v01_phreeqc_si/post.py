#!/usr/bin/env python3
"""V-01 post-processing: residual of the database's four-term calcite
expression against Plummer and Busenberg (1982) Table 14 primary data,
50-90 C (programme row B-05 re-verification).

Reads the Table 14 CSV vendored under
cases/sensitivity/s09_database_validation/data/ (S-09's own copy of the
literature table; not duplicated here) and reports RMS residual in log
units over the 50-90 C band that V-01's README states.

Usage: python3 post.py
"""

import csv
from pathlib import Path

import numpy as np

CASE_DIR = Path(__file__).parent
TABLE14_CSV = (CASE_DIR / ".." / ".." / "sensitivity" / "s09_database_validation"
               / "data" / "plummer_busenberg_1982_table14.csv").resolve()


def pb82_four_term(T_C):
    """Database's calcite -analytic line, chemistry/phreeqc.dat:970,
    adopted 2026-09-02 (programme row B-05). Plummer and Busenberg (1982)
    Table 15 regression."""
    T_K = np.asarray(T_C, dtype=float) + 273.15
    return (-171.9065 - 0.077993 * T_K + 2839.319 / T_K
            + 71.595 * np.log10(T_K))


def load_table14(path=TABLE14_CSV):
    rows = []
    with open(path, newline="") as fh:
        for row in csv.DictReader(l for l in fh if not l.startswith("#")):
            rows.append((float(row["T_degC"]), float(row["log_Kc_exp"]),
                         float(row["std_dev"])))
    return rows


def main():
    table14 = load_table14()
    band = [(t, e, s) for t, e, s in table14 if 50.0 <= t <= 90.0]
    temps = np.array([t for t, e, s in band])
    exp = np.array([e for t, e, s in band])
    std = np.array([s for t, e, s in band])

    fit = pb82_four_term(temps)
    resid = exp - fit
    rms = float(np.sqrt(np.mean(resid ** 2)))
    mean_bias = float(np.mean(resid))
    max_abs = float(np.max(np.abs(resid)))
    mean_chi = float(np.mean(np.abs(resid / std)))

    print(f"V-01 database expression vs Plummer and Busenberg (1982) Table 14")
    print(f"n = {len(band)} points, {temps.min():.1f}-{temps.max():.1f} C")
    print(f"RMS residual        : {rms:.4f} log units")
    print(f"mean bias           : {mean_bias:+.4f} log units")
    print(f"max |residual|      : {max_abs:.4f} log units")
    print(f"mean |resid/std_dev|: {mean_chi:.2f}")

    out_csv = CASE_DIR / "v01_pb82_residual.csv"
    with open(out_csv, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["T_degC", "log_Kc_exp", "std_dev", "log_Kc_database_fit",
                    "residual"])
        for t, e, s, f, r in zip(temps, exp, std, fit, resid):
            w.writerow([t, e, s, f, r])
    print(f"\nwrote: {out_csv}")
    print(f"RMS={rms:.4f}")


if __name__ == "__main__":
    main()
