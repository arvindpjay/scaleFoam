#!/usr/bin/env python3
"""
Run the water precursor and write the composition table the case generator
reads.

    python3 reader_db.py        # once, to build the standalone-reader database
    python3 run_precursor.py    # writes precursor.out and compositions.csv

The three constructions are described in
the rebuilt-anchor specification section 2.  Totals reach the
transported fields in mol/m3 of solution through the precursor's own reported
solution volume, so the conversion carries no assumed density.
"""

import os
import pathlib
import sys

from phreeqpython.viphreeqc import VIPhreeqc

HERE = pathlib.Path(os.path.dirname(os.path.abspath(__file__)))
DB = HERE / "phreeqc_reader.dat"
INP = HERE / "water_precursor.pqi"

# Selected-output row order of water_precursor.pqi.
ROWS = [
    ("closed", "a: recipe closed to air, pH by charge balance (level 2's water)"),
    ("alk_form", "b, before: recipe in alkalinity form, no gas equilibration"),
    ("openair", "b: alkalinity held, equilibrated with CO2(g) at 10^-3.5 atm"),
    ("ph816", "c: pH held at the 2015 calculated 8.16, carbonate by charge balance"),
    ("base", "base: measured pH 8.10 held, carbonate by charge balance"),
]

# Totals written into the transported fields, and their PHREEQC names.
SPECIES = [("C_Ca", "Ca(mol/kgw)"), ("C_C4", "C(4)(mol/kgw)"),
           ("C_Na", "Na(mol/kgw)"), ("C_Cl", "Cl(mol/kgw)")]


def main():
    if not DB.exists():
        sys.exit(f"reader database missing: {DB}\nrun reader_db.py first")
    ip = VIPhreeqc()
    ip.create_iphreeqc()
    ip.load_database(DB)
    err = ip.get_error_string()
    if err:
        sys.exit("database load failed:\n" + err)
    ip.run_string(INP.read_text())
    err = ip.get_error_string()
    if err:
        sys.exit("precursor run failed:\n" + err)

    arr = ip.get_selected_output_array()
    hdr = list(arr[0])
    rows = [dict(zip(hdr, r)) for r in arr[1:]]
    if len(rows) != len(ROWS):
        sys.exit(f"expected {len(ROWS)} selected-output rows, read {len(rows)}")

    lines = []
    for (key, label), r in zip(ROWS, rows):
        lines.append("=" * 72)
        lines.append(f"{key}   {label}")
        for h in hdr:
            lines.append(f"   {h:26s} {r[h]}")
    out = "\n".join(lines) + "\n"
    (HERE / "precursor.out").write_text(out)
    print(out)

    with open(HERE / "compositions.csv", "w") as fh:
        fh.write("key,description,pH,total_C4_mmol_kgw,SI_calcite,Omega,"
                 "soln_vol_L_per_kgw,charge_err_pct,"
                 + ",".join(f"{n}_mol_m3" for n, _ in SPECIES) + "\n")
        for (key, label), r in zip(ROWS, rows):
            v = r["SolnVol_L"]
            fh.write(f"{key},\"{label}\",{r['pH']:.4f},"
                     f"{r['C(4)(mol/kgw)']*1e3:.5f},{r['si_Calcite']:.4f},"
                     f"{r['Omega_calcite']:.4f},{v:.6f},"
                     f"{r['ChargeErr_pct']:.4e},"
                     + ",".join(f"{r[c]*1e3/v:.6f}" for _, c in SPECIES) + "\n")
    print(f"wrote {HERE/'precursor.out'} and {HERE/'compositions.csv'}")


if __name__ == "__main__":
    main()
