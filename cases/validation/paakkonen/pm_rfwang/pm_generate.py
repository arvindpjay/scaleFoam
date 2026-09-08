#!/usr/bin/env python3
"""
Generate the Wang-panel fouling-resistance family.

Track M1b of the Paakkonen match programme (ADR-094).  Wang et al. (2024,
Int. J. Heat Mass Transfer 232, 125980) draw their Fig. 5 as two panels of
fouling resistance against time, over Paakkonen 2012 Fig. 8: panel (a) four
velocities at 59.2 kW/m2, panel (b) three heat fluxes at 0.27 m/s.  This
family is scaleFoam's counterpart to those panels, on the declared
calibration of ADR-065.

Every run here is `../pm_rf/rf54_v027_q576` with two things changed and
nothing else: the inlet velocity, which also selects the fully developed
inlet profile from `../pm_anchor/precursor/oneside_v<NNN>`, and the heat flux
imposed on the heater face of the solid.  Held from that case: the deposit's
own thermal resistance on the conjugate interface at the layer properties
Paakkonen 2015 section 4.1.1 measured (porosity 0.93, effective conductivity
0.97 W/(m K)), one heated wall, base water, Ea 54000 J/mol, A_r 1.366
mol/(m2 s), reaction order 2, the 19 mm channel over 2 mm of AISI 316L, the
200 mm plate, kOmegaSST with the low-Reynolds-number wall set, Sct 0.7,
chemistryDepth 114 um, Strang splitting with chemistry every flow step,
transported excess hydrogen and oxygen, temperatureDependentD, the four-term
calcite line, frozen flow after the 5 s development phase, dt 0.1 s and zero
gravity.

The construction goes through `../pm_anchor/pm_generate.py`, which is the
generator `rf54_v027_q576` itself was made with, so a leg here and a leg there
differ only in the arguments printed in its own Allrun header.

endTime is 21605 s: the 5 s development phase plus 21600 s, which is the
360 min time axis of Paakkonen 2012 Fig. 8.  The function objects sample every
50 s, so the resistance history carries 432 points over that axis.

    python3 pm_generate.py --all
    python3 pm_generate.py --only rf54_v020_q592
"""

import argparse
import importlib.util
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ANCHOR = os.path.abspath(os.path.join(HERE, "..", "pm_anchor"))

spec = importlib.util.spec_from_file_location(
    "pm_anchor_generate", os.path.join(ANCHOR, "pm_generate.py"))
pmg = importlib.util.module_from_spec(spec)
sys.modules["pm_anchor_generate"] = pmg
spec.loader.exec_module(pmg)

# --- the family ------------------------------------------------------------
# Declared calibration throughout (ADR-065): Ea 54000 J/mol from Turner and
# Smith, A_r 1.366 mol/(m2 s) fitted to the anchor.
E_A = 54000
A_R = "1.366"
ENDTIME = 21605.0          # 5 s development + 360 min, the Fig. 8 time axis
Q_A = 59200.0              # panel (a) heat flux, W/m2

FAMILY = [
    # name,              velocity, flux,   panel, purpose
    ("rf54_v020_q592", 0.20, Q_A,     "a",
     "Panel a: 0.20 m/s at 59.2 kW/m2."),
    ("rf54_v027_q592", 0.27, Q_A,     "a and b",
     "Panels a and b: 0.27 m/s at 59.2 kW/m2, the shared leg."),
    ("rf54_v033_q592", 0.33, Q_A,     "a",
     "Panel a: 0.33 m/s at 59.2 kW/m2."),
    ("rf54_v040_q592", 0.40, Q_A,     "a",
     "Panel a: 0.40 m/s at 59.2 kW/m2."),
    ("rf54_v027_q530", 0.27, 53000.0, "b",
     "Panel b: 0.27 m/s at 53 kW/m2."),
    ("rf54_v027_q620", 0.27, 62000.0, "b",
     "Panel b: 0.27 m/s at 62 kW/m2."),
]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--only", nargs="*", default=None)
    args = ap.parse_args()

    want = set(args.only) if args.only else None
    if not args.all and want is None:
        sys.exit("give --all or --only <name> ...")

    rows = []
    for (name, velocity, flux, panel, purpose) in FAMILY:
        if want is not None and name not in want:
            continue
        rows.append((panel, flux, pmg.make_run(
            name, velocity, E_A, A_R, "oneside", "base", "on",
            flux=flux, endtime=ENDTIME, threads=4,
            purpose=f"{purpose}  Wang 2024 Fig. 5{panel}, over Paakkonen "
                    f"2012 Fig. 8{panel}.",
            feedback=True, outdir=HERE)))

    if not rows:
        sys.exit("no run matched")

    print(f"{'run':16s} {'panel':>7s} {'U':>6s} {'q [W/m2]':>9s} {'Ea':>7s} "
          f"{'A_r':>7s} {'Ny':>4s} {'dy1 [um]':>9s} {'a_v [1/m]':>11s} "
          f"{'endTime':>9s}")
    for (panel, flux, r) in rows:
        print(f"{r['name']:16s} {panel:>7s} {r['velocity']:6.3f} "
              f"{flux:9.0f} {r['e_a']:7d} {r['a_r']:>7s} {r['ny']:4d} "
              f"{r['dy1']*1e6:9.4f} {r['a_v']:11.1f} {r['endtime']:9.1f}")


if __name__ == "__main__":
    main()
