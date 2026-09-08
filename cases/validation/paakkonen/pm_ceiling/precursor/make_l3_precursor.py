#!/usr/bin/env python3
"""
The fully developed inlet profile for the ceiling ladder's level-3 mesh leg.

The anchor's production case is handed a fully developed momentum field at
x = 0, written cell by cell on the production wall-normal distribution
(REBUILT-ANCHOR-SPEC section 1.2).  A leg that refines that distribution
therefore needs its own precursor, because the profile transfers cell for cell
and no interpolation is allowed to enter.

This script drives ../../pm_anchor/precursor/make_precursors.py with one extra
configuration, the mesh study's level 3 wall-normal distribution, and writes the
case into this directory so that track M0's own precursors are left alone.

    python3 make_l3_precursor.py
    (then) cd oneside_l3_v200 && ./Allrun && python3 ../extract.py oneside_l3_v200
"""

import importlib.util
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ANCHOR_PREC = os.path.abspath(
    os.path.join(HERE, "..", "..", "pm_anchor", "precursor"))

_spec = importlib.util.spec_from_file_location(
    "make_precursors", os.path.join(ANCHOR_PREC, "make_precursors.py"))
mkp = importlib.util.module_from_spec(_spec)
sys.modules["make_precursors"] = mkp
_spec.loader.exec_module(mkp)

mkp.HERE = HERE
mkp.CONFIGS["oneside_l3"] = (
    0.019, ((0.35, 60, 50.0), (0.30, 40, 1.0), (0.35, 60, 0.02)), "wall")

if __name__ == "__main__":
    name, ny, k, om = mkp.write_case("oneside_l3", 0.20)
    print(f"{name}: Ny = {ny}, k = {k:.6e}, omega = {om:.3f}")
