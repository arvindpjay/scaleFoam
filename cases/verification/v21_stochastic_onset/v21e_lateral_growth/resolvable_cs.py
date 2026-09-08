#!/usr/bin/env python3
"""The kernel width at which lateral growth spans about one wall cell.

The kernel width is c_s times the local deposit thickness, so on a mesh whose
wall cells are far wider than the deposit is thick the kernel is narrower than
a cell and moves nothing.  This reads the reference run's own final thickness
and its own wall spacing and returns the c_s that makes the two comparable,
which is what V-21e uses for its third run.
"""
import sys
import os

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "..", "..", "..", "tests"))
import soc_ensemble as se  # noqa: E402

run = sys.argv[1]
_t, x, d = se.wall_profile(run, "fluid", "fluid_to_solid", "scaleThickness",
                           "x", None)
dx = float(np.median(np.diff(np.sort(x))))
peak = float(d.max())
if peak <= 0:
    print("0")
    sys.exit(0)
print(f"{dx / peak:.6g}")
