#!/usr/bin/env python3
"""Post-processing for V-06 mass conservation verification.
Verifies that concentrations remain unchanged after PhreeqcRM round-trip."""

import os
import numpy as np

casedir = os.path.dirname(os.path.abspath(__file__))

# Read conservation log
data = np.genfromtxt(os.path.join(casedir, 'conservationCheck_fluid.dat'),
                     skip_header=1, names=['time', 'Ca', 'C4', 'Na', 'Cl'])

print("V-06 Mass Conservation Verification")
print("=" * 50)

species = ['Ca', 'C4', 'Na', 'Cl']
all_pass = True

for sp in species:
    vals = data[sp]
    initial = vals[0]
    max_dev = np.max(np.abs(vals - initial))
    rel_dev = max_dev / initial if initial > 0 else 0.0

    status = "PASS" if max_dev < 1e-12 else "FAIL"
    if status == "FAIL":
        all_pass = False

    print(f"  {sp:4s}: initial={initial:.10e}, max_deviation={max_dev:.2e}, "
          f"relative={rel_dev:.2e} [{status}]")

print(f"\nOverall: {'PASS' if all_pass else 'FAIL'}")
print("Criterion: max deviation < 1e-12 mol (machine precision)")
