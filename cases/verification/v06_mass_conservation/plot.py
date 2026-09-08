#!/usr/bin/env python3
"""Post-processing for V-06 mass conservation verification.
Verifies that concentrations remain unchanged after PhreeqcRM round-trip,
and plots the per-species deviation from the initial value vs time."""

import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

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

fig, ax = plt.subplots(figsize=(6, 4))
t = data['time']
for sp in species:
    vals = data[sp]
    dev = np.abs(vals - vals[0])
    dev = np.where(dev == 0, 1e-16, dev)  # avoid log(0) on a perfectly flat series
    ax.semilogy(t, dev, marker='o', label=sp)
ax.axhline(1e-12, color='k', linestyle='--', linewidth=1, label='1e-12 mol criterion')
ax.set_xlabel('time (s)')
ax.set_ylabel('|deviation from t=1 s value| (mol)')
ax.set_title('V-06: species mass deviation after PhreeqcRM round-trip')
ax.legend(fontsize=8)
fig.tight_layout()
outbase = os.path.join(casedir, 'v06_mass_conservation')
fig.savefig(outbase + '.png', dpi=150)
fig.savefig(outbase + '.pdf')
print(f"\nWrote {outbase}.png and .pdf")
