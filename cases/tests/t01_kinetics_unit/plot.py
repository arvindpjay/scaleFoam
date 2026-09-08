#!/usr/bin/env python3
"""T-01: plot calcite precipitation vs time at each of the 4 test
temperatures, from t01_results.csv (written by ./t01_kinetics_batch)."""
import csv
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

casedir = os.path.dirname(os.path.abspath(__file__))
rows = []
with open(os.path.join(casedir, "t01_results.csv")) as f:
    for row in csv.DictReader(f):
        rows.append({k: float(v) for k, v in row.items()})

temps = sorted(set(r["T_C"] for r in rows))
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 4))
for T in temps:
    series = sorted([r for r in rows if r["T_C"] == T], key=lambda r: r["step"])
    steps = [r["step"] for r in series]
    calcite = [r["Calcite_mol"] for r in series]
    si = [r["SI_Calcite"] for r in series]
    ax1.plot(steps, calcite, marker="o", label=f"{T:.0f} C")
    ax2.plot(steps, si, marker="o", label=f"{T:.0f} C")

ax1.set_xlabel("step (600 s each)")
ax1.set_ylabel("calcite (mol)")
ax1.set_title("Calcite growth")
ax1.legend(fontsize=8)

ax2.set_xlabel("step (600 s each)")
ax2.set_ylabel("$SI_{calcite}$")
ax2.set_title("Saturation index")
ax2.legend(fontsize=8)

fig.suptitle("T-01: PhreeqcRM KINETICS unit test")
fig.tight_layout()
outbase = os.path.join(casedir, "t01_kinetics_unit")
fig.savefig(outbase + ".png", dpi=150)
fig.savefig(outbase + ".pdf")
print(f"Wrote {outbase}.png and .pdf")
