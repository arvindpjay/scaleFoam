#!/usr/bin/env python3
"""
V-18 Q1 figure: the run-to-run spread of V-08 by field, at one and at four
PhreeqcRM threads, before and after the thread partition is frozen.
"""
import os
import itertools
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import compare as C

CASE = os.path.dirname(os.path.abspath(__file__))
WORK = os.path.join(CASE, "runs")
SETS = [("1 thread, default rebalancing", ["t1_a", "t1_b", "t1_c"], "#1565C0"),
        ("4 threads, default rebalancing", ["t4_a", "t4_b", "t4_c"], "#C62828"),
        ("4 threads, partition frozen", ["r4_a", "r4_b", "r4_c"], "#2E7D32")]
FLOOR = 1e-17          # where a byte-identical pair is drawn on a log axis


def spread(runs):
    """Largest difference per field over every pair, as a fraction of range."""
    out = {}
    for a, b in itertools.combinations(runs, 2):
        pa, pb = os.path.join(WORK, a), os.path.join(WORK, b)
        if not (os.path.isdir(pa) and os.path.isdir(pb)):
            return None
        _, _, worst = C.compare(pa, pb)
        for rel, region, field, t in worst:
            key = field
            out[key] = max(out.get(key, 0.0), rel)
    return out


sets = [(lab, spread(runs), col) for lab, runs, col in SETS]
sets = [s for s in sets if s[1] is not None]
fields = sorted({f for _, d, _ in sets for f in d})
if not fields:
    fields = ["C_Ca", "C_C4", "Omega", "SI_calcite", "pH",
              "precipitationRate", "calciteMoles", "scaleThickness"]

x = np.arange(len(fields))
w = 0.8 / len(sets)
fig, ax = plt.subplots(figsize=(11, 4.6))
for k, (lab, d, col) in enumerate(sets):
    vals = [max(d.get(f, 0.0), FLOOR) for f in fields]
    ax.bar(x + (k - (len(sets) - 1) / 2) * w, vals, w, color=col, label=lab)
ax.set_yscale("log")
ax.set_ylim(FLOOR / 3, 3e-3)
ax.set_xticks(x)
ax.set_xticklabels(fields, rotation=30, ha="right")
ax.set_ylabel("largest run-to-run difference,\nas a fraction of the field range")
ax.axhline(FLOOR, color="0.4", lw=0.8, ls=":")
ax.text(len(fields) - 0.4, FLOOR * 1.3, "byte-identical", fontsize=8,
        ha="right", color="0.4")
ax.legend(fontsize=9)
ax.grid(axis="y", alpha=0.3)
ax.set_title("V-18 Q1: reproducibility of V-08 at 15 s, three runs per set")
fig.tight_layout()
for ext in ("png", "pdf"):
    fig.savefig(os.path.join(CASE, "v18_q1_threading." + ext), dpi=150,
                bbox_inches="tight")
print("wrote v18_q1_threading.png and .pdf")
