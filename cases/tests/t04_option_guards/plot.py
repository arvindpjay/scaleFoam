#!/usr/bin/env python3
"""T-04 option guards: pass/fail summary.

Reads results.csv (written by Allrun, one row per guard: guard, expect,
exit_code, verdict) and draws a summary bar, one bar per guard, coloured by
verdict.  This is a procedural check, not a physical measurement, so the
figure records outcomes (did the guard fire the way its spec says it must),
not a quantity with units.
"""
import csv
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
CSV_PATH = os.path.join(HERE, "results.csv")

LABELS = {
    "g1_fouling_kernseaton": "G1: foulingAcceleration\n+ kernSeatonKr > 0\n(must abort)",
    "g2_kappascale_disagree": "G2: three kappaScale\nreadings disagree\n(must warn)",
    "g3_kineticsregion": "G3: kineticsRegion\nset\n(must abort)",
    "g4_chemthreshold": "G4: chemThreshold\nset\n(must warn)",
}
ORDER = [
    "g1_fouling_kernseaton",
    "g2_kappascale_disagree",
    "g3_kineticsregion",
    "g4_chemthreshold",
]


def load_results(path):
    rows = {}
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh):
            rows[row["guard"]] = row
    return rows


def main():
    if not os.path.exists(CSV_PATH):
        raise SystemExit(
            f"{CSV_PATH} not found -- run ./Allrun first"
        )

    rows = load_results(CSV_PATH)

    labels = [LABELS[g] for g in ORDER]
    verdicts = [rows[g]["verdict"] for g in ORDER]
    colors = ["#2a7d3f" if v == "PASS" else "#b23a3a" for v in verdicts]

    fig, ax = plt.subplots(figsize=(8.5, 4.2))
    xpos = range(len(ORDER))
    ax.bar(xpos, [1] * len(ORDER), color=colors, width=0.6)
    ax.set_xticks(list(xpos))
    ax.set_xticklabels(labels, fontsize=8)
    ax.set_yticks([])
    ax.set_ylim(0, 1.3)

    for x, v, g in zip(xpos, verdicts, ORDER):
        ax.text(
            x, 1.05, v, ha="center", va="bottom",
            fontsize=11, fontweight="bold",
            color="#2a7d3f" if v == "PASS" else "#b23a3a",
        )
        ax.text(
            x, 0.5, f"exit {rows[g]['exit_code']}", ha="center", va="center",
            fontsize=9, color="white",
        )

    ax.set_title("T-04: option-guard acceptance (SOW row A-29)")
    for spine in ("top", "right", "left"):
        ax.spines[spine].set_visible(False)

    fig.tight_layout()
    out_base = os.path.join(HERE, "t04_option_guards")
    fig.savefig(out_base + ".png", dpi=150)
    fig.savefig(out_base + ".pdf")
    print(f"Wrote {out_base}.png and .pdf")


if __name__ == "__main__":
    main()
