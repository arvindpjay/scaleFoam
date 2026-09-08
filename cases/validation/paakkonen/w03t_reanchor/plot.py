#!/usr/bin/env python3
"""
w03t_reanchor plot.py

Plots the plate-averaged CaCO3 deposition rate history of the re-anchoring
run (ADR-073 Decision 4: Ea 54 kJ/mol, Strang splitting at chemistryInterval
1, four-term Plummer and Busenberg Calcite line, A_r unchanged at 1.366).

Reuses stitched_rate.py's own segment-stitching (imported, not
reimplemented) rather than reading postProcessing/ directly: the run
restarted three times and calciteMoles resets at every restart
(IOobject::NO_READ, see README Discussion), so a naive read of the raw
postProcessing/**/*.dat files (what post_matched_window.py does, valid
only within one uninterrupted execution) would plot a curve with three
spurious drops. The anchor's own window-average numbers are drawn as
reference lines only -- no anchor time series is available on disk to
overlay (see w03t_matched_window/README.md, Provenance).

Usage:
    python3 plot.py

Saves w03t_reanchor.png and .pdf beside this script.
"""

import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import stitched_rate as sr

CASE_DIR = os.path.dirname(os.path.abspath(__file__))

# Anchor reference values, all CaCO3 mass basis, from
# cases/validation/paakkonen/w03t_matched_window/README.md (Ea 48 kJ/mol,
# SNIA, chemistryInterval 10, three-term Calcite line -- the pre-ADR-073
# settings this run corrects).
ANCHOR_REF = {
    "anchor, Fig.7 Re=6000 window (1.39 h)": 0.4266e-6,
    "anchor, 2015 worked-example window (4.98 h)": 0.4250e-6,
}
CORRECTED_TARGET = 1.3468e-6  # ADR-067 Decision 1, CaCO3 basis, 42.9 um/day precise


def main():
    area = sr.find_area()
    segs = sr.find_segments()
    t0 = segs[0][1][0][0]
    stitched = list(segs[0][1])
    established_rate = sr.segment_rate(segs[0][1])[0]
    for seg_idx in range(1, len(segs)):
        prev_last_t, prev_last_v = stitched[-1]
        seg_start, rows = segs[seg_idx]
        rate, _, _ = sr.segment_rate(rows)
        if rate is not None:
            established_rate = rate
        gap_s = rows[0][0] - prev_last_t
        offset = (prev_last_v + established_rate * gap_s) - rows[0][1]
        stitched.extend((t, v + offset) for t, v in rows)
    stitched.sort()

    ts = [t for t, _ in stitched]
    areal = [v * sr.M_CACO3 / area for _, v in stitched]
    rate_avg = [(a / (t - t0)) if t > t0 else float("nan")
                for t, a in zip(ts, areal)]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.0, 4.3))

    ax1.plot(ts, [a * 1e6 for a in areal], "s-", color="#1B7837", ms=3,
             label="w03t_reanchor (this case, stitched)")
    ax1.set_xlabel("t (s)")
    ax1.set_ylabel(r"areal deposit (mg/m$^2$)")
    ax1.set_title("(a) cumulative CaCO$_3$ deposit (stitched)", fontsize=9,
                  loc="left")
    ax1.legend(fontsize=7.5)
    ax1.grid(alpha=0.25, lw=0.5)

    ax2.plot(ts[1:], [r * 1e6 for r in rate_avg[1:]], "s-", color="#1B7837",
              ms=3, label="w03t_reanchor (this case, stitched)")
    colors = ["#C0392B", "#8E44AD"]
    for (label, val), col in zip(ANCHOR_REF.items(), colors):
        ax2.axhline(val * 1e6, color=col, ls="--", lw=1.1, label=label)
    ax2.axhline(CORRECTED_TARGET * 1e6, color="#2C3E50", ls=":", lw=1.3,
                label="42.9 um/day target (ADR-067, not fitted to)")
    ax2.set_yscale("log")
    ax2.set_xlabel("t (s)")
    ax2.set_ylabel(r"plate-averaged rate, $10^{-6}$ kg/m$^2$s (log scale)")
    ax2.set_title(f"(b) rate vs time, final = {rate_avg[-1]*1e6:.4f}e-6 kg/m2s",
                  fontsize=9, loc="left")
    ax2.legend(fontsize=6.5, loc="best")
    ax2.grid(alpha=0.25, lw=0.5, which="both")

    fig.suptitle("w03t_reanchor: Ea=54 kJ/mol, Strang/interval-1, four-term "
                 "Ksp (ADR-073 Decision 4), stitched across 3 restarts",
                 fontsize=9.5, y=1.03)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        out = os.path.join(CASE_DIR, f"w03t_reanchor.{ext}")
        fig.savefig(out, dpi=150, bbox_inches="tight")
        print(f"wrote: {out}")


if __name__ == "__main__":
    main()
