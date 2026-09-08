#!/usr/bin/env python3
"""
w03t_reanchor_c plot.py

Plots the plate-averaged CaCO3 deposition rate history of this run
(w03t_reanchor plus transported excess H/O in place of the ADR-018 reset,
programme row B-06) against w03t_reanchor's own reported rate at the same
matched windows. w03t_reanchor's numbers are read from its own README
(hardcoded below with the source stated), not fabricated as a time series:
its own case folder documents why no full anchor-family time series is
carried between cases without its run.

Method matches post_matched_window.py: areal deposit [kg/m2] =
volIntegrate(calciteMoles) * M_CaCO3 / A_wall; rate = areal / (t - t0).

Usage:
    python3 plot.py

Saves w03t_reanchor_c.png and .pdf beside this script.
"""

import glob
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

M_CACO3 = 0.1000869  # kg/mol
RHO_CALCITE = 2710.0  # kg/m3, scaleFoam's dense-calcite convention
DAY = 86400.0
CASE_DIR = os.path.dirname(os.path.abspath(__file__))

# w03t_reanchor reference values, CaCO3 mass basis, from
# cases/validation/paakkonen/w03t_reanchor/README.md Results (this case's
# sibling, same water chemistry/mesh/splitting/database, no transported
# H/O). Filled in once w03t_reanchor's production run completes; update
# both this dict and the source comment together, never one without the
# other.
REANCHOR_REF = {
    "w03t_reanchor (with the reset), 1.39 h window": 5.6058e-9,
    "w03t_reanchor (with the reset), 4.98 h window": 3.0747e-9,
}
CORRECTED_TARGET = 1.35e-6  # ADR-067 Decision 1, CaCO3 basis, 43 um/day equiv.


def read_series(path):
    out = []
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.split()
            try:
                out.append((float(parts[0]), float(parts[-1])))
            except (ValueError, IndexError):
                continue
    return out


def find_dat(fo_name):
    pat = os.path.join(CASE_DIR, "postProcessing", "**", fo_name, "*", "*.dat")
    files = sorted(glob.glob(pat, recursive=True))
    if not files:
        sys.exit(f"ERROR: no output for functionObject '{fo_name}'. "
                  f"Did the run complete? Looked in {pat}")
    return files


def wall_area():
    for f in find_dat("wallArea"):
        with open(f) as fh:
            for line in fh:
                if "Area" in line or "area" in line:
                    try:
                        return float(line.split()[-1])
                    except ValueError:
                        pass
    return 2.15e-4


def main():
    area = wall_area()
    print(f"Wall area: {area:.4e} m2")

    series = []
    for f in find_dat("calciteIntegral"):
        series.extend(read_series(f))
    series = sorted(set(series))
    if len(series) < 2:
        sys.exit("ERROR: fewer than two calciteIntegral samples.")

    t0 = series[0][0]
    ts = [t for t, _ in series]
    areal = [(m * M_CACO3 / area) for _, m in series]
    rate_avg = [(a / (t - t0)) if t > t0 else float("nan")
                for t, a in zip(ts, areal)]

    final_rate = rate_avg[-1]
    print(f"Samples: {len(series)}  ({ts[0]:.0f} to {ts[-1]:.0f} s)")
    print(f"Final plate-averaged rate: {final_rate:.4e} kg/m2s "
          f"= {final_rate * DAY / RHO_CALCITE * 1e6:.2f} um/day")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.0, 4.3))

    ax1.plot(ts, [a * 1e6 for a in areal], "s-", color="#1B7837", ms=3,
             label="w03t_reanchor_c (this case)")
    ax1.set_xlabel("t (s)")
    ax1.set_ylabel(r"areal deposit (mg/m$^2$)")
    ax1.set_title("(a) cumulative CaCO$_3$ deposit", fontsize=9, loc="left")
    ax1.legend(fontsize=7.5)
    ax1.grid(alpha=0.25, lw=0.5)

    ax2.plot(ts[1:], [r * 1e6 for r in rate_avg[1:]], "s-", color="#1B7837",
              ms=3, label="w03t_reanchor_c (this case)")
    colors = ["#C0392B", "#8E44AD"]
    for (label, val), c in zip(REANCHOR_REF.items(), colors):
        ax2.axhline(val * 1e6, color=c, ls="--", lw=1.1, label=label)
    ax2.axhline(CORRECTED_TARGET * 1e6, color="#2C3E50", ls=":", lw=1.3,
                label="corrected Paakkonen target (ADR-067)")
    ax2.set_xlabel("t (s)")
    ax2.set_ylabel(r"plate-averaged rate, $10^{-6}$ kg/m$^2$s")
    ax2.set_title(f"(b) rate vs time, final = {final_rate*1e6:.4f}e-6 kg/m2s",
                  fontsize=9, loc="left")
    ax2.legend(fontsize=6.8, loc="best")
    ax2.grid(alpha=0.25, lw=0.5)

    fig.suptitle("w03t_reanchor_c: transported excess H/O in place of the "
                 "ADR-018 reset (B-06)", fontsize=9.5, y=1.03)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        out = os.path.join(CASE_DIR, f"w03t_reanchor_c.{ext}")
        fig.savefig(out, dpi=150, bbox_inches="tight")
        print(f"wrote: {out}")


if __name__ == "__main__":
    main()
