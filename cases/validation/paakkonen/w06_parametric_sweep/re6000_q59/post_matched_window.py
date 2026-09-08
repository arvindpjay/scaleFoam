#!/usr/bin/env python3
"""
w03t_matched_window post-processing.

Produces the plate-averaged CaCO3 deposition rate on windows matched to
Paakkonen's own averaging, which is what their reported m_d actually is:
a time-average over the linear phase of a run lasting 1.39 h at Re = 6000.

Method (validated against w03t_recal_dt, which reproduces to 6%):

    areal deposit [kg/m2] = volIntegrate(calciteMoles) * M_CaCO3 / A_wall
    rate [kg/m2 s]        = d(areal)/dt

volIntegrate(calciteMoles) is a plate-wide total, so this is a SPATIAL
AVERAGE. The solver log's "scaleThickness on fluid_to_solid: [min, max]"
is a LOCAL PEAK and is not comparable to Paakkonen.

Reference values, all CaCO3 mass basis:
    Paakkonen Fig. 5, Re=6000, q=50 kW/m2, as printed   7.40e-6 kg/m2s
      ... but that is WET-LAYER accumulation (rho_f = 1104 kg/m3).
    Corrected to CaCO3 (x 0.07*2870/1104 = 0.182)       1.35e-6 kg/m2s
    Analytic diffusion ceiling h_m (C_b - C_eq)         2.502e-6 kg/m2s
    scaleFoam simulation asymptote (S-05 two-resistance) 0.800e-6 kg/m2s

See the research repository
"""

import os
import glob
import sys

M_CACO3 = 0.1000869  # kg/mol
RHO_CALCITE = 2710.0  # kg/m3, scaleFoam's dense-calcite convention
DAY = 86400.0

# Paakkonen matched windows, seconds of chemistry time (t - 5 s flow phase)
WINDOWS = {
    "Paakkonen Fig.7 Re=6000 (1.39 h)": 5004.0,
    "Paakkonen 2015 worked example (4.98 h)": 17928.0,
}

REF = {
    "Paakkonen as printed (WET layer)": 7.40e-6,
    "Paakkonen corrected to CaCO3": 1.35e-6,
    "analytic diffusion ceiling": 2.502e-6,
    "scaleFoam S-05 asymptote": 0.800e-6,
}


def read_series(path):
    """Read an OpenFOAM functionObject .dat file -> [(time, value), ...]."""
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
    """Locate a functionObject's .dat files.

    This is a multi-region case, so postProcess writes under
    postProcessing/<region>/<fo>/<time>/, not postProcessing/<fo>/<time>/.
    Search recursively rather than assuming either layout.
    """
    pat = os.path.join("postProcessing", "**", fo_name, "*", "*.dat")
    files = sorted(glob.glob(pat, recursive=True))
    if not files:
        sys.exit(f"ERROR: no output for functionObject '{fo_name}'. "
                 f"Did the run complete? Looked in {pat}")
    return files


def main():
    # --- wall area, read from the run rather than hard-coded ---
    area = None
    for f in find_dat("wallArea"):
        with open(f) as fh:
            for line in fh:
                if "Area" in line or "area" in line:
                    try:
                        area = float(line.split()[-1])
                    except ValueError:
                        pass
    if area is None:
        area = 2.15e-4
        print(f"NOTE: wall area not found in output; using {area:.3e} m2")
    print(f"Wall area              : {area:.4e} m2")

    # --- calcite time series ---
    series = []
    for f in find_dat("calciteIntegral"):
        series.extend(read_series(f))
    series = sorted(set(series))
    if len(series) < 2:
        sys.exit("ERROR: fewer than two calciteIntegral samples.")

    t0 = series[0][0]
    print(f"Samples                : {len(series)}  "
          f"({series[0][0]:.0f} to {series[-1][0]:.0f} s)")
    print()

    # --- cumulative areal deposit and windowed averages ---
    print(f"{'t [s]':>9} {'t [h]':>7} {'areal [kg/m2]':>14} "
          f"{'avg rate [e-6]':>15} {'inst rate [e-6]':>16} {'um/day':>9}")
    print("-" * 76)
    prev = None
    rows = []
    for t, moles in series:
        areal = moles * M_CACO3 / area
        dt = t - t0
        avg = areal / dt if dt > 0 else float("nan")
        inst = float("nan")
        if prev is not None and t > prev[0]:
            inst = (areal - prev[1]) / (t - prev[0])
        rows.append((t, areal, avg, inst))
        if dt > 0:
            print(f"{t:9.0f} {dt/3600:7.2f} {areal:14.4e} "
                  f"{avg*1e6:15.4f} {inst*1e6:16.4f} "
                  f"{avg*DAY/RHO_CALCITE*1e6:9.2f}")
        prev = (t, areal)

    # --- matched windows ---
    print()
    print("=" * 76)
    print("MATCHED-WINDOW AVERAGES (this is the number the comparison needs)")
    print("=" * 76)
    for label, win in WINDOWS.items():
        target = t0 + win
        best = min(rows, key=lambda r: abs(r[0] - target))
        if abs(best[0] - target) > 400:
            print(f"{label:42s} : window not covered by the run")
            continue
        rate = best[2]
        print(f"{label:42s} : {rate*1e6:.4f}e-6 kg/m2s "
              f"= {rate*DAY/RHO_CALCITE*1e6:.2f} um/day "
              f"(at t = {best[0]:.0f} s)")

    # --- linearity test: is Paakkonen's constant-rate assumption met? ---
    print()
    print("LINEARITY (Paakkonen model only the linear period; a falling")
    print("instantaneous rate means the window choice matters):")
    # Skip the t = 5 s snapshot: that is the end of the flow-development
    # phase, run at dt = 0.005 with chemistryInterval 1, so its apparent
    # rate is a startup artefact and not comparable with the production
    # phase. Comparing against it makes a linear run look like a decaying one.
    prod = [r for r in rows if r[0] > 300.0]
    mid = prod[len(prod)//2]
    last = prod[-1]
    if prod[1][3] == prod[1][3]:  # not nan
        early = prod[1][3]
        print(f"  instantaneous rate, first interval : {early*1e6:.4f}e-6")
        print(f"  instantaneous rate, midpoint       : {mid[3]*1e6:.4f}e-6")
        print(f"  instantaneous rate, final interval : {last[3]*1e6:.4f}e-6")
        if early > 0:
            print(f"  change over the production phase   : {last[3]/early:.4f}x")
            spread = max(r[3] for r in prod[1:]) / min(r[3] for r in prod[1:])
            print(f"  max/min instantaneous rate         : {spread:.4f}")
            print("  -> Paakkonen's constant-rate assumption HOLDS here"
                  if spread < 1.05 else
                  "  -> rate is NOT constant; the window choice matters")

    # --- comparison ---
    final_avg = rows[-1][2]
    print()
    print("=" * 76)
    print(f"{'Reference':42s} {'kg/m2s':>12} {'ratio sim/ref':>16}")
    print("-" * 76)
    for k, v in REF.items():
        print(f"{k:42s} {v:12.3e} {final_avg/v:16.3f}")
    print()
    print(f"scaleFoam, full-run average            : {final_avg:12.3e}"
          f" = {final_avg*DAY/RHO_CALCITE*1e6:.2f} um/day")


if __name__ == "__main__":
    main()
