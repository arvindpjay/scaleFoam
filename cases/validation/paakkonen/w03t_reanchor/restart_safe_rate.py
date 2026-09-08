#!/usr/bin/env python3
"""
w03t_reanchor restart_safe_rate.py

This run was killed externally (SIGTERM from another process on the shared
machine, not a solver error) at t = 6053.6 s and restarted from the 6005 s
snapshot. Source inspection (src/scaleFoam/fluid/createPhreeqcRM.H:855-871)
found that the OpenFOAM field `calciteMoles` is declared IOobject::NO_READ:
it is written at every snapshot but is NEVER read back on restart, so it
restarts at 0 every time a new `scaleFoam` process starts (each of phase 1,
phase 2 and this restart). It mirrors PhreeqcRM's own internal kinetic
calcite mass M directly (phreeqcStep.H: `calcMoles[globalI] = M_new * 1000.0`,
no accumulation on the OpenFOAM side), and PhreeqcRM's M itself resets to the
`.pqi` KINETICS block's `-m0 0.01` at every process start. This makes
`post_matched_window.py`'s method (volIntegrate(calciteMoles) as an absolute
cumulative deposit) invalid across a restart: the reported cumulative value
resets to a small baseline at t=6005 and re-grows from there, so a window
computed against wall-clock t0 after a restart understates the true rate
during the settling period and is not directly comparable across the
restart boundary.

`precipitationRate` (mol/m3/s) is a plain forward difference of PhreeqcRM's
M between consecutive calls (`dM = M_new - M_old`) and is NOT affected: the
baseline cancels in the subtraction, restart or not.

`scaleThickness` and `scaleDeposited` are the field this script uses
instead. Both are IOobject::READ_IF_PRESENT (createPhreeqcRM.H:876-895) and
are updated by `scaleThick[cellI] += phi_d * dt` / `scaleDep[cellI] +=
phi_d * dt` (scaleAccumulation.H), where phi_d is built from precipRate --
a true, restart-safe accumulator. kernSeatonKr is unset in this case
(removal off), so scaleThickness == scaleDeposited exactly and either can
be read; scaleDeposited is used because it is the field explicitly meant
as the auditable gross-deposition record.

Method: read Cx/Cy (via `postProcess -func writeCellCentres`, run once;
mesh is static so cell ordering is identical at every time) to select the
wall-adjacent cell row (same decile threshold as w03t_baseline/post.py),
then read scaleDeposited [m] at every time directory on disk (both sides of
the restart) and average over that row. Cell spacing is uniform in x in
both blockMeshDict blocks (`simpleGrading (1 1 1)` in x), so the unweighted
mean over the wall row equals the area-weighted plate average.

    rate [kg/m2 s] = RHO_CALCITE * d(mean scaleDeposited)/dt
    rate [um/day]  = d(mean scaleDeposited)/dt * 86400 * 1e6

Usage:
    postProcess -func writeCellCentres -region fluid -time <any one time>
    python3 restart_safe_rate.py
"""

import glob
import os
import sys

import numpy as np

RHO_CALCITE = 2710.0  # kg/m3, scaleFoam's dense-calcite convention
DAY = 86400.0
CASE_DIR = os.path.dirname(os.path.abspath(__file__))

# Matched windows, seconds of chemistry time (t - 5 s flow-development phase),
# same definitions as post_matched_window.py / the anchor's own README.
WINDOWS = {
    "Paakkonen Fig.7 Re=6000 (1.39 h)": 5004.0,
    "Paakkonen 2015 worked example (4.98 h)": 17928.0,
}
CORRECTED_TARGET = 1.35e-6  # ADR-067 Decision 1, kg/m2s, CaCO3 basis
ANCHOR_RATE = 4.244e-7      # ADR-067 context, kg/m2s (= 0.4244e-6)


def read_field(path):
    with open(path) as f:
        c = f.read()
    idx = c.find("internalField")
    if idx == -1:
        raise ValueError(f"no internalField in {path}")
    rest = c[idx:]
    boundary_idx = rest.find("boundaryField")
    rest_before = rest[:boundary_idx] if boundary_idx > 0 else rest
    if "nonuniform" in rest_before:
        i1 = rest.find("(")
        i2 = rest.find(")", i1)
        return np.array([float(x) for x in rest[i1 + 1:i2].split()])
    elif "uniform" in rest_before:
        val = rest_before.split("uniform")[1].split(";")[0].strip()
        return np.full(1, float(val))
    raise ValueError(f"cannot parse internalField in {path}")


def find_time_dirs(case_dir):
    out = []
    for d in os.listdir(case_dir):
        try:
            t = float(d)
            out.append((t, d))
        except ValueError:
            pass
    out.sort()
    return out


def main():
    time_dirs = find_time_dirs(CASE_DIR)
    if not time_dirs:
        sys.exit("ERROR: no time directories found")

    # wall mask, once, from whichever time directory has Cx/Cy
    cx = cy = None
    for _, d in time_dirs:
        cxp = os.path.join(CASE_DIR, d, "fluid", "Cx")
        cyp = os.path.join(CASE_DIR, d, "fluid", "Cy")
        if os.path.exists(cxp) and os.path.exists(cyp):
            cx, cy = read_field(cxp), read_field(cyp)
            break
    if cx is None:
        sys.exit(
            "ERROR: no Cx/Cy found in any time directory. Run:\n"
            "  postProcess -func writeCellCentres -region fluid -time <t>"
        )
    y_threshold = np.percentile(cy, 10)
    wall_mask = cy < y_threshold
    cx_wall = cx[wall_mask]
    order = np.argsort(cx_wall)  # axial order, inlet to outlet
    n_wall = wall_mask.sum()
    print(f"Wall-adjacent cells: {n_wall} (cy < {y_threshold:.3e} m)")

    rows = []  # (t, mean scaleDeposited [m])
    for t, d in time_dirs:
        p = os.path.join(CASE_DIR, d, "fluid", "scaleDeposited")
        if not os.path.exists(p):
            continue
        sd = read_field(p)
        if sd.size == 1:
            sd = np.full(cx.size, sd[0])
        mean_sd = sd[wall_mask].mean()
        rows.append((t, mean_sd))
    rows.sort()

    print(f"\n{'t [s]':>9} {'t [h]':>7} {'mean scaleDeposited [um]':>26} "
          f"{'rate [1e-7 kg/m2s]':>19} {'um/day':>9}")
    print("-" * 78)
    t0 = rows[0][0]
    prev = None
    for t, sd in rows:
        rate_kgm2s = float("nan")
        rate_umday = float("nan")
        if prev is not None and t > prev[0]:
            rate_ms = (sd - prev[1]) / (t - prev[0])
            rate_kgm2s = rate_ms * RHO_CALCITE
            rate_umday = rate_ms * DAY * 1e6
        print(f"{t:9.0f} {(t - t0)/3600:7.2f} {sd*1e6:26.6f} "
              f"{rate_kgm2s*1e7:19.4f} {rate_umday:9.3f}")
        prev = (t, sd)

    # --- matched-window averages, cumulative from t0 ---
    print()
    print("=" * 78)
    print("MATCHED-WINDOW AVERAGES (cumulative scaleDeposited from t0, "
          "restart-safe)")
    print("=" * 78)
    for label, win in WINDOWS.items():
        target = t0 + win
        best = min(rows, key=lambda r: abs(r[0] - target))
        if abs(best[0] - target) > 400:
            print(f"{label:42s} : window not covered by the run")
            continue
        dt = best[0] - t0
        rate_ms = (best[1] - rows[0][1]) / dt if dt > 0 else float("nan")
        rate_kgm2s = rate_ms * RHO_CALCITE
        print(f"{label:42s} : {rate_kgm2s:.4e} kg/m2s "
              f"= {rate_ms*DAY*1e6:.2f} um/day (at t = {best[0]:.0f} s)")

    final_t, final_sd = rows[-1]
    final_rate_ms = (final_sd - rows[0][1]) / (final_t - t0)
    final_rate_kgm2s = final_rate_ms * RHO_CALCITE
    print()
    print(f"Full-run average ({t0:.0f} to {final_t:.0f} s): "
          f"{final_rate_kgm2s:.4e} kg/m2s = {final_rate_ms*DAY*1e6:.2f} um/day")
    print(f"Ratio to anchor's present rate ({ANCHOR_RATE:.4e} kg/m2s): "
          f"{final_rate_kgm2s/ANCHOR_RATE:.4f}")
    print(f"Ratio to corrected Paakkonen target ({CORRECTED_TARGET:.4e} "
          f"kg/m2s): {final_rate_kgm2s/CORRECTED_TARGET:.4f}")


if __name__ == "__main__":
    main()
