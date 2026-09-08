#!/usr/bin/env python3
"""
w03t_reanchor rate_integral.py

The restart-safe replacement for post_matched_window.py's method, made
necessary by an external kill and restart partway through this run (see
README Status). Source inspection (src/scaleFoam/fluid/createPhreeqcRM.H:
855-871, phreeqcStep.H:340-380) established:

  - `calciteMoles` is IOobject::NO_READ and mirrors PhreeqcRM's own internal
    kinetic calcite mass M directly (`calcMoles = M_new * 1000.0`, no
    OpenFOAM-side accumulation). M itself resets to the .pqi KINETICS
    block's `-m0 0.01` at every process start (phase 1, phase 2, and this
    restart), so a bare cumulative reading of calciteMoles is not
    comparable across a restart -- this is what post_matched_window.py
    reads, so its number is only valid for an uninterrupted run.
  - `precipitationRate` is a plain forward difference of PhreeqcRM's own
    M between consecutive chemistry calls (`dM = M_new - M_old`, both from
    the same PhreeqcRM-internal scale), so the M0 baseline cancels: the
    RATE field is correct and restart-safe at every single step.
  - `scaleThickness`/`scaleDeposited` are true accumulators
    (`+= phi_d*dt`, READ_IF_PRESENT) but only integrate the true wall-row
    cell's OWN local precipitationRate (scaleAccumulation.H loops over
    `patch.faceCells()`, the single cell layer touching the fluid_to_solid
    patch). `chemistryLayers 5` assigns KINETICS to five wall-normal cell
    layers as a NUMERICAL device to resolve the near-wall reactive-diffusive
    sublayer (ADR-069), and the calibration's own convention throughout this
    programme (post_matched_window.py, ADR-065, ADR-067) is the volume
    integral of the WHOLE reactive zone divided by wall area, not the single
    wall cell's own deposit. scaleThickness/scaleDeposited is a mean
    thickness [m] at one cell row, calciteMoles a domain-integrated mole
    count [mol]; the two are not the same physical quantity and are not
    directly comparable by a simple ratio. Reading scaleThickness/
    scaleDeposited instead of calciteMoles would not reproduce the
    convention this project's record is built on, independent of any
    restart question.

This script reconstructs the calciteMoles-equivalent cumulative total the
restart erased, by trapezoidally integrating volIntegrate(precipitationRate)
over time using the actual field snapshots on disk (both sides of the
restart), rather than reading the (post-restart-reset) state variable
directly. This uses only quantities already validated as restart-safe and
reproduces the pre-kill, single-execution segment's own numbers as a check
(see README Discussion).

    total_moles(t) = total_moles(t0) + integral_{t0}^{t} volIntegrate(precipRate) dt'
    (trapezoidal on the write-time samples actually on disk)

    areal deposit [kg/m2] = total_moles * M_CACO3 / A_wall
    rate [kg/m2 s]        = d(areal)/dt

Requires cell volumes (V) in at least one time directory:
    postProcess -func writeCellVolumes -region fluid -time <any one time>

Usage:
    python3 rate_integral.py
"""

import os
import sys

import numpy as np

M_CACO3 = 0.1000869  # kg/mol
RHO_CALCITE = 2710.0  # kg/m3
DAY = 86400.0
A_WALL = 2.15e-4  # m2, from the anchor's own wallArea function object output
CASE_DIR = os.path.dirname(os.path.abspath(__file__))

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
    bidx = rest.find("boundaryField")
    rb = rest[:bidx] if bidx > 0 else rest
    if "nonuniform" in rb:
        i1 = rest.find("(")
        i2 = rest.find(")", i1)
        return np.array([float(x) for x in rest[i1 + 1:i2].split()])
    val = rb.split("uniform")[1].split(";")[0].strip()
    return np.full(1, float(val))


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

    vol = None
    for _, d in time_dirs:
        vp = os.path.join(CASE_DIR, d, "fluid", "V")
        if os.path.exists(vp):
            vol = read_field(vp)
            break
    if vol is None:
        sys.exit(
            "ERROR: no cell-volume field V found. Run:\n"
            "  postProcess -func writeCellVolumes -region fluid -time <t>"
        )
    print(f"Cell volumes: n={vol.size}, total = {vol.sum():.6e} m3")

    series = []  # (t, volIntegrate(precipRate) [mol/s])
    for t, d in time_dirs:
        p = os.path.join(CASE_DIR, d, "fluid", "precipitationRate")
        if not os.path.exists(p):
            continue
        pr = read_field(p)
        if pr.size == 1:
            pr = np.full(vol.size, pr[0])
        total_rate = float(np.sum(pr * vol))  # mol/s, domain-integrated
        series.append((t, total_rate))
    series.sort()

    print(f"\n{'t [s]':>9} {'t [h]':>7} {'domain rate [mol/s]':>20}")
    print("-" * 42)
    for t, r in series:
        print(f"{t:9.0f} {(t - series[0][0])/3600:7.2f} {r:20.6e}")

    # --- trapezoidal cumulative integral, mol ---
    t0 = series[0][0]
    cum = [0.0]
    for k in range(1, len(series)):
        t_prev, r_prev = series[k - 1]
        t_cur, r_cur = series[k]
        dt = t_cur - t_prev
        cum.append(cum[-1] + 0.5 * (r_prev + r_cur) * dt)
    ts = [t for t, _ in series]

    print(f"\n{'t [s]':>9} {'t [h]':>7} {'cum moles [mol]':>16} "
          f"{'areal [kg/m2]':>14} {'avg rate [1e-7]':>16} {'um/day':>9}")
    print("-" * 78)
    for t, c in zip(ts, cum):
        areal = c * M_CACO3 / A_WALL
        dt = t - t0
        avg = areal / dt if dt > 0 else float("nan")
        print(f"{t:9.0f} {(t-t0)/3600:7.2f} {c:16.6e} {areal:14.4e} "
              f"{avg*1e7:16.4f} {avg*DAY/RHO_CALCITE*1e6:9.2f}")

    print()
    print("=" * 78)
    print("MATCHED-WINDOW AVERAGES (restart-safe, rate-integrated)")
    print("=" * 78)
    for label, win in WINDOWS.items():
        target = t0 + win
        idx = min(range(len(ts)), key=lambda k: abs(ts[k] - target))
        if abs(ts[idx] - target) > 400:
            print(f"{label:42s} : window not covered by the run")
            continue
        areal = cum[idx] * M_CACO3 / A_WALL
        dt = ts[idx] - t0
        rate = areal / dt
        print(f"{label:42s} : {rate:.4e} kg/m2s = {rate*DAY/RHO_CALCITE*1e6:.2f} "
              f"um/day (at t = {ts[idx]:.0f} s)")

    final_areal = cum[-1] * M_CACO3 / A_WALL
    final_rate = final_areal / (ts[-1] - t0)
    print()
    print(f"Full-run average ({t0:.0f} to {ts[-1]:.0f} s): "
          f"{final_rate:.4e} kg/m2s = {final_rate*DAY/RHO_CALCITE*1e6:.2f} um/day")
    print(f"Ratio to anchor's present rate ({ANCHOR_RATE:.4e} kg/m2s): "
          f"{final_rate/ANCHOR_RATE:.4f}")
    print(f"Ratio to corrected Paakkonen target ({CORRECTED_TARGET:.4e} "
          f"kg/m2s): {final_rate/CORRECTED_TARGET:.4f}")


if __name__ == "__main__":
    main()
