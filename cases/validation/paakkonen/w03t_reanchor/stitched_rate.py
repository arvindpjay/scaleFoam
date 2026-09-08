#!/usr/bin/env python3
"""
w03t_reanchor stitched_rate.py

The reporting script for this run, which restarted three times (see
README Status) before completing to endTime = 18005 s. Reads every
postProcessing/fluid/calciteIntegral/<execution-start-time>/ folder --
one per uninterrupted execution segment -- and stitches them into one
cumulative curve.

Why stitching is needed and why it is valid (see README Discussion for the
full source-level argument):

  - `calciteMoles` is IOobject::NO_READ (createPhreeqcRM.H:855-871) and
    mirrors PhreeqcRM's own internal kinetic calcite mass M directly, which
    resets to the .pqi KINETICS block's `-m0 0.01` at every process start.
    Each restart's own execution folder is therefore on a different
    baseline than the previous segment's and cannot be read directly
    against it. Two independent resets 300 s apart (segments starting at
    9005 and 9305) landed within 6e-13 mol of each other at the same
    physical time, t=9305 -- direct confirmation that the reset baseline is
    a deterministic function of the (near-identical) physical state at the
    reset, not noise.
  - The species concentration fields (C_Ca etc., hence Omega and the
    physical rate) were checked directly and are continuous across a
    restart: the wall-row C_Ca profile is identical (to eight figures)
    immediately before and 300 s after a restart. The true physical
    deposition rate is therefore continuous through every restart; only
    the calciteMoles bookkeeping baseline is not.
  - Every segment long enough to measure its own settled window-to-window
    delta (second window onward, skipping the one window that spans its
    own reset) gives the identical increment, to the printed precision,
    across all three restarts. This is the established per-window rate
    used to bridge every reset, including the one segment (9005) that
    was killed after a single write and cannot measure its own rate.

Method: process execution folders (postProcessing/fluid/calciteIntegral/*,
excluding folder "0", phase 1's own output) in start-time order. The first
folder's values stand unmodified. A running "established rate" (mol/s) is
carried forward, updated from any segment with at least two samples (its
own settled window-to-window delta, skipping the first, transient-baseline
window, divided by the window length). Every subsequent folder's values
are shifted by a constant offset so that its first sample continues the
running cumulative total, extrapolated from the previous segment's last
point at the established rate over however many seconds actually separate
them (not assumed to be exactly one write interval) -- this is what
handles segment 9005, which has only one sample and cannot supply its own
rate, without silently mispricing the two write intervals (600 s) that
actually separate the prior segment's last point from the next segment's
first.

    areal deposit [kg/m2] = cumulative_moles * M_CACO3 / A_wall
    rate [kg/m2 s]        = d(areal)/dt

Usage:
    python3 stitched_rate.py
"""

import glob
import os
import re
import sys

M_CACO3 = 0.1000869  # kg/mol
RHO_CALCITE = 2710.0  # kg/m3
DAY = 86400.0
CASE_DIR = os.path.dirname(os.path.abspath(__file__))

WINDOWS = {
    "Paakkonen Fig.7 Re=6000 (1.39 h)": 5004.0,
    "Paakkonen 2015 worked example (4.98 h)": 17928.0,
}
CORRECTED_TARGET = 1.35e-6  # ADR-067 Decision 1, kg/m2s, CaCO3 basis
ANCHOR_RATE = 4.244e-7      # ADR-067 context, kg/m2s (= 0.4244e-6)


def read_dat(path):
    out = []
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            t, v = line.split()
            out.append((float(t), float(v)))
    return out


def find_area():
    for f in sorted(glob.glob(os.path.join(CASE_DIR, "postProcessing", "**",
                                            "wallArea", "*", "*.dat"),
                               recursive=True)):
        with open(f) as fh:
            for line in fh:
                if "Area" in line:
                    try:
                        return float(line.split()[-1])
                    except ValueError:
                        pass
    return 2.15e-4


def find_segments():
    """Return [(start_time, [(t, v), ...]), ...] sorted by start_time,
    one entry per PRODUCTION (phase 2) execution folder with at least one
    sample. The "0" folder is phase 1's own output (flow development,
    t=0 to 5 s, a different transport regime entirely -- dt=0.005,
    chemistryInterval 1, SNIA, no D(T) steady state yet) and is excluded:
    it is not a production restart and stitching it in would treat the
    phase1/phase2 boundary as an extra reset, which it is not comparable
    to (the anchor's own README calls the t=5 s value a "startup
    artefact" for the same reason)."""
    base = os.path.join(CASE_DIR, "postProcessing", "fluid", "calciteIntegral")
    segs = []
    for d in sorted(os.listdir(base)):
        if not re.match(r"^[0-9.]+$", d):
            continue
        if float(d) <= 0.0:
            continue
        f = os.path.join(base, d, "volFieldValue.dat")
        if not os.path.exists(f):
            continue
        rows = sorted(set(read_dat(f)))
        if rows:
            segs.append((float(d), rows))
    segs.sort(key=lambda s: s[0])
    return segs


def segment_rate(rows):
    """Settled per-second rate from a segment's own window-to-window
    deltas, skipping the first window (spans this segment's own reset).
    Returns (rate_per_s, deltas, dt) or (None, [], None) if too short."""
    if len(rows) < 3:
        return None, [], None
    deltas = [rows[k + 1][1] - rows[k][1] for k in range(1, len(rows) - 1)]
    dts = [rows[k + 1][0] - rows[k][0] for k in range(1, len(rows) - 1)]
    # All windows here are the same writeInterval in this run; use the mean
    # dt defensively in case of an uneven write schedule.
    dt = sum(dts) / len(dts)
    rate = sum(deltas) / len(deltas) / dt
    return rate, deltas, dt


def main():
    area = find_area()
    print(f"Wall area: {area:.4e} m2")

    segs = find_segments()
    if not segs:
        sys.exit("ERROR: no calciteIntegral postProcessing data found.")
    print(f"Execution segments found (start times): {[s[0] for s in segs]}")

    t0 = segs[0][1][0][0]
    stitched = list(segs[0][1])

    established_rate = None
    rate0, deltas0, dt0 = segment_rate(segs[0][1])
    if rate0 is not None:
        spread0 = max(deltas0) - min(deltas0)
        print(f"Segment {segs[0][0]:.0f} (first, no bridging needed): "
              f"settled deltas span {spread0:.3e} mol "
              f"({'CONSTANT' if spread0 < 1e-15 else 'CHECK: not constant'}), "
              f"rate {rate0:.6e} mol/s")
        established_rate = rate0

    for seg_idx in range(1, len(segs)):
        prev_last_t, prev_last_v = stitched[-1]
        seg_start, rows = segs[seg_idx]

        rate, deltas, dt = segment_rate(rows)
        if rate is not None:
            spread = max(deltas) - min(deltas)
            print(f"Segment {seg_start:.0f}: settled deltas span {spread:.3e} mol "
                  f"({'CONSTANT' if spread < 1e-15 else 'CHECK: not constant'}), "
                  f"rate {rate:.6e} mol/s "
                  f"({'matches' if established_rate is not None and abs(rate/established_rate - 1) < 1e-6 else 'DIFFERS from'} "
                  f"the established rate)")
            established_rate = rate
        else:
            if established_rate is None:
                sys.exit(f"ERROR: segment {seg_start:.0f} cannot supply its own "
                          f"rate and no established rate exists yet to bridge it.")
            print(f"Segment {seg_start:.0f}: only {len(rows)} sample(s), cannot "
                  f"measure its own rate; bridged using the established rate "
                  f"{established_rate:.6e} mol/s carried from the previous "
                  f"segment.")

        # Bridge: extrapolate from the previous segment's last known point
        # to this segment's first sample, over however many seconds actually
        # separate them (handles a segment killed before its second write,
        # which leaves a double-length gap for the next segment to bridge).
        gap_s = rows[0][0] - prev_last_t
        bridge_val = prev_last_v + established_rate * gap_s
        offset = bridge_val - rows[0][1]
        print(f"  gap {gap_s:.0f} s from t={prev_last_t:.0f} to t={rows[0][0]:.0f}; "
              f"bridge cumulative {bridge_val:.6e} mol (offset {offset:.6e})")

        stitched.extend((t, v + offset) for t, v in rows)

    stitched.sort()

    print(f"\n{'t [s]':>9} {'t [h]':>7} {'cum moles [mol]':>16} "
          f"{'avg rate [1e-7]':>16} {'um/day':>9}")
    print("-" * 68)
    for t, c in stitched:
        dt_ = t - t0
        areal = c * M_CACO3 / area
        avg = areal / dt_ if dt_ > 0 else float("nan")
        print(f"{t:9.0f} {dt_/3600:7.2f} {c:16.6e} {avg*1e7:16.4f} "
              f"{avg*DAY/RHO_CALCITE*1e6:9.2f}")

    print()
    print("=" * 68)
    print("MATCHED-WINDOW AVERAGES (stitched)")
    print("=" * 68)
    for label, win in WINDOWS.items():
        target = t0 + win
        best = min(stitched, key=lambda r: abs(r[0] - target))
        if abs(best[0] - target) > 400:
            print(f"{label:42s} : window not covered by the run")
            continue
        dt_ = best[0] - t0
        areal = best[1] * M_CACO3 / area
        rate = areal / dt_
        print(f"{label:42s} : {rate:.4e} kg/m2s = {rate*DAY/RHO_CALCITE*1e6:.2f} "
              f"um/day (at t = {best[0]:.0f} s)")

    final_t, final_c = stitched[-1]
    final_areal = final_c * M_CACO3 / area
    final_rate = final_areal / (final_t - t0)
    print()
    print(f"Full-run average ({t0:.0f} to {final_t:.0f} s): "
          f"{final_rate:.4e} kg/m2s = {final_rate*DAY/RHO_CALCITE*1e6:.2f} um/day")
    print(f"Ratio to anchor's former rate ({ANCHOR_RATE:.4e} kg/m2s): "
          f"{final_rate/ANCHOR_RATE:.4f}")
    print(f"Ratio to corrected Paakkonen target ({CORRECTED_TARGET:.4e} "
          f"kg/m2s): {final_rate/CORRECTED_TARGET:.4f}")

    # Instantaneous rate at true steady state (last established segment
    # rate), independent of the cumulative-average metric above, which is
    # still settling out of the early transient at t0.
    print(f"\nInstantaneous established rate (last segment): "
          f"{established_rate*M_CACO3/area:.4e} kg/m2s = "
          f"{established_rate*M_CACO3/area*DAY/RHO_CALCITE*1e6:.4f} um/day")


if __name__ == "__main__":
    main()
