#!/usr/bin/env python3
"""
Zero-removal regression check for the Kern-Seaton refactor.

WHAT IT GUARDS.  The removal term and the deposit-balance accounting were added
to a solver with a large body of existing results, all of which run K_r = 0.
The claim that those results are untouched is only worth as much as the check
behind it, so the baseline trajectory is vendored here rather than left in a
session log, and this script diffs against it.

Compares the per-chemistry-step scaleThickness range in log.scaleFoam.phase2
against ks_reference_trace.csv.  Requires EXACT agreement -- the zero-removal
branch takes the series limit x + phi_d*dt and performs no floating-point
operation that the pre-refactor code did not, so anything other than a
bit-for-bit match means the path was disturbed.

Usage:  ./Allrun && python3 post_ks_regression.py
Exit:   0 pass, 1 fail, 2 could not run the comparison
"""

import csv
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
LOG = HERE / "log.scaleFoam.phase2"
REF = HERE / "ks_reference_trace.csv"

LINE = re.compile(
    r"scaleThickness on fluid_to_solid: \[(\S+), (\S+)\] m")


def read_log(path):
    if not path.exists():
        sys.exit(f"[SKIP] {path.name} not found -- run ./Allrun first (exit 2)")
    out = []
    for line in path.open(encoding="utf-8", errors="replace"):
        m = LINE.search(line)
        if m:
            out.append((float(m.group(1)), float(m.group(2))))
    return out


def read_ref(path):
    if not path.exists():
        sys.exit(f"[SKIP] {path.name} missing (exit 2)")
    rows = csv.DictReader(
        l for l in path.open(encoding="utf-8") if not l.startswith("#"))
    return [(float(r["scaleThickness_min_m"]),
             float(r["scaleThickness_max_m"])) for r in rows]


def main():
    got = read_log(LOG)
    ref = read_ref(REF)

    print("=== Kern-Seaton zero-removal regression ===")
    print(f"  reference samples : {len(ref)}")
    print(f"  this run          : {len(got)}")

    if len(got) != len(ref):
        print(f"[FAIL] sample count differs ({len(got)} vs {len(ref)}). "
              "The run did not reach the same end time, so the comparison "
              "is not meaningful.")
        return 1

    worst, worst_i = 0.0, -1
    ndiff = 0
    for i, ((a0, b0), (a1, b1)) in enumerate(zip(ref, got), 1):
        for r, g in ((a0, a1), (b0, b1)):
            if r != g:
                ndiff += 1
                rel = abs(g - r) / max(abs(r), 1e-300)
                if rel > worst:
                    worst, worst_i = rel, i

    if ndiff == 0:
        print("  worst relative difference : 0.000e+00")
        print("[PASS] bit-for-bit identical across all "
              f"{len(ref)} samples -- the zero-removal path is unchanged.")
        return 0

    print(f"  differing values          : {ndiff} of {2*len(ref)}")
    print(f"  worst relative difference : {worst:.3e} at sample {worst_i}")
    print("[FAIL] the zero-removal path changed. Either this is a deliberate "
          "model change -- in which case regenerate ks_reference_trace.csv and "
          "say so in the commit message -- or it is a regression.")
    return 1


if __name__ == "__main__":
    sys.exit(main())
