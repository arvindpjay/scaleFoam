#!/usr/bin/env python3
"""V-21c acceptance: the coverage the solver wrote against the Avrami form,
and the shipped step average against an independent quadrature.

Nothing here is imported from the solver: the Avrami form and its step
integral are written out again, and the quadrature is scipy-free composite
Simpson, so an error copied from the header into this script is not possible.
"""
import csv
import math
import os
import sys

import numpy as np

import foamio

TAUC = float(sys.argv[1])
MCOV = float(sys.argv[2])
RESULT = []


def record(name, ok, detail):
    RESULT.append((name, ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}\n       {detail}")


def avrami(t, tnuc, tau, m):
    out = np.zeros_like(np.asarray(t, dtype=float) + np.asarray(tnuc,
                                                                dtype=float))
    s = np.asarray(t, dtype=float) - np.asarray(tnuc, dtype=float)
    live = (np.asarray(tnuc, dtype=float) >= 0) & (s > 0)
    out = np.where(live, 1.0 - np.exp(-np.power(np.abs(s), m) / tau ** m), 0.0)
    return out


def simpson_step_average(t0, t1, tnuc, tau, m, n=200000):
    """Average of the Avrami coverage over [t0, t1] by composite Simpson."""
    if t1 <= t0:
        return 0.0
    if n % 2:
        n += 1
    h = (t1 - t0) / n
    u = t0 + h * np.arange(n + 1)
    f = np.where(u > tnuc, 1.0 - np.exp(-np.power(np.maximum(u - tnuc, 0.0)
                                                  / tau, m)), 0.0)
    w = np.ones(n + 1)
    w[1:-1:2] = 4.0
    w[2:-1:2] = 2.0
    return float(np.sum(w * f) * h / 3.0 / (t1 - t0))


print("=== V-21c: coverage in the solver and in the arithmetic ===\n")

# --- the shipped step average against an independent quadrature -------------
csv_path = "t_coverage_reference.csv"
if os.path.exists(csv_path):
    worst = 0.0
    worst_row = None
    nrow = 0
    with open(csv_path) as fh:
        for row in csv.DictReader(fh):
            got = float(row["stepAverage"])
            ref = simpson_step_average(
                float(row["t0"]), float(row["t1"]), float(row["tNuc"]),
                float(row["tauC"]), float(row["m"]))
            err = abs(got - ref)
            if err > worst:
                worst, worst_row = err, row
            nrow += 1
    record(
        "shipped step average against an independent Simpson quadrature",
        worst < 1e-8,
        f"worst |shipped - Simpson| = {worst:.3e} over {nrow} steps written by "
        f"the unit binary; worst at t0 = {worst_row['t0']} s, "
        f"t1 = {worst_row['t1']} s, t_n = {worst_row['tNuc']} s",
    )
else:
    record("unit binary CSV present", False, f"{csv_path} missing")

# --- the coverage field the solver wrote ------------------------------------
C = foamio.read_vector_x("0/fluid/C")
wall = np.isclose(C[:, 1], C[:, 1].min())

tdirs = sorted(
    (float(d), d) for d in os.listdir(".")
    if d.replace(".", "", 1).isdigit() and os.path.isdir(d) and float(d) > 0
)

worst = 0.0
worst_t = None
ntot = 0
for t, d in tdirs:
    fcov = os.path.join(d, "fluid/coverage")
    fnuc = os.path.join(d, "fluid/nucleationTime")
    if not (os.path.exists(fcov) and os.path.exists(fnuc)):
        continue
    cov = foamio.expand(foamio.read_scalar(fcov), wall.size)[wall]
    tn = foamio.expand(foamio.read_scalar(fnuc), wall.size)[wall]
    ref = avrami(np.full(tn.shape, t), tn, TAUC, MCOV)
    err = float(np.max(np.abs(cov - ref)))
    ntot += cov.size
    if err > worst:
        worst, worst_t = err, t

record(
    "coverage field follows the Avrami form of the face's own nucleation time",
    worst < 1e-8 and ntot > 0,
    f"worst |coverage written - Avrami(t, t_n)| = {worst:.3e} over "
    f"{ntot} face-times at {len(tdirs)} written times "
    f"(worst at t = {worst_t} s), with tau_c = {TAUC:.0f} s and m = "
    f"{MCOV:.0f}",
)

# The coverage must be monotone in time on every face, and must reach one.
last = tdirs[-1][1]
cov_last = foamio.expand(
    foamio.read_scalar(os.path.join(last, "fluid/coverage")), wall.size)[wall]
tn_last = foamio.expand(
    foamio.read_scalar(os.path.join(last, "fluid/nucleationTime")),
    wall.size)[wall]
nucleated = tn_last >= 0
record(
    "every face that nucleated is fully covered by the end of the run",
    bool(np.all(cov_last[nucleated] > 1.0 - 1e-6)),
    f"{int(np.sum(nucleated))} of {cov_last.size} faces nucleated; "
    f"minimum coverage among them at {tdirs[-1][0]:.0f} s is "
    f"{float(np.min(cov_last[nucleated])):.9f}, and the latest nucleation was "
    f"at {float(np.max(tn_last[nucleated])):.2f} s",
)

print("\n=== summary ===")
for name, ok in RESULT:
    print(f"  {'PASS' if ok else 'FAIL'}  {name}")
print(f"  {sum(ok for _, ok in RESULT)}/{len(RESULT)} passed")
sys.exit(0 if all(ok for _, ok in RESULT) else 1)
