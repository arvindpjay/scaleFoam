#!/usr/bin/env python3
"""
Turn each converged precursor into the inlet profile the production case reads.

The precursor is streamwise-periodic, so its solution does not vary with x and
the profile is the fully developed one.  Values at a given wall distance are
averaged across the ten axial cells, which removes nothing physical and gives
a single column keyed on the cell-centre height.

Written per case as profile_U.csv, profile_k.csv and profile_omega.csv beside
the run, in the column layout OpenFOAM's fixedProfile boundary condition reads
through its csvFile Function1: reference column first, then the components.

    python3 extract_profiles.py
"""

import glob
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
_NUM = r"[-+0-9.eE]+"


def read_scalar(path):
    txt = open(path).read()
    m = re.search(r"internalField\s+uniform\s+(" + _NUM + r")\s*;", txt)
    if m:
        return [float(m.group(1))]
    m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s*\n?\s*(\d+)\s*\(",
                  txt)
    if not m:
        raise RuntimeError(f"{path}: no internal field")
    n = int(m.group(1))
    start = txt.index("(", m.end() - 1) + 1
    vals = [float(v) for v in txt[start:txt.index(")", start)].split()]
    if len(vals) != n:
        raise RuntimeError(f"{path}: expected {n}, read {len(vals)}")
    return vals


def read_vector(path):
    txt = open(path).read()
    m = re.search(r"internalField\s+nonuniform\s+List<vector>\s*\n?\s*(\d+)\s*\(",
                  txt)
    if not m:
        m = re.search(r"internalField\s+uniform\s+\(([^)]*)\)\s*;", txt)
        if m:
            return [tuple(float(x) for x in m.group(1).split())]
        raise RuntimeError(f"{path}: no internal field")
    start = txt.index("(", m.end() - 1) + 1
    body = txt[start:txt.index("\n)\n", start)]
    return [tuple(float(x) for x in v.split())
            for v in re.findall(r"\(([^)]*)\)", body)]


def latest_time(case):
    ts = []
    for d in os.listdir(case):
        try:
            t = float(d)
        except ValueError:
            continue
        if os.path.isdir(os.path.join(case, d)) and t > 0:
            ts.append((t, d))
    if not ts:
        raise RuntimeError(f"{case}: no written time")
    return os.path.join(case, max(ts)[1])


def bin_by_y(cy, vals, tol=1e-9):
    """Group cell values by cell-centre height and average within each row.
    The smallest cell is 17 um tall, so a 1 nm tolerance separates every row
    while absorbing the last-bit differences between identical x columns."""
    rows = {}
    for y, v in zip(cy, vals):
        rows.setdefault(round(y / tol), []).append(v)
    out = []
    for key in sorted(rows):
        vs = rows[key]
        key = key * tol
        if isinstance(vs[0], tuple):
            n = len(vs)
            out.append((key, tuple(sum(v[i] for v in vs) / n for i in range(3))))
        else:
            out.append((key, sum(vs) / len(vs)))
    return out


def main():
    cases = sorted(d for d in os.listdir(HERE)
                   if os.path.isdir(os.path.join(HERE, d))
                   and (d.startswith("oneside_") or d.startswith("symmetry_")))
    if not cases:
        sys.exit("no precursor cases found")
    print(f"{'case':20s} {'rows':>5s} {'U_max [m/s]':>12s} "
          f"{'U_wall cell':>12s} {'tau_w [Pa]':>11s}")
    for case in cases:
        d = os.path.join(HERE, case)
        t = latest_time(d)
        cy = read_scalar(os.path.join(t, "Cy"))
        u = bin_by_y(cy, read_vector(os.path.join(t, "U")))
        k = bin_by_y(cy, read_scalar(os.path.join(t, "k")))
        om = bin_by_y(cy, read_scalar(os.path.join(t, "omega")))

        with open(os.path.join(d, "profile_U.csv"), "w") as fh:
            fh.write("y,Ux,Uy,Uz\n")
            for y, v in u:
                fh.write(f"{y:.12e},{v[0]:.12e},{v[1]:.12e},{v[2]:.12e}\n")
        for name, series in (("k", k), ("omega", om)):
            with open(os.path.join(d, f"profile_{name}.csv"), "w") as fh:
                fh.write(f"y,{name}\n")
                for y, v in series:
                    fh.write(f"{y:.12e},{v:.12e}\n")

        # Wall shear from the near-wall velocity gradient, for the record.
        nu = 8.03212851e-07
        rho = 996.0
        tau = rho * nu * u[0][1][0] / u[0][0]
        print(f"{case:20s} {len(u):5d} {max(v[0] for _, v in u):12.6f} "
              f"{u[0][1][0]:12.6e} {tau:11.6f}")


if __name__ == "__main__":
    main()
