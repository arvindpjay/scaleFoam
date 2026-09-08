#!/usr/bin/env python3
"""
w03t_reanchor report_state.py

Reads the final time directory of this run and reports:
  - wall-adjacent saturation ratio (Omega) at the inlet-most and
    outlet-most wall cells
  - maximum wall temperature
  - the conservationCheck_fluid.dat inventory change over the run
    (first logged time to last logged time, per species)

Requires Cx/Cy cell-centre fields in the final time directory; if absent,
run first:
    postProcess -func writeCellCentres -region fluid -time <finalTime>

Usage:
    python3 report_state.py
"""

import os
import sys
import glob

import numpy as np


def read_openfoam_scalar_field(filepath):
    with open(filepath, "r") as f:
        content = f.read()
    idx = content.find("internalField")
    if idx == -1:
        raise ValueError(f"No internalField found in {filepath}")
    rest = content[idx:]
    boundary_idx = rest.find("boundaryField")
    rest_before_boundary = rest[:boundary_idx] if boundary_idx > 0 else rest
    if "nonuniform" in rest_before_boundary:
        idx2 = rest.find("(")
        idx3 = rest.find(")", idx2)
        values = rest[idx2 + 1 : idx3].split()
        return np.array([float(v) for v in values])
    elif "uniform" in rest_before_boundary:
        val_str = rest_before_boundary.split("uniform")[1].split(";")[0].strip()
        return np.array([float(val_str)])
    raise ValueError(f"Cannot parse internalField in {filepath}")


def find_latest_time(case_dir, min_time=0):
    time_dirs = []
    for d in os.listdir(case_dir):
        try:
            t = float(d)
            if t > min_time:
                time_dirs.append((t, d))
        except ValueError:
            pass
    if not time_dirs:
        return None
    time_dirs.sort()
    return time_dirs[-1][1]


def main():
    case_dir = os.path.dirname(os.path.abspath(__file__))
    latest = find_latest_time(case_dir)
    if latest is None:
        sys.exit("ERROR: no time directories found")
    fluid_dir = os.path.join(case_dir, latest, "fluid")
    print(f"Final time directory: {latest}")

    fields = {}
    for name in ["Omega", "T", "Cx", "Cy"]:
        fpath = os.path.join(fluid_dir, name)
        if not os.path.exists(fpath):
            print(f"  MISSING: {name} at {fpath}")
            continue
        fields[name] = read_openfoam_scalar_field(fpath)

    if "Cx" not in fields or "Cy" not in fields:
        sys.exit(
            "ERROR: Cx/Cy not found. Run:\n"
            f"  postProcess -func writeCellCentres -region fluid -time {latest}"
        )

    cx, cy = fields["Cx"], fields["Cy"]
    T = fields.get("T")
    Omega = fields.get("Omega")

    # Wall-adjacent cells: lowest-y decile (matches w03t_baseline/post.py's
    # method, consistent across the paakkonen case family).
    y_threshold = np.percentile(cy, 10)
    wall_mask = cy < y_threshold
    cx_wall = cx[wall_mask]
    idx_inlet = np.argmin(cx_wall)
    idx_outlet = np.argmax(cx_wall)

    print(f"\nWall-adjacent cells (cy < {y_threshold:.3e} m): {wall_mask.sum()}")
    print(f"  inlet-most wall cell:  x = {cx_wall[idx_inlet]*1e3:.3f} mm")
    print(f"  outlet-most wall cell: x = {cx_wall[idx_outlet]*1e3:.3f} mm")

    if Omega is not None:
        Omega_wall = Omega[wall_mask]
        print(f"\nOmega (wall row):")
        print(f"  inlet  : {Omega_wall[idx_inlet]:.4f}")
        print(f"  outlet : {Omega_wall[idx_outlet]:.4f}")
        print(f"  min/max over wall row: {Omega_wall.min():.4f} / {Omega_wall.max():.4f}")

    if T is not None:
        print(f"\nMax T (whole fluid domain): {T.max():.4f} K "
              f"= {T.max()-273.15:.4f} degC")
        T_wall = T[wall_mask]
        print(f"Max T (wall row): {T_wall.max():.4f} K = {T_wall.max()-273.15:.4f} degC")

    # --- conservationCheck_fluid.dat inventory change ---
    cc_path = os.path.join(case_dir, "conservationCheck_fluid.dat")
    if os.path.exists(cc_path):
        rows = []
        with open(cc_path) as fh:
            header = fh.readline()
            for line in fh:
                parts = line.split()
                if len(parts) == 5:
                    rows.append([float(p) for p in parts])
        if rows:
            first, last = rows[0], rows[-1]
            names = ["C_Ca_total", "C_C4_total", "C_Na_total", "C_Cl_total"]
            print(f"\nconservationCheck_fluid.dat: {len(rows)} rows, "
                  f"t = {first[0]:.0f} to {last[0]:.0f} s")
            for i, name in enumerate(names, start=1):
                f0, f1 = first[i], last[i]
                pct = (f1 - f0) / f0 * 100.0 if f0 != 0 else float("nan")
                print(f"  {name}: {f0:.6e} -> {f1:.6e} mol  ({pct:+.4f} %)")
    else:
        print(f"\nWARNING: {cc_path} not found")


if __name__ == "__main__":
    main()
