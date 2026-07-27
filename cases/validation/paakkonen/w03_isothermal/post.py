#!/usr/bin/env python3
"""W-03: Paakkonen isothermal validation — post-processing.

Checks:
  1. Deposition occurs (scaleThickness > 0 somewhere)
  2. Wall temperature is elevated (CHT working)
  3. SI > 0 at wall (supersaturation present)
  4. Precipitation rate > 0 at wall
  5. Ca consumed (outlet < inlet)
"""

import os
import sys
import re
import numpy as np


def read_openfoam_scalar_field(filepath):
    """Read an OpenFOAM volScalarField (internal field only)."""
    with open(filepath, 'r') as f:
        content = f.read()

    idx = content.find('internalField')
    if idx == -1:
        raise ValueError(f"No internalField found in {filepath}")

    rest = content[idx:]
    boundary_idx = rest.find('boundaryField')
    if boundary_idx > 0:
        rest_before_boundary = rest[:boundary_idx]
    else:
        rest_before_boundary = rest

    if 'nonuniform' in rest_before_boundary:
        idx2 = rest.find('(')
        idx3 = rest.find(')', idx2)
        values = rest[idx2+1:idx3].split()
        return np.array([float(v) for v in values])
    elif 'uniform' in rest_before_boundary:
        val_str = rest_before_boundary.split('uniform')[1].split(';')[0].strip()
        return np.array([float(val_str)])
    else:
        raise ValueError(f"Cannot parse internalField in {filepath}")


def read_cell_centres(case_dir, time_dir):
    """Read cell centre coordinates from writeCellCentres output."""
    cx_file = os.path.join(case_dir, time_dir, 'fluid', 'Cx')
    cy_file = os.path.join(case_dir, time_dir, 'fluid', 'Cy')
    if os.path.exists(cx_file):
        return read_openfoam_scalar_field(cx_file), read_openfoam_scalar_field(cy_file)
    return None, None


def find_latest_time(case_dir, min_time=0):
    """Find the latest time directory."""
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
    latest = find_latest_time(case_dir, min_time=0)
    if latest is None:
        print("ERROR: No time directories found")
        sys.exit(1)

    print(f"W-03 Post-Processing — t = {latest}")
    print("=" * 60)

    # Read fields
    fluid_dir = os.path.join(case_dir, latest, 'fluid')

    fields = {}
    for name in ['T', 'C_Ca', 'C_C4', 'SI_calcite', 'precipitationRate',
                  'scaleThickness', 'Omega', 'pH', 'calciteMoles']:
        fpath = os.path.join(fluid_dir, name)
        if os.path.exists(fpath):
            fields[name] = read_openfoam_scalar_field(fpath)
        else:
            print(f"  WARNING: {name} not found")

    # Read cell centres for spatial analysis
    cx, cy = read_cell_centres(case_dir, latest)

    print("\n--- Field Summary ---")
    for name, data in fields.items():
        if len(data) > 1:
            print(f"  {name}: min={np.min(data):.6g}, max={np.max(data):.6g}, mean={np.mean(data):.6g}")
        else:
            print(f"  {name}: uniform {data[0]:.6g}")

    # --- Check 1: Deposition occurs ---
    print("\n--- W-03 Checks ---")
    checks_pass = 0
    total_checks = 5

    if 'scaleThickness' in fields:
        delta = fields['scaleThickness']
        delta_max = np.max(delta)
        ok = delta_max > 0
        print(f"1. Deposition occurs:    {'PASS' if ok else 'FAIL'} "
              f"(max delta = {delta_max:.3e} m)")
        if ok:
            checks_pass += 1
    else:
        print("1. Deposition occurs:    SKIP (scaleThickness not found)")

    # --- Check 2: Wall temperature elevated ---
    if 'T' in fields:
        T = fields['T']
        T_max = np.max(T)
        T_min = np.min(T)
        ok = T_max > 304  # at least 1 K above inlet (303 K)
        print(f"2. Wall T elevated:      {'PASS' if ok else 'FAIL'} "
              f"(T range: [{T_min:.1f}, {T_max:.1f}] K)")
        if ok:
            checks_pass += 1
    else:
        print("2. Wall T elevated:      SKIP")

    # --- Check 3: SI > 0 at wall ---
    if 'SI_calcite' in fields and cy is not None:
        SI = fields['SI_calcite']
        # Wall-adjacent cells: lowest y values
        y_threshold = np.percentile(cy, 10)
        wall_mask = cy < y_threshold
        SI_wall = SI[wall_mask]
        SI_wall_mean = np.mean(SI_wall)
        ok = SI_wall_mean > 0
        print(f"3. SI > 0 at wall:       {'PASS' if ok else 'FAIL'} "
              f"(mean SI_wall = {SI_wall_mean:.4f})")
        if ok:
            checks_pass += 1
    elif 'SI_calcite' in fields:
        SI = fields['SI_calcite']
        ok = np.max(SI) > 0
        print(f"3. SI > 0 somewhere:     {'PASS' if ok else 'FAIL'} "
              f"(max SI = {np.max(SI):.4f})")
        if ok:
            checks_pass += 1
    else:
        print("3. SI > 0 at wall:       SKIP")

    # --- Check 4: Precipitation rate > 0 ---
    if 'precipitationRate' in fields:
        rate = fields['precipitationRate']
        rate_max = np.max(rate)
        ok = rate_max > 0
        print(f"4. precip rate > 0:      {'PASS' if ok else 'FAIL'} "
              f"(max rate = {rate_max:.3e} mol/m3/s)")
        if ok:
            checks_pass += 1
    else:
        print("4. precip rate > 0:      SKIP")

    # --- Check 5: Ca consumed ---
    if 'C_Ca' in fields and cx is not None:
        Ca = fields['C_Ca']
        # Inlet cells (x < 0.01) vs outlet cells (x > 0.20)
        inlet_mask = cx < 0.01
        outlet_mask = cx > 0.20
        if np.any(inlet_mask) and np.any(outlet_mask):
            Ca_in = np.mean(Ca[inlet_mask])
            Ca_out = np.mean(Ca[outlet_mask])
            Ca_removal = (Ca_in - Ca_out) / Ca_in * 100
            ok = Ca_out < Ca_in
            print(f"5. Ca consumed:          {'PASS' if ok else 'FAIL'} "
                  f"(inlet={Ca_in:.4f}, outlet={Ca_out:.4f}, removal={Ca_removal:.2f}%)")
            if ok:
                checks_pass += 1
        else:
            print("5. Ca consumed:          SKIP (cannot identify inlet/outlet cells)")
    elif 'C_Ca' in fields:
        Ca = fields['C_Ca']
        if len(Ca) > 1:
            ok = np.min(Ca) < np.max(Ca) * 0.9999
            print(f"5. Ca consumed:          {'PASS' if ok else 'FAIL'} "
                  f"(min={np.min(Ca):.4f}, max={np.max(Ca):.4f})")
            if ok:
                checks_pass += 1
        else:
            print("5. Ca consumed:          SKIP (uniform field)")
    else:
        print("5. Ca consumed:          SKIP")

    print(f"\n--- W-03 Result: {checks_pass}/{total_checks} checks passed ---")
    if checks_pass >= 4:
        print("W-03: PASS (qualitative validation)")
    elif checks_pass >= 3:
        print("W-03: PARTIAL PASS")
    else:
        print("W-03: FAIL")
        sys.exit(1)


if __name__ == '__main__':
    main()
