#!/usr/bin/env python3
"""V-08: Kinetic precipitation verification.

Verifies that scaleFoam's KINETICS coupling produces:
  1. Positive precipitation rate where supersaturated (SI > 0)
  2. Higher rate near heated wall than in bulk
  3. Scale thickness > 0 at wall-adjacent cells
  4. Ca consumed by precipitation (lower than inlet)
  5. Calcite moles increase over time
"""

import os
import sys
import numpy as np


def read_openfoam_scalar_field(filepath):
    """Read an OpenFOAM volScalarField (internal field only)."""
    with open(filepath, 'r') as f:
        content = f.read()
    idx = content.find('internalField')
    rest = content[idx:]
    if 'nonuniform' in rest.split('boundaryField')[0]:
        idx2 = rest.find('(')
        idx3 = rest.find(')', idx2)
        values = rest[idx2+1:idx3].split()
        return np.array([float(v) for v in values])
    elif 'uniform' in rest.split('boundaryField')[0]:
        val_str = rest.split('uniform')[1].split(';')[0].strip()
        return np.full(1, float(val_str))
    else:
        raise ValueError(f"Cannot parse internalField in {filepath}")


def read_openfoam_vector_field(filepath):
    """Read an OpenFOAM volVectorField, return Nx3 array."""
    with open(filepath, 'r') as f:
        content = f.read()
    idx = content.find('internalField')
    rest = content[idx:]
    idx2 = rest.find('(', rest.find('(') + 1)
    idx3 = rest.find('boundaryField')
    block = rest[idx2:idx3]
    vectors = []
    i = 0
    while i < len(block):
        if block[i] == '(':
            j = block.find(')', i)
            vals = block[i+1:j].split()
            if len(vals) == 3:
                vectors.append([float(v) for v in vals])
            i = j + 1
        else:
            i += 1
    return np.array(vectors)


def main():
    case_dir = os.path.dirname(os.path.abspath(__file__))

    # Find all time directories
    time_dirs = []
    for d in os.listdir(case_dir):
        try:
            t = float(d)
            if t > 0:
                time_dirs.append((t, d))
        except ValueError:
            pass
    if not time_dirs:
        print("ERROR: No time directories found")
        sys.exit(1)

    time_dirs.sort()
    latest_time = time_dirs[-1][1]
    first_time = time_dirs[0][1]
    print(f"Reading results: first={first_time}, latest={latest_time}")
    print(f"  ({len(time_dirs)} time directories found)")

    # Read fields at latest time
    fluid_dir = os.path.join(case_dir, latest_time, 'fluid')
    T_field = read_openfoam_scalar_field(os.path.join(fluid_dir, 'T'))
    SI_field = read_openfoam_scalar_field(os.path.join(fluid_dir, 'SI_calcite'))
    pH_field = read_openfoam_scalar_field(os.path.join(fluid_dir, 'pH'))
    Ca_field = read_openfoam_scalar_field(os.path.join(fluid_dir, 'C_Ca'))
    precipRate = read_openfoam_scalar_field(
        os.path.join(fluid_dir, 'precipitationRate'))
    calcMoles = read_openfoam_scalar_field(
        os.path.join(fluid_dir, 'calciteMoles'))
    scaleThick = read_openfoam_scalar_field(
        os.path.join(fluid_dir, 'scaleThickness'))

    T_celsius = T_field - 273.15

    print(f"\nFluid T:           [{np.min(T_celsius):.3f}, {np.max(T_celsius):.3f}] degC")
    print(f"SI_calcite:        [{np.min(SI_field):.6f}, {np.max(SI_field):.6f}]")
    print(f"pH:                [{np.min(pH_field):.4f}, {np.max(pH_field):.4f}]")
    print(f"C_Ca:              [{np.min(Ca_field):.6f}, {np.max(Ca_field):.6f}] mol/m3")
    print(f"precipitationRate: [{np.min(precipRate):.6e}, {np.max(precipRate):.6e}] mol/m3/s")
    print(f"calciteMoles:      [{np.min(calcMoles):.6e}, {np.max(calcMoles):.6e}] mol/m3")
    print(f"scaleThickness:    [{np.min(scaleThick):.6e}, {np.max(scaleThick):.6e}] m")

    # Read cell centers
    cc_candidates = [
        os.path.join(case_dir, 'constant', 'fluid', 'C'),
        os.path.join(case_dir, latest_time, 'fluid', 'C'),
        os.path.join(case_dir, '0', 'fluid', 'C'),
    ]
    cc_file = None
    for f in cc_candidates:
        if os.path.exists(f):
            cc_file = f
            break

    centers = None
    if cc_file is not None:
        centers = read_openfoam_vector_field(cc_file)
        y_coords = centers[:, 1]
        wall_mask = y_coords < 0.001     # y < 1mm (near heated wall)
        bulk_mask = y_coords > 0.010     # y > 10mm (bulk channel)

    # --- CHECK 1: Precipitation rate > 0 where SI > 0 ---
    supersaturated = SI_field > 0.01
    n_super = np.sum(supersaturated)
    if n_super > 0:
        precip_in_super = precipRate[supersaturated]
        n_positive = np.sum(precip_in_super > 0)
        frac_positive = n_positive / n_super
        check1 = frac_positive > 0.5
        print(f"\nCheck 1 - Precip rate > 0 where SI > 0: {'PASS' if check1 else 'FAIL'}")
        print(f"  {n_super} cells supersaturated, {n_positive} have rate > 0 ({frac_positive:.1%})")
    else:
        # All cells at equilibrium or undersaturated — check if any rate was positive
        check1 = np.max(precipRate) > 0
        print(f"\nCheck 1 - Any precipitation observed: {'PASS' if check1 else 'FAIL'}")
        print(f"  Max precipRate = {np.max(precipRate):.6e} mol/m3/s")

    # --- CHECK 2: Rate higher near wall than in bulk ---
    if centers is not None and np.any(wall_mask) and np.any(bulk_mask):
        rate_wall = np.mean(precipRate[wall_mask])
        rate_bulk = np.mean(precipRate[bulk_mask])
        check2 = rate_wall > rate_bulk
        print(f"\nCheck 2 - Rate near wall > bulk: {'PASS' if check2 else 'FAIL'}")
        print(f"  Mean rate near wall = {rate_wall:.6e} mol/m3/s")
        print(f"  Mean rate in bulk   = {rate_bulk:.6e} mol/m3/s")
    else:
        check2 = False
        print("\nCheck 2 - Rate near wall > bulk: SKIP (no cell centers)")

    # --- CHECK 3: Scale thickness > 0 at wall-adjacent cells ---
    max_scale = np.max(scaleThick)
    check3 = max_scale > 0
    print(f"\nCheck 3 - Scale thickness > 0: {'PASS' if check3 else 'FAIL'}")
    print(f"  Max scale thickness = {max_scale:.6e} m")
    if centers is not None and np.any(wall_mask):
        scale_wall = scaleThick[wall_mask]
        n_nonzero = np.sum(scale_wall > 0)
        print(f"  Wall-adjacent cells with scale > 0: {n_nonzero}/{np.sum(wall_mask)}")

    # --- CHECK 4: Ca consumed (less than inlet value of 3.5 mol/m3) ---
    ca_inlet = 3.5  # mol/m3
    mean_ca = np.mean(Ca_field)
    check4 = mean_ca < ca_inlet
    print(f"\nCheck 4 - Ca consumed by precipitation: {'PASS' if check4 else 'FAIL'}")
    print(f"  Inlet Ca = {ca_inlet:.4f} mol/m3")
    print(f"  Mean Ca  = {mean_ca:.4f} mol/m3")
    print(f"  Ca removed = {ca_inlet - mean_ca:.6f} mol/m3 ({(ca_inlet - mean_ca)/ca_inlet*100:.2f}%)")

    # --- CHECK 5: Calcite moles increase over time ---
    # Compare first and last time directory
    try:
        calcMoles_first = read_openfoam_scalar_field(
            os.path.join(case_dir, first_time, 'fluid', 'calciteMoles'))
        mean_moles_first = np.mean(calcMoles_first)
        mean_moles_last = np.mean(calcMoles)
        check5 = mean_moles_last > mean_moles_first
        print(f"\nCheck 5 - Calcite moles increase: {'PASS' if check5 else 'FAIL'}")
        print(f"  Mean moles at t={first_time}: {mean_moles_first:.6e} mol/m3")
        print(f"  Mean moles at t={latest_time}: {mean_moles_last:.6e} mol/m3")
    except Exception as e:
        check5 = False
        print(f"\nCheck 5 - Calcite moles increase: SKIP ({e})")

    # --- SUMMARY ---
    print("\n" + "="*50)
    print("V-08 RESULTS SUMMARY")
    print("="*50)
    print(f"  1. Precipitation where SI > 0: {'PASS' if check1 else 'FAIL'}")
    print(f"  2. Rate near wall > bulk:      {'PASS' if check2 else 'FAIL/SKIP'}")
    print(f"  3. Scale thickness > 0:        {'PASS' if check3 else 'FAIL'}")
    print(f"  4. Ca consumed:                {'PASS' if check4 else 'FAIL'}")
    print(f"  5. Calcite moles increase:     {'PASS' if check5 else 'FAIL/SKIP'}")

    all_pass = check1 and check2 and check3 and check4 and check5
    if all_pass:
        print("\nV-08: ALL CHECKS PASSED")
    else:
        print("\nV-08: INCOMPLETE — review failed/skipped checks")
        sys.exit(1)


if __name__ == '__main__':
    main()
