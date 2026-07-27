#!/usr/bin/env python3
"""V-07: Non-isothermal equilibrium verification.

Verifies that scaleFoam's thermal coupling (T -> PhreeqcRM) produces
correct temperature-dependent equilibrium with calcite.

With EQUILIBRIUM_PHASES active, PhreeqcRM maintains calcite equilibrium
at each cell's local temperature. At higher T, Ksp drops, causing more
calcite precipitation and lower Ca/C(4) concentrations.

Acceptance criteria:
  1. Ca varies spatially — not uniform (confirms T modifies chemistry)
  2. SI_calcite ~ 0 everywhere (equilibrium maintained at each local T)
  3. pH varies with temperature (speciation responds to T)
  4. Ca lower near heated wall than in bulk (retrograde solubility)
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


def run_phreeqc_equilibrium_batch(temperatures, ca_mmol=3.5, c4_mmol=3.5,
                                   na_mmol=3.5, cl_mmol=3.5):
    """Run PHREEQC batch: equilibrate inlet solution with calcite at each T.

    Uses IPhreeqc SELECTED_OUTPUT to extract post-equilibration values.
    Returns (ca_eq, c4_eq, ph_eq) arrays in mol/m3, mol/m3, and pH units.
    """
    try:
        from phreeqpython import PhreeqPython
    except ImportError:
        print("WARNING: phreeqpython not installed.")
        return None, None, None

    pp = PhreeqPython()
    n = len(temperatures)
    ca_eq = np.zeros(n)
    c4_eq = np.zeros(n)
    ph_eq = np.zeros(n)

    # Build a single input string with all temperatures
    # Each gets its own SOLUTION + EQUILIBRIUM_PHASES block
    input_blocks = []
    for i, T in enumerate(temperatures):
        sol_num = i + 1
        input_blocks.append(f"""
SOLUTION {sol_num}
    temp {T:.4f}
    pressure 1.0
    pH 7.0 charge
    units mmol/kgw
    Ca {ca_mmol}
    C(4) {c4_mmol} as HCO3
    Na {na_mmol}
    Cl {cl_mmol}
EQUILIBRIUM_PHASES {sol_num}
    Calcite 0.0 0.0
SELECTED_OUTPUT {sol_num}
    -reset false
    -totals Ca C(4)
    -pH true
    -si Calcite
END
""")

    full_input = "\n".join(input_blocks)

    try:
        pp.ip.run_string(full_input)
        out = pp.ip.get_selected_output_array()

        if len(out) < 2:
            print("WARNING: No SELECTED_OUTPUT data returned")
            return None, None, None

        # Header row: ['pH', 'Ca(mol/kgw)', 'C(4)(mol/kgw)', 'si_Calcite']
        # Each solution produces 2 data rows: initial + after equilibration
        # We want the equilibrated rows (even indices: 2, 4, 6, ...)
        data_rows = out[1:]  # skip header
        for i in range(n):
            eq_row_idx = 2 * i + 1  # equilibrated result (second of each pair)
            if eq_row_idx < len(data_rows):
                row = data_rows[eq_row_idx]
                ph_eq[i] = float(row[0])
                ca_eq[i] = float(row[1]) * 1000.0  # mol/kgw -> mmol/kgw ≈ mol/m3
                c4_eq[i] = float(row[2]) * 1000.0
            else:
                ca_eq[i] = np.nan
                c4_eq[i] = np.nan
                ph_eq[i] = np.nan

    except Exception as e:
        print(f"WARNING: PHREEQC batch failed: {e}")
        return None, None, None

    return ca_eq, c4_eq, ph_eq


def main():
    case_dir = os.path.dirname(os.path.abspath(__file__))

    # Find latest time directory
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
    print(f"Reading results from t = {latest_time}")

    # Read fields
    T_field = read_openfoam_scalar_field(
        os.path.join(case_dir, latest_time, 'fluid', 'T'))
    SI_field = read_openfoam_scalar_field(
        os.path.join(case_dir, latest_time, 'fluid', 'SI_calcite'))
    pH_field = read_openfoam_scalar_field(
        os.path.join(case_dir, latest_time, 'fluid', 'pH'))
    Ca_field = read_openfoam_scalar_field(
        os.path.join(case_dir, latest_time, 'fluid', 'C_Ca'))
    C4_field = read_openfoam_scalar_field(
        os.path.join(case_dir, latest_time, 'fluid', 'C_C4'))

    T_celsius = T_field - 273.15

    print(f"\nFluid T:     [{np.min(T_celsius):.3f}, {np.max(T_celsius):.3f}] degC")
    print(f"SI_calcite:  [{np.min(SI_field):.6f}, {np.max(SI_field):.6f}]")
    print(f"pH:          [{np.min(pH_field):.6f}, {np.max(pH_field):.6f}]")
    print(f"C_Ca:        [{np.min(Ca_field):.6f}, {np.max(Ca_field):.6f}] mol/m3")
    print(f"C_C4:        [{np.min(C4_field):.6f}, {np.max(C4_field):.6f}] mol/m3")

    # --- CHECK 1: Ca varies spatially ---
    ca_range = np.max(Ca_field) - np.min(Ca_field)
    ca_varies = ca_range > 0.001
    print(f"\nCheck 1 - Ca varies spatially: {'PASS' if ca_varies else 'FAIL'}")
    print(f"  Ca range = {ca_range:.6f} mol/m3 (need > 0.001)")

    # --- CHECK 2: SI ~ 0 everywhere (equilibrium maintained) ---
    max_si = np.max(np.abs(SI_field))
    si_zero = max_si < 0.01
    print(f"\nCheck 2 - SI ~ 0 (equilibrium): {'PASS' if si_zero else 'FAIL'}")
    print(f"  max |SI| = {max_si:.6f} (need < 0.01)")

    # --- CHECK 3: pH varies with temperature ---
    ph_range = np.max(pH_field) - np.min(pH_field)
    ph_varies = ph_range > 0.01
    print(f"\nCheck 3 - pH varies: {'PASS' if ph_varies else 'FAIL'}")
    print(f"  pH range = {ph_range:.6f} (need > 0.01)")

    # --- CHECK 4: Ca lower near heated wall (retrograde) ---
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

    retrograde = False
    if cc_file is not None:
        centers = read_openfoam_vector_field(cc_file)
        y_coords = centers[:, 1]
        wall_mask = y_coords < 0.001
        bulk_mask = y_coords > 0.01

        if np.any(wall_mask) and np.any(bulk_mask):
            ca_wall = np.mean(Ca_field[wall_mask])
            ca_bulk = np.mean(Ca_field[bulk_mask])
            retrograde = ca_wall < ca_bulk
            print(f"\nCheck 4 - Retrograde (Ca lower near wall): {'PASS' if retrograde else 'FAIL'}")
            print(f"  Ca near wall = {ca_wall:.6f} mol/m3")
            print(f"  Ca in bulk   = {ca_bulk:.6f} mol/m3")
    else:
        print("\nCheck 4 - Retrograde: SKIP (no cell centers)")

    # --- BATCH REFERENCE (informational, for plotting) ---
    T_binned = np.round(T_celsius * 2) / 2
    unique_T = np.unique(T_binned)
    print(f"\nRunning PHREEQC batch at {len(unique_T)} temperature bins...")

    ca_batch, c4_batch, ph_batch = run_phreeqc_equilibrium_batch(unique_T)

    if ca_batch is not None:
        ca_at_low = ca_batch[np.argmin(np.abs(unique_T - 27))]
        ca_at_high = ca_batch[np.argmin(np.abs(unique_T - 65))]
        print(f"  Batch Ca at ~27C = {ca_at_low:.4f} mol/m3")
        print(f"  Batch Ca at ~65C = {ca_at_high:.4f} mol/m3")
        if ca_at_high < ca_at_low:
            print(f"  Batch confirms retrograde solubility")

        ref_file = os.path.join(case_dir, 'phreeqc_batch_reference.csv')
        np.savetxt(ref_file,
                   np.column_stack([unique_T, ca_batch, c4_batch, ph_batch]),
                   header='T_degC\tCa_eq_mol_m3\tC4_eq_mol_m3\tpH',
                   delimiter='\t', fmt='%.6f')
        print(f"  Saved batch reference to {os.path.basename(ref_file)}")

    # --- SUMMARY ---
    print("\n" + "="*50)
    print("V-07 RESULTS SUMMARY")
    print("="*50)
    print(f"  1. Ca varies spatially:     {'PASS' if ca_varies else 'FAIL'}")
    print(f"  2. SI ~ 0 (equilibrium):    {'PASS' if si_zero else 'FAIL'}")
    print(f"  3. pH varies:               {'PASS' if ph_varies else 'FAIL'}")
    print(f"  4. Retrograde (Ca pattern): {'PASS' if retrograde else 'FAIL/SKIP'}")

    all_pass = ca_varies and si_zero and ph_varies and retrograde
    if all_pass:
        print("\nV-07: ALL CHECKS PASSED")
    else:
        print("\nV-07: INCOMPLETE — review failed/skipped checks")
        sys.exit(1)


if __name__ == '__main__':
    main()
