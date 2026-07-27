#!/usr/bin/env python3
"""V-07: Generate verification plots for non-isothermal equilibrium.

Produces:
  1. Ca vs T: coupled solver points + PHREEQC batch reference curve
  2. Axial profiles: T(x), Ca(x), pH(x) along centerline and near-wall
"""

import os
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def read_openfoam_scalar_field(filepath):
    """Read an OpenFOAM volScalarField (internal field only)."""
    with open(filepath, 'r') as f:
        content = f.read()

    idx = content.find('internalField')
    if idx == -1:
        raise ValueError(f"No internalField found in {filepath}")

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
    if idx == -1:
        raise ValueError(f"No internalField found in {filepath}")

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

    # Find latest time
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

    # Read fields
    T_field = read_openfoam_scalar_field(
        os.path.join(case_dir, latest_time, 'fluid', 'T'))
    Ca_field = read_openfoam_scalar_field(
        os.path.join(case_dir, latest_time, 'fluid', 'C_Ca'))
    pH_field = read_openfoam_scalar_field(
        os.path.join(case_dir, latest_time, 'fluid', 'pH'))

    T_celsius = T_field - 273.15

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
    if cc_file is None:
        print("ERROR: Cell centers not found. Run: postProcess -func writeCellCentres -region fluid")
        sys.exit(1)
    centers = read_openfoam_vector_field(cc_file)
    x_coords = centers[:, 0] * 1000  # mm
    y_coords = centers[:, 1] * 1000  # mm

    # Centerline: middle of channel (y ~ 7.5 mm)
    y_center = 7.5
    tol = 0.5
    centerline_mask = np.abs(y_coords - y_center) < tol

    # Wall-adjacent: y < 1 mm
    wall_mask = y_coords < 1.0

    # Load batch reference if available
    ref_file = os.path.join(case_dir, 'phreeqc_batch_reference.csv')
    has_ref = os.path.exists(ref_file)
    if has_ref:
        ref_data = np.loadtxt(ref_file, delimiter='\t')
        ref_T = ref_data[:, 0]
        ref_Ca = ref_data[:, 1]
        ref_pH = ref_data[:, 3]

    # --- PLOT 1: Ca vs T (key verification plot) ---
    fig, ax = plt.subplots(figsize=(8, 5))

    n_cells = len(T_celsius)
    step = max(1, n_cells // 500)
    ax.scatter(T_celsius[::step], Ca_field[::step],
               s=5, alpha=0.3, color='steelblue', label='scaleFoam cells')

    if has_ref:
        ax.plot(ref_T, ref_Ca, 'r-', linewidth=2, label='PHREEQC batch reference')

    ax.set_xlabel('Temperature (\u00b0C)')
    ax.set_ylabel('Ca (mol/m\u00b3)')
    ax.set_title('V-07: Equilibrium Ca vs Temperature (retrograde solubility)')
    ax.legend()
    ax.grid(True, alpha=0.3)
    fig.tight_layout()
    fig.savefig(os.path.join(case_dir, 'v07_ca_vs_temperature.png'), dpi=150)
    fig.savefig(os.path.join(case_dir, 'v07_ca_vs_temperature.pdf'))
    plt.close(fig)
    print("Saved: v07_ca_vs_temperature.png/pdf")

    # --- PLOT 2: Axial profiles (T, Ca, pH) ---
    fig, axes = plt.subplots(3, 1, figsize=(10, 10), sharex=True)

    # Temperature
    ax = axes[0]
    if np.any(centerline_mask):
        idx_c = np.argsort(x_coords[centerline_mask])
        ax.plot(x_coords[centerline_mask][idx_c], T_celsius[centerline_mask][idx_c],
                'b-', label='Centerline')
    if np.any(wall_mask):
        idx_w = np.argsort(x_coords[wall_mask])
        ax.plot(x_coords[wall_mask][idx_w], T_celsius[wall_mask][idx_w],
                'r-', label='Near wall')
    ax.set_ylabel('T (\u00b0C)')
    ax.set_title('V-07: Axial profiles')
    ax.legend()
    ax.grid(True, alpha=0.3)

    # Ca
    ax = axes[1]
    if np.any(centerline_mask):
        ax.plot(x_coords[centerline_mask][idx_c], Ca_field[centerline_mask][idx_c],
                'b-', label='Centerline')
    if np.any(wall_mask):
        ax.plot(x_coords[wall_mask][idx_w], Ca_field[wall_mask][idx_w],
                'r-', label='Near wall')
    ax.set_ylabel('Ca (mol/m\u00b3)')
    ax.legend()
    ax.grid(True, alpha=0.3)

    # pH
    ax = axes[2]
    if np.any(centerline_mask):
        ax.plot(x_coords[centerline_mask][idx_c], pH_field[centerline_mask][idx_c],
                'b-', label='Centerline')
    if np.any(wall_mask):
        ax.plot(x_coords[wall_mask][idx_w], pH_field[wall_mask][idx_w],
                'r-', label='Near wall')
    ax.set_xlabel('x (mm)')
    ax.set_ylabel('pH')
    ax.legend()
    ax.grid(True, alpha=0.3)

    fig.tight_layout()
    fig.savefig(os.path.join(case_dir, 'v07_axial_profiles.png'), dpi=150)
    fig.savefig(os.path.join(case_dir, 'v07_axial_profiles.pdf'))
    plt.close(fig)
    print("Saved: v07_axial_profiles.png/pdf")


if __name__ == '__main__':
    main()
