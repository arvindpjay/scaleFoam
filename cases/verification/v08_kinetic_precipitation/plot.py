#!/usr/bin/env python3
"""V-08: Generate verification plots for kinetic precipitation.

Produces:
  1. Precipitation rate vs y-position (shows wall enhancement)
  2. Axial profiles: T(x), Ca(x), precipRate(x) near-wall vs centerline
  3. Scale thickness along wall interface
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
    fluid_dir = os.path.join(case_dir, latest_time, 'fluid')
    T_field = read_openfoam_scalar_field(os.path.join(fluid_dir, 'T'))
    Ca_field = read_openfoam_scalar_field(os.path.join(fluid_dir, 'C_Ca'))
    precipRate = read_openfoam_scalar_field(
        os.path.join(fluid_dir, 'precipitationRate'))
    scaleThick = read_openfoam_scalar_field(
        os.path.join(fluid_dir, 'scaleThickness'))
    SI_field = read_openfoam_scalar_field(os.path.join(fluid_dir, 'SI_calcite'))

    T_celsius = T_field - 273.15

    # Read cell centers
    cc_candidates = [
        os.path.join(case_dir, 'constant', 'fluid', 'C'),
        os.path.join(case_dir, latest_time, 'fluid', 'C'),
    ]
    cc_file = None
    for f in cc_candidates:
        if os.path.exists(f):
            cc_file = f
            break
    if cc_file is None:
        print("ERROR: Cell centers not found")
        sys.exit(1)
    centers = read_openfoam_vector_field(cc_file)
    x_coords = centers[:, 0] * 1000  # mm
    y_coords = centers[:, 1] * 1000  # mm

    # Masks
    wall_mask = y_coords < 1.0      # y < 1mm
    centerline_mask = np.abs(y_coords - 7.5) < 0.5  # channel center

    # --- PLOT 1: Precipitation rate and T across channel (mid-length) ---
    mid_x_mask = np.abs(x_coords - 100) < 5  # x ~ 100mm
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))

    if np.any(mid_x_mask):
        idx = np.argsort(y_coords[mid_x_mask])
        ax1.plot(y_coords[mid_x_mask][idx], precipRate[mid_x_mask][idx],
                 'b-o', markersize=3)
        ax1.set_xlabel('y (mm)')
        ax1.set_ylabel('Precipitation rate (mol/m\u00b3/s)')
        ax1.set_title(f'Rate across channel at x=100mm, t={latest_time}s')
        ax1.grid(True, alpha=0.3)

        ax2.plot(y_coords[mid_x_mask][idx], T_celsius[mid_x_mask][idx],
                 'r-o', markersize=3)
        ax2.set_xlabel('y (mm)')
        ax2.set_ylabel('T (\u00b0C)')
        ax2.set_title(f'Temperature across channel at x=100mm')
        ax2.grid(True, alpha=0.3)

    fig.tight_layout()
    fig.savefig(os.path.join(case_dir, 'v08_cross_section.png'), dpi=150)
    plt.close(fig)
    print("Saved: v08_cross_section.png")

    # --- PLOT 2: Axial profiles (T, Ca, precipRate) ---
    fig, axes = plt.subplots(3, 1, figsize=(10, 10), sharex=True)

    for mask, label, color in [(wall_mask, 'Near wall', 'r'),
                                (centerline_mask, 'Centerline', 'b')]:
        if not np.any(mask):
            continue
        idx = np.argsort(x_coords[mask])

        axes[0].plot(x_coords[mask][idx], T_celsius[mask][idx],
                     color=color, label=label)
        axes[1].plot(x_coords[mask][idx], Ca_field[mask][idx],
                     color=color, label=label)
        axes[2].plot(x_coords[mask][idx], precipRate[mask][idx],
                     color=color, label=label)

    axes[0].set_ylabel('T (\u00b0C)')
    axes[0].set_title(f'V-08: Axial profiles at t={latest_time}s')
    axes[0].legend()
    axes[0].grid(True, alpha=0.3)

    axes[1].set_ylabel('Ca (mol/m\u00b3)')
    axes[1].legend()
    axes[1].grid(True, alpha=0.3)

    axes[2].set_ylabel('Precip rate (mol/m\u00b3/s)')
    axes[2].set_xlabel('x (mm)')
    axes[2].legend()
    axes[2].grid(True, alpha=0.3)

    fig.tight_layout()
    fig.savefig(os.path.join(case_dir, 'v08_axial_profiles.png'), dpi=150)
    plt.close(fig)
    print("Saved: v08_axial_profiles.png")

    # --- PLOT 3: Scale thickness along wall ---
    # Trim first 8 mm (inlet boundary artifact): SNIA operator splitting produces
    # artificial scale accumulation in entry-region cells due to one-way
    # accumulation gate + steep transient gradients at the inlet.
    X_TRIM_MM = 20.0
    if np.any(wall_mask):
        fig, ax = plt.subplots(figsize=(8, 4))
        idx = np.argsort(x_coords[wall_mask])
        x_wall = x_coords[wall_mask][idx]
        d_wall = scaleThick[wall_mask][idx] * 1e6
        trim = x_wall >= X_TRIM_MM
        ax.plot(x_wall[trim], d_wall[trim], 'k-o', markersize=3)
        ax.set_xlabel('x (mm)')
        ax.set_ylabel('Scale thickness (\u03bcm)')
        ax.set_title(f'V-08: Scale thickness at fluid-solid interface, t={latest_time}s')
        ax.grid(True, alpha=0.3)
        fig.tight_layout()
        fig.savefig(os.path.join(case_dir, 'v08_scale_thickness.png'), dpi=150)
        plt.close(fig)
        print("Saved: v08_scale_thickness.png")

    # --- PLOT 4: 2D contour of precipitation rate ---
    fig, axes = plt.subplots(2, 1, figsize=(12, 6))

    # Use scatter for irregular grid
    n = len(x_coords)
    sc = axes[0].scatter(x_coords, y_coords, c=precipRate, s=5,
                          cmap='hot_r', edgecolors='none')
    plt.colorbar(sc, ax=axes[0], label='Precip rate (mol/m\u00b3/s)')
    axes[0].set_ylabel('y (mm)')
    axes[0].set_title(f'V-08: Precipitation rate at t={latest_time}s')
    axes[0].set_aspect('equal')

    sc2 = axes[1].scatter(x_coords, y_coords, c=T_celsius, s=5,
                           cmap='hot', edgecolors='none')
    plt.colorbar(sc2, ax=axes[1], label='T (\u00b0C)')
    axes[1].set_xlabel('x (mm)')
    axes[1].set_ylabel('y (mm)')
    axes[1].set_title(f'Temperature at t={latest_time}s')
    axes[1].set_aspect('equal')

    fig.tight_layout()
    fig.savefig(os.path.join(case_dir, 'v08_contours.png'), dpi=150)
    plt.close(fig)
    print("Saved: v08_contours.png")


if __name__ == '__main__':
    main()
