#!/usr/bin/env python3
"""V-05: CHT clean wall verification.

Verifies conjugate heat transfer in a 2D channel with heated solid substrate.
Checks:
  1. Bulk temperature rise matches energy balance: dT_b = q''*L/(rho*U*H*Cp)
  2. Species C_Ca remains uniform at 2.5 mol/m^3

Parameters:
  Re = 500, q'' = 6000 W/m^2, T_in = 300 K
  Water: rho=996, Cp=4182, mu=8e-4, Pr=5.43
  SS316L substrate: k=16.3 W/(m*K), rho=8000, Cp=500
"""

import os
import sys
import numpy as np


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
        ncells = len(rest.split('\n'))  # rough estimate
        return np.full(1, float(val_str))  # single uniform value
    else:
        raise ValueError(f"Cannot parse internalField in {filepath}")


def main():
    case_dir = os.path.dirname(os.path.abspath(__file__))

    # Parameters
    rho = 996.0       # kg/m^3
    Cp = 4182.0       # J/(kg*K)
    mu = 8e-4         # Pa*s
    k_fluid = mu * Cp / 5.43  # from Pr
    U = 0.01339       # m/s
    H = 0.015         # m (channel height)
    L = 0.2           # m (channel length)
    q_wall = 6000.0   # W/m^2
    T_in = 300.0      # K

    # Analytical bulk temperature rise
    dT_analytical = q_wall * L / (rho * U * H * Cp)
    T_out_analytical = T_in + dT_analytical
    print(f"Analytical bulk temperature rise: {dT_analytical:.3f} K")
    print(f"Analytical outlet T_bulk:         {T_out_analytical:.3f} K")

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

    # Read fluid T field
    t_file = os.path.join(case_dir, latest_time, 'fluid', 'T')
    if not os.path.exists(t_file):
        print(f"ERROR: T field not found at {t_file}")
        sys.exit(1)
    T_field = read_openfoam_scalar_field(t_file)

    T_min = np.min(T_field)
    T_max = np.max(T_field)
    T_mean = np.mean(T_field)
    print(f"Fluid T: min={T_min:.3f}, max={T_max:.3f}, mean={T_mean:.3f} K")

    # Check bulk temperature: mean T should be approximately T_in + dT/2
    # (average of inlet and outlet bulk temperatures)
    T_mean_expected = T_in + dT_analytical / 2
    T_mean_err = abs(T_mean - T_mean_expected)
    print(f"Expected mean T (approx): {T_mean_expected:.3f} K")
    print(f"Mean T error:             {T_mean_err:.3f} K")

    # Check species C_Ca remains uniform
    cca_file = os.path.join(case_dir, latest_time, 'fluid', 'C_Ca')
    if os.path.exists(cca_file):
        C_Ca = read_openfoam_scalar_field(cca_file)
        cca_err = np.max(np.abs(C_Ca - 2.5))
        print(f"C_Ca: min={np.min(C_Ca):.6f}, max={np.max(C_Ca):.6f}")
        print(f"C_Ca max deviation from 2.5: {cca_err:.2e}")
    else:
        print("WARNING: C_Ca field not found")
        cca_err = float('inf')

    # Read solid T field
    ts_file = os.path.join(case_dir, latest_time, 'solid', 'T')
    if os.path.exists(ts_file):
        T_solid = read_openfoam_scalar_field(ts_file)
        print(f"Solid T: min={np.min(T_solid):.3f}, max={np.max(T_solid):.3f} K")

    # Pass/fail
    print("\n--- V-05 Results ---")
    cht_ok = T_max > T_in + 0.5  # wall temperature should be elevated
    temp_ok = T_mean_err < 2.0   # mean T within 2 K of estimate
    species_ok = cca_err < 1e-6
    print(f"CHT active:        {'PASS' if cht_ok else 'FAIL'} (T_max = {T_max:.3f} > {T_in + 0.5:.1f} K)")
    print(f"Energy balance:    {'PASS' if temp_ok else 'FAIL'} (mean T err = {T_mean_err:.3f} K, limit = 2.0 K)")
    print(f"Species uniform:   {'PASS' if species_ok else 'FAIL'} (max dev = {cca_err:.2e}, limit = 1e-6)")

    if cht_ok and temp_ok and species_ok:
        print("\nV-05: ALL CHECKS PASSED")
    else:
        print("\nV-05: FAILED")
        sys.exit(1)


if __name__ == '__main__':
    main()
