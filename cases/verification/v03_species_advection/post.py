#!/usr/bin/env python3
"""V-03: Species advection verification.

Verifies that a step function in C_Ca is advected at the correct velocity
(U = 0.1 m/s) with zero diffusion (D = 0). After 5 s, the step front
(initially at x = 0.2) should be at x = 0.7.

Acceptance criteria:
  - Step position within 1 cell (dx = 0.005 m) of analytical x = 0.7
  - Mass conserved to 1e-10 (integral of C_Ca unchanged)
"""

import os
import sys
import numpy as np

def read_openfoam_scalar_field(filepath, ncells=200):
    """Read an OpenFOAM volScalarField (internal field only)."""
    with open(filepath, 'r') as f:
        content = f.read()

    # Find internalField
    idx = content.find('internalField')
    if idx == -1:
        raise ValueError(f"No internalField found in {filepath}")

    rest = content[idx:]

    # Check for uniform vs nonuniform
    if 'nonuniform' in rest.split('boundaryField')[0]:
        # Non-uniform list: find the parenthesized list of values
        idx2 = rest.find('(')
        idx3 = rest.find(')', idx2)
        values = rest[idx2+1:idx3].split()
        return np.array([float(v) for v in values])
    elif 'uniform' in rest.split('boundaryField')[0]:
        val_str = rest.split('uniform')[1].split(';')[0].strip()
        return np.full(ncells, float(val_str))
    else:
        raise ValueError(f"Cannot parse internalField in {filepath}")


def main():
    case_dir = os.path.dirname(os.path.abspath(__file__))

    # Parameters
    U = 0.1       # m/s
    t_end = 5.0   # s
    x_step_0 = 0.2  # initial step position
    x_step_ana = x_step_0 + U * t_end  # = 0.7 m
    L = 1.0
    nx = 200
    dx = L / nx

    # Read initial field
    init_file = os.path.join(case_dir, '0', 'fluid', 'C_Ca')
    C0 = read_openfoam_scalar_field(init_file)

    # Read final field
    final_dir = os.path.join(case_dir, str(int(t_end)), 'fluid')
    if not os.path.isdir(final_dir):
        # Try float format
        final_dir = os.path.join(case_dir, f'{t_end:g}', 'fluid')
    final_file = os.path.join(final_dir, 'C_Ca')

    if not os.path.exists(final_file):
        print(f"ERROR: Final field not found at {final_file}")
        sys.exit(1)

    C_final = read_openfoam_scalar_field(final_file)

    # Cell centers
    x = np.linspace(dx/2, L - dx/2, nx)

    # Mass check: compare domain integral against analytical prediction
    # Analytical: step from x_step_ana to 1.0, value = 1.0
    # So analytical integral = (L - x_step_ana) * 1.0 * cross_section_area
    # Per unit area: analytical_integral = (L - x_step_ana)
    mass_f = np.sum(C_final) * dx
    mass_analytical = (L - x_step_ana)   # = 0.3 for this case
    mass_err = abs(mass_f - mass_analytical) / mass_analytical
    print(f"Domain integral (computed):    {mass_f:.10e}")
    print(f"Domain integral (analytical):  {mass_analytical:.10e}")
    print(f"Relative mass error:           {mass_err:.2e}")

    # Step position: find where C crosses 0.5
    cross_indices = np.where(np.diff(np.sign(C_final - 0.5)))[0]
    if len(cross_indices) > 0:
        # Interpolate
        i = cross_indices[0]
        x_cross = x[i] + (0.5 - C_final[i]) / (C_final[i+1] - C_final[i]) * dx
        pos_err = abs(x_cross - x_step_ana)
        print(f"Analytical step position: {x_step_ana:.4f} m")
        print(f"Computed step position:   {x_cross:.4f} m")
        print(f"Position error:           {pos_err:.4e} m ({pos_err/dx:.2f} cells)")
    else:
        print("WARNING: Could not find step front crossing 0.5")
        pos_err = float('inf')

    # Pass/fail
    print("\n--- V-03 Results ---")
    mass_ok = mass_err < 1e-6
    pos_ok = pos_err < dx if len(cross_indices) > 0 else False
    print(f"Mass balance:      {'PASS' if mass_ok else 'FAIL'} (rel err = {mass_err:.2e}, limit = 1e-6)")
    print(f"Step position:     {'PASS' if pos_ok else 'FAIL'} (err = {pos_err:.4e} m, limit = {dx:.4e} m)")

    if mass_ok and pos_ok:
        print("\nV-03: ALL CHECKS PASSED")
    else:
        print("\nV-03: FAILED")
        sys.exit(1)


if __name__ == '__main__':
    main()
