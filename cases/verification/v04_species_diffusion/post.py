#!/usr/bin/env python3
"""V-04: Species diffusion verification.

Verifies that a Gaussian concentration pulse diffuses according to the
analytical solution: sigma(t)^2 = sigma_0^2 + 2*D*t

Parameters:
  D = 1e-5 m^2/s, U = 0, sigma_0 = 0.02 m, x_0 = 0.5 m, t = 1 s

Acceptance criteria:
  - L2 error < 1e-4 (relative to peak)
  - Mass conserved (domain integral unchanged)
"""

import os
import sys
import numpy as np


def read_openfoam_scalar_field(filepath, ncells=400):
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
        return np.full(ncells, float(val_str))
    else:
        raise ValueError(f"Cannot parse internalField in {filepath}")


def main():
    case_dir = os.path.dirname(os.path.abspath(__file__))

    # Parameters
    D = 1e-5
    t_end = 1.0
    x0 = 0.5
    sigma0 = 0.02
    L = 1.0
    nx = 400
    dx = L / nx
    x = np.linspace(dx/2, L - dx/2, nx)

    # Analytical solution at t_end
    sigma_t = np.sqrt(sigma0**2 + 2*D*t_end)
    C_analytical = (sigma0/sigma_t) * np.exp(-0.5 * ((x - x0)/sigma_t)**2)

    # Read initial field
    init_file = os.path.join(case_dir, '0', 'fluid', 'C_Ca')
    C0 = read_openfoam_scalar_field(init_file)

    # Read final field
    final_dir = os.path.join(case_dir, str(int(t_end)), 'fluid')
    if not os.path.isdir(final_dir):
        final_dir = os.path.join(case_dir, f'{t_end:g}', 'fluid')
    final_file = os.path.join(final_dir, 'C_Ca')

    if not os.path.exists(final_file):
        print(f"ERROR: Final field not found at {final_file}")
        sys.exit(1)

    C_final = read_openfoam_scalar_field(final_file)

    # L2 error (normalized by peak of analytical)
    peak_ana = np.max(C_analytical)
    l2_err = np.sqrt(np.sum((C_final - C_analytical)**2) * dx) / peak_ana
    print(f"Analytical sigma(t): {sigma_t:.6f} m (sigma_0 = {sigma0})")
    print(f"Analytical peak:     {peak_ana:.6f}")
    print(f"Computed peak:       {np.max(C_final):.6f}")
    print(f"L2 error (norm):     {l2_err:.2e}")

    # Mass conservation
    mass_0 = np.sum(C0) * dx
    mass_f = np.sum(C_final) * dx
    mass_err = abs(mass_f - mass_0) / mass_0 if mass_0 > 0 else 0
    print(f"Initial mass:        {mass_0:.10e}")
    print(f"Final mass:          {mass_f:.10e}")
    print(f"Relative mass error: {mass_err:.2e}")

    # Pass/fail
    print("\n--- V-04 Results ---")
    l2_ok = l2_err < 1e-4
    mass_ok = mass_err < 1e-6
    print(f"L2 error:          {'PASS' if l2_ok else 'FAIL'} (err = {l2_err:.2e}, limit = 1e-4)")
    print(f"Mass conservation: {'PASS' if mass_ok else 'FAIL'} (rel err = {mass_err:.2e}, limit = 1e-6)")

    if l2_ok and mass_ok:
        print("\nV-04: ALL CHECKS PASSED")
    else:
        print("\nV-04: FAILED")
        sys.exit(1)


if __name__ == '__main__':
    main()
