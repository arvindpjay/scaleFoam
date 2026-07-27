#!/usr/bin/env python3
"""V-04: Gaussian diffusion verification plot.

Generates a publication-quality figure showing C_Ca vs x at t=0 and t=1 s,
overlaid with the analytical Gaussian solution.
"""

import os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def read_openfoam_scalar_field(filepath, ncells=400):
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
        return np.full(ncells, float(val_str))


def main():
    case_dir = os.path.dirname(os.path.abspath(__file__))

    D = 1e-5
    t_end = 1.0
    x0 = 0.5
    sigma0 = 0.02
    L = 1.0
    nx = 400
    dx = L / nx
    x = np.linspace(dx/2, L - dx/2, nx)

    C0 = read_openfoam_scalar_field(os.path.join(case_dir, '0', 'fluid', 'C_Ca'))
    C1 = read_openfoam_scalar_field(os.path.join(case_dir, '1', 'fluid', 'C_Ca'))

    # Analytical Gaussian at t=1 (matches post.py formula: peak = sigma0/sigma_t)
    sigma_t = np.sqrt(sigma0**2 + 2 * D * t_end)
    C_ana = (sigma0 / sigma_t) * np.exp(-0.5 * ((x - x0) / sigma_t)**2)

    # L2 error (normalized by peak, matching post.py)
    peak_ana = np.max(C_ana)
    L2 = np.sqrt(np.sum((C1 - C_ana)**2) * dx) / peak_ana

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 3.8))

    # Left panel: profiles
    ax1.plot(x * 100, C0, '-', color='0.6', linewidth=1.5, label=r'$t = 0$ s (initial)')
    ax1.plot(x * 100, C1, 'k-', linewidth=1.5, label=r'$t = 1$ s (numerical)')
    ax1.plot(x * 100, C_ana, 'r--', linewidth=1.5, label=r'$t = 1$ s (analytical)')

    ax1.set_xlabel('$x$ (cm)')
    ax1.set_ylabel('$C_{Ca}$ (mol/m$^3$)')
    ax1.set_xlim(35, 65)
    ax1.set_ylim(-0.05, 1.15)
    ax1.legend(loc='upper right', fontsize=9, framealpha=0.9)
    ax1.set_title('V-04: Gaussian Diffusion ($D = 10^{-5}$ m$^2$/s)', fontsize=11)
    ax1.annotate(f'$L_2$ error = {L2:.2e}',
                 xy=(0.05, 0.92), xycoords='axes fraction', fontsize=9,
                 bbox=dict(boxstyle='round,pad=0.3', facecolor='wheat', alpha=0.8))

    # Right panel: error distribution
    error = C1 - C_ana
    ax2.plot(x * 100, error * 1e3, 'k-', linewidth=1.0)
    ax2.axhline(y=0, color='0.7', linewidth=0.5)
    ax2.set_xlabel('$x$ (cm)')
    ax2.set_ylabel('Error ($\\times 10^{-3}$ mol/m$^3$)')
    ax2.set_xlim(35, 65)
    ax2.set_title('Numerical $-$ Analytical', fontsize=11)

    fig.tight_layout()
    outpath = os.path.join(case_dir, 'v04_diffusion.pdf')
    fig.savefig(outpath, dpi=300)
    fig.savefig(outpath.replace('.pdf', '.png'), dpi=200)
    print(f"Saved: {outpath}")
    plt.close()


if __name__ == '__main__':
    main()
