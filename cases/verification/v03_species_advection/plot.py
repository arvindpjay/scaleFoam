#!/usr/bin/env python3
"""V-03: Step advection verification plot.

Generates a publication-quality figure showing C_Ca vs x at t=0 and t=5 s,
with the analytical step position marked.
"""

import os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def read_openfoam_scalar_field(filepath, ncells=200):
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

    U = 0.1
    t_end = 5.0
    x_step_0 = 0.2
    x_step_ana = x_step_0 + U * t_end
    L = 1.0
    nx = 200
    dx = L / nx
    x = np.linspace(dx/2, L - dx/2, nx)

    C0 = read_openfoam_scalar_field(os.path.join(case_dir, '0', 'fluid', 'C_Ca'))
    C5 = read_openfoam_scalar_field(os.path.join(case_dir, '5', 'fluid', 'C_Ca'))

    # Analytical step at t=5: C=1 for x >= 0.7, C=0 for x < 0.7
    C_ana = np.where(x >= x_step_ana, 1.0, 0.0)

    fig, ax = plt.subplots(figsize=(6.5, 3.5))

    ax.plot(x * 100, C0, '-', color='0.6', linewidth=1.5, label=r'$t = 0$ s (initial)')
    ax.plot(x * 100, C5, 'k-', linewidth=1.5, label=r'$t = 5$ s (numerical)')
    ax.axvline(x=x_step_ana * 100, color='r', linestyle='--', linewidth=1.0,
               label=f'Analytical front ($x = {x_step_ana*100:.0f}$ cm)')

    ax.set_xlabel('$x$ (cm)')
    ax.set_ylabel('$C_{Ca}$ (mol/m$^3$)')
    ax.set_xlim(0, 100)
    ax.set_ylim(-0.05, 1.15)
    ax.legend(loc='upper left', fontsize=9, framealpha=0.9)
    ax.set_title('V-03: Step Advection ($U = 0.1$ m/s, $D = 0$)', fontsize=11)

    # Annotate position error
    cross_idx = np.where(np.diff(np.sign(C5 - 0.5)))[0]
    if len(cross_idx) > 0:
        i = cross_idx[0]
        x_cross = x[i] + (0.5 - C5[i]) / (C5[i+1] - C5[i]) * dx
        pos_err = abs(x_cross - x_step_ana)
        ax.annotate(f'Position error: {pos_err/dx:.2f} cells',
                    xy=(x_cross * 100, 0.5), xytext=(50, 0.7),
                    fontsize=8, arrowprops=dict(arrowstyle='->', color='0.4'),
                    color='0.3')

    fig.tight_layout()
    outpath = os.path.join(case_dir, 'v03_advection.pdf')
    fig.savefig(outpath, dpi=300)
    fig.savefig(outpath.replace('.pdf', '.png'), dpi=200)
    print(f"Saved: {outpath}")
    plt.close()


if __name__ == '__main__':
    main()
