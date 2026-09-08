#!/usr/bin/env python3
"""Post-processing for W-01 Engesgaard-Kipp benchmark.
Plots Ca and C(4) profiles at multiple times, with optional PHREEQC reference."""

import os
import re
import numpy as np
import matplotlib.pyplot as plt

def read_of_field(casedir, time, field, ncells=40):
    """Read an OpenFOAM volScalarField from time/fluid/field."""
    fpath = os.path.join(casedir, str(time), 'fluid', field)
    with open(fpath) as f:
        content = f.read()
    if 'nonuniform' in content:
        vals_str = content.split('List<scalar>')[1].split(')')[0]
        vals = re.findall(r'[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?', vals_str)
        return np.array([float(v) for v in vals[1:]])  # skip count
    else:
        m = re.search(r'uniform\s+([-+]?\d*\.?\d+(?:[eE][-+]?\d+)?)',
                       content.split('internalField')[1])
        return np.full(ncells, float(m.group(1)))

def read_phreeqc_reference(csvfile):
    """Read PHREEQC SELECTED_OUTPUT CSV file."""
    if not os.path.exists(csvfile):
        return None
    data = np.genfromtxt(csvfile, delimiter='\t', skip_header=1, names=True)
    return data

# Case parameters
casedir = os.path.dirname(os.path.abspath(__file__))
ncells = 40
L = 1.0
dx = L / ncells
x = np.linspace(dx/2, L - dx/2, ncells)
times = [200, 400, 600, 800, 1000]

# Read OpenFOAM results
fig, axes = plt.subplots(2, 1, figsize=(10, 8), sharex=True)

colors = plt.cm.viridis(np.linspace(0.2, 0.9, len(times)))

for idx, t in enumerate(times):
    tdir = os.path.join(casedir, str(t))
    if not os.path.isdir(os.path.join(tdir, 'fluid')):
        continue
    ca = read_of_field(casedir, t, 'C_Ca', ncells)
    c4 = read_of_field(casedir, t, 'C_C4', ncells)

    axes[0].plot(x, ca, '-o', color=colors[idx], markersize=3,
                 label=f't = {t} s')
    axes[1].plot(x, c4, '-o', color=colors[idx], markersize=3,
                 label=f't = {t} s')

# Try to overlay PHREEQC reference
ref = read_phreeqc_reference(os.path.join(casedir, 'phreeqc_reference.csv'))
if ref is not None:
    ref_times = np.unique(ref['time'])
    for idx, t in enumerate(times):
        closest = ref_times[np.argmin(np.abs(ref_times - t))]
        mask = ref['time'] == closest
        if np.any(mask):
            xref = ref['dist_x'][mask]
            ca_ref = ref['Ca_mol_kgw'][mask] * 1000  # mmol/kgw -> mol/m3
            c4_ref = ref['C4_mol_kgw'][mask] * 1000
            axes[0].plot(xref, ca_ref, '--', color=colors[idx], alpha=0.6)
            axes[1].plot(xref, c4_ref, '--', color=colors[idx], alpha=0.6)

axes[0].set_ylabel('Ca (mol/m$^3$)')
axes[0].set_title('W-01: CaCl$_2$ displacing NaHCO$_3$ — Calcite precipitation front')
axes[0].legend(fontsize=8, ncol=2)
axes[0].grid(True, alpha=0.3)
axes[0].set_ylim(-0.5, 6)

axes[1].set_ylabel('C(4) (mol/m$^3$)')
axes[1].set_xlabel('Position (m)')
axes[1].legend(fontsize=8, ncol=2)
axes[1].grid(True, alpha=0.3)
axes[1].set_ylim(-0.5, 12)

plt.tight_layout()
plt.savefig(os.path.join(casedir, 'w01_reactive_front.pdf'), bbox_inches='tight')
plt.savefig(os.path.join(casedir, 'w01_reactive_front.png'), dpi=150, bbox_inches='tight')
print('Saved: w01_reactive_front.pdf, w01_reactive_front.png')

# Also plot SI and pH
fig2, axes2 = plt.subplots(2, 1, figsize=(10, 8), sharex=True)

for idx, t in enumerate(times):
    tdir = os.path.join(casedir, str(t))
    if not os.path.isdir(os.path.join(tdir, 'fluid')):
        continue
    si = read_of_field(casedir, t, 'SI_calcite', ncells)
    ph = read_of_field(casedir, t, 'pH', ncells)

    axes2[0].plot(x, si, '-o', color=colors[idx], markersize=3,
                  label=f't = {t} s')
    axes2[1].plot(x, ph, '-o', color=colors[idx], markersize=3,
                  label=f't = {t} s')

axes2[0].set_ylabel('SI$_{\\rm calcite}$')
axes2[0].set_title('W-01: Saturation index and pH profiles')
axes2[0].axhline(y=0, color='k', linestyle=':', alpha=0.5, label='SI = 0 (equilibrium)')
axes2[0].legend(fontsize=8, ncol=2)
axes2[0].grid(True, alpha=0.3)

axes2[1].set_ylabel('pH')
axes2[1].set_xlabel('Position (m)')
axes2[1].legend(fontsize=8, ncol=2)
axes2[1].grid(True, alpha=0.3)

plt.tight_layout()
plt.savefig(os.path.join(casedir, 'w01_si_ph.pdf'), bbox_inches='tight')
plt.savefig(os.path.join(casedir, 'w01_si_ph.png'), dpi=150, bbox_inches='tight')
print('Saved: w01_si_ph.pdf, w01_si_ph.png')
