#!/usr/bin/env python3
"""
W-05: Axial profiles of scale thickness, T_wall, and precipitation rate
at 6h intervals for wall and surface chemistryTemperature modes.
"""
import os, re
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

CASE_DIR = os.path.dirname(os.path.abspath(__file__))
KAPPA = 2.0
TEMP_MODELS = ['wall', 'surface']
WRITE_TIMES = [21600, 43200, 64800, 86400]
TIME_LABELS = ['6 h', '12 h', '18 h', '24 h']
COLORS = ['#1f77b4', '#ff7f0e', '#2ca02c', '#d62728']


def read_of_scalar_field(filepath):
    """Read an OpenFOAM volScalarField internal field."""
    with open(filepath, 'r', errors='replace') as f:
        text = f.read()
    # Find internalField
    m = re.search(r'internalField\s+nonuniform\s+List<scalar>\s*\n(\d+)\s*\n\(', text)
    if not m:
        # Try uniform
        m = re.search(r'internalField\s+uniform\s+([\d.eE+-]+)', text)
        if m:
            return None  # uniform field, need count
        return None
    n = int(m.group(1))
    start = m.end()
    end = text.find(')', start)
    values = np.array([float(x) for x in text[start:end].split()])
    return values


def read_of_patch_field(filepath, patch_name):
    """Read the value field from a specific boundary patch."""
    with open(filepath, 'r', errors='replace') as f:
        text = f.read()
    # Find the patch in boundaryField
    pidx = text.find(patch_name, text.find('boundaryField'))
    if pidx < 0:
        return None
    # Find 'value' after the patch name
    vidx = text.find('value', pidx)
    if vidx < 0 or vidx > pidx + 2000:
        return None
    # Check for uniform
    um = re.search(r'uniform\s+([\d.eE+-]+)', text[vidx:vidx+200])
    if um:
        return float(um.group(1))
    # nonuniform
    nm = re.search(r'nonuniform\s+List<scalar>\s*\n(\d+)\s*\n\(', text[vidx:])
    if not nm:
        return None
    n = int(nm.group(1))
    start = vidx + nm.end()
    end = text.find(')', start)
    values = np.array([float(x) for x in text[start:end].split()])
    return values


# --- Read mesh coordinates ---
cx = read_of_scalar_field(os.path.join(CASE_DIR, 'results', 'mesh', 'Cx'))
cy = read_of_scalar_field(os.path.join(CASE_DIR, 'results', 'mesh', 'Cy'))

if cx is None or cy is None:
    print('ERROR: Could not read cell centres. Run Allrun_profiles first.')
    exit(1)

print(f'Mesh: {len(cx)} cells')
print(f'Cy range: {cy.min()*1e6:.1f} to {cy.max()*1e6:.1f} um')

# Identify wall-adjacent cells (smallest Cy, i.e. closest to heated wall)
cy_min = cy.min()
wall_mask = cy < cy_min * 1.5  # cells in the first row
wall_idx = np.where(wall_mask)[0]
x_wall = cx[wall_idx]
sort_order = np.argsort(x_wall)
wall_idx = wall_idx[sort_order]
x_wall = x_wall[sort_order]
print(f'Wall-adjacent cells: {len(wall_idx)} (Cy < {cy_min*1.5*1e6:.1f} um)')
print(f'x range: {x_wall.min()*1000:.1f} to {x_wall.max()*1000:.1f} mm')


# --- Read fields for each variant and time ---
data = {}  # data[(tmodel, time)] = {'scale': ..., 'T': ..., 'rate': ...}

for tmodel in TEMP_MODELS:
    tag = f'kappa_{KAPPA}_{tmodel}'
    fields_dir = os.path.join(CASE_DIR, 'results', f'{tag}_fields')
    for wt in WRITE_TIMES:
        fdir = os.path.join(fields_dir, str(wt))
        if not os.path.exists(fdir):
            # Try with decimals
            for d in os.listdir(fields_dir):
                if d.startswith(str(wt)):
                    fdir = os.path.join(fields_dir, d)
                    break
        if not os.path.exists(fdir):
            print(f'  WARNING: missing {tag}/{wt}')
            continue

        scale = read_of_scalar_field(os.path.join(fdir, 'scaleThickness'))
        T = read_of_scalar_field(os.path.join(fdir, 'T'))
        rate = read_of_scalar_field(os.path.join(fdir, 'precipitationRate'))

        if scale is not None:
            data[(tmodel, wt)] = {
                'scale': scale[wall_idx],
                'T_cell': T[wall_idx] if T is not None else None,
                'rate': rate[wall_idx] if rate is not None else None,
            }
            print(f'  {tag} t={wt}: scale max={scale[wall_idx].max()*1e6:.2f} um, '
                  f'T_cell max={T[wall_idx].max():.2f} K' if T is not None else '')

# Also read T at the fluid_to_solid patch face for T_wall
for tmodel in TEMP_MODELS:
    tag = f'kappa_{KAPPA}_{tmodel}'
    fields_dir = os.path.join(CASE_DIR, 'results', f'{tag}_fields')
    for wt in WRITE_TIMES:
        fdir = os.path.join(fields_dir, str(wt))
        if not os.path.exists(fdir):
            for d in os.listdir(fields_dir):
                if d.startswith(str(wt)):
                    fdir = os.path.join(fields_dir, d)
                    break
        if not os.path.exists(fdir):
            continue
        T_patch = read_of_patch_field(os.path.join(fdir, 'T'), 'fluid_to_solid')
        if (tmodel, wt) in data and T_patch is not None:
            if isinstance(T_patch, (int, float)):
                data[(tmodel, wt)]['T_wall'] = np.full(len(wall_idx), T_patch)
            else:
                data[(tmodel, wt)]['T_wall'] = T_patch


# ==============================================================
# Figure: 3-row x 2-col panel (wall | surface) x (scale, T, rate)
# ==============================================================
fig, axes = plt.subplots(3, 2, figsize=(14, 13))
fig.suptitle(r'W-05: Axial Profiles — Constant $T_{wall}$ = 323 K, '
             rf'$\kappa_s$ = {KAPPA} W/(mK)',
             fontsize=14, fontweight='bold')

x_mm = x_wall * 1000  # convert to mm

for col, tmodel in enumerate(TEMP_MODELS):
    # --- Row 0: Scale thickness ---
    ax = axes[0, col]
    for i, (wt, label, c) in enumerate(zip(WRITE_TIMES, TIME_LABELS, COLORS)):
        d = data.get((tmodel, wt))
        if d is None:
            continue
        ax.plot(x_mm, d['scale'] * 1e6, color=c, linewidth=1.5, label=label)
    ax.set_ylabel(r'Scale thickness [$\mu$m]')
    mode_label = 'wall (T$_{bottom}$)' if tmodel == 'wall' else 'surface (T$_{top}$)'
    ax.set_title(f'({"a" if col == 0 else "b"}) Scale deposit — {mode_label}')
    ax.legend(fontsize=9, loc='upper right')
    ax.grid(True, alpha=0.3)
    ax.set_xlim(0, 215)
    ax.set_ylim(bottom=0)

    # --- Row 1: Wall-adjacent cell temperature ---
    ax = axes[1, col]
    for i, (wt, label, c) in enumerate(zip(WRITE_TIMES, TIME_LABELS, COLORS)):
        d = data.get((tmodel, wt))
        if d is None or d.get('T_cell') is None:
            continue
        ax.plot(x_mm, d['T_cell'] - 273.15, color=c, linewidth=1.5, label=label)
    ax.set_ylabel(r'$T_{wall\text{-}cell}$ [$^\circ$C]')
    ax.set_title(f'({"c" if col == 0 else "d"}) Wall-adjacent cell temperature')
    ax.legend(fontsize=9, loc='lower right')
    ax.grid(True, alpha=0.3)
    ax.set_xlim(0, 215)

    # --- Row 2: Precipitation rate ---
    ax = axes[2, col]
    for i, (wt, label, c) in enumerate(zip(WRITE_TIMES, TIME_LABELS, COLORS)):
        d = data.get((tmodel, wt))
        if d is None or d.get('rate') is None:
            continue
        ax.plot(x_mm, d['rate'], color=c, linewidth=1.5, label=label)
    ax.set_xlabel('Axial position [mm]')
    ax.set_ylabel(r'Precipitation rate [mol/m$^3$/s]')
    ax.set_title(f'({"e" if col == 0 else "f"}) Precipitation rate')
    ax.legend(fontsize=9, loc='upper right')
    ax.grid(True, alpha=0.3)
    ax.set_xlim(0, 215)
    ax.set_ylim(bottom=0)

plt.tight_layout()
outfile = os.path.join(CASE_DIR, 'w05_axial_profiles.png')
plt.savefig(outfile, dpi=150, bbox_inches='tight')
print(f'\nPlot saved: {outfile}')


# ==============================================================
# Figure 2: Wall vs Surface overlay at 24h
# ==============================================================
fig2, axes2 = plt.subplots(1, 3, figsize=(16, 4.5))
fig2.suptitle(r'W-05: Wall vs Surface at 24 h — Constant $T_{wall}$ = 323 K, '
              rf'$\kappa_s$ = {KAPPA} W/(mK)',
              fontsize=13, fontweight='bold')

wt_final = 86400
titles = [r'(a) Scale thickness', r'(b) Wall-cell temperature',
          r'(c) Precipitation rate']
ylabels = [r'Scale thickness [$\mu$m]', r'$T_{wall\text{-}cell}$ [$^\circ$C]',
           r'Precipitation rate [mol/m$^3$/s]']
keys = ['scale', 'T_cell', 'rate']
scales = [1e6, -273.15, 1]  # multipliers / offsets

for ax, title, ylabel, key in zip(axes2, titles, ylabels, keys):
    for tmodel, ls, clr, lbl in [('wall', '-', '#2ca02c', 'wall'),
                                   ('surface', '--', '#9467bd', 'surface')]:
        d = data.get((tmodel, wt_final))
        if d is None or d.get(key) is None:
            continue
        yvals = d[key]
        if key == 'scale':
            yvals = yvals * 1e6
        elif key == 'T_cell':
            yvals = yvals - 273.15
        ax.plot(x_mm, yvals, linestyle=ls, color=clr, linewidth=2, label=lbl)
    ax.set_xlabel('Axial position [mm]')
    ax.set_ylabel(ylabel)
    ax.set_title(title)
    ax.legend(fontsize=10)
    ax.grid(True, alpha=0.3)
    ax.set_xlim(0, 215)

plt.tight_layout()
outfile2 = os.path.join(CASE_DIR, 'w05_wall_vs_surface_24h.png')
plt.savefig(outfile2, dpi=150, bbox_inches='tight')
print(f'Plot saved: {outfile2}')


# ==============================================================
# Figure 3: Scale deposit at 24h compared with W-04 (CHT) if available
# ==============================================================
# Try to read W-04 data from w04_accel
w04_dir = os.path.join(CASE_DIR, '..', 'w04_accel')
w04_scale = None
w04_time = None
for td in ['86405', '86400']:
    if os.path.exists(os.path.join(w04_dir, td, 'fluid', 'scaleThickness')):
        w04_time = td
        break
if w04_time:
    w04_s = read_of_scalar_field(
        os.path.join(w04_dir, w04_time, 'fluid', 'scaleThickness'))
    if w04_s is not None and len(w04_s) == len(cx):
        # Mesh is identical, use same wall indices
        w04_scale = w04_s[wall_idx]
        print(f'\nW-04 data loaded (t={w04_time}): scale max = {w04_scale.max()*1e6:.2f} um')

if w04_scale is not None:
    fig3, ax3 = plt.subplots(figsize=(10, 5))
    ax3.set_title(r'Scale Deposit at 24 h: W-05 (const $T_{wall}$) vs W-04 (CHT)',
                  fontsize=13, fontweight='bold')
    ax3.plot(x_mm, w04_scale * 1e6, 'b-', linewidth=2,
             label=r'W-04: CHT (const $q^{\prime\prime}$)')
    for tmodel, ls, clr, lbl in [('wall', '--', '#2ca02c', r'W-05 wall'),
                                   ('surface', ':', '#9467bd', r'W-05 surface')]:
        d = data.get((tmodel, wt_final))
        if d is not None:
            ax3.plot(x_mm, d['scale'] * 1e6, linestyle=ls, color=clr,
                     linewidth=2, label=lbl)
    ax3.set_xlabel('Axial position [mm]')
    ax3.set_ylabel(r'Scale thickness [$\mu$m]')
    ax3.legend(fontsize=10)
    ax3.grid(True, alpha=0.3)
    ax3.set_xlim(0, 215)
    ax3.set_ylim(bottom=0)
    plt.tight_layout()
    outfile3 = os.path.join(CASE_DIR, 'w05_vs_w04_axial.png')
    plt.savefig(outfile3, dpi=150, bbox_inches='tight')
    print(f'Plot saved: {outfile3}')
