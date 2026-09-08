#!/usr/bin/env python3
"""Plot wall temperature and deposit thickness vs radial distance."""
import re
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path

CASE = Path(__file__).parent

def read_scalar(fpath):
    with open(fpath) as f:
        txt = f.read()
    m = re.search(r'internalField\s+nonuniform\s+List<scalar>\s*\n(\d+)\s*\n\(', txt)
    if m:
        n = int(m.group(1))
        start = m.end()
        end = txt.find(')', start)
        return np.array([float(x) for x in txt[start:end].split()][:n])
    m = re.search(r'internalField\s+uniform\s+([-\d.eE+]+)', txt)
    if m:
        return np.full(4000, float(m.group(1)))
    return None

# Cell centres
cx = read_scalar(CASE / '0/fluid/Cx')
cy = read_scalar(CASE / '0/fluid/Cy')

# First cell layer above coupon: smallest y > 0 at each radial position
# Group by radial position (unique r values for wall-adjacent cells)
# Wall cells are those with scaleThickness field (chemistryLayers cells)
# Use: y < first-cell-height and r < coupon radius
# First cell centres are at y ~ 0.01 mm (dy1/2)
mask_wall = (cy > 0) & (cy < 0.0003) & (cx < 0.016)  # first cell layer on coupon

r_w = cx[mask_wall] * 1000  # mm
idx = np.argsort(r_w)
r_sorted = r_w[idx]

# Get unique radial positions
r_unique = np.unique(np.round(r_sorted, 2))

def get_wall_profile(tdir, field_name):
    """Extract wall-cell values at unique radial positions."""
    data = read_scalar(tdir / field_name)
    if data is None:
        return r_unique, np.full_like(r_unique, np.nan)
    vals = data[mask_wall][idx]
    r_vals = r_sorted
    # Average at each unique r
    profile = []
    for ru in r_unique:
        m = np.abs(r_vals - ru) < 0.05
        if m.sum() > 0:
            profile.append(vals[m].mean())
        else:
            profile.append(np.nan)
    return r_unique, np.array(profile)

# === Load data from all available snapshots ===
cases = {}

# Frozen flow at t=3900
fdir = CASE / 'results_accelerated/3900/fluid'
if fdir.exists():
    r_f, T_f = get_wall_profile(fdir.parent, 'fluid/T')
    _, Ca_f = get_wall_profile(fdir.parent, 'fluid/C_Ca')
    _, st_f = get_wall_profile(fdir.parent, 'fluid/scaleThickness')
    _, SI_f = get_wall_profile(fdir.parent, 'fluid/SI_calcite')
    cases['Frozen (t=3900, 3600s dep)'] = {
        'r': r_f, 'T': T_f - 273.15, 'Ca': Ca_f, 'st': st_f * 1e6, 'SI': SI_f,
        'color': 'r', 'marker': 'o'
    }

# Live flow at t=999
ldir = CASE / '999/fluid'
if ldir.exists():
    r_l, T_l = get_wall_profile(CASE / '999', 'fluid/T')
    _, Ca_l = get_wall_profile(CASE / '999', 'fluid/C_Ca')
    _, st_l = get_wall_profile(CASE / '999', 'fluid/scaleThickness')
    _, SI_l = get_wall_profile(CASE / '999', 'fluid/SI_calcite')
    cases['Live (t=999, 699s dep)'] = {
        'r': r_l, 'T': T_l - 273.15, 'Ca': Ca_l, 'st': st_l * 1e6, 'SI': SI_l,
        'color': 'b', 'marker': 's'
    }

# Live flow at latest time (~2852)
import glob
latest_dirs = sorted(glob.glob(str(CASE / '28*')), key=lambda d: float(Path(d).name))
if latest_dirs:
    ldir2 = latest_dirs[-1]
    tval = Path(ldir2).name
    r_l2, T_l2 = get_wall_profile(Path(ldir2), 'fluid/T')
    _, Ca_l2 = get_wall_profile(Path(ldir2), 'fluid/C_Ca')
    _, st_l2 = get_wall_profile(Path(ldir2), 'fluid/scaleThickness')
    _, SI_l2 = get_wall_profile(Path(ldir2), 'fluid/SI_calcite')
    dep_time = float(tval) - 300
    cases[f'Live (t={tval}, {dep_time:.0f}s dep)'] = {
        'r': r_l2, 'T': T_l2 - 273.15, 'Ca': Ca_l2, 'st': st_l2 * 1e6, 'SI': SI_l2,
        'color': 'g', 'marker': '^'
    }

# === Figure: 2x2 radial profiles ===
fig, axes = plt.subplots(2, 2, figsize=(14, 10))

# Wall temperature
ax = axes[0, 0]
for label, d in cases.items():
    ax.plot(d['r'], d['T'], f"{d['color']}-{d['marker']}", markersize=4, linewidth=1, label=label)
ax.axhline(70, color='k', linestyle='--', alpha=0.4, label='T_heater = 70°C')
ax.set_xlabel('r (mm)')
ax.set_ylabel('T_wall (°C)')
ax.set_title('Wall Temperature vs Radial Distance')
ax.legend(fontsize=8)
ax.grid(True, alpha=0.3)
ax.set_xlim(0, 15.5)

# Scale thickness
ax = axes[0, 1]
for label, d in cases.items():
    # Skip axis cell for clearer view
    mask_noaxis = d['r'] > 0.8
    ax.plot(d['r'][mask_noaxis], d['st'][mask_noaxis],
            f"{d['color']}-{d['marker']}", markersize=4, linewidth=1, label=label)
ax.set_xlabel('r (mm)')
ax.set_ylabel('Scale thickness (µm)')
ax.set_title('Deposit Thickness vs Radial Distance (r > 0.8 mm)')
ax.legend(fontsize=8)
ax.grid(True, alpha=0.3)
ax.set_xlim(0, 15.5)

# Ca concentration
ax = axes[1, 0]
for label, d in cases.items():
    Ca_clip = np.clip(d['Ca'], 0, 5)
    ax.plot(d['r'], Ca_clip, f"{d['color']}-{d['marker']}", markersize=4, linewidth=1, label=label)
ax.axhline(3.5, color='k', linestyle='--', alpha=0.4, label='Initial C_Ca')
ax.set_xlabel('r (mm)')
ax.set_ylabel('C_Ca (mol/m³)')
ax.set_title('Ca Concentration at Wall')
ax.legend(fontsize=8)
ax.grid(True, alpha=0.3)
ax.set_xlim(0, 15.5)

# SI_calcite
ax = axes[1, 1]
for label, d in cases.items():
    SI_clip = np.clip(d['SI'], -1, 4)
    ax.plot(d['r'], SI_clip, f"{d['color']}-{d['marker']}", markersize=4, linewidth=1, label=label)
ax.axhline(0, color='k', linestyle='--', alpha=0.4, label='Equilibrium')
ax.set_xlabel('r (mm)')
ax.set_ylabel('SI_calcite')
ax.set_title('Saturation Index at Wall')
ax.legend(fontsize=8)
ax.grid(True, alpha=0.3)
ax.set_xlim(0, 15.5)

plt.suptitle('W-07 Pool: Radial Wall Profiles — Frozen vs Live Flow', fontsize=14)
plt.tight_layout()
plt.savefig(CASE / 'w07_radial_wall_profiles.png', dpi=150, bbox_inches='tight')
print("Saved: w07_radial_wall_profiles.png")

# === Figure 2: Full deposit profile including axis cell ===
fig, axes = plt.subplots(1, 2, figsize=(14, 5))

ax = axes[0]
for label, d in cases.items():
    ax.plot(d['r'], d['st'], f"{d['color']}-{d['marker']}", markersize=4, linewidth=1, label=label)
ax.set_xlabel('r (mm)')
ax.set_ylabel('Scale thickness (µm)')
ax.set_title('Full Deposit Profile (including axis cell)')
ax.legend(fontsize=8)
ax.grid(True, alpha=0.3)
ax.set_xlim(0, 15.5)

ax = axes[1]
for label, d in cases.items():
    mask_noaxis = d['r'] > 0.8
    ax.plot(d['r'][mask_noaxis], d['st'][mask_noaxis],
            f"{d['color']}-{d['marker']}", markersize=4, linewidth=1, label=label)
ax.set_xlabel('r (mm)')
ax.set_ylabel('Scale thickness (µm)')
ax.set_title('Deposit Profile (excluding axis cell, r > 0.8 mm)')
ax.legend(fontsize=8)
ax.grid(True, alpha=0.3)
ax.set_xlim(0, 15.5)

plt.suptitle('W-07 Pool: Scale Deposit vs Radial Distance', fontsize=14)
plt.tight_layout()
plt.savefig(CASE / 'w07_deposit_radial.png', dpi=150, bbox_inches='tight')
print("Saved: w07_deposit_radial.png")

# Print summary
print("\n=== Wall Profile Summary ===")
for label, d in cases.items():
    noaxis = d['r'] > 0.8
    print(f"\n{label}:")
    print(f"  T_wall: [{d['T'].min():.1f}, {d['T'].max():.1f}] °C (avg excl axis: {d['T'][noaxis].mean():.1f})")
    print(f"  delta:  [{d['st'].min():.2f}, {d['st'].max():.2f}] µm (avg excl axis: {d['st'][noaxis].mean():.2f})")
    print(f"  C_Ca:   [{d['Ca'].min():.3f}, {d['Ca'].max():.3f}] (avg excl axis: {np.clip(d['Ca'][noaxis],0,5).mean():.3f})")
