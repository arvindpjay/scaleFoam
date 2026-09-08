#!/usr/bin/env python3
"""Top-down view of scale deposition on the circular coupon (axi-symmetric revolve)."""
import re, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from pathlib import Path

CASE = Path(__file__).parent

def read_scalar(fpath):
    with open(fpath) as f: txt = f.read()
    m = re.search(r'internalField\s+nonuniform\s+List<scalar>\s*\n(\d+)\s*\n\(', txt)
    if m:
        n = int(m.group(1))
        start = m.end()
        end = txt.find(')', start)
        return np.array([float(x) for x in txt[start:end].split()][:n])
    return None

# Load cell centres
cx = read_scalar(CASE / '0/fluid/Cx')
cy = read_scalar(CASE / '0/fluid/Cy')

# Wall-adjacent cells
mask_wall = (cy > 0) & (cy < 5e-6) & (cx < 0.016)
r_w = cx[mask_wall] * 1000  # mm
idx = np.argsort(r_w)
r_sorted = r_w[idx]

# Deduplicate wedge faces
r_uniq, inv_idx = np.unique(np.round(r_sorted, 6), return_inverse=True)

def wall_profile(field_vals):
    vals = field_vals[mask_wall][idx]
    out = np.zeros(len(r_uniq))
    for k in range(len(r_uniq)):
        out[k] = vals[inv_idx == k].mean()
    return out

# Find latest Phase 2 snapshot
phase2_dirs = {}
phase2_times = []
for d in sorted(CASE.iterdir()):
    if d.is_dir() and (d / 'fluid' / 'scaleThickness').exists():
        try:
            t = float(d.name)
            if t >= 300:
                phase2_times.append(t)
                phase2_dirs[t] = d.name
        except ValueError:
            continue
phase2_times.sort()

if not phase2_times:
    print("No Phase 2 snapshots with scaleThickness found")
    sys.exit(1)

t_last = phase2_times[-1]
print(f"Using t = {t_last:.1f} s (dir: {phase2_dirs[t_last]})")

# Get scale thickness radial profile
st = read_scalar(CASE / phase2_dirs[t_last] / 'fluid' / 'scaleThickness')
st_w = wall_profile(st) * 1e6  # µm

# Also get Omega and T for multi-panel
Om = read_scalar(CASE / phase2_dirs[t_last] / 'fluid' / 'Omega')
T = read_scalar(CASE / phase2_dirs[t_last] / 'fluid' / 'T')
Om_w = wall_profile(Om) if Om is not None else None
T_w = (wall_profile(T) - 273.15) if T is not None else None

# ============================================================
# Create 2D circular grid by revolving the radial profile
# ============================================================
n_theta = 360
theta = np.linspace(0, 2 * np.pi, n_theta)
R_1d = r_uniq  # mm

# Create meshgrid in polar
R_grid, Theta_grid = np.meshgrid(R_1d, theta)
X = R_grid * np.cos(Theta_grid)
Y = R_grid * np.sin(Theta_grid)

# Revolve the 1D profiles into 2D (axisymmetric → just tile)
ST_2d = np.tile(st_w, (n_theta, 1))
Om_2d = np.tile(Om_w, (n_theta, 1)) if Om_w is not None else None
T_2d = np.tile(T_w, (n_theta, 1)) if T_w is not None else None

# ============================================================
# Figure: 2x2 top-down views
# ============================================================
fig, axes = plt.subplots(2, 2, figsize=(14, 13))

# Coupon radius for reference circle
R_coupon = 15.875  # mm (1.25 inch diameter = 31.75 mm diameter → 15.875 mm radius)
R_heater = 15.875  # heated zone matches coupon

theta_circle = np.linspace(0, 2*np.pi, 200)

# --- Panel 1: Scale thickness (top-down) ---
ax = axes[0, 0]
pc = ax.pcolormesh(X, Y, ST_2d, cmap='hot_r', shading='gouraud',
                   vmin=0, vmax=st_w.max() * 1.05)
cb = plt.colorbar(pc, ax=ax, label='Scale Thickness (µm)', shrink=0.85)
ax.plot(R_coupon * np.cos(theta_circle), R_coupon * np.sin(theta_circle),
        'k--', lw=1.5, alpha=0.5, label='Coupon edge')
ax.set_xlabel('x (mm)')
ax.set_ylabel('y (mm)')
ax.set_title(f'Scale Deposit (top view) at t={t_last:.0f}s')
ax.set_aspect('equal')
ax.set_xlim(-17, 17)
ax.set_ylim(-17, 17)
ax.legend(loc='lower right', fontsize=8)

# --- Panel 2: Omega (top-down) ---
ax = axes[0, 1]
if Om_2d is not None:
    pc2 = ax.pcolormesh(X, Y, Om_2d, cmap='YlOrRd', shading='gouraud',
                        vmin=1, vmax=Om_w.max() * 1.05)
    plt.colorbar(pc2, ax=ax, label='Ω (saturation ratio)', shrink=0.85)
ax.plot(R_coupon * np.cos(theta_circle), R_coupon * np.sin(theta_circle),
        'k--', lw=1.5, alpha=0.5)
ax.set_xlabel('x (mm)')
ax.set_ylabel('y (mm)')
ax.set_title(f'Saturation Ratio Ω (top view) at t={t_last:.0f}s')
ax.set_aspect('equal')
ax.set_xlim(-17, 17)
ax.set_ylim(-17, 17)

# --- Panel 3: Wall temperature (top-down) ---
ax = axes[1, 0]
if T_2d is not None:
    pc3 = ax.pcolormesh(X, Y, T_2d, cmap='RdYlBu_r', shading='gouraud',
                        vmin=20, vmax=70)
    plt.colorbar(pc3, ax=ax, label='T_wall (°C)', shrink=0.85)
ax.plot(R_coupon * np.cos(theta_circle), R_coupon * np.sin(theta_circle),
        'k--', lw=1.5, alpha=0.5)
ax.set_xlabel('x (mm)')
ax.set_ylabel('y (mm)')
ax.set_title(f'Wall Temperature (top view) at t={t_last:.0f}s')
ax.set_aspect('equal')
ax.set_xlim(-17, 17)
ax.set_ylim(-17, 17)

# --- Panel 4: Scale thickness — radial profile (for reference) ---
ax = axes[1, 1]
ax.fill_between(r_uniq, 0, st_w, alpha=0.3, color='firebrick')
ax.plot(r_uniq, st_w, 'firebrick', lw=2)
ax.set_xlabel('r (mm)')
ax.set_ylabel('Scale Thickness (µm)')
ax.set_title(f'Radial Scale Profile at t={t_last:.0f}s')
ax.grid(True, alpha=0.3)
ax.set_xlim(0, 16)
ax.axvline(R_coupon, color='k', ls='--', alpha=0.5, label='Coupon edge')
ax.legend()

# Annotate key values
ax.annotate(f'Max: {st_w.max():.3f} µm\nat r={r_uniq[np.argmax(st_w)]:.1f} mm',
            xy=(r_uniq[np.argmax(st_w)], st_w.max()),
            xytext=(8, st_w.max() * 0.7),
            arrowprops=dict(arrowstyle='->', color='k'),
            fontsize=9)

plt.suptitle(f'W-07 Pool: Top-Down Deposition View at t={t_last:.0f}s\n'
             f'(Axisymmetric revolve of 2D-axi simulation)',
             fontsize=13)
plt.tight_layout()
plt.savefig(CASE / 'w07_topdown_deposition.png', dpi=150, bbox_inches='tight')
print('Saved: w07_topdown_deposition.png')

# ============================================================
# Figure 2: Single large top-down with annotation
# ============================================================
fig2, ax2 = plt.subplots(figsize=(10, 10))

pc_main = ax2.pcolormesh(X, Y, ST_2d, cmap='hot_r', shading='gouraud',
                          vmin=0, vmax=st_w.max() * 1.05)
cb2 = plt.colorbar(pc_main, ax=ax2, label='Scale Thickness (µm)', shrink=0.8, pad=0.02)

# Coupon edge
ax2.plot(R_coupon * np.cos(theta_circle), R_coupon * np.sin(theta_circle),
         'w--', lw=2, alpha=0.8, label='Coupon edge')

# Radial reference lines
for r_ref in [2, 5, 10]:
    ax2.plot(r_ref * np.cos(theta_circle), r_ref * np.sin(theta_circle),
             'w:', lw=0.5, alpha=0.4)
    ax2.text(r_ref * 0.71, r_ref * 0.71, f'{r_ref}mm', color='w',
             fontsize=7, alpha=0.6, ha='center')

# Crosshair
ax2.axhline(0, color='w', lw=0.3, alpha=0.3)
ax2.axvline(0, color='w', lw=0.3, alpha=0.3)

# Annotations
ax2.annotate(f'Stagnation point\n{st_w[0]:.3f} µm',
             xy=(0, 0), xytext=(6, 6),
             arrowprops=dict(arrowstyle='->', color='white', lw=1.5),
             fontsize=10, color='white', fontweight='bold',
             bbox=dict(boxstyle='round,pad=0.3', facecolor='black', alpha=0.6))

i_max = np.argmax(st_w)
ax2.annotate(f'Peak: {st_w.max():.3f} µm\nat r={r_uniq[i_max]:.1f} mm',
             xy=(r_uniq[i_max], 0), xytext=(12, -8),
             arrowprops=dict(arrowstyle='->', color='white', lw=1.5),
             fontsize=10, color='white', fontweight='bold',
             bbox=dict(boxstyle='round,pad=0.3', facecolor='black', alpha=0.6))

ax2.set_xlabel('x (mm)', fontsize=12)
ax2.set_ylabel('y (mm)', fontsize=12)
ax2.set_title(f'W-07 Pool: CaCO₃ Scale Deposit — Top View at t={t_last:.0f}s\n'
              f'Max thickness: {st_w.max():.3f} µm | Mean: {st_w.mean():.3f} µm | '
              f'Growth rate: {st_w.max()/(t_last-300)*3600:.2f} µm/hr',
              fontsize=11)
ax2.set_aspect('equal')
ax2.set_xlim(-17, 17)
ax2.set_ylim(-17, 17)
ax2.legend(loc='lower left', fontsize=10)

plt.tight_layout()
plt.savefig(CASE / 'w07_topdown_scale_large.png', dpi=200, bbox_inches='tight')
print('Saved: w07_topdown_scale_large.png')

# Print summary
print(f'\nDeposition summary at t={t_last:.0f}s:')
print(f'  Max scale: {st_w.max():.4f} µm at r={r_uniq[i_max]:.2f} mm')
print(f'  Stagnation (r=0): {st_w[0]:.4f} µm')
print(f'  Mean (heated zone): {st_w[r_uniq < 15].mean():.4f} µm')
print(f'  Growth rate: {st_w.max()/(t_last-300)*3600:.3f} µm/hr')
print(f'  Uniformity (min/max in r<10mm): {st_w[r_uniq<10].min()/st_w[r_uniq<10].max():.2f}')
