#!/usr/bin/env python3
"""Plot wall T and velocity evolution at multiple snapshots during Phase 1."""
import re, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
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

def read_vector(fpath):
    with open(fpath) as f: txt = f.read()
    m = re.search(r'internalField\s+nonuniform\s+List<vector>\s*\n(\d+)\s*\n\(', txt)
    if m:
        n = int(m.group(1))
        start = m.end()
        vecs = re.findall(r'\(([-\d.eE+]+)\s+([-\d.eE+]+)\s+([-\d.eE+]+)\)', txt[start:])
        return np.array([[float(a),float(b),float(c)] for a,b,c in vecs[:n]])
    return None

# Cell centres
cx = read_scalar(CASE / '0/fluid/Cx')
cy = read_scalar(CASE / '0/fluid/Cy')

# First cell layer mask
mask_wall = (cy > 0) & (cy < 5e-6) & (cx < 0.016)
r_w = cx[mask_wall] * 1000
idx = np.argsort(r_w)
r_sorted = r_w[idx]

# Collect available snapshots
times = [25, 60, 150, 200, 250, 300]
colors = ['gray', 'purple', 'blue', 'green', 'orange', 'red']
available = []
for t in times:
    if (CASE / str(t) / 'fluid' / 'T').exists():
        available.append(t)

print(f"Available snapshots: {available}")
if len(available) < 2:
    print("Need at least 2 snapshots. Exiting.")
    sys.exit(0)

# === Figure 1: Wall T evolution ===
fig, axes = plt.subplots(2, 2, figsize=(14, 10))

ax = axes[0, 0]
for t, c in zip(available, colors[:len(available)]):
    T = read_scalar(CASE / str(t) / 'fluid' / 'T')
    T_w = T[mask_wall][idx] - 273.15
    ax.plot(r_sorted, T_w, f'-', color=c, linewidth=1.2, label=f't={t}s')
ax.axhline(70, color='k', ls='--', alpha=0.4, label='T_heater=70°C')
ax.set_xlabel('r (mm)')
ax.set_ylabel('T_wall (°C)')
ax.set_title('Wall Temperature Evolution')
ax.legend(fontsize=8)
ax.grid(True, alpha=0.3)
ax.set_xlim(0, 15.5)

# Stagnation zone zoom
ax = axes[0, 1]
for t, c in zip(available, colors[:len(available)]):
    T = read_scalar(CASE / str(t) / 'fluid' / 'T')
    T_w = T[mask_wall][idx] - 273.15
    m = r_sorted < 5
    ax.plot(r_sorted[m], T_w[m], '-', color=c, linewidth=1.2, label=f't={t}s')
ax.axhline(70, color='k', ls='--', alpha=0.4, label='T_heater=70°C')
ax.set_xlabel('r (mm)')
ax.set_ylabel('T_wall (°C)')
ax.set_title('Stagnation Zone (r < 5mm)')
ax.legend(fontsize=8)
ax.grid(True, alpha=0.3)

# Vertical T profiles at latest time — pick narrow radial band, bin by y
ax = axes[1, 0]
t_last = available[-1]
T_last = read_scalar(CASE / str(t_last) / 'fluid' / 'T')
for r_target, color, label in [(0.001, 'r', 'r≈1mm'), (0.003, 'b', 'r≈3mm'),
                                 (0.007, 'g', 'r≈7mm'), (0.012, 'm', 'r≈12mm')]:
    dr = 0.0003  # tight band to get single column
    mask = (cx > r_target-dr) & (cx < r_target+dr)
    if mask.sum() == 0:
        continue
    y_v = cy[mask]
    T_v = T_last[mask] - 273.15
    # Bin by y to collapse any azimuthal duplicates
    ii = np.argsort(y_v)
    y_s, T_s = y_v[ii], T_v[ii]
    # Deduplicate: average T at same y (wedge front/back faces)
    y_uniq, idx_inv = np.unique(np.round(y_s, 8), return_inverse=True)
    T_uniq = np.zeros_like(y_uniq)
    for k in range(len(y_uniq)):
        T_uniq[k] = T_s[idx_inv == k].mean()
    ax.plot(T_uniq, y_uniq*1000, f'{color}-', lw=1.2, label=label)
ax.set_xlabel('T (°C)')
ax.set_ylabel('y (mm)')
ax.set_title(f'Vertical T Profiles at t={t_last}s')
ax.legend()
ax.grid(True, alpha=0.3)
ax.set_ylim(0, 100)

# Velocity profiles at latest time
ax = axes[1, 1]
U_last = read_vector(CASE / str(t_last) / 'fluid' / 'U')
if U_last is not None:
    Umag = np.sqrt(U_last[:,0]**2 + U_last[:,1]**2 + U_last[:,2]**2)
    Uy = U_last[:,1]  # vertical velocity
    for y_um, color, label in [(3, 'r', 'y≈3µm'), (50, 'b', 'y≈50µm'),
                                 (500, 'g', 'y≈0.5mm'), (5000, 'm', 'y≈5mm')]:
        y_target = y_um * 1e-6
        dy = max(y_target * 0.3, 3e-6)
        mask = (cy > y_target-dy) & (cy < y_target+dy) & (cx > 0.001) & (cx < 0.016)
        if mask.sum() == 0:
            continue
        r_v = cx[mask] * 1000
        Uy_v = Uy[mask] * 1000  # mm/s
        # Deduplicate by r (wedge front/back)
        r_uniq, idx_inv = np.unique(np.round(r_v, 6), return_inverse=True)
        Uy_uniq = np.zeros_like(r_uniq)
        for k in range(len(r_uniq)):
            Uy_uniq[k] = Uy_v[idx_inv == k].mean()
        ax.plot(r_uniq, Uy_uniq, f'{color}-', lw=1.2, label=label)
    ax.set_xlabel('r (mm)')
    ax.set_ylabel('Uy (mm/s) — vertical')
    ax.set_title(f'Vertical Velocity Profiles at t={t_last}s')
    ax.legend()
    ax.grid(True, alpha=0.3)
    ax.set_xlim(0, 15.5)

plt.suptitle(f'W-07 Pool: Flow Development (Phase 1, snapshots: {available})', fontsize=14)
plt.tight_layout()
plt.savefig(CASE / 'w07_flow_evolution.png', dpi=150, bbox_inches='tight')
print('Saved: w07_flow_evolution.png')

# === Figure 2: T_wall convergence ===
fig, ax = plt.subplots(figsize=(10, 5))
r_targets = [0.5, 1.5, 3.0, 7.0, 12.0]
for r_t in r_targets:
    T_vals = []
    for t in available:
        T = read_scalar(CASE / str(t) / 'fluid' / 'T')
        T_w = T[mask_wall][idx] - 273.15
        # Find closest r
        i_r = np.argmin(np.abs(r_sorted - r_t))
        T_vals.append(T_w[i_r])
    ax.plot(available, T_vals, '-o', markersize=5, lw=1.5, label=f'r={r_t}mm')

ax.set_xlabel('Time (s)')
ax.set_ylabel('T_wall (°C)')
ax.set_title('Wall Temperature Convergence at Selected Radial Positions')
ax.legend()
ax.grid(True, alpha=0.3)
ax.axhline(70, color='k', ls='--', alpha=0.3)
plt.tight_layout()
plt.savefig(CASE / 'w07_Twall_convergence.png', dpi=150, bbox_inches='tight')
print('Saved: w07_Twall_convergence.png')

# Summary
print(f'\n=== Summary at t={t_last}s ===')
T_w_last = T_last[mask_wall][idx] - 273.15
print(f'T_wall range: {T_w_last.min():.1f} to {T_w_last.max():.1f} °C')
print(f'  r=0: {T_w_last[0]:.1f}°C')
print(f'  r≈1.5mm: {T_w_last[np.argmin(np.abs(r_sorted-1.5))]:.1f}°C')
print(f'  r≈7mm: {T_w_last[np.argmin(np.abs(r_sorted-7))]:.1f}°C')
if U_last is not None:
    print(f'Max |U| near wall: {Umag[cy<0.005].max()*1000:.1f} mm/s')
    print(f'Max Uy at axis: {np.abs(Uy[cx<0.001]).max()*1000:.1f} mm/s')
