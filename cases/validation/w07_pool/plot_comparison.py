#!/usr/bin/env python3
"""Compare frozen-flow (accelerated) vs live-flow scale deposition."""
import re
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.tri import Triangulation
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

def read_vector(fpath):
    with open(fpath) as f:
        txt = f.read()
    m = re.search(r'internalField\s+nonuniform\s+List<vector>\s*\n(\d+)\s*\n\(', txt)
    if m:
        n = int(m.group(1))
        start = m.end()
        end = txt.find('\n)', start)
        vectors = re.findall(r'\(([-\d.eE+]+)\s+([-\d.eE+]+)\s+([-\d.eE+]+)\)', txt[start:end])
        vx = np.array([float(v[0]) for v in vectors[:n]])
        vy = np.array([float(v[1]) for v in vectors[:n]])
        return vx, vy
    return None, None

cx = read_scalar(CASE / '0/fluid/Cx')
cy = read_scalar(CASE / '0/fluid/Cy')
r = cx * 1000  # mm
y = cy * 1000  # mm

# ========== Load both cases ==========
# Frozen flow: results_accelerated/3900 (3600s deposition)
# Live flow: 999 (~699s deposition)
frozen_T = read_scalar(CASE / 'results_accelerated/3900/fluid/T')
frozen_Ca = read_scalar(CASE / 'results_accelerated/3900/fluid/C_Ca')
frozen_st = read_scalar(CASE / 'results_accelerated/3900/fluid/scaleThickness')

live_T = read_scalar(CASE / '999/fluid/T')
live_Ca = read_scalar(CASE / '999/fluid/C_Ca')
live_st = read_scalar(CASE / '999/fluid/scaleThickness')
live_Ux, live_Uy = read_vector(CASE / '999/fluid/U')

tri = Triangulation(r, y)

# ========== Figure 1: T and Ca contours comparison ==========
fig, axes = plt.subplots(2, 2, figsize=(14, 10))

# Frozen T
ax = axes[0, 0]
cf = ax.tricontourf(tri, frozen_T - 273.15, levels=20, cmap='hot')
plt.colorbar(cf, ax=ax, label='T (°C)')
ax.set_title('Frozen flow: T at t=3900s')
ax.set_xlabel('r (mm)')
ax.set_ylabel('y (mm)')
ax.set_xlim(0, 20)
ax.set_ylim(-1, 30)

# Live T
ax = axes[0, 1]
cf = ax.tricontourf(tri, live_T - 273.15, levels=20, cmap='hot')
plt.colorbar(cf, ax=ax, label='T (°C)')
ax.set_title('Live flow: T at t=999s')
ax.set_xlabel('r (mm)')
ax.set_ylabel('y (mm)')
ax.set_xlim(0, 20)
ax.set_ylim(-1, 30)

# Frozen Ca
ax = axes[1, 0]
cf = ax.tricontourf(tri, frozen_Ca, levels=np.linspace(0, 3.5, 20), cmap='viridis')
plt.colorbar(cf, ax=ax, label='C_Ca (mol/m³)')
ax.set_title('Frozen flow: C_Ca at t=3900s')
ax.set_xlabel('r (mm)')
ax.set_ylabel('y (mm)')
ax.set_xlim(0, 20)
ax.set_ylim(-1, 30)

# Live Ca (clip to sane range)
ax = axes[1, 1]
Ca_clipped = np.clip(live_Ca, 0, 3.5)
cf = ax.tricontourf(tri, Ca_clipped, levels=np.linspace(0, 3.5, 20), cmap='viridis')
plt.colorbar(cf, ax=ax, label='C_Ca (mol/m³)')
ax.set_title('Live flow: C_Ca at t=999s')
ax.set_xlabel('r (mm)')
ax.set_ylabel('y (mm)')
ax.set_xlim(0, 20)
ax.set_ylim(-1, 30)

plt.suptitle('W-07 Pool: Frozen vs Live Flow — Near-coupon T and Ca', fontsize=13)
plt.tight_layout()
plt.savefig(CASE / 'w07_frozen_vs_live_contours.png', dpi=150, bbox_inches='tight')
print("Saved: w07_frozen_vs_live_contours.png")

# ========== Figure 2: Radial profiles at first cell layer ==========
fig, axes = plt.subplots(2, 2, figsize=(14, 9))

# First cell layer
mask_wall = (cy * 1000 < 0.5) & (cx < 0.016)
r_w = cx[mask_wall] * 1000

# Frozen wall profiles
idx_f = np.argsort(r_w)
r_sorted = r_w[idx_f]

ax = axes[0, 0]
ax.plot(r_sorted, frozen_T[mask_wall][idx_f] - 273.15, 'r-o', markersize=3, label='Frozen (t=3900)')
ax.plot(r_sorted, live_T[mask_wall][idx_f] - 273.15, 'b-s', markersize=3, label='Live (t=999)')
ax.set_xlabel('r (mm)')
ax.set_ylabel('T_wall (°C)')
ax.set_title('Wall temperature')
ax.legend()
ax.grid(True, alpha=0.3)

ax = axes[0, 1]
ax.plot(r_sorted, frozen_Ca[mask_wall][idx_f], 'r-o', markersize=3, label='Frozen (t=3900)')
Ca_live_wall = np.clip(live_Ca[mask_wall][idx_f], 0, 5)
ax.plot(r_sorted, Ca_live_wall, 'b-s', markersize=3, label='Live (t=999)')
ax.axhline(3.5, color='k', linestyle='--', alpha=0.5, label='Initial')
ax.set_xlabel('r (mm)')
ax.set_ylabel('C_Ca (mol/m³)')
ax.set_title('Ca concentration at wall')
ax.legend()
ax.grid(True, alpha=0.3)

ax = axes[1, 0]
ax.plot(r_sorted, frozen_st[mask_wall][idx_f] * 1e6, 'r-o', markersize=3, label='Frozen (t=3900)')
ax.plot(r_sorted, live_st[mask_wall][idx_f] * 1e6, 'b-s', markersize=3, label='Live (t=999)')
ax.set_xlabel('r (mm)')
ax.set_ylabel('Scale thickness (µm)')
ax.set_title('Deposit thickness at wall')
ax.legend()
ax.grid(True, alpha=0.3)

# Live flow velocity vectors near coupon
ax = axes[1, 1]
if live_Ux is not None:
    mask_near = y < 20  # below 20mm
    skip = max(1, mask_near.sum() // 300)
    idx_v = np.where(mask_near)[0][::skip]
    Umag = np.sqrt(live_Ux**2 + live_Uy**2)
    q = ax.quiver(r[idx_v], y[idx_v], live_Ux[idx_v], live_Uy[idx_v],
                  Umag[idx_v]*1000, cmap='viridis', scale=0.3, width=0.004)
    plt.colorbar(q, ax=ax, label='|U| (mm/s)')
    ax.set_xlim(0, 20)
    ax.set_ylim(-1, 20)
ax.set_xlabel('r (mm)')
ax.set_ylabel('y (mm)')
ax.set_title('Live flow: velocity vectors at t=999s')

plt.suptitle('W-07 Pool: Frozen vs Live Flow — Wall Profiles', fontsize=13)
plt.tight_layout()
plt.savefig(CASE / 'w07_frozen_vs_live_profiles.png', dpi=150, bbox_inches='tight')
print("Saved: w07_frozen_vs_live_profiles.png")

# ========== Figure 3: Scale growth history from log ==========
def parse_scale_history(logpath):
    t_list, smax_list = [], []
    cur_t = None
    with open(logpath) as f:
        for line in f:
            m = re.match(r'^Time = ([\d.]+)', line)
            if m:
                cur_t = float(m.group(1))
            if 'scaleThickness on fluid_to_solid' in line:
                m2 = re.search(r'\[[\d.eE+-]+, ([\d.eE+-]+)\]', line)
                if m2 and cur_t:
                    t_list.append(cur_t)
                    smax_list.append(float(m2.group(1)))
    return np.array(t_list), np.array(smax_list)

fig, ax = plt.subplots(figsize=(10, 6))

# Live flow
t_live, s_live = parse_scale_history(CASE / 'log.scaleFoam.phase2_nofreeze')
ax.plot(t_live - 300, s_live * 1e6, 'b-', linewidth=1, label='Live flow (dt=0.01)')

# Accelerated (frozen)
t_acc, s_acc = parse_scale_history(CASE / 'results_accelerated/log.scaleFoam.phase2')
if len(t_acc) > 0:
    ax.plot(t_acc - 300, s_acc * 1e6, 'r-', linewidth=1, label='Frozen flow (accelerated)')

ax.set_xlabel('Deposition time (s)')
ax.set_ylabel('Max scale thickness (µm)')
ax.set_title('W-07 Pool: Scale Growth — Frozen vs Live Flow')
ax.legend()
ax.grid(True, alpha=0.3)
plt.tight_layout()
plt.savefig(CASE / 'w07_scale_growth_comparison.png', dpi=150, bbox_inches='tight')
print("Saved: w07_scale_growth_comparison.png")

# Summary
print(f"\n=== Summary ===")
print(f"Frozen flow (t=3900, 3600s dep): max delta = {frozen_st.max()*1e6:.1f} um")
print(f"Live flow   (t=999,   699s dep): max delta = {live_st.max()*1e6:.1f} um")
print(f"Live flow rate: {live_st.max()*1e6 / 699:.3f} um/s")
print(f"Frozen flow rate: {frozen_st.max()*1e6 / 3600:.3f} um/s")
print(f"Both cases: scale only at axis cell (r=0.5mm) — axisymmetric artifact")
