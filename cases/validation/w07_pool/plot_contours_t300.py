#!/usr/bin/env python3
"""Plot T contours, velocity magnitude, and quiver vectors at t=300 using matplotlib."""
import re, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable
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
T = read_scalar(CASE / '300/fluid/T')
U = read_vector(CASE / '300/fluid/U')

if T is None or U is None:
    print("Missing T or U at t=300")
    sys.exit(1)

Ux, Uy = U[:,0], U[:,1]
Umag = np.sqrt(Ux**2 + Uy**2)
T_C = T - 273.15

# Convert to mm
r_mm = cx * 1000
y_mm = cy * 1000

# ============================================================
# Figure 1: 2x2 — T contour, U contour, quiver near-wall, quiver full
# ============================================================
fig, axes = plt.subplots(2, 2, figsize=(16, 14))

# --- Panel 1: T contour (near-wall, r=0..16mm, y=0..80mm) ---
ax = axes[0, 0]
mask_nw = (r_mm < 16) & (y_mm < 80)
sc = ax.tricontourf(r_mm[mask_nw], y_mm[mask_nw], T_C[mask_nw],
                     levels=np.linspace(20, 70, 26), cmap='RdYlBu_r', extend='both')
plt.colorbar(sc, ax=ax, label='T (°C)')
ax.set_xlabel('r (mm)')
ax.set_ylabel('y (mm)')
ax.set_title('Temperature at t=300s')
ax.set_aspect('equal')
ax.set_xlim(0, 16)
ax.set_ylim(-2, 80)

# --- Panel 2: Velocity magnitude (near-wall) ---
ax = axes[0, 1]
sc2 = ax.tricontourf(r_mm[mask_nw], y_mm[mask_nw], Umag[mask_nw]*1000,
                      levels=np.linspace(0, 10, 21), cmap='inferno', extend='max')
plt.colorbar(sc2, ax=ax, label='|U| (mm/s)')
ax.set_xlabel('r (mm)')
ax.set_ylabel('y (mm)')
ax.set_title('Velocity Magnitude at t=300s')
ax.set_aspect('equal')
ax.set_xlim(0, 16)
ax.set_ylim(-2, 80)

# --- Panel 3: Quiver near-wall (r=0..16, y=0..50) ---
ax = axes[1, 0]
# Grid the data for quiver — subsample on regular grid
mask_q = (r_mm < 16) & (y_mm > 0) & (y_mm < 50)
r_q, y_q = r_mm[mask_q], y_mm[mask_q]
ux_q, uy_q = Ux[mask_q], Uy[mask_q]
umag_q = Umag[mask_q]

# Bin into regular grid for clean quiver
nr, ny_bins = 30, 40
r_edges = np.linspace(0, 16, nr+1)
y_edges = np.linspace(0, 50, ny_bins+1)
r_c = 0.5*(r_edges[:-1] + r_edges[1:])
y_c = 0.5*(y_edges[:-1] + y_edges[1:])
R_grid, Y_grid = np.meshgrid(r_c, y_c)
Ux_grid = np.full_like(R_grid, np.nan)
Uy_grid = np.full_like(R_grid, np.nan)
Umag_grid = np.full_like(R_grid, np.nan)

for i in range(ny_bins):
    for j in range(nr):
        m = (r_q >= r_edges[j]) & (r_q < r_edges[j+1]) & \
            (y_q >= y_edges[i]) & (y_q < y_edges[i+1])
        if m.sum() > 0:
            Ux_grid[i,j] = ux_q[m].mean()
            Uy_grid[i,j] = uy_q[m].mean()
            Umag_grid[i,j] = umag_q[m].mean()

# T background
sc3 = ax.tricontourf(r_mm[mask_q], y_mm[mask_q], T_C[mask_q],
                      levels=np.linspace(20, 70, 26), cmap='RdYlBu_r', extend='both', alpha=0.5)
plt.colorbar(sc3, ax=ax, label='T (°C)')
# Quiver — uniform-length black arrows (direction only)
valid = ~np.isnan(Ux_grid)
speed = np.sqrt(Ux_grid**2 + Uy_grid**2)
# Normalize each arrow to unit length
speed_safe = np.where(speed > 0, speed, 1.0)
ax.quiver(R_grid[valid], Y_grid[valid],
          (Ux_grid/speed_safe)[valid], (Uy_grid/speed_safe)[valid],
          color='k', scale=30, width=0.003, headwidth=3.5, alpha=0.7)
ax.set_xlabel('r (mm)')
ax.set_ylabel('y (mm)')
ax.set_title('Velocity Vectors (near-wall)')
ax.set_aspect('equal')
ax.set_xlim(0, 16)
ax.set_ylim(0, 50)

# --- Panel 4: Quiver full domain ---
ax = axes[1, 1]
mask_full = (y_mm > 0) & (y_mm < 330) & (r_mm < 70)
r_f, y_f = r_mm[mask_full], y_mm[mask_full]
ux_f, uy_f = Ux[mask_full], Uy[mask_full]
umag_f = Umag[mask_full]

nr2, ny2 = 20, 50
r_edges2 = np.linspace(0, 70, nr2+1)
y_edges2 = np.linspace(0, 330, ny2+1)
r_c2 = 0.5*(r_edges2[:-1] + r_edges2[1:])
y_c2 = 0.5*(y_edges2[:-1] + y_edges2[1:])
R2, Y2 = np.meshgrid(r_c2, y_c2)
Ux2 = np.full_like(R2, np.nan)
Uy2 = np.full_like(R2, np.nan)
Um2 = np.full_like(R2, np.nan)

for i in range(ny2):
    for j in range(nr2):
        m = (r_f >= r_edges2[j]) & (r_f < r_edges2[j+1]) & \
            (y_f >= y_edges2[i]) & (y_f < y_edges2[i+1])
        if m.sum() > 0:
            Ux2[i,j] = ux_f[m].mean()
            Uy2[i,j] = uy_f[m].mean()
            Um2[i,j] = umag_f[m].mean()

# T background
sc4 = ax.tricontourf(r_f, y_f, (T[mask_full]-273.15),
                      levels=np.linspace(20, 70, 26), cmap='RdYlBu_r', extend='both', alpha=0.5)
plt.colorbar(sc4, ax=ax, label='T (°C)')
valid2 = ~np.isnan(Ux2)
speed2 = np.sqrt(Ux2**2 + Uy2**2)
speed2_safe = np.where(speed2 > 0, speed2, 1.0)
ax.quiver(R2[valid2], Y2[valid2],
          (Ux2/speed2_safe)[valid2], (Uy2/speed2_safe)[valid2],
          color='k', scale=18, width=0.003, headwidth=3.5, alpha=0.7)
ax.set_xlabel('r (mm)')
ax.set_ylabel('y (mm)')
ax.set_title('Velocity Vectors (full domain)')
ax.set_xlim(0, 70)
ax.set_ylim(0, 330)

plt.suptitle('W-07 Pool: Contours & Vectors at t=300s (end of Phase 1)', fontsize=14)
plt.tight_layout()
plt.savefig(CASE / 'w07_contours_t300.png', dpi=150, bbox_inches='tight')
print('Saved: w07_contours_t300.png')

# ============================================================
# Figure 2: Clean near-wall detail (stagnation zone)
# ============================================================
fig2, (ax1, ax2) = plt.subplots(1, 2, figsize=(16, 8))

# T contour + streamlines (stagnation zone)
mask_stag = (r_mm < 8) & (y_mm > 0) & (y_mm < 30)
sc5 = ax1.tricontourf(r_mm[mask_stag], y_mm[mask_stag], T_C[mask_stag],
                       levels=np.linspace(20, 70, 26), cmap='RdYlBu_r', extend='both')
plt.colorbar(sc5, ax=ax1, label='T (°C)')

# Quiver in stagnation zone
nr3, ny3 = 20, 30
r_e3 = np.linspace(0.2, 8, nr3+1)
y_e3 = np.linspace(0.1, 30, ny3+1)
r_c3 = 0.5*(r_e3[:-1] + r_e3[1:])
y_c3 = 0.5*(y_e3[:-1] + y_e3[1:])
R3, Y3 = np.meshgrid(r_c3, y_c3)
Ux3 = np.full_like(R3, np.nan)
Uy3 = np.full_like(R3, np.nan)
r_s, y_s = r_mm[mask_stag], y_mm[mask_stag]
ux_s, uy_s = Ux[mask_stag], Uy[mask_stag]

for i in range(ny3):
    for j in range(nr3):
        m = (r_s >= r_e3[j]) & (r_s < r_e3[j+1]) & \
            (y_s >= y_e3[i]) & (y_s < y_e3[i+1])
        if m.sum() > 0:
            Ux3[i,j] = ux_s[m].mean()
            Uy3[i,j] = uy_s[m].mean()

valid3 = ~np.isnan(Ux3)
sp3 = np.sqrt(Ux3**2 + Uy3**2)
sp3_safe = np.where(sp3 > 0, sp3, 1.0)
ax1.quiver(R3[valid3], Y3[valid3],
           (Ux3/sp3_safe)[valid3], (Uy3/sp3_safe)[valid3],
           color='k', scale=30, width=0.003, headwidth=3.5, alpha=0.7)
ax1.set_xlabel('r (mm)')
ax1.set_ylabel('y (mm)')
ax1.set_title('Stagnation Zone: T + Velocity Vectors')
ax1.set_aspect('equal')
ax1.set_xlim(0, 8)
ax1.set_ylim(0, 30)

# U magnitude contour + vectors (stagnation zone)
sc6 = ax2.tricontourf(r_mm[mask_stag], y_mm[mask_stag], Umag[mask_stag]*1000,
                       levels=np.linspace(0, 8, 17), cmap='inferno', extend='max')
plt.colorbar(sc6, ax=ax2, label='|U| (mm/s)')
ax2.quiver(R3[valid3], Y3[valid3],
           (Ux3/sp3_safe)[valid3], (Uy3/sp3_safe)[valid3],
           color='white', scale=30, width=0.003, headwidth=3.5, alpha=0.8)
ax2.set_xlabel('r (mm)')
ax2.set_ylabel('y (mm)')
ax2.set_title('Stagnation Zone: |U| + Velocity Vectors')
ax2.set_aspect('equal')
ax2.set_xlim(0, 8)
ax2.set_ylim(0, 30)

plt.suptitle('W-07 Pool: Stagnation Zone Detail at t=300s', fontsize=14)
plt.tight_layout()
plt.savefig(CASE / 'w07_stagnation_t300.png', dpi=150, bbox_inches='tight')
print('Saved: w07_stagnation_t300.png')
