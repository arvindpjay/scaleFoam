#!/usr/bin/env python3
"""Plot steady-state results for optimized 4-inch pool geometry."""
import re
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from pathlib import Path

CASE = Path(__file__).parent
TIME = '5000'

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

# Load data
cx = read_scalar(CASE / TIME / 'Cx')
cy = read_scalar(CASE / TIME / 'Cy')
T = read_scalar(CASE / TIME / 'T')
U = read_vector(CASE / TIME / 'U')

r_mm = cx * 1000
y_mm = cy * 1000
T_C = T - 273.15
Ux, Uy = U[:,0], U[:,1]
Umag = np.sqrt(Ux**2 + Uy**2)

# Wall cells
mask_wall = (cy > 0) & (cy < 5e-6) & (cx < 0.015)
r_w = cx[mask_wall] * 1000
idx_w = np.argsort(r_w)
r_uniq, inv_idx = np.unique(np.round(r_w[idx_w], 6), return_inverse=True)

def wall_profile(field):
    vals = field[mask_wall][idx_w]
    out = np.zeros(len(r_uniq))
    for k in range(len(r_uniq)):
        out[k] = vals[inv_idx == k].mean()
    return out

T_wall = wall_profile(T) - 273.15

# Heat transfer
T_coupon, T_bulk, k_w = 335.0, 298.0, 0.647
T_fc = T[mask_wall][idx_w]
dy = cy[mask_wall][idx_w]
q_local = k_w * (T_coupon - T_fc) / dy
h_local = q_local / (T_coupon - T_bulk)
h_wall = np.zeros(len(r_uniq))
q_wall = np.zeros(len(r_uniq))
for k in range(len(r_uniq)):
    h_wall[k] = h_local[inv_idx == k].mean()
    q_wall[k] = q_local[inv_idx == k].mean()

# ============================================================
# Figure 1: 2x2 — T contour, U contour, quiver, wall profiles
# ============================================================
fig, axes = plt.subplots(2, 2, figsize=(16, 14))

# Panel 1: T contour (full domain)
ax = axes[0, 0]
mask = (r_mm < 45) & (y_mm > -1) & (y_mm < 201)
sc = ax.tricontourf(r_mm[mask], y_mm[mask], T_C[mask],
                    levels=np.linspace(24, 62, 20), cmap='RdYlBu_r', extend='both')
plt.colorbar(sc, ax=ax, label='T (°C)')
ax.axvline(15, color='k', ls='--', lw=0.8, alpha=0.5, label='Coupon edge')
ax.set_xlabel('r (mm)')
ax.set_ylabel('y (mm)')
ax.set_title('Temperature (steady state)')
ax.set_xlim(0, 45)
ax.set_ylim(-1, 200)
ax.legend(fontsize=8)

# Panel 2: T contour near-wall zoom
ax = axes[0, 1]
mask_nw = (r_mm < 20) & (y_mm > -1) & (y_mm < 60)
sc2 = ax.tricontourf(r_mm[mask_nw], y_mm[mask_nw], T_C[mask_nw],
                     levels=np.linspace(24, 62, 20), cmap='RdYlBu_r', extend='both')
plt.colorbar(sc2, ax=ax, label='T (°C)')
ax.axvline(15, color='k', ls='--', lw=0.8, alpha=0.5)
ax.set_xlabel('r (mm)')
ax.set_ylabel('y (mm)')
ax.set_title('Temperature — Near-Wall Zoom')
ax.set_aspect('equal')
ax.set_xlim(0, 20)
ax.set_ylim(-1, 60)

# Panel 3: Velocity magnitude + quiver (near-wall)
ax = axes[1, 0]
sc3 = ax.tricontourf(r_mm[mask_nw], y_mm[mask_nw], Umag[mask_nw]*1000,
                     levels=np.linspace(0, 25, 26), cmap='inferno', extend='max')
plt.colorbar(sc3, ax=ax, label='|U| (mm/s)')

# Quiver on regular grid
mask_q = (r_mm < 20) & (y_mm > 0.5) & (y_mm < 60)
nr, ny = 20, 30
r_edges = np.linspace(0.2, 20, nr+1)
y_edges = np.linspace(0.5, 60, ny+1)
r_c = 0.5*(r_edges[:-1]+r_edges[1:])
y_c = 0.5*(y_edges[:-1]+y_edges[1:])
Rg, Yg = np.meshgrid(r_c, y_c)
Uxg = np.full_like(Rg, np.nan)
Uyg = np.full_like(Rg, np.nan)
r_q, y_q = r_mm[mask_q], y_mm[mask_q]
ux_q, uy_q = Ux[mask_q], Uy[mask_q]
for i in range(ny):
    for j in range(nr):
        m = (r_q >= r_edges[j]) & (r_q < r_edges[j+1]) & \
            (y_q >= y_edges[i]) & (y_q < y_edges[i+1])
        if m.sum() > 0:
            Uxg[i,j] = ux_q[m].mean()
            Uyg[i,j] = uy_q[m].mean()

valid = ~np.isnan(Uxg)
speed = np.sqrt(Uxg**2 + Uyg**2)
speed_safe = np.where(speed > 0, speed, 1.0)
ax.quiver(Rg[valid], Yg[valid],
          (Uxg/speed_safe)[valid], (Uyg/speed_safe)[valid],
          color='w', scale=30, width=0.003, headwidth=3.5, alpha=0.7)
ax.axvline(15, color='w', ls='--', lw=0.8, alpha=0.5)
ax.set_xlabel('r (mm)')
ax.set_ylabel('y (mm)')
ax.set_title('Velocity + Direction Vectors')
ax.set_aspect('equal')
ax.set_xlim(0, 20)
ax.set_ylim(0, 60)

# Panel 4: Wall profiles — T_wall and h
ax = axes[1, 1]
ax.plot(r_uniq, T_wall, 'r-', lw=2, label='T_wall (°C)')
ax.set_xlabel('r (mm)')
ax.set_ylabel('T_wall (°C)', color='r')
ax.tick_params(axis='y', labelcolor='r')
ax.set_ylim(55, 65)
ax.set_xlim(0, 15.5)
ax.grid(True, alpha=0.3)

ax2 = ax.twinx()
ax2.plot(r_uniq, h_wall, 'b-', lw=2, label='h (W/m²K)')
ax2.set_ylabel('h (W/m²K)', color='b')
ax2.tick_params(axis='y', labelcolor='b')

ax.set_title('Wall T and Heat Transfer Coefficient')
lines1, labels1 = ax.get_legend_handles_labels()
lines2, labels2 = ax2.get_legend_handles_labels()
ax.legend(lines1+lines2, labels1+labels2, loc='center right', fontsize=9)

plt.suptitle('W-07 Optimized Pool (4" tube, 200mm, water bath)\n'
             'Steady-state buoyantSimpleFoam, SIMPLE @ 1000 iterations', fontsize=13)
plt.tight_layout()
plt.savefig(CASE / 'w07_ss_results.png', dpi=150, bbox_inches='tight')
print('Saved: w07_ss_results.png')

# ============================================================
# Figure 2: Full domain velocity + streamlines (quiver)
# ============================================================
fig2, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 8))

# Full domain T + vectors
mask_full = (r_mm < 45) & (y_mm > 0) & (y_mm < 200)
sc4 = ax1.tricontourf(r_mm[mask_full], y_mm[mask_full], T_C[mask_full],
                      levels=np.linspace(24, 62, 20), cmap='RdYlBu_r', extend='both', alpha=0.7)
plt.colorbar(sc4, ax=ax1, label='T (°C)')

# Full domain quiver
nr2, ny2 = 15, 30
r_e2 = np.linspace(0.5, 44, nr2+1)
y_e2 = np.linspace(1, 198, ny2+1)
r_c2 = 0.5*(r_e2[:-1]+r_e2[1:])
y_c2 = 0.5*(y_e2[:-1]+y_e2[1:])
R2, Y2 = np.meshgrid(r_c2, y_c2)
Ux2 = np.full_like(R2, np.nan)
Uy2 = np.full_like(R2, np.nan)
r_f, y_f = r_mm[mask_full], y_mm[mask_full]
ux_f, uy_f = Ux[mask_full], Uy[mask_full]
for i in range(ny2):
    for j in range(nr2):
        m = (r_f >= r_e2[j]) & (r_f < r_e2[j+1]) & \
            (y_f >= y_e2[i]) & (y_f < y_e2[i+1])
        if m.sum() > 0:
            Ux2[i,j] = ux_f[m].mean()
            Uy2[i,j] = uy_f[m].mean()

v2 = ~np.isnan(Ux2)
sp2 = np.sqrt(Ux2**2 + Uy2**2)
sp2s = np.where(sp2 > 0, sp2, 1.0)
ax1.quiver(R2[v2], Y2[v2], (Ux2/sp2s)[v2], (Uy2/sp2s)[v2],
           color='k', scale=18, width=0.003, headwidth=3.5, alpha=0.6)
ax1.axvline(15, color='k', ls='--', lw=0.8, alpha=0.5)
ax1.axvline(44.4, color='gray', ls='-', lw=1.5, alpha=0.5, label='Tube wall')
ax1.set_xlabel('r (mm)')
ax1.set_ylabel('y (mm)')
ax1.set_title('Full Domain: T + Flow Vectors')
ax1.set_xlim(0, 46)
ax1.set_ylim(0, 200)
ax1.legend(fontsize=8)

# Full domain |U| contour
sc5 = ax2.tricontourf(r_mm[mask_full], y_mm[mask_full], Umag[mask_full]*1000,
                      levels=np.linspace(0, 25, 26), cmap='inferno', extend='max')
plt.colorbar(sc5, ax=ax2, label='|U| (mm/s)')
ax2.axvline(15, color='w', ls='--', lw=0.8, alpha=0.5)
ax2.axvline(44.4, color='w', ls='-', lw=1.5, alpha=0.5, label='Tube wall')
ax2.set_xlabel('r (mm)')
ax2.set_ylabel('y (mm)')
ax2.set_title('Full Domain: Velocity Magnitude')
ax2.set_xlim(0, 46)
ax2.set_ylim(0, 200)
ax2.legend(fontsize=8)

plt.suptitle('W-07 Optimized Pool: Full Domain Flow Pattern (steady state)', fontsize=13)
plt.tight_layout()
plt.savefig(CASE / 'w07_ss_flow.png', dpi=150, bbox_inches='tight')
print('Saved: w07_ss_flow.png')

# ============================================================
# Figure 3: Top-down deposition view (revolve wall profile)
# ============================================================
fig3, ax3 = plt.subplots(figsize=(10, 10))

n_theta = 360
theta = np.linspace(0, 2*np.pi, n_theta)
R_1d = r_uniq
R_grid, Theta_grid = np.meshgrid(R_1d, theta)
X = R_grid * np.cos(Theta_grid)
Y = R_grid * np.sin(Theta_grid)

# Revolve h profile for visualization (proxy for deposition rate)
H_2d = np.tile(h_wall, (n_theta, 1))

pc = ax3.pcolormesh(X, Y, H_2d, cmap='hot_r', shading='gouraud')
cb = plt.colorbar(pc, ax=ax3, label='h (W/m²K)', shrink=0.8)

# Coupon edge + tube wall
theta_c = np.linspace(0, 2*np.pi, 200)
ax3.plot(15*np.cos(theta_c), 15*np.sin(theta_c), 'w--', lw=2, label='Coupon edge (15mm)')
ax3.plot(44.4*np.cos(theta_c), 44.4*np.sin(theta_c), 'gray', lw=2, label='Tube wall (44.4mm)')

ax3.set_xlabel('x (mm)')
ax3.set_ylabel('y (mm)')
ax3.set_title('Top-Down View: Heat Transfer Coefficient\n'
              f'Mean h = {h_wall.mean():.0f} W/(m²K), '
              f'q = {q_wall.mean()/1000:.1f} kW/m²')
ax3.set_aspect('equal')
ax3.set_xlim(-50, 50)
ax3.set_ylim(-50, 50)
ax3.legend(loc='lower left', fontsize=9)

plt.tight_layout()
plt.savefig(CASE / 'w07_ss_topdown.png', dpi=150, bbox_inches='tight')
print('Saved: w07_ss_topdown.png')

# Summary
print(f'\n=== STEADY-STATE SUMMARY ===')
print(f'Geometry: 4" OD H.W. glass (ID=88.8mm), 200mm column, water bath @ 25C')
print(f'T_wall stagnation: {T_wall[0]:.1f} C')
print(f'T_wall mean:       {T_wall.mean():.1f} C')
print(f'h mean:            {h_wall.mean():.0f} W/(m2K)')
print(f'q mean:            {q_wall.mean()/1000:.1f} kW/m2')
print(f'Max |U|:           {Umag.max()*1000:.1f} mm/s')
print(f'Bulk T:            {T[cy>0.05].mean()-273.15:.1f} C')
