#!/usr/bin/env python3
"""Compare optimized 4" pool (w07_pool_optimized) vs original 6" pool (w07_pool).

Both at t=300 s (Phase 1 — flow development, no chemistry).
Extracts: T contours, velocity, wall T, heat transfer coefficient, flow patterns.
"""
import re
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path

# ── Paths ──────────────────────────────────────────────────────────
OPT  = Path(__file__).parent                          # w07_pool_optimized
ORIG = OPT.parent / 'w07_pool'                        # w07_pool
TIME = '300'

# ── Geometry constants ─────────────────────────────────────────────
R_COUPON = 15.0    # mm
R_TUBE_OPT  = 44.4  # mm  (4" OD H.W., ID=88.8mm)
R_TUBE_ORIG = 69.85 # mm  (6" OD, ID=139.7mm)
H_OPT  = 200.0    # mm
H_ORIG = 335.0    # mm

# ── Readers ────────────────────────────────────────────────────────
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

def load_case(case_dir, time):
    """Load fluid fields + cell centres at given time."""
    fluid = case_dir / time / 'fluid'
    d = {}
    d['cx'] = read_scalar(fluid / 'Cx')
    d['cy'] = read_scalar(fluid / 'Cy')
    d['T']  = read_scalar(fluid / 'T')
    d['U']  = read_vector(fluid / 'U')
    d['r_mm'] = d['cx'] * 1000
    d['y_mm'] = d['cy'] * 1000
    d['T_C']  = d['T'] - 273.15
    d['Ux'] = d['U'][:,0]
    d['Uy'] = d['U'][:,1]
    d['Umag'] = np.sqrt(d['Ux']**2 + d['Uy']**2)
    return d

# ── Load data ──────────────────────────────────────────────────────
print("Loading optimized 4\" case...")
opt = load_case(OPT, TIME)
print(f"  Cells: {len(opt['T'])}, T range: {opt['T_C'].min():.1f}–{opt['T_C'].max():.1f} °C")

print("Loading original 6\" case...")
orig = load_case(ORIG, TIME)
print(f"  Cells: {len(orig['T'])}, T range: {orig['T_C'].min():.1f}–{orig['T_C'].max():.1f} °C")

# ── Wall extraction ────────────────────────────────────────────────
def extract_wall(d, r_coupon=15.0):
    """Extract wall-adjacent cells (y < 10 um, r < coupon) and compute h, q."""
    mask = (d['cy'] > 0) & (d['cy'] < 1e-5) & (d['cx'] < r_coupon/1000)
    r_w = d['cx'][mask] * 1000
    idx = np.argsort(r_w)
    r_sorted = r_w[idx]
    r_uniq, inv = np.unique(np.round(r_sorted, 6), return_inverse=True)

    T_wall_K = np.zeros(len(r_uniq))
    dy_wall  = np.zeros(len(r_uniq))
    for k in range(len(r_uniq)):
        sel = inv == k
        T_wall_K[k] = d['T'][mask][idx][sel].mean()
        dy_wall[k]  = d['cy'][mask][idx][sel].mean()

    T_wall_C = T_wall_K - 273.15

    # Heat transfer: q = k_w * (T_coupon - T_fc) / dy
    T_coupon = 335.0   # K (fixed value at coupon bottom → steady state ≈ this)
    T_bulk   = 298.0   # K (initial / far-field)
    k_w      = 0.647   # W/(m·K) water at ~50°C

    # Read solid T to get actual coupon surface temperature
    # For now, estimate from fluid side: q ≈ k_w * dT/dy
    q_local = k_w * (T_coupon - T_wall_K) / dy_wall
    h_local = q_local / (T_coupon - T_bulk)

    return {
        'r': r_uniq,
        'T_wall': T_wall_C,
        'q': q_local,
        'h': h_local,
        'dy': dy_wall,
    }

print("\nExtracting wall profiles...")
w_opt  = extract_wall(opt)
w_orig = extract_wall(orig)

print(f"\nOptimized 4\":")
print(f"  T_wall stagnation: {w_opt['T_wall'][0]:.1f} °C")
print(f"  T_wall mean:       {w_opt['T_wall'].mean():.1f} °C")
print(f"  h mean:            {w_opt['h'].mean():.0f} W/(m²K)")
print(f"  q mean:            {w_opt['q'].mean()/1000:.1f} kW/m²")

print(f"\nOriginal 6\":")
print(f"  T_wall stagnation: {w_orig['T_wall'][0]:.1f} °C")
print(f"  T_wall mean:       {w_orig['T_wall'].mean():.1f} °C")
print(f"  h mean:            {w_orig['h'].mean():.0f} W/(m²K)")
print(f"  q mean:            {w_orig['q'].mean()/1000:.1f} kW/m²")

# ── Velocity statistics ────────────────────────────────────────────
print(f"\nVelocity:")
print(f"  Opt  max |U|: {opt['Umag'].max()*1000:.1f} mm/s")
print(f"  Orig max |U|: {orig['Umag'].max()*1000:.1f} mm/s")

# Bulk temperature (cells above 50mm height)
mask_bulk_opt  = opt['cy'] > 0.05
mask_bulk_orig = orig['cy'] > 0.05
print(f"\nBulk T (y > 50mm):")
print(f"  Opt:  {opt['T_C'][mask_bulk_opt].mean():.2f} °C")
print(f"  Orig: {orig['T_C'][mask_bulk_orig].mean():.2f} °C")

# ════════════════════════════════════════════════════════════════════
# Figure 1: Side-by-side T contours
# ════════════════════════════════════════════════════════════════════
fig, axes = plt.subplots(1, 2, figsize=(16, 10))

for ax, d, label, r_tube, height in [
    (axes[0], opt,  'Optimized 4" (ID=88.8mm, 200mm)', R_TUBE_OPT, H_OPT),
    (axes[1], orig, 'Original 6" (ID=139.7mm, 335mm)',  R_TUBE_ORIG, H_ORIG),
]:
    mask = (d['r_mm'] < r_tube+2) & (d['y_mm'] > -1) & (d['y_mm'] < height+5)
    sc = ax.tricontourf(d['r_mm'][mask], d['y_mm'][mask], d['T_C'][mask],
                        levels=np.linspace(24, 62, 20), cmap='RdYlBu_r', extend='both')
    plt.colorbar(sc, ax=ax, label='T (°C)', shrink=0.8)
    ax.axvline(R_COUPON, color='k', ls='--', lw=0.8, alpha=0.5, label='Coupon edge')
    ax.axvline(r_tube, color='gray', ls='-', lw=1.5, alpha=0.5, label='Tube wall')
    ax.set_xlabel('r (mm)')
    ax.set_ylabel('y (mm)')
    ax.set_title(label)
    ax.set_xlim(0, r_tube+3)
    ax.set_ylim(-1, height+2)
    ax.legend(fontsize=8, loc='upper right')

fig.suptitle('Temperature Field Comparison at t=300 s\n'
             'Water bath BC (T=25°C) vs adiabatic walls', fontsize=13)
plt.tight_layout()
fig.savefig(OPT / 'comparison_T_full.png', dpi=150, bbox_inches='tight')
print('\nSaved: comparison_T_full.png')

# ════════════════════════════════════════════════════════════════════
# Figure 2: Near-wall zoom (r < 20mm, y < 60mm) — T + velocity vectors
# ════════════════════════════════════════════════════════════════════
fig2, axes2 = plt.subplots(2, 2, figsize=(16, 14))

for col, (d, label) in enumerate([
    (opt,  'Optimized 4"'), (orig, 'Original 6"')
]):
    # Top row: T near-wall
    ax = axes2[0, col]
    mask_nw = (d['r_mm'] < 20) & (d['y_mm'] > -0.5) & (d['y_mm'] < 60)
    sc = ax.tricontourf(d['r_mm'][mask_nw], d['y_mm'][mask_nw], d['T_C'][mask_nw],
                        levels=np.linspace(24, 62, 20), cmap='RdYlBu_r', extend='both')
    plt.colorbar(sc, ax=ax, label='T (°C)')
    ax.axvline(R_COUPON, color='k', ls='--', lw=0.8, alpha=0.5)
    ax.set_xlabel('r (mm)')
    ax.set_ylabel('y (mm)')
    ax.set_title(f'{label}: T Near-Wall')
    ax.set_aspect('equal')
    ax.set_xlim(0, 20)
    ax.set_ylim(-0.5, 60)

    # Bottom row: |U| + quiver
    ax = axes2[1, col]
    sc2 = ax.tricontourf(d['r_mm'][mask_nw], d['y_mm'][mask_nw],
                         d['Umag'][mask_nw]*1000,
                         levels=np.linspace(0, 25, 26), cmap='inferno', extend='max')
    plt.colorbar(sc2, ax=ax, label='|U| (mm/s)')

    # Quiver on regular grid
    mask_q = (d['r_mm'] < 20) & (d['y_mm'] > 0.5) & (d['y_mm'] < 60)
    nr, ny = 20, 30
    r_edges = np.linspace(0.2, 20, nr+1)
    y_edges = np.linspace(0.5, 60, ny+1)
    r_c = 0.5*(r_edges[:-1]+r_edges[1:])
    y_c = 0.5*(y_edges[:-1]+y_edges[1:])
    Rg, Yg = np.meshgrid(r_c, y_c)
    Uxg = np.full_like(Rg, np.nan)
    Uyg = np.full_like(Rg, np.nan)
    r_q, y_q = d['r_mm'][mask_q], d['y_mm'][mask_q]
    ux_q, uy_q = d['Ux'][mask_q], d['Uy'][mask_q]
    for i in range(ny):
        for j in range(nr):
            m = ((r_q >= r_edges[j]) & (r_q < r_edges[j+1]) &
                 (y_q >= y_edges[i]) & (y_q < y_edges[i+1]))
            if m.sum() > 0:
                Uxg[i,j] = ux_q[m].mean()
                Uyg[i,j] = uy_q[m].mean()

    valid = ~np.isnan(Uxg)
    speed = np.sqrt(Uxg**2 + Uyg**2)
    speed_safe = np.where(speed > 0, speed, 1.0)
    ax.quiver(Rg[valid], Yg[valid],
              (Uxg/speed_safe)[valid], (Uyg/speed_safe)[valid],
              color='w', scale=30, width=0.003, headwidth=3.5, alpha=0.7)
    ax.axvline(R_COUPON, color='w', ls='--', lw=0.8, alpha=0.5)
    ax.set_xlabel('r (mm)')
    ax.set_ylabel('y (mm)')
    ax.set_title(f'{label}: |U| + Flow Vectors')
    ax.set_aspect('equal')
    ax.set_xlim(0, 20)
    ax.set_ylim(0, 60)

fig2.suptitle('Near-Wall Comparison at t=300 s\n'
              'Top: Temperature | Bottom: Velocity + Direction', fontsize=13)
plt.tight_layout()
fig2.savefig(OPT / 'comparison_nearwall.png', dpi=150, bbox_inches='tight')
print('Saved: comparison_nearwall.png')

# ════════════════════════════════════════════════════════════════════
# Figure 3: Wall profiles — T_wall and h overlay
# ════════════════════════════════════════════════════════════════════
fig3, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 6))

# T_wall
ax1.plot(w_opt['r'],  w_opt['T_wall'],  'r-',  lw=2, label=f'Opt 4" (mean={w_opt["T_wall"].mean():.1f}°C)')
ax1.plot(w_orig['r'], w_orig['T_wall'], 'b--', lw=2, label=f'Orig 6" (mean={w_orig["T_wall"].mean():.1f}°C)')
ax1.set_xlabel('r (mm)')
ax1.set_ylabel('T_wall (°C)')
ax1.set_title('Wall Temperature')
ax1.set_xlim(0, 15.5)
ax1.grid(True, alpha=0.3)
ax1.legend(fontsize=9)

# h
ax2.plot(w_opt['r'],  w_opt['h'],  'r-',  lw=2, label=f'Opt 4" (mean={w_opt["h"].mean():.0f} W/m²K)')
ax2.plot(w_orig['r'], w_orig['h'], 'b--', lw=2, label=f'Orig 6" (mean={w_orig["h"].mean():.0f} W/m²K)')
ax2.set_xlabel('r (mm)')
ax2.set_ylabel('h (W/m²K)')
ax2.set_title('Heat Transfer Coefficient')
ax2.set_xlim(0, 15.5)
ax2.grid(True, alpha=0.3)
ax2.legend(fontsize=9)

fig3.suptitle('Coupon Wall Profiles: Optimized 4" vs Original 6"', fontsize=13)
plt.tight_layout()
fig3.savefig(OPT / 'comparison_wall_profiles.png', dpi=150, bbox_inches='tight')
print('Saved: comparison_wall_profiles.png')

# ════════════════════════════════════════════════════════════════════
# Figure 4: Full-domain velocity comparison
# ════════════════════════════════════════════════════════════════════
fig4, axes4 = plt.subplots(1, 2, figsize=(16, 10))

for ax, d, label, r_tube, height in [
    (axes4[0], opt,  'Optimized 4"',  R_TUBE_OPT, H_OPT),
    (axes4[1], orig, 'Original 6"',   R_TUBE_ORIG, H_ORIG),
]:
    mask = (d['r_mm'] < r_tube+2) & (d['y_mm'] > 0) & (d['y_mm'] < height)
    sc = ax.tricontourf(d['r_mm'][mask], d['y_mm'][mask], d['Umag'][mask]*1000,
                        levels=np.linspace(0, 25, 26), cmap='inferno', extend='max')
    plt.colorbar(sc, ax=ax, label='|U| (mm/s)', shrink=0.8)

    # Quiver on coarse grid
    nr2, ny2 = 15, 25
    r_e = np.linspace(0.5, r_tube, nr2+1)
    y_e = np.linspace(1, height-2, ny2+1)
    r_c = 0.5*(r_e[:-1]+r_e[1:])
    y_c = 0.5*(y_e[:-1]+y_e[1:])
    Rg, Yg = np.meshgrid(r_c, y_c)
    Uxg = np.full_like(Rg, np.nan)
    Uyg = np.full_like(Rg, np.nan)
    r_m, y_m = d['r_mm'][mask], d['y_mm'][mask]
    ux_m, uy_m = d['Ux'][mask], d['Uy'][mask]
    for i in range(ny2):
        for j in range(nr2):
            sel = ((r_m >= r_e[j]) & (r_m < r_e[j+1]) &
                   (y_m >= y_e[i]) & (y_m < y_e[i+1]))
            if sel.sum() > 0:
                Uxg[i,j] = ux_m[sel].mean()
                Uyg[i,j] = uy_m[sel].mean()

    v = ~np.isnan(Uxg)
    sp = np.sqrt(Uxg**2 + Uyg**2)
    sps = np.where(sp > 0, sp, 1.0)
    ax.quiver(Rg[v], Yg[v], (Uxg/sps)[v], (Uyg/sps)[v],
              color='w', scale=20, width=0.003, headwidth=3.5, alpha=0.6)
    ax.axvline(R_COUPON, color='w', ls='--', lw=0.8, alpha=0.5, label='Coupon edge')
    ax.axvline(r_tube, color='gray', ls='-', lw=1.5, alpha=0.3, label='Tube wall')
    ax.set_xlabel('r (mm)')
    ax.set_ylabel('y (mm)')
    ax.set_title(f'{label}: |U| + Flow Pattern')
    ax.set_xlim(0, r_tube+3)
    ax.set_ylim(0, height)
    ax.legend(fontsize=8, loc='upper right')

fig4.suptitle('Full Domain Velocity + Flow Vectors at t=300 s', fontsize=13)
plt.tight_layout()
fig4.savefig(OPT / 'comparison_velocity.png', dpi=150, bbox_inches='tight')
print('Saved: comparison_velocity.png')

# ════════════════════════════════════════════════════════════════════
# Figure 5: Vertical profiles at r=0 (centreline) and r=7.5 mm
# ════════════════════════════════════════════════════════════════════
fig5, axes5 = plt.subplots(1, 3, figsize=(18, 7))

# Extract vertical profiles at specific radii
def vertical_profile(d, r_target_mm, dr_mm=0.5):
    mask = (np.abs(d['r_mm'] - r_target_mm) < dr_mm) & (d['y_mm'] > 0)
    y = d['y_mm'][mask]
    idx = np.argsort(y)
    return y[idx], d['T_C'][mask][idx], d['Umag'][mask][idx]*1000, d['Uy'][mask][idx]*1000

# r=0 (stagnation)
y_opt_0, T_opt_0, U_opt_0, Uy_opt_0 = vertical_profile(opt, 0.5, 0.6)
y_orig_0, T_orig_0, U_orig_0, Uy_orig_0 = vertical_profile(orig, 0.5, 0.6)

# r=7.5 mm (mid-coupon)
y_opt_7, T_opt_7, U_opt_7, Uy_opt_7 = vertical_profile(opt, 7.5)
y_orig_7, T_orig_7, U_orig_7, Uy_orig_7 = vertical_profile(orig, 7.5)

# T profiles
ax = axes5[0]
ax.plot(T_opt_0,  y_opt_0,  'r-',  lw=1.5, label='Opt r=0.5mm')
ax.plot(T_orig_0, y_orig_0, 'b--', lw=1.5, label='Orig r=0.5mm')
ax.plot(T_opt_7,  y_opt_7,  'r-',  lw=1.5, alpha=0.5, label='Opt r=7.5mm')
ax.plot(T_orig_7, y_orig_7, 'b--', lw=1.5, alpha=0.5, label='Orig r=7.5mm')
ax.set_xlabel('T (°C)')
ax.set_ylabel('y (mm)')
ax.set_title('Temperature Profiles')
ax.set_ylim(0, 100)
ax.grid(True, alpha=0.3)
ax.legend(fontsize=8)

# Uy profiles (vertical velocity — buoyant plume)
ax = axes5[1]
ax.plot(Uy_opt_0,  y_opt_0,  'r-',  lw=1.5, label='Opt r=0.5mm')
ax.plot(Uy_orig_0, y_orig_0, 'b--', lw=1.5, label='Orig r=0.5mm')
ax.plot(Uy_opt_7,  y_opt_7,  'r-',  lw=1.5, alpha=0.5, label='Opt r=7.5mm')
ax.plot(Uy_orig_7, y_orig_7, 'b--', lw=1.5, alpha=0.5, label='Orig r=7.5mm')
ax.set_xlabel('Uy (mm/s)')
ax.set_ylabel('y (mm)')
ax.set_title('Vertical Velocity (Buoyant Plume)')
ax.set_ylim(0, 100)
ax.grid(True, alpha=0.3)
ax.legend(fontsize=8)

# |U| profiles
ax = axes5[2]
ax.plot(U_opt_0,  y_opt_0,  'r-',  lw=1.5, label='Opt r=0.5mm')
ax.plot(U_orig_0, y_orig_0, 'b--', lw=1.5, label='Orig r=0.5mm')
ax.plot(U_opt_7,  y_opt_7,  'r-',  lw=1.5, alpha=0.5, label='Opt r=7.5mm')
ax.plot(U_orig_7, y_orig_7, 'b--', lw=1.5, alpha=0.5, label='Orig r=7.5mm')
ax.set_xlabel('|U| (mm/s)')
ax.set_ylabel('y (mm)')
ax.set_title('Velocity Magnitude')
ax.set_ylim(0, 100)
ax.grid(True, alpha=0.3)
ax.legend(fontsize=8)

fig5.suptitle('Vertical Profiles: Centreline (r=0.5mm) and Mid-Coupon (r=7.5mm)', fontsize=13)
plt.tight_layout()
fig5.savefig(OPT / 'comparison_vertical.png', dpi=150, bbox_inches='tight')
print('Saved: comparison_vertical.png')

# ════════════════════════════════════════════════════════════════════
# Figure 6: Top-down h comparison
# ════════════════════════════════════════════════════════════════════
fig6, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 7))

n_theta = 360
theta = np.linspace(0, 2*np.pi, n_theta)
theta_c = np.linspace(0, 2*np.pi, 200)

for ax, w, label, r_tube in [
    (ax1, w_opt,  'Optimized 4"', R_TUBE_OPT),
    (ax2, w_orig, 'Original 6"',  R_TUBE_ORIG),
]:
    R_grid, Theta_grid = np.meshgrid(w['r'], theta)
    X = R_grid * np.cos(Theta_grid)
    Y = R_grid * np.sin(Theta_grid)
    H_2d = np.tile(w['h'], (n_theta, 1))

    pc = ax.pcolormesh(X, Y, H_2d, cmap='hot_r', shading='gouraud',
                       vmin=0, vmax=max(w_opt['h'].max(), w_orig['h'].max()))
    plt.colorbar(pc, ax=ax, label='h (W/m²K)', shrink=0.8)
    ax.plot(R_COUPON*np.cos(theta_c), R_COUPON*np.sin(theta_c), 'w--', lw=2, label='Coupon')
    ax.plot(r_tube*np.cos(theta_c), r_tube*np.sin(theta_c), 'gray', lw=2, label='Tube wall')
    ax.set_xlabel('x (mm)')
    ax.set_ylabel('y (mm)')
    ax.set_title(f'{label}\nmean h = {w["h"].mean():.0f} W/(m²K), '
                 f'q = {w["q"].mean()/1000:.1f} kW/m²')
    ax.set_aspect('equal')
    lim = r_tube + 5
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.legend(fontsize=8, loc='lower left')

fig6.suptitle('Top-Down Heat Transfer Coefficient Comparison', fontsize=13)
plt.tight_layout()
fig6.savefig(OPT / 'comparison_topdown.png', dpi=150, bbox_inches='tight')
print('Saved: comparison_topdown.png')

# ════════════════════════════════════════════════════════════════════
# Summary table
# ════════════════════════════════════════════════════════════════════
print('\n' + '='*65)
print('COMPARISON SUMMARY: Optimized 4" vs Original 6" at t=300 s')
print('='*65)
q = '"'
print(f'{"Quantity":<30} {"Opt 4" + q:<18} {"Orig 6" + q:<18} {"pct":<10}')
print('-'*65)

def row(name, vo, vr, fmt='.1f', pct=True):
    vo_s = format(vo, fmt)
    vr_s = format(vr, fmt)
    pct_s = f'{(vo-vr)/vr*100:+.1f}%' if pct and vr != 0 else ''
    print(f'{name:<30} {vo_s:<18} {vr_s:<18} {pct_s}')

row('T_wall stagnation (°C)', w_opt['T_wall'][0], w_orig['T_wall'][0])
row('T_wall mean (°C)',       w_opt['T_wall'].mean(), w_orig['T_wall'].mean())
row('h mean (W/m²K)',         w_opt['h'].mean(), w_orig['h'].mean(), '.0f')
row('q mean (kW/m²)',         w_opt['q'].mean()/1000, w_orig['q'].mean()/1000)
row('Max |U| (mm/s)',         opt['Umag'].max()*1000, orig['Umag'].max()*1000)
row('Bulk T >50mm (°C)',      opt['T_C'][mask_bulk_opt].mean(),
                              orig['T_C'][mask_bulk_orig].mean())

print('='*65)
print(f'\nGeometry:')
print(f'  Tube ID:  {2*R_TUBE_OPT:.1f} mm (4" OD H.W.)  vs  {2*R_TUBE_ORIG:.1f} mm (6" OD)')
print(f'  Height:   {H_OPT:.0f} mm  vs  {H_ORIG:.0f} mm')
print(f'  Volume:   {np.pi*(R_TUBE_OPT/1000)**2*(H_OPT/1000)*1000:.2f} L  vs  '
      f'{np.pi*(R_TUBE_ORIG/1000)**2*(H_ORIG/1000)*1000:.2f} L')
print(f'  Annulus/coupon ratio: '
      f'{(R_TUBE_OPT/R_COUPON)**2 - 1:.1f}  vs  {(R_TUBE_ORIG/R_COUPON)**2 - 1:.1f}')
