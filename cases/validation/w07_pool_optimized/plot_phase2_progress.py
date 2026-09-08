#!/usr/bin/env python3
"""Plot W-07 optimized pool Phase 2 progress from available snapshots.

Uses writeCellCentres output (Cx, Cy) for exact cell positions.
Run `postProcess -func writeCellCentres -region fluid` first.
"""
import re
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path

CASE = Path(__file__).parent
ORIG = CASE.parent / 'w07_pool'
R_COUPON = 15.0   # mm
C_CA_INIT = 3.5   # mol/m3

# ── OpenFOAM scalar reader ────────────────────────────────────────
def read_scalar(fpath):
    with open(fpath) as f:
        txt = f.read()
    m = re.search(r'internalField\s+nonuniform\s+List<scalar>\s*\n(\d+)\s*\n\(', txt)
    if m:
        n = int(m.group(1))
        start = m.end()
        end = txt.find(')', start)
        return np.array([float(x) for x in txt[start:end].split()[:n]])
    m2 = re.search(r'internalField\s+uniform\s+([-\d.eE+]+)', txt)
    if m2:
        return float(m2.group(1))
    return None

# ── Extract wall-adjacent cells ───────────────────────────────────
def get_wall_cells(case_dir, time_str):
    """Get wall-adjacent cell indices using exact Cx, Cy from writeCellCentres."""
    fluid = case_dir / time_str / 'fluid'
    cx = read_scalar(fluid / 'Cx')
    cy = read_scalar(fluid / 'Cy')
    if cx is None or cy is None:
        return None, None, None

    # Axisymmetric wedge: x = radial, y = axial. Wall at y = y_min.
    y_min = cy.min()
    # First cell layer: find the smallest y gap
    y_unique = np.unique(np.round(cy, 8))
    if len(y_unique) > 1:
        dy_first = y_unique[1] - y_unique[0]
    else:
        dy_first = 1e-4
    # Select only the first cell layer within coupon radius
    wall_mask = (cy < y_min + 0.6 * dy_first) & (cx < R_COUPON / 1000 * 1.02)

    r_mm = cx[wall_mask] * 1000
    sort_idx = np.argsort(r_mm)
    return wall_mask, sort_idx, r_mm[sort_idx]

# ── Load wall data for a snapshot ─────────────────────────────────
def load_snapshot(case_dir, time_str, wall_mask, sort_idx):
    fluid = case_dir / time_str / 'fluid'
    ncells = wall_mask.size
    data = {}
    for field in ['scaleThickness', 'T', 'Omega', 'C_Ca', 'precipitationRate']:
        fpath = fluid / field
        if fpath.exists():
            vals = read_scalar(fpath)
            if vals is not None:
                if isinstance(vals, (int, float)):
                    vals = np.full(ncells, vals)
                data[field] = vals[wall_mask][sort_idx]
            else:
                data[field] = None
        else:
            data[field] = None
    return data

# ── Discover Phase 2 snapshots ────────────────────────────────────
def find_snapshots(case_dir, t_start=300):
    times = []
    for d in sorted(case_dir.iterdir()):
        try:
            t = float(d.name)
        except ValueError:
            continue
        if t > t_start and (d / 'fluid' / 'Cx').exists() and (d / 'fluid' / 'scaleThickness').exists():
            times.append((t, d.name))
    return sorted(times)

# ── Load all data ─────────────────────────────────────────────────
print("Scanning optimized 4\"...")
opt_snaps = find_snapshots(CASE)
print(f"  Snapshots: {[s[0] for s in opt_snaps]}")

print("Scanning original 6\"...")
orig_snaps = find_snapshots(ORIG)
print(f"  Snapshots: {[s[0] for s in orig_snaps]}")

# Get wall cells from latest snapshot of each case
opt_mask, opt_sort, r_opt = None, None, None
if opt_snaps:
    opt_mask, opt_sort, r_opt = get_wall_cells(CASE, opt_snaps[-1][1])
    print(f"  Opt wall cells: {opt_mask.sum() if opt_mask is not None else 0}")

orig_mask, orig_sort, r_orig = None, None, None
if orig_snaps:
    orig_mask, orig_sort, r_orig = get_wall_cells(ORIG, orig_snaps[-1][1])
    print(f"  Orig wall cells: {orig_mask.sum() if orig_mask is not None else 0}")

# Load snapshots
opt_data = {}
if opt_mask is not None:
    for t, tstr in opt_snaps:
        d = load_snapshot(CASE, tstr, opt_mask, opt_sort)
        if d.get('scaleThickness') is not None:
            opt_data[t] = d

orig_data = {}
if orig_mask is not None:
    for t, tstr in orig_snaps:
        # Use the wall mask from this specific time (Cx might differ)
        m, s, r = get_wall_cells(ORIG, tstr)
        if m is not None:
            d = load_snapshot(ORIG, tstr, m, s)
            if d.get('scaleThickness') is not None:
                orig_data[t] = d
                # Update r_orig to this time's radial coords
                if t == max(t_ for t_, _ in orig_snaps):
                    r_orig = r

print(f"\nLoaded: {len(opt_data)} optimized, {len(orig_data)} original snapshots")
if not opt_data and not orig_data:
    print("No data to plot!")
    exit(0)

t_opt = sorted(opt_data.keys())
t_orig = sorted(orig_data.keys())

# ════════════════════════════════════════════════════════════════════
# Figure 1: 4-panel time series
# ════════════════════════════════════════════════════════════════════
fig1, axes = plt.subplots(2, 2, figsize=(14, 10))

# Panel 1: Scale thickness vs time
ax = axes[0, 0]
if opt_data:
    ax.plot(t_opt, [opt_data[t]['scaleThickness'].max() * 1e6 for t in t_opt],
            'r-s', lw=2, ms=7, label='Opt 4" max', zorder=3)
    ax.plot(t_opt, [opt_data[t]['scaleThickness'].mean() * 1e6 for t in t_opt],
            'r--s', lw=1.5, ms=5, label='Opt 4" mean', zorder=3)
if orig_data:
    ax.plot(t_orig, [orig_data[t]['scaleThickness'].max() * 1e6 for t in t_orig],
            'b-o', lw=2, ms=7, label='Orig 6" max')
    ax.plot(t_orig, [orig_data[t]['scaleThickness'].mean() * 1e6 for t in t_orig],
            'b--o', lw=1.5, ms=5, label='Orig 6" mean')
ax.set_xlabel('Time (s)', fontsize=11)
ax.set_ylabel('Scale thickness (µm)', fontsize=11)
ax.set_title('Scale Growth', fontsize=12, fontweight='bold')
ax.grid(True, alpha=0.3)
ax.legend(fontsize=9)

# Panel 2: Growth rate
ax = axes[0, 1]
if len(t_opt) >= 2:
    means = [opt_data[t]['scaleThickness'].mean() * 1e6 for t in t_opt]
    rates = np.diff(means) / np.diff(t_opt) * 3600
    t_mid = [(t_opt[i] + t_opt[i+1]) / 2 for i in range(len(t_opt) - 1)]
    ax.plot(t_mid, rates, 'r-s', lw=2, ms=7, label='Opt 4"', zorder=3)
if len(t_orig) >= 2:
    means = [orig_data[t]['scaleThickness'].mean() * 1e6 for t in t_orig]
    rates = np.diff(means) / np.diff(t_orig) * 3600
    t_mid = [(t_orig[i] + t_orig[i+1]) / 2 for i in range(len(t_orig) - 1)]
    ax.plot(t_mid, rates, 'b-o', lw=2, ms=7, label='Orig 6"')
ax.set_xlabel('Time (s)', fontsize=11)
ax.set_ylabel('Growth rate (µm/hr)', fontsize=11)
ax.set_title('Deposition Rate', fontsize=12, fontweight='bold')
ax.grid(True, alpha=0.3)
ax.legend(fontsize=9)

# Panel 3: Omega at wall
ax = axes[1, 0]
if opt_data:
    ax.fill_between(t_opt,
                     [opt_data[t]['Omega'].min() for t in t_opt],
                     [opt_data[t]['Omega'].max() for t in t_opt],
                     alpha=0.2, color='red')
    ax.plot(t_opt, [opt_data[t]['Omega'].mean() for t in t_opt],
            'r-s', lw=2, ms=6, label='Opt 4" mean', zorder=3)
if orig_data:
    ax.fill_between(t_orig,
                     [orig_data[t]['Omega'].min() for t in t_orig],
                     [orig_data[t]['Omega'].max() for t in t_orig],
                     alpha=0.2, color='blue')
    ax.plot(t_orig, [orig_data[t]['Omega'].mean() for t in t_orig],
            'b-o', lw=2, ms=6, label='Orig 6" mean')
ax.axhline(1, color='k', ls=':', alpha=0.5, label='Equilibrium')
ax.set_xlabel('Time (s)', fontsize=11)
ax.set_ylabel('Ω (saturation ratio)', fontsize=11)
ax.set_title('Saturation State at Wall', fontsize=12, fontweight='bold')
ax.grid(True, alpha=0.3)
ax.legend(fontsize=9)

# Panel 4: Ca depletion
ax = axes[1, 1]
if opt_data:
    depl = [(1 - opt_data[t]['C_Ca'].min() / C_CA_INIT) * 100 for t in t_opt]
    ax.plot(t_opt, depl, 'r-s', lw=2, ms=7, label='Opt 4" (wall min)', zorder=3)
    depl_mean = [(1 - opt_data[t]['C_Ca'].mean() / C_CA_INIT) * 100 for t in t_opt]
    ax.plot(t_opt, depl_mean, 'r--s', lw=1.5, ms=5, label='Opt 4" (wall mean)', zorder=3)
if orig_data:
    depl = [(1 - orig_data[t]['C_Ca'].min() / C_CA_INIT) * 100 for t in t_orig]
    ax.plot(t_orig, depl, 'b-o', lw=2, ms=7, label='Orig 6" (wall min)')
    depl_mean = [(1 - orig_data[t]['C_Ca'].mean() / C_CA_INIT) * 100 for t in t_orig]
    ax.plot(t_orig, depl_mean, 'b--o', lw=1.5, ms=5, label='Orig 6" (wall mean)')
ax.set_xlabel('Time (s)', fontsize=11)
ax.set_ylabel('Ca depletion (%)', fontsize=11)
ax.set_title('Calcium Depletion', fontsize=12, fontweight='bold')
ax.grid(True, alpha=0.3)
ax.legend(fontsize=9)

fig1.suptitle('W-07 Optimized Pool Phase 2 — In-Progress Results', fontsize=14, fontweight='bold')
plt.tight_layout()
fig1.savefig(CASE / 'phase2_progress_timeline.png', dpi=150, bbox_inches='tight')
print('\nSaved: phase2_progress_timeline.png')

# ════════════════════════════════════════════════════════════════════
# Figure 2: Radial profiles at latest snapshot
# ════════════════════════════════════════════════════════════════════
fig2, axes2 = plt.subplots(2, 2, figsize=(14, 10))

t_last_opt = max(opt_data.keys()) if opt_data else None
t_last_orig = max(orig_data.keys()) if orig_data else None

# Scale profile
ax = axes2[0, 0]
if t_last_opt:
    ax.plot(r_opt, opt_data[t_last_opt]['scaleThickness'] * 1e6,
            'r-', lw=2, label=f'Opt 4" (t={t_last_opt:.0f}s)')
if t_last_orig:
    ax.plot(r_orig, orig_data[t_last_orig]['scaleThickness'] * 1e6,
            'b-', lw=2, label=f'Orig 6" (t={t_last_orig:.0f}s)')
ax.set_xlabel('r (mm)', fontsize=11)
ax.set_ylabel('Scale thickness (µm)', fontsize=11)
ax.set_title('Radial Scale Profile', fontsize=12, fontweight='bold')
ax.axvline(R_COUPON, color='gray', ls='--', alpha=0.5, label='Coupon edge')
ax.set_xlim(0, R_COUPON + 2)
ax.grid(True, alpha=0.3)
ax.legend(fontsize=9)

# Temperature
ax = axes2[0, 1]
if t_last_opt and opt_data[t_last_opt]['T'] is not None:
    ax.plot(r_opt, opt_data[t_last_opt]['T'] - 273.15,
            'r-', lw=2, label='Opt 4"')
if t_last_orig and orig_data[t_last_orig]['T'] is not None:
    ax.plot(r_orig, orig_data[t_last_orig]['T'] - 273.15,
            'b-', lw=2, label='Orig 6"')
ax.set_xlabel('r (mm)', fontsize=11)
ax.set_ylabel('T_wall (°C)', fontsize=11)
ax.set_title('Wall Temperature', fontsize=12, fontweight='bold')
ax.axvline(R_COUPON, color='gray', ls='--', alpha=0.5)
ax.set_xlim(0, R_COUPON + 2)
ax.grid(True, alpha=0.3)
ax.legend(fontsize=9)

# Omega
ax = axes2[1, 0]
if t_last_opt and opt_data[t_last_opt]['Omega'] is not None:
    ax.plot(r_opt, opt_data[t_last_opt]['Omega'],
            'r-', lw=2, label='Opt 4"')
if t_last_orig and orig_data[t_last_orig]['Omega'] is not None:
    ax.plot(r_orig, orig_data[t_last_orig]['Omega'],
            'b-', lw=2, label='Orig 6"')
ax.axhline(1, color='k', ls=':', alpha=0.5, label='Equilibrium')
ax.set_xlabel('r (mm)', fontsize=11)
ax.set_ylabel('Ω', fontsize=11)
ax.set_title('Saturation Ratio at Wall', fontsize=12, fontweight='bold')
ax.axvline(R_COUPON, color='gray', ls='--', alpha=0.5)
ax.set_xlim(0, R_COUPON + 2)
ax.grid(True, alpha=0.3)
ax.legend(fontsize=9)

# Ca concentration
ax = axes2[1, 1]
if t_last_opt and opt_data[t_last_opt]['C_Ca'] is not None:
    ax.plot(r_opt, opt_data[t_last_opt]['C_Ca'],
            'r-', lw=2, label='Opt 4"')
if t_last_orig and orig_data[t_last_orig]['C_Ca'] is not None:
    ax.plot(r_orig, orig_data[t_last_orig]['C_Ca'],
            'b-', lw=2, label='Orig 6"')
ax.axhline(C_CA_INIT, color='k', ls=':', alpha=0.5, label=f'Initial ({C_CA_INIT})')
ax.set_xlabel('r (mm)', fontsize=11)
ax.set_ylabel('C_Ca (mol/m³)', fontsize=11)
ax.set_title('Wall Ca Concentration', fontsize=12, fontweight='bold')
ax.axvline(R_COUPON, color='gray', ls='--', alpha=0.5)
ax.set_xlim(0, R_COUPON + 2)
ax.grid(True, alpha=0.3)
ax.legend(fontsize=9)

fig2.suptitle('W-07 Radial Wall Profiles — Latest Snapshots', fontsize=14, fontweight='bold')
plt.tight_layout()
fig2.savefig(CASE / 'phase2_progress_profiles.png', dpi=150, bbox_inches='tight')
print('Saved: phase2_progress_profiles.png')

# ════════════════════════════════════════════════════════════════════
# Figure 3: Radial scale profile evolution (optimized only)
# ════════════════════════════════════════════════════════════════════
if len(opt_data) >= 2:
    fig3, ax3 = plt.subplots(figsize=(10, 6))
    colors = plt.cm.YlOrRd(np.linspace(0.3, 0.9, len(t_opt)))
    for i, t in enumerate(t_opt):
        dt = t - 300
        ax3.plot(r_opt, opt_data[t]['scaleThickness'] * 1e6,
                 color=colors[i], lw=2.5,
                 label=f't = {t:.0f} s  ({dt:.0f} s chem)')
    ax3.axvline(R_COUPON, color='gray', ls='--', alpha=0.5, label='Coupon edge')
    ax3.set_xlabel('r (mm)', fontsize=12)
    ax3.set_ylabel('Scale thickness (µm)', fontsize=12)
    ax3.set_title('Radial Scale Profile Evolution — Optimized 4" Pool', fontsize=13, fontweight='bold')
    ax3.set_xlim(0, R_COUPON + 2)
    ax3.grid(True, alpha=0.3)
    ax3.legend(fontsize=10)
    plt.tight_layout()
    fig3.savefig(CASE / 'phase2_progress_evolution.png', dpi=150, bbox_inches='tight')
    print('Saved: phase2_progress_evolution.png')

# ════════════════════════════════════════════════════════════════════
# Figure 4: Top-down deposition view (latest optimized)
# ════════════════════════════════════════════════════════════════════
if t_last_opt:
    fig4, ax4 = plt.subplots(figsize=(8, 8))
    n_theta = 360
    theta = np.linspace(0, 2 * np.pi, n_theta)
    R_grid, Theta_grid = np.meshgrid(r_opt, theta)
    X = R_grid * np.cos(Theta_grid)
    Y = R_grid * np.sin(Theta_grid)
    S_2d = np.tile(opt_data[t_last_opt]['scaleThickness'] * 1e6, (n_theta, 1))

    pc = ax4.pcolormesh(X, Y, S_2d, cmap='hot_r', shading='gouraud')
    plt.colorbar(pc, ax=ax4, label='Scale thickness (µm)', shrink=0.8)
    theta_c = np.linspace(0, 2 * np.pi, 200)
    ax4.plot(R_COUPON * np.cos(theta_c), R_COUPON * np.sin(theta_c),
             'w--', lw=2, label='Coupon edge')
    dt = t_last_opt - 300
    ax4.set_title(f'Deposit Pattern — Opt 4" (t={t_last_opt:.0f}s, {dt:.0f}s chem)\n'
                  f'mean = {opt_data[t_last_opt]["scaleThickness"].mean()*1e6:.4f} µm, '
                  f'max = {opt_data[t_last_opt]["scaleThickness"].max()*1e6:.3f} µm',
                  fontsize=12, fontweight='bold')
    ax4.set_xlabel('x (mm)', fontsize=11)
    ax4.set_ylabel('y (mm)', fontsize=11)
    ax4.set_aspect('equal')
    ax4.set_xlim(-18, 18)
    ax4.set_ylim(-18, 18)
    ax4.legend(fontsize=9, loc='lower left')
    plt.tight_layout()
    fig4.savefig(CASE / 'phase2_progress_topdown.png', dpi=150, bbox_inches='tight')
    print('Saved: phase2_progress_topdown.png')

# ── Summary ───────────────────────────────────────────────────────
print('\n' + '=' * 60)
print('PHASE 2 PROGRESS SUMMARY')
print('=' * 60)

for label, data, times, r in [('Optimized 4"', opt_data, t_opt, r_opt),
                                ('Original 6"', orig_data, t_orig, r_orig)]:
    if not data:
        continue
    t_last = max(data.keys())
    d = data[t_last]
    dt_chem = t_last - 300
    print(f'\n{label} at t={t_last:.0f}s ({dt_chem:.0f}s chemistry):')
    print(f'  Wall cells:     {len(r)}')
    print(f'  r range:        {r.min():.2f} – {r.max():.2f} mm')
    print(f'  Max scale:      {d["scaleThickness"].max() * 1e6:.4f} µm')
    print(f'  Mean scale:     {d["scaleThickness"].mean() * 1e6:.4f} µm')
    print(f'  Growth rate:    {d["scaleThickness"].mean() * 1e6 / (dt_chem / 3600):.4f} µm/hr')
    if d['Omega'] is not None:
        print(f'  Omega range:    {d["Omega"].min():.2f} – {d["Omega"].max():.2f}')
        print(f'  Omega mean:     {d["Omega"].mean():.2f}')
    if d['C_Ca'] is not None:
        print(f'  Ca wall min:    {d["C_Ca"].min():.3f} mol/m³')
        print(f'  Ca depletion:   {(1 - d["C_Ca"].min() / C_CA_INIT) * 100:.1f}% (min)')
        print(f'                  {(1 - d["C_Ca"].mean() / C_CA_INIT) * 100:.1f}% (mean)')

print(f'\nSimulation target: 1500 s (Phase 2: 300–1500 s)')
