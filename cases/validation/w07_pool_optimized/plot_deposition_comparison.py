#!/usr/bin/env python3
"""Deposition analysis: Original W-07 Phase 2 + Optimized 4" (when available).

Processes all available snapshots. Run again after optimized Phase 2 completes.
"""
import re
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path

# ── Paths ──────────────────────────────────────────────────────────
OPT  = Path(__file__).parent
ORIG = OPT.parent / 'w07_pool'

R_COUPON = 15.0  # mm

# ── Readers ────────────────────────────────────────────────────────
def read_scalar(fpath):
    with open(fpath) as f: txt = f.read()
    m = re.search(r'internalField\s+nonuniform\s+List<scalar>\s*\n(\d+)\s*\n\(', txt)
    if m:
        n = int(m.group(1))
        start = m.end()
        end = txt.find(')', start)
        return np.array([float(x) for x in txt[start:end].split()][:n])
    m2 = re.search(r'internalField\s+uniform\s+([-\d.eE+]+)', txt)
    if m2:
        return float(m2.group(1))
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

def wall_data(case_dir, time_str):
    """Extract wall-adjacent data for a given snapshot."""
    fluid = case_dir / time_str / 'fluid'
    if not fluid.exists():
        return None

    cx = read_scalar(fluid / 'Cx')
    cy = read_scalar(fluid / 'Cy')
    if cx is None or cy is None:
        return None

    T = read_scalar(fluid / 'T')
    scale = read_scalar(fluid / 'scaleThickness')
    Omega = read_scalar(fluid / 'Omega')
    C_Ca = read_scalar(fluid / 'C_Ca')
    rate = read_scalar(fluid / 'precipitationRate')

    # Handle uniform fields (no deposition yet)
    ncells = len(cx)
    if isinstance(scale, (int, float)):
        scale = np.full(ncells, scale)
    if isinstance(Omega, (int, float)):
        Omega = np.full(ncells, Omega)
    if isinstance(C_Ca, (int, float)):
        C_Ca = np.full(ncells, C_Ca)
    if isinstance(rate, (int, float)):
        rate = np.full(ncells, rate)

    # Wall-adjacent cells: y < 10 um, r < coupon
    mask = (cy > 0) & (cy < 1e-5) & (cx < R_COUPON/1000)
    r_w = cx[mask] * 1000
    idx = np.argsort(r_w)
    r_sorted = r_w[idx]
    r_uniq, inv = np.unique(np.round(r_sorted, 6), return_inverse=True)

    def avg(field):
        vals = field[mask][idx]
        out = np.zeros(len(r_uniq))
        for k in range(len(r_uniq)):
            out[k] = vals[inv == k].mean()
        return out

    return {
        'r': r_uniq,
        'T': avg(T) - 273.15,
        'scale_um': avg(scale) * 1e6,
        'Omega': avg(Omega),
        'C_Ca': avg(C_Ca),
        'rate': avg(rate),
        'scale_max_um': scale[mask].max() * 1e6 if scale is not None else 0,
        'scale_mean_um': scale[mask].mean() * 1e6 if scale is not None else 0,
        'Ca_depletion': (1 - C_Ca[mask].min() / 3.5) * 100 if C_Ca is not None else 0,
    }

# ── Discover snapshots ─────────────────────────────────────────────
def find_snapshots(case_dir, t_chem_start=300):
    """Find all time directories after chemistry start with Cx available."""
    times = []
    for d in sorted(case_dir.iterdir()):
        try:
            t = float(d.name)
        except ValueError:
            continue
        if t > t_chem_start and (d / 'fluid' / 'Cx').exists():
            times.append((t, d.name))
    return times

print("Scanning original W-07...")
orig_snaps = find_snapshots(ORIG)
print(f"  Found {len(orig_snaps)} snapshots: {[s[0] for s in orig_snaps]}")

print("Scanning optimized 4\"...")
opt_snaps = find_snapshots(OPT)
print(f"  Found {len(opt_snaps)} snapshots: {[s[0] for s in opt_snaps]}")

# ── Load all data ──────────────────────────────────────────────────
print("\nLoading original W-07 data...")
orig_data = {}
for t, tstr in orig_snaps:
    d = wall_data(ORIG, tstr)
    if d is not None and d['scale_mean_um'] > 0:
        orig_data[t] = d
        print(f"  t={t}: scale max={d['scale_max_um']:.3f} um, "
              f"Ca depl={d['Ca_depletion']:.1f}%")

print("\nLoading optimized 4\" data...")
opt_data = {}
for t, tstr in opt_snaps:
    d = wall_data(OPT, tstr)
    if d is not None and d['scale_mean_um'] > 0:
        opt_data[t] = d
        print(f"  t={t}: scale max={d['scale_max_um']:.3f} um, "
              f"Ca depl={d['Ca_depletion']:.1f}%")

has_opt = len(opt_data) > 0
has_orig = len(orig_data) > 0

if not has_orig and not has_opt:
    print("\nNo deposition data available yet!")
    exit(0)

# ════════════════════════════════════════════════════════════════════
# Figure 1: Scale growth timeline
# ════════════════════════════════════════════════════════════════════
fig1, axes1 = plt.subplots(2, 2, figsize=(14, 10))

# Panel 1: Max scale thickness vs time
ax = axes1[0, 0]
if has_orig:
    t_orig = sorted(orig_data.keys())
    ax.plot(t_orig, [orig_data[t]['scale_max_um'] for t in t_orig],
            'b-o', lw=2, markersize=6, label='Original 6"')
if has_opt:
    t_opt = sorted(opt_data.keys())
    ax.plot(t_opt, [opt_data[t]['scale_max_um'] for t in t_opt],
            'r-s', lw=2, markersize=6, label='Optimized 4"')
ax.set_xlabel('Time (s)')
ax.set_ylabel('Max scale thickness (um)')
ax.set_title('Peak Scale Growth')
ax.grid(True, alpha=0.3)
ax.legend()

# Panel 2: Mean scale thickness vs time
ax = axes1[0, 1]
if has_orig:
    ax.plot(t_orig, [orig_data[t]['scale_mean_um'] for t in t_orig],
            'b-o', lw=2, markersize=6, label='Original 6"')
if has_opt:
    ax.plot(t_opt, [opt_data[t]['scale_mean_um'] for t in t_opt],
            'r-s', lw=2, markersize=6, label='Optimized 4"')
ax.set_xlabel('Time (s)')
ax.set_ylabel('Mean scale thickness (um)')
ax.set_title('Mean Scale Growth (coupon face)')
ax.grid(True, alpha=0.3)
ax.legend()

# Panel 3: Ca depletion vs time
ax = axes1[1, 0]
if has_orig:
    ax.plot(t_orig, [orig_data[t]['Ca_depletion'] for t in t_orig],
            'b-o', lw=2, markersize=6, label='Original 6"')
if has_opt:
    ax.plot(t_opt, [opt_data[t]['Ca_depletion'] for t in t_opt],
            'r-s', lw=2, markersize=6, label='Optimized 4"')
ax.axhline(20, color='k', ls=':', alpha=0.5, label='20% limit')
ax.set_xlabel('Time (s)')
ax.set_ylabel('Ca depletion (%)')
ax.set_title('Calcium Depletion')
ax.grid(True, alpha=0.3)
ax.legend()

# Panel 4: Growth rate (um/hr) from linear fit
ax = axes1[1, 1]
if has_orig and len(t_orig) >= 2:
    scale_vals = [orig_data[t]['scale_mean_um'] for t in t_orig]
    rate_umhr = np.diff(scale_vals) / np.diff(t_orig) * 3600
    t_mid = [(t_orig[i]+t_orig[i+1])/2 for i in range(len(t_orig)-1)]
    ax.plot(t_mid, rate_umhr, 'b-o', lw=2, markersize=6, label='Original 6"')
if has_opt and len(t_opt) >= 2:
    scale_vals = [opt_data[t]['scale_mean_um'] for t in t_opt]
    rate_umhr = np.diff(scale_vals) / np.diff(t_opt) * 3600
    t_mid = [(t_opt[i]+t_opt[i+1])/2 for i in range(len(t_opt)-1)]
    ax.plot(t_mid, rate_umhr, 'r-s', lw=2, markersize=6, label='Optimized 4"')
ax.set_xlabel('Time (s)')
ax.set_ylabel('Growth rate (um/hr)')
ax.set_title('Deposition Rate')
ax.grid(True, alpha=0.3)
ax.legend()

fig1.suptitle('Deposition Timeline: Original 6" vs Optimized 4"', fontsize=13)
plt.tight_layout()
fig1.savefig(OPT / 'deposition_timeline.png', dpi=150, bbox_inches='tight')
print('\nSaved: deposition_timeline.png')

# ════════════════════════════════════════════════════════════════════
# Figure 2: Radial profiles at latest time
# ════════════════════════════════════════════════════════════════════
fig2, axes2 = plt.subplots(2, 2, figsize=(14, 10))

# Use the latest available snapshot for each
if has_orig:
    t_last_orig = max(orig_data.keys())
    do = orig_data[t_last_orig]
if has_opt:
    t_last_opt = max(opt_data.keys())
    dop = opt_data[t_last_opt]

# Scale thickness profile
ax = axes2[0, 0]
if has_orig:
    ax.plot(do['r'], do['scale_um'], 'b-', lw=2,
            label=f'Orig 6" (t={t_last_orig:.0f}s)')
if has_opt:
    ax.plot(dop['r'], dop['scale_um'], 'r-', lw=2,
            label=f'Opt 4" (t={t_last_opt:.0f}s)')
ax.set_xlabel('r (mm)')
ax.set_ylabel('Scale thickness (um)')
ax.set_title('Radial Scale Profile')
ax.set_xlim(0, 15.5)
ax.grid(True, alpha=0.3)
ax.legend()

# Omega profile
ax = axes2[0, 1]
if has_orig:
    ax.plot(do['r'], do['Omega'], 'b-', lw=2, label=f'Orig 6"')
if has_opt:
    ax.plot(dop['r'], dop['Omega'], 'r-', lw=2, label=f'Opt 4"')
ax.axhline(1, color='k', ls=':', alpha=0.5, label='Equilibrium')
ax.set_xlabel('r (mm)')
ax.set_ylabel('Omega (saturation ratio)')
ax.set_title('Saturation State at Wall')
ax.set_xlim(0, 15.5)
ax.grid(True, alpha=0.3)
ax.legend()

# Wall T profile
ax = axes2[1, 0]
if has_orig:
    ax.plot(do['r'], do['T'], 'b-', lw=2, label=f'Orig 6"')
if has_opt:
    ax.plot(dop['r'], dop['T'], 'r-', lw=2, label=f'Opt 4"')
ax.set_xlabel('r (mm)')
ax.set_ylabel('T_wall (°C)')
ax.set_title('Wall Temperature')
ax.set_xlim(0, 15.5)
ax.grid(True, alpha=0.3)
ax.legend()

# Ca concentration profile
ax = axes2[1, 1]
if has_orig:
    ax.plot(do['r'], do['C_Ca'], 'b-', lw=2, label=f'Orig 6"')
if has_opt:
    ax.plot(dop['r'], dop['C_Ca'], 'r-', lw=2, label=f'Opt 4"')
ax.axhline(3.5, color='k', ls=':', alpha=0.5, label='Initial (3.5 mol/m³)')
ax.set_xlabel('r (mm)')
ax.set_ylabel('C_Ca (mol/m³)')
ax.set_title('Wall Ca Concentration')
ax.set_xlim(0, 15.5)
ax.grid(True, alpha=0.3)
ax.legend()

fig2.suptitle('Radial Wall Profiles: Latest Available Snapshots', fontsize=13)
plt.tight_layout()
fig2.savefig(OPT / 'deposition_profiles.png', dpi=150, bbox_inches='tight')
print('Saved: deposition_profiles.png')

# ════════════════════════════════════════════════════════════════════
# Figure 3: Top-down deposition views
# ════════════════════════════════════════════════════════════════════
n_theta = 360
theta = np.linspace(0, 2*np.pi, n_theta)
theta_c = np.linspace(0, 2*np.pi, 200)

ncols = (1 if not has_opt else 2) if has_orig else 1
fig3, axes3 = plt.subplots(1, ncols, figsize=(7*ncols, 7))
if ncols == 1:
    axes3 = [axes3]

datasets = []
if has_orig:
    datasets.append((axes3[0], do, f'Original 6" (t={t_last_orig:.0f}s)', R_COUPON*3))
if has_opt:
    idx = 1 if has_orig else 0
    datasets.append((axes3[idx], dop, f'Optimized 4" (t={t_last_opt:.0f}s)', R_COUPON*3))

# Get common color scale
all_scale = []
if has_orig: all_scale.extend(do['scale_um'])
if has_opt: all_scale.extend(dop['scale_um'])
vmax = max(all_scale) * 1.05

for ax, d, label, r_lim in datasets:
    R_grid, Theta_grid = np.meshgrid(d['r'], theta)
    X = R_grid * np.cos(Theta_grid)
    Y = R_grid * np.sin(Theta_grid)
    S_2d = np.tile(d['scale_um'], (n_theta, 1))

    pc = ax.pcolormesh(X, Y, S_2d, cmap='hot_r', shading='gouraud',
                       vmin=0, vmax=vmax)
    plt.colorbar(pc, ax=ax, label='Scale (um)', shrink=0.8)
    ax.plot(R_COUPON*np.cos(theta_c), R_COUPON*np.sin(theta_c),
            'w--', lw=2, label='Coupon edge')
    ax.set_xlabel('x (mm)')
    ax.set_ylabel('y (mm)')
    ax.set_title(f'{label}\nmean={d["scale_um"].mean():.3f} um, '
                 f'max={d["scale_um"].max():.3f} um')
    ax.set_aspect('equal')
    ax.set_xlim(-20, 20)
    ax.set_ylim(-20, 20)
    ax.legend(fontsize=8, loc='lower left')

fig3.suptitle('Top-Down Scale Deposit View', fontsize=13)
plt.tight_layout()
fig3.savefig(OPT / 'deposition_topdown.png', dpi=150, bbox_inches='tight')
print('Saved: deposition_topdown.png')

# ════════════════════════════════════════════════════════════════════
# Summary
# ════════════════════════════════════════════════════════════════════
print('\n' + '='*60)
print('DEPOSITION SUMMARY')
print('='*60)

if has_orig:
    t_last = max(orig_data.keys())
    d = orig_data[t_last]
    dt_chem = t_last - 300  # seconds of chemistry
    print(f'\nOriginal 6" (t={t_last:.0f}s, {dt_chem:.0f}s chemistry):')
    print(f'  Max scale:      {d["scale_max_um"]:.3f} um')
    print(f'  Mean scale:     {d["scale_mean_um"]:.3f} um')
    print(f'  Growth rate:    {d["scale_mean_um"] / (dt_chem/3600):.3f} um/hr')
    print(f'  Ca depletion:   {d["Ca_depletion"]:.1f}%')
    print(f'  Omega range:    {d["Omega"].min():.1f} - {d["Omega"].max():.1f}')

if has_opt:
    t_last = max(opt_data.keys())
    d = opt_data[t_last]
    dt_chem = t_last - 300
    print(f'\nOptimized 4" (t={t_last:.0f}s, {dt_chem:.0f}s chemistry):')
    print(f'  Max scale:      {d["scale_max_um"]:.3f} um')
    print(f'  Mean scale:     {d["scale_mean_um"]:.3f} um')
    print(f'  Growth rate:    {d["scale_mean_um"] / (dt_chem/3600):.3f} um/hr')
    print(f'  Ca depletion:   {d["Ca_depletion"]:.1f}%')
    print(f'  Omega range:    {d["Omega"].min():.1f} - {d["Omega"].max():.1f}')

if has_orig and not has_opt:
    print('\n** Optimized case Phase 2 still running — rerun this script later **')
