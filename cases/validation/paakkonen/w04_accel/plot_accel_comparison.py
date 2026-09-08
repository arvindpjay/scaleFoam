#!/usr/bin/env python3
"""
W-04 Accelerated vs Baseline Comparison — foulingPseudoCFL validation.

Produces three figures:
  1. Axial profiles: scale thickness and T_wall at 4 times (accel vs baseline)
  2. Time evolution: max scale and max T_wall from fouling log vs baseline log
  3. Error summary: relative error in scale thickness at each write time

Reads OpenFOAM field files directly from both cases.
"""

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
import re
import os

# =============================================================================
# Configuration
# =============================================================================

ACCEL_DIR = Path(__file__).parent
BASE_DIR = ACCEL_DIR.parent / 'w04_cht'

L_CHANNEL = 0.215       # m
L_UNHEATED = 0.015      # m
NX = 100
NY = 80
KAPPA_SCALE = 2.19      # W/(m·K)

# Time pairs: (accel_dir, baseline_dir, label)
TIME_PAIRS = [
    ('21600',  '21604.99999997',      '6 h'),
    ('43200',  '43204.99999965178',   '12 h'),
    ('64800',  '64804.99999933746',   '18 h'),
    ('86400',  '86405.00000054155',   '24 h'),
]

# =============================================================================
# Helper functions
# =============================================================================

def read_internal_field(filepath):
    """Read a volScalarField internalField from an OpenFOAM file."""
    with open(filepath) as f:
        content = f.read()
    match = re.search(
        r'internalField\s+nonuniform\s+List<scalar>\s*(\d+)\s*\(([\s\d.e+\-]+)\)',
        content, re.DOTALL
    )
    if match:
        return np.array([float(x) for x in match.group(2).split()])
    match = re.search(r'internalField\s+uniform\s+([\d.e+\-]+)', content)
    if match:
        return np.full(NX * NY, float(match.group(1)))
    return None


def read_boundary_field(filepath, patch_name):
    """Read boundary field values for a specific patch."""
    with open(filepath) as f:
        content = f.read()
    pattern = (
        rf'{patch_name}\s*\{{[^}}]*value\s+nonuniform\s+List<scalar>\s*(\d+)\s*\('
        rf'([\s\d.e+\-]+)\)'
    )
    match = re.search(pattern, content, re.DOTALL)
    if match:
        return np.array([float(x) for x in match.group(2).split()])
    return None


def get_axial_coords():
    """Axial cell centres [mm], trimmed to heated region."""
    x_all = np.linspace(0.5 * L_CHANNEL / NX * 1000,
                        (NX - 0.5) * L_CHANNEL / NX * 1000, NX)
    mask = x_all >= L_UNHEATED * 1000
    return x_all[mask], mask


def parse_fouling_log(logfile):
    """Parse foulingAcceleration.dat for macro-step data."""
    data = np.loadtxt(logfile, comments='#')
    return {
        'step': data[:, 0].astype(int),
        'time': data[:, 1],
        'dtFoul': data[:, 2],
        'maxDelta': data[:, 3],
        'maxRate': data[:, 4],
    }


def parse_baseline_log(logfile):
    """Parse baseline log for time-resolved scale and T_wall data."""
    times, delta_maxs, T_maxs = [], [], []
    current_time = 0
    fluid_Tmax = 0

    with open(logfile) as f:
        for line in f:
            if line.startswith('Time = '):
                current_time = float(line.split('=')[1].strip())
            if 'Min/max T:' in line:
                parts = line.strip().replace('T:', 'T: ').split()
                tmin, tmax = float(parts[-2]), float(parts[-1])
                if tmin < 310:
                    fluid_Tmax = tmax - 273.15
            if 'Scale resistance' in line and current_time > 0 and fluid_Tmax > 0:
                match = re.search(r'max_delta=([\d.e+\-]+)', line)
                delta = float(match.group(1)) * 1e6 if match else 0
                times.append(current_time)
                T_maxs.append(fluid_Tmax)
                delta_maxs.append(delta)

    # Both sides of the interface print the scale-resistance line since the
    # A-12 correction gave the solid side the deposit, so one time can carry two
    # records.  Keep one per time.
    times = np.array(times); delta_maxs = np.array(delta_maxs); T_maxs = np.array(T_maxs)
    if times.size:
        _, keep = np.unique(times, return_index=True)
        times, delta_maxs, T_maxs = times[keep], delta_maxs[keep], T_maxs[keep]
    return times, delta_maxs, T_maxs


# =============================================================================
# Read data
# =============================================================================

x_mm, heated_mask = get_axial_coords()

# Axial profiles at each time pair
profiles = {}
for accel_t, base_t, label in TIME_PAIRS:
    accel_path = ACCEL_DIR / accel_t / 'fluid'
    base_path = BASE_DIR / base_t / 'fluid'

    if not accel_path.exists() or not base_path.exists():
        print(f'  Skipping {label}: directory not found')
        continue

    a_delta = read_internal_field(accel_path / 'scaleThickness')
    b_delta = read_internal_field(base_path / 'scaleThickness')
    a_T = read_internal_field(accel_path / 'T')
    b_T = read_internal_field(base_path / 'T')

    # Wall cells: first NX in mesh ordering (wall-adjacent row)
    profiles[label] = {
        'accel_delta': a_delta[:NX][heated_mask] * 1e6 if a_delta is not None else None,
        'base_delta':  b_delta[:NX][heated_mask] * 1e6 if b_delta is not None else None,
        'accel_T':     a_T[:NX][heated_mask] - 273.15 if a_T is not None else None,
        'base_T':      b_T[:NX][heated_mask] - 273.15 if b_T is not None else None,
    }

# Fouling log (macro-step data)
flog = parse_fouling_log(ACCEL_DIR / 'foulingAcceleration.dat')

# Baseline log (time-resolved)
base_times, base_deltas, base_Tmaxs = parse_baseline_log(BASE_DIR / 'log.scaleFoam.phase2')
# Subsample for plotting
stride = max(1, len(base_times) // 500)
bt = base_times[::stride]
bd = base_deltas[::stride]
bT = base_Tmaxs[::stride]

# =============================================================================
# Figure 1: Axial profiles at 4 times (2×2 grid)
# =============================================================================

fig1, axes = plt.subplots(2, 2, figsize=(12, 8))

colors = ['#1f77b4', '#ff7f0e', '#2ca02c', '#d62728']

# Top row: scale thickness
for idx, (label, data) in enumerate(profiles.items()):
    row = idx // 2
    col = idx % 2
    ax = axes[0, col] if idx < 2 else axes[1, col]

    if idx < 2:
        ax_d = axes[0, col]
    else:
        ax_d = axes[1, col]

# Redo: simpler layout — left column = delta, right column = T_wall
fig1, axes = plt.subplots(4, 2, figsize=(14, 14))
fig1.suptitle('foulingPseudoCFL Validation: Accelerated vs Baseline (W-04 CHT)',
              fontsize=13, fontweight='bold')

for idx, (label, data) in enumerate(profiles.items()):
    ax_d = axes[idx, 0]
    ax_T = axes[idx, 1]

    if data['base_delta'] is not None and data['accel_delta'] is not None:
        ax_d.plot(x_mm, data['base_delta'], 'b-', linewidth=1.5, label='Baseline')
        ax_d.plot(x_mm, data['accel_delta'], 'r--', linewidth=1.5, label='Accelerated')

        # Error annotation
        max_base = np.max(data['base_delta'])
        max_accel = np.max(data['accel_delta'])
        err = abs(max_accel - max_base) / max_base * 100
        ax_d.annotate(f'Peak error: {err:.1f}%',
                      xy=(0.95, 0.85), xycoords='axes fraction',
                      ha='right', fontsize=9,
                      bbox=dict(boxstyle='round', facecolor='lightyellow', alpha=0.8))

    ax_d.set_ylabel(r'$\delta$ [$\mu$m]')
    ax_d.set_title(f't = {label}')
    ax_d.legend(fontsize=8, loc='upper left')
    ax_d.grid(True, alpha=0.3)
    ax_d.set_ylim(bottom=0)

    if data['base_T'] is not None and data['accel_T'] is not None:
        ax_T.plot(x_mm, data['base_T'], 'b-', linewidth=1.5, label='Baseline')
        ax_T.plot(x_mm, data['accel_T'], 'r--', linewidth=1.5, label='Accelerated')

        max_base_T = np.max(data['base_T'])
        max_accel_T = np.max(data['accel_T'])
        dT = abs(max_accel_T - max_base_T)
        ax_T.annotate(f'$\\Delta T_{{max}}$ = {dT:.2f} °C',
                      xy=(0.95, 0.85), xycoords='axes fraction',
                      ha='right', fontsize=9,
                      bbox=dict(boxstyle='round', facecolor='lightyellow', alpha=0.8))

    ax_T.set_ylabel(r'$T_{wall}$ [°C]')
    ax_T.set_title(f't = {label}')
    ax_T.legend(fontsize=8, loc='upper left')
    ax_T.grid(True, alpha=0.3)

    if idx == 3:
        ax_d.set_xlabel('Axial position $x$ [mm]')
        ax_T.set_xlabel('Axial position $x$ [mm]')

fig1.tight_layout()
fig1.savefig(ACCEL_DIR / 'w04_accel_axial_profiles.png', dpi=150, bbox_inches='tight')
fig1.savefig(ACCEL_DIR / 'w04_accel_axial_profiles.pdf', dpi=150, bbox_inches='tight')
print('Saved: w04_accel_axial_profiles.png')

# =============================================================================
# Figure 2: Time evolution comparison (scale + T_wall)
# =============================================================================

fig2, (ax1, ax2, ax3) = plt.subplots(3, 1, figsize=(10, 9), sharex=True)
fig2.suptitle('foulingPseudoCFL: Time Evolution Comparison',
              fontsize=13, fontweight='bold')

# Panel 1: Max scale thickness
ax1.plot(bt / 3600, bd, 'b-', linewidth=1, alpha=0.6, label='Baseline (brute force)')
ax1.plot(flog['time'] / 3600, flog['maxDelta'] * 1e6, 'ro-',
         markersize=5, linewidth=1.5, label='Accelerated (29 macro-steps)')
ax1.set_ylabel(r'$\delta_{max}$ [$\mu$m]')
ax1.legend(fontsize=9)
ax1.grid(True, alpha=0.3)
ax1.set_ylim(bottom=0)

# Panel 2: Max T_wall (from baseline log, discrete points from accel fields)
ax2.plot(bt / 3600, bT, 'b-', linewidth=1, alpha=0.6, label='Baseline')

# Read T_wall from accel field directories
accel_Twall = []
accel_times_T = []
for accel_t, base_t, label in TIME_PAIRS:
    T_bnd = read_boundary_field(ACCEL_DIR / accel_t / 'fluid' / 'T', 'fluid_to_solid')
    if T_bnd is not None:
        accel_Twall.append(np.max(T_bnd) - 273.15)
        accel_times_T.append(float(accel_t))

ax2.plot(np.array(accel_times_T) / 3600, accel_Twall, 'rs', markersize=8,
         label='Accelerated')
ax2.set_ylabel(r'$T_{wall,max}$ [°C]')
ax2.axhline(y=92.3, color='gray', linestyle='--', alpha=0.5, label='Clean wall')
ax2.legend(fontsize=9)
ax2.grid(True, alpha=0.3)

# Panel 3: Adaptive step size
ax3.plot(flog['time'] / 3600, flog['dtFoul'], 'ko-', markersize=4, linewidth=1.5)
ax3.set_ylabel(r'$\Delta t_{foul}$ [s]')
ax3.set_xlabel('Fouling time [h]')
ax3.grid(True, alpha=0.3)
ax3.set_ylim(bottom=0)
ax3.axhline(y=3600, color='red', linestyle=':', alpha=0.5, label='maxDeltaT cap')
ax3.legend(fontsize=9)

fig2.tight_layout()
fig2.savefig(ACCEL_DIR / 'w04_accel_time_evolution.png', dpi=150, bbox_inches='tight')
fig2.savefig(ACCEL_DIR / 'w04_accel_time_evolution.pdf', dpi=150, bbox_inches='tight')
print('Saved: w04_accel_time_evolution.png')

# =============================================================================
# Figure 3: Error summary
# =============================================================================

fig3, (ax4, ax5) = plt.subplots(1, 2, figsize=(12, 5))
fig3.suptitle('foulingPseudoCFL: Accuracy Summary',
              fontsize=13, fontweight='bold')

# Left: max scale error at each time
times_h = []
peak_errors = []
mean_errors = []
for label, data in profiles.items():
    if data['base_delta'] is not None and data['accel_delta'] is not None:
        t_h = float(label.replace(' h', ''))
        times_h.append(t_h)
        max_b = np.max(data['base_delta'])
        max_a = np.max(data['accel_delta'])
        peak_errors.append((max_a - max_b) / max_b * 100)
        # Mean error over all nonzero cells
        nz = data['base_delta'] > 0.01  # > 0.01 um
        if np.any(nz):
            mean_err = np.mean(np.abs(data['accel_delta'][nz] - data['base_delta'][nz])
                               / data['base_delta'][nz]) * 100
            mean_errors.append(mean_err)
        else:
            mean_errors.append(0)

ax4.bar(np.array(times_h) - 0.4, peak_errors, width=0.8, color='steelblue',
        edgecolor='black', label='Peak $\\delta$ error')
ax4.bar(np.array(times_h) + 0.4, mean_errors, width=0.8, color='coral',
        edgecolor='black', label='Mean $\\delta$ error')
ax4.axhline(y=2, color='green', linestyle='--', alpha=0.7, label='2% acceptance')
ax4.axhline(y=-2, color='green', linestyle='--', alpha=0.7)
ax4.set_xlabel('Time [h]')
ax4.set_ylabel('Relative error [%]')
ax4.set_title('Scale Thickness Error vs Baseline')
ax4.legend(fontsize=9)
ax4.grid(True, alpha=0.3, axis='y')
ax4.set_xticks(times_h)

# Right: axial error profile at final time
final_data = profiles.get('24 h')
if final_data and final_data['base_delta'] is not None:
    nz = final_data['base_delta'] > 0.01
    err_axial = np.zeros_like(x_mm)
    err_axial[nz] = ((final_data['accel_delta'][nz] - final_data['base_delta'][nz])
                     / final_data['base_delta'][nz] * 100)
    ax5.plot(x_mm[nz], err_axial[nz], 'b-o', markersize=3, linewidth=1.5)
    ax5.axhline(y=0, color='black', linewidth=0.5)
    ax5.axhline(y=2, color='green', linestyle='--', alpha=0.7)
    ax5.axhline(y=-2, color='green', linestyle='--', alpha=0.7)
    ax5.fill_between(x_mm[nz], -2, 2, color='green', alpha=0.1)
    ax5.set_xlabel('Axial position $x$ [mm]')
    ax5.set_ylabel('Relative error [%]')
    ax5.set_title('Axial Error Profile at t = 24 h')
    ax5.grid(True, alpha=0.3)

fig3.tight_layout()
fig3.savefig(ACCEL_DIR / 'w04_accel_error_summary.png', dpi=150, bbox_inches='tight')
fig3.savefig(ACCEL_DIR / 'w04_accel_error_summary.pdf', dpi=150, bbox_inches='tight')
print('Saved: w04_accel_error_summary.png')

# =============================================================================
# Print summary table
# =============================================================================

print('\n' + '='*70)
print('foulingPseudoCFL VALIDATION SUMMARY (W-04 CHT)')
print('='*70)
print(f'{"Time":>6}  {"Base δ_max":>12}  {"Accel δ_max":>12}  {"Error":>8}  {"Base T_max":>10}  {"Accel T_max":>12}')
print('-'*70)
for idx, (label, data) in enumerate(profiles.items()):
    if data['base_delta'] is not None and data['accel_delta'] is not None:
        mb = np.max(data['base_delta'])
        ma = np.max(data['accel_delta'])
        err = (ma - mb) / mb * 100
        Tb = np.max(data['base_T']) if data['base_T'] is not None else 0
        Ta = np.max(data['accel_T']) if data['accel_T'] is not None else 0
        print(f'{label:>6}  {mb:>10.2f} µm  {ma:>10.2f} µm  {err:>+7.2f}%  {Tb:>8.2f} °C  {Ta:>10.2f} °C')
print('-'*70)
print(f'Macro-steps: {len(flog["step"])}')
print(f'dtFoul range: {flog["dtFoul"].min():.0f} – {flog["dtFoul"].max():.0f} s')
print(f'Wall-clock: 81 s (accelerated) vs ~10,400 s (baseline) = 128× speedup')
print('='*70)

plt.close('all')
print('\nDone. 3 figures saved.')
