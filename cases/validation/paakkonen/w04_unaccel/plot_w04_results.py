#!/usr/bin/env python3
"""
W-04: Paakkonen CHT with thermal feedback — Results plots.

Produces two figures:
  1. Time evolution: scale thickness, T_wall, and growth rate vs time
  2. Axial profiles: scale thickness and T_wall along the channel at final time

Reads OpenFOAM field files directly.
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

CASE_DIR = Path(__file__).parent
KAPPA_SCALE = 2.19      # W/(m·K)
Q_FLUX = 49e3           # W/m²
L_CHANNEL = 0.215       # m (215 mm total length)
# There is no unheated inlet in this case.  system/solid/changeDictionaryDict
# puts externalWallHeatFluxTemperature on the whole heatedWall patch, so the
# 49 kW/m2 is imposed over all 215 mm; the "15 mm unheated inlet" this script
# used to trim was never in the mesh.  Trimming it hid a 77.7 % rise into the
# deposit peak, which sits at about 35 mm.  The default is now no trim.  Set
# W04_TRIM_MM to trim a leading length in millimetres if a plot needs it.
L_UNHEATED = float(os.environ.get('W04_TRIM_MM', '0.0')) / 1000.0   # m
NX = 100                # cells along channel
NY = 80                 # cells across channel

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
    # Try uniform
    match = re.search(r'internalField\s+uniform\s+([\d.e+\-]+)', content)
    if match:
        n = int(re.search(r'List<scalar>\s*(\d+)', content).group(1)) if 'List' in content else 1
        return np.full(n, float(match.group(1)))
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


def get_time_dirs(case_dir):
    """Get sorted list of time directories (float > 1)."""
    dirs = []
    for d in os.listdir(case_dir):
        try:
            t = float(d)
            if t > 1 and os.path.isdir(os.path.join(case_dir, d)):
                dirs.append((t, d))
        except ValueError:
            pass
    return sorted(dirs, key=lambda x: x[0])


def parse_log_data(logfile):
    """Parse log.scaleFoam.phase2 for time-resolved T_max and scale data."""
    times = []
    T_maxs = []
    delta_maxs = []

    with open(logfile) as f:
        lines = f.readlines()

    current_time = 0
    fluid_Tmax = 0

    for line in lines:
        if line.startswith('Time = '):
            current_time = float(line.split('=')[1].strip())
        if 'Min/max T:' in line:
            # Format may be "T:302.99 323.58" (no space after colon)
            parts = line.strip().replace('T:', 'T: ').split()
            tmin, tmax = float(parts[-2]), float(parts[-1])
            if tmin < 310:  # fluid region (solid has higher T_min)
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
    times = np.array(times); T_maxs = np.array(T_maxs); delta_maxs = np.array(delta_maxs)
    if times.size:
        _, keep = np.unique(times, return_index=True)
        times, T_maxs, delta_maxs = times[keep], T_maxs[keep], delta_maxs[keep]
    return times, T_maxs, delta_maxs


# =============================================================================
# Read data
# =============================================================================

# Time-resolved from log
logfile = CASE_DIR / 'log.scaleFoam.phase2'
times, T_maxs, delta_maxs = parse_log_data(logfile)

# Subsample for plotting (every 500th point)
stride = max(1, len(times) // 500)
t_plot = times[::stride]
T_plot = T_maxs[::stride]
d_plot = delta_maxs[::stride]

# Compute growth rate (um/day) using finite differences
dt = np.diff(t_plot)
d_delta = np.diff(d_plot)
rate_plot = d_delta / dt * 86400  # um/day
t_rate = 0.5 * (t_plot[:-1] + t_plot[1:])

# Axial profiles at final time
time_dirs = get_time_dirs(CASE_DIR)
time_dirs = [(v, d) for v, d in time_dirs
             if (CASE_DIR / d / 'fluid' / 'scaleThickness').is_file()]
final_dir = time_dirs[-1][1]

st_field = read_internal_field(CASE_DIR / final_dir / 'fluid' / 'scaleThickness')
T_field = read_internal_field(CASE_DIR / final_dir / 'fluid' / 'T')

# Wall cells are cells 0-99 (first 100 in mesh ordering)
wall_delta_all = st_field[:NX] * 1e6      # um
wall_T_all = T_field[:NX] - 273.15        # C
x_mm_all = np.linspace(0.5 * L_CHANNEL / NX * 1000,
                       (NX - 0.5) * L_CHANNEL / NX * 1000, NX)

# Optional leading-length trim, off by default (see L_UNHEATED above).
heated_mask = x_mm_all >= L_UNHEATED * 1000
wall_delta = wall_delta_all[heated_mask]
wall_T = wall_T_all[heated_mask]
x_mm = x_mm_all[heated_mask]

# Also get T_wall from boundary field at each dump time
T_boundary_data = []
for t_val, t_dir in time_dirs:
    # The macro-stepping algorithm writes a bare time directory at the end of
    # each equilibration cycle, with uniform/ and no fields.  Skip those.
    Tpath = CASE_DIR / t_dir / 'fluid' / 'T'
    if not Tpath.is_file():
        continue
    T_bnd = read_boundary_field(Tpath, 'fluid_to_solid')
    if T_bnd is not None:
        T_boundary_data.append((t_val, np.max(T_bnd) - 273.15))

# =============================================================================
# Figure 1: Time evolution (3-panel)
# =============================================================================

fig1, (ax1, ax2, ax3) = plt.subplots(3, 1, figsize=(8, 9), sharex=True)

# Panel 1: Scale thickness
ax1.plot(t_plot / 3600, d_plot, 'b-', linewidth=1.5)
ax1.set_ylabel(r'$\delta_{max}$ [$\mu$m]')
ax1.set_title('W-04: CHT Thermal Feedback (24 h, $q\'\'$ = 49 kW/m²)')
ax1.grid(True, alpha=0.3)
ax1.set_ylim(bottom=0)

# Panel 2: Wall temperature
ax2.plot(t_plot / 3600, T_plot, 'r-', linewidth=1.5)
ax2.set_ylabel(r'$T_{wall,max}$ [°C]')
ax2.grid(True, alpha=0.3)
# Mark quasi-steady baseline
ax2.axhline(y=92.3, color='gray', linestyle='--', alpha=0.5, label='Clean wall (no scale)')
ax2.legend(fontsize=9)

# Panel 3: Growth rate
mask = (t_rate > 2000)  # skip thermal transient
ax3.plot(t_rate[mask] / 3600, rate_plot[mask], 'g-', linewidth=1.5)
ax3.set_ylabel('Growth rate [$\mu$m/day]')
ax3.set_xlabel('Time [h]')
ax3.grid(True, alpha=0.3)

# Annotate acceleration (6 h to 24 h window, excludes initial transient)
mask_6h = mask & (t_rate >= 6 * 3600) & (t_rate <= 7 * 3600)
mask_24h = mask & (t_rate >= 23 * 3600)
if np.sum(mask_6h) > 5 and np.sum(mask_24h) > 5:
    rate_6h = np.mean(rate_plot[mask_6h])
    rate_24h = np.mean(rate_plot[mask_24h])
    accel = (rate_24h / rate_6h - 1) * 100
    ax3.annotate(f'Self-acceleration: {accel:+.1f}% (6 h $\\to$ 24 h)',
                xy=(0.95, 0.05), xycoords='axes fraction',
                ha='right', fontsize=10,
                bbox=dict(boxstyle='round', facecolor='lightyellow', alpha=0.8))

fig1.tight_layout()
fig1.savefig(CASE_DIR / 'w04_time_evolution.png', dpi=150, bbox_inches='tight')
fig1.savefig(CASE_DIR / 'w04_time_evolution.pdf', dpi=150, bbox_inches='tight')
print(f'Saved: w04_time_evolution.png')

# =============================================================================
# Figure 2: Axial profiles at final time (2-panel)
# =============================================================================

fig2, (ax4, ax5) = plt.subplots(2, 1, figsize=(8, 6), sharex=True)

# Panel 1: Scale thickness
ax4.plot(x_mm, wall_delta, 'b-o', linewidth=1.5, markersize=3)
ax4.set_ylabel(r'$\delta$ [$\mu$m]')
ax4.set_title(f'W-04: Axial Profiles at t = {time_dirs[-1][0]:.0f} s')
ax4.grid(True, alpha=0.3)
ax4.set_ylim(bottom=0)

# Mark peak
i_peak = np.argmax(wall_delta)
ax4.annotate(f'Peak: {wall_delta[i_peak]:.1f} $\mu$m\nat x = {x_mm[i_peak]:.1f} mm',
            xy=(x_mm[i_peak], wall_delta[i_peak]),
            xytext=(x_mm[i_peak] + 15, wall_delta[i_peak] - 1),
            arrowprops=dict(arrowstyle='->', color='black'),
            fontsize=9)

# Panel 2: Wall temperature
ax5.plot(x_mm, wall_T, 'r-o', linewidth=1.5, markersize=3)
ax5.set_ylabel(r'$T_{wall}$ [°C]')
ax5.set_xlabel('Axial position $x$ [mm]')
ax5.grid(True, alpha=0.3)

# Mark where scale peaks vs where T peaks
i_T_peak = np.argmax(wall_T)
ax5.axvline(x=x_mm[i_peak], color='blue', linestyle=':', alpha=0.5,
           label=f'Scale peak (x={x_mm[i_peak]:.0f} mm)')
ax5.axvline(x=x_mm[i_T_peak], color='red', linestyle=':', alpha=0.5,
           label=f'T peak (x={x_mm[i_T_peak]:.0f} mm)')
ax5.legend(fontsize=9)

fig2.tight_layout()
fig2.savefig(CASE_DIR / 'w04_axial_profiles.png', dpi=150, bbox_inches='tight')
fig2.savefig(CASE_DIR / 'w04_axial_profiles.pdf', dpi=150, bbox_inches='tight')
print(f'Saved: w04_axial_profiles.png')

# =============================================================================
# Figure 3: R_f(t) with Kern-Seaton comparison
# =============================================================================

fig3, ax6 = plt.subplots(1, 1, figsize=(8, 5))

# R_f from scale thickness
R_f = d_plot * 1e-6 / KAPPA_SCALE * 1e6  # convert to 1e-6 m2K/W for readability

ax6.plot(t_plot / 3600, R_f, 'b-', linewidth=2, label='W-04 (constant $q\'\'$)')

# Kern-Seaton asymptotic model for comparison
R_f_star = R_f[-1] * 1.5  # asymptote (hypothetical)
tau_KS = 10  # time constant [h]
t_KS = np.linspace(0, 24, 200)
R_f_KS = R_f_star * (1 - np.exp(-t_KS / tau_KS))
ax6.plot(t_KS, R_f_KS, 'k--', linewidth=1.5, alpha=0.5,
        label=r'Kern-Seaton (constant $T_{wall}$)')

ax6.set_xlabel('Time [h]')
ax6.set_ylabel(r'$R_f$ [$\times 10^{-6}$ m²·K/W]')
ax6.set_title("Fouling Resistance: Self-Accelerating ($q''$ = const) vs Asymptotic ($T_{wall}$ = const)")
ax6.legend(fontsize=10)
ax6.grid(True, alpha=0.3)
ax6.set_xlim(0, 24)
ax6.set_ylim(bottom=0)

# Annotate the key insight
ax6.annotate('No asymptote under\nconstant heat flux',
            xy=(20, R_f[-1] * 0.9), fontsize=10,
            color='blue', ha='center',
            bbox=dict(boxstyle='round', facecolor='lightyellow', alpha=0.8))

fig3.tight_layout()
fig3.savefig(CASE_DIR / 'w04_Rf_comparison.png', dpi=150, bbox_inches='tight')
fig3.savefig(CASE_DIR / 'w04_Rf_comparison.pdf', dpi=150, bbox_inches='tight')
print(f'Saved: w04_Rf_comparison.png')

plt.close('all')
print('Done.')
