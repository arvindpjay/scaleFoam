#!/usr/bin/env python3
"""
W-04: Three alternative presentations of the T_wall startup transient.

Option 1: Annotated step — label the thermal equilibration with an arrow
Option 2: Broken x-axis — log scale first 100 s, linear 0-24 h
Option 3: Start at t = 100 s — skip transient entirely

Saves: w04_twall_option1.png, w04_twall_option2.png, w04_twall_option3.png
"""
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
from pathlib import Path
import re

CASE_DIR = Path(__file__).parent

# =============================================================================
# Parse log
# =============================================================================

def parse_log_data(logfile):
    times, T_maxs, delta_maxs = [], [], []
    current_time = 0
    fluid_Tmax = 0
    with open(logfile) as f:
        lines = f.readlines()
    for line in lines:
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
    times = np.array(times); T_maxs = np.array(T_maxs); delta_maxs = np.array(delta_maxs)
    if times.size:
        _, keep = np.unique(times, return_index=True)
        times, T_maxs, delta_maxs = times[keep], T_maxs[keep], delta_maxs[keep]
    return times, T_maxs, delta_maxs

logfile = CASE_DIR / 'log.scaleFoam.phase2'
times, T_maxs, delta_maxs = parse_log_data(logfile)

stride = max(1, len(times) // 500)
t_plot = times[::stride]
T_plot = T_maxs[::stride]
T_BASELINE = 92.3   # clean-wall quasi-steady T_wall [C]


def make_panel(ax, t_h, T, label_step=False, xlim=None):
    """Plot T_wall on ax with optional step annotation."""
    ax.plot(t_h, T, 'r-', linewidth=1.5)
    ax.axhline(y=T_BASELINE, color='gray', linestyle='--', alpha=0.6,
               label=f'Clean wall ({T_BASELINE}°C)')
    ax.set_ylabel(r'$T_{wall,max}$ [°C]')
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=9)
    if xlim:
        ax.set_xlim(xlim)
    if label_step:
        # Arrow pointing to the vertical rise
        ax.annotate(
            'Thermal equilibration\n($\\tau \\approx L/U \\approx 2$ s)',
            xy=(0.15, T_BASELINE + 0.3),
            xytext=(2.5, 87),
            fontsize=9,
            arrowprops=dict(arrowstyle='->', color='black', lw=1.2),
            bbox=dict(boxstyle='round,pad=0.3', facecolor='lightyellow', alpha=0.85)
        )


# =============================================================================
# Option 1: Annotated step
# =============================================================================
fig1, ax = plt.subplots(figsize=(8, 4))
make_panel(ax, t_plot / 3600, T_plot, label_step=True)
ax.set_xlabel('Time [h]')
ax.set_title('Option 1: Annotated step')
fig1.tight_layout()
fig1.savefig(CASE_DIR / 'w04_twall_option1.png', dpi=150, bbox_inches='tight')
fig1.savefig(CASE_DIR / 'w04_twall_option1.pdf', dpi=150, bbox_inches='tight')
print('Saved: w04_twall_option1.png')

# =============================================================================
# Option 2: Broken x-axis — left panel shows 0-100 s ramp, right shows
# quasi-steady fouling rise (after transient).  Each panel has its own y-axis
# scale so the slow +4.5 C rise is visible on the right.
# =============================================================================
T_SPLIT_S = 100   # seconds — ramp completes by t=76 s

fig2, (ax_left, ax_right) = plt.subplots(1, 2, figsize=(10, 4),
                                          gridspec_kw={'width_ratios': [1, 4]})
fig2.subplots_adjust(wspace=0.08)

# ---- Left panel: 0–100 s, full ramp ----
# Use raw (unsubsampled) arrays — stride=1728 means no subsampled point falls in 0–100 s
mask_early = times <= T_SPLIT_S
ax_left.plot(times[mask_early], T_maxs[mask_early], 'r-', linewidth=1.5)
ax_left.axhline(y=T_BASELINE, color='gray', linestyle='--', alpha=0.6)
ax_left.set_xlabel('Time [s]')
ax_left.set_ylabel(r'$T_{wall,max}$ [°C]')
ax_left.set_xlim(0, T_SPLIT_S)
ax_left.set_ylim(50, 95)
ax_left.grid(True, alpha=0.3)
ax_left.set_title('Thermal startup (0 – 100 s)', fontsize=10)
ax_left.annotate('Ramp: ~76 s\n($\\tau \\approx L/U$)',
                 xy=(76, T_BASELINE), xytext=(30, 75),
                 fontsize=8, arrowprops=dict(arrowstyle='->', color='black'),
                 bbox=dict(boxstyle='round', facecolor='lightyellow', alpha=0.85))

# ---- Right panel: quasi-steady + fouling rise ----
mask_late = t_plot > T_SPLIT_S
t_late_h = t_plot[mask_late] / 3600
T_late   = T_plot[mask_late]
ax_right.plot(t_late_h, T_late, 'r-', linewidth=1.5)
ax_right.axhline(y=T_BASELINE, color='gray', linestyle='--', alpha=0.6,
                 label=f'Clean wall ({T_BASELINE}°C)')
ax_right.set_xlabel('Time [h]')
ax_right.set_ylabel(r'$T_{wall,max}$ [°C]')
ax_right.set_xlim(0, 24)
ax_right.set_ylim(91.5, 97.5)   # zoom in to show +4.5 C rise clearly
ax_right.grid(True, alpha=0.3)
ax_right.legend(fontsize=9, loc='upper left')
ax_right.set_title('Fouling-driven rise (0 – 24 h)', fontsize=10)
ax_right.annotate(f'+4.45°C from\nthermal feedback',
                  xy=(24, T_late[-1]), xytext=(15, 93.5),
                  fontsize=8, arrowprops=dict(arrowstyle='->', color='darkred'),
                  bbox=dict(boxstyle='round', facecolor='lightyellow', alpha=0.85))

# Broken axis markers on shared border
d = 0.015
for ax, side in [(ax_left, 'right'), (ax_right, 'left')]:
    kw = dict(transform=ax.transAxes, color='k', clip_on=False, lw=1.5)
    x = 1 if side == 'right' else 0
    ax.plot([x - d, x + d], [-d, +d], **kw)
    ax.plot([x - d, x + d], [1 - d, 1 + d], **kw)

fig2.suptitle('Option 2: Broken x-axis — startup detail (left) + full 24 h (right)',
              fontsize=11)
fig2.tight_layout()
fig2.savefig(CASE_DIR / 'w04_twall_option2.png', dpi=150, bbox_inches='tight')
fig2.savefig(CASE_DIR / 'w04_twall_option2.pdf', dpi=150, bbox_inches='tight')
print('Saved: w04_twall_option2.png')

# =============================================================================
# Option 3: Start at t = 100 s
# =============================================================================
fig3, ax = plt.subplots(figsize=(8, 4))
mask_trim = t_plot > 100
make_panel(ax, t_plot[mask_trim] / 3600, T_plot[mask_trim], xlim=(0, 24))
ax.set_xlabel('Time [h]')
ax.set_title('Option 3: Start after thermal transient (t > 100 s)')
# Note
ax.text(0.02, 0.08, 'Thermal startup transient (< 100 s) omitted',
        transform=ax.transAxes, fontsize=8, color='gray', style='italic')
fig3.tight_layout()
fig3.savefig(CASE_DIR / 'w04_twall_option3.png', dpi=150, bbox_inches='tight')
fig3.savefig(CASE_DIR / 'w04_twall_option3.pdf', dpi=150, bbox_inches='tight')
print('Saved: w04_twall_option3.png')

plt.close('all')
print('Done.')
