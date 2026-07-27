#!/usr/bin/env python3
"""Post-process A_r recalibration runs.

Extracts steady-state rate from each A_r run and plots:
1. Growth rate vs A_r (showing transport ceiling)
2. Rate ratio vs A_r ratio (showing diminishing returns)
"""

import os
import re
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

# Constants
RHO_CALCITE = 2710.0      # kg/m³
M_CALCITE = 0.10009        # kg/mol
DY1 = 17.08e-6             # first cell height [m] (baseline Ny=80)
PAAKKONEN_TARGET = 29.0    # μm/day at q''=49, Re=6000

AR_VALUES = [1.366, 2.6, 5.0, 10.0]

def parse_log(logfile):
    """Extract time series of max precipitation rate from log."""
    times = []
    rates = []
    current_time = None
    with open(logfile) as f:
        for line in f:
            # Time step
            m = re.match(r'^Time = ([\d.e+-]+)', line)
            if m:
                current_time = float(m.group(1))
                continue
            # precipitationRate: [min, max] mol/m3/s
            m = re.search(r'precipitationRate.*\[\s*([\d.e+-]+)\s*,\s*([\d.e+-]+)\s*\]', line)
            if m and current_time is not None:
                times.append(current_time)
                rates.append(float(m.group(2)))  # max value
    return np.array(times), np.array(rates)

def rate_to_um_day(rate_mol_m3_s):
    """Convert volumetric rate [mol/m³/s] to growth rate [μm/day]."""
    return rate_mol_m3_s * M_CALCITE / RHO_CALCITE * DY1 * 86400 * 1e6

results = {}

for ar in AR_VALUES:
    logfile = f'results/ar_{ar}/log.scaleFoam.ar_{ar}'
    if not os.path.exists(logfile):
        logfile = f'log.scaleFoam.ar_{ar}'
    if not os.path.exists(logfile):
        print(f"WARNING: No log for A_r={ar}")
        continue

    times, rates = parse_log(logfile)
    if len(times) == 0:
        print(f"WARNING: No rate data for A_r={ar}")
        continue

    # Steady-state: average last 20% of time series
    n_ss = max(1, len(rates) // 5)
    rate_ss = np.mean(rates[-n_ss:])
    rate_std = np.std(rates[-n_ss:])
    growth = rate_to_um_day(rate_ss)

    results[ar] = {
        'rate_ss': rate_ss,
        'rate_std': rate_std,
        'growth': growth,
        'times': times,
        'rates': rates,
    }
    print(f"A_r={ar:6.3f}  rate={rate_ss:.4f} mol/m³/s  growth={growth:.1f} μm/day  "
          f"({growth/PAAKKONEN_TARGET*100:.0f}% of Pääkkönen)")

if len(results) < 2:
    print("ERROR: Need at least 2 runs for comparison")
    sys.exit(1)

# --- Plot 1: Growth rate vs A_r ---
fig, axes = plt.subplots(1, 2, figsize=(12, 5))

ar_list = sorted(results.keys())
growth_list = [results[ar]['growth'] for ar in ar_list]

ax = axes[0]
ax.semilogx(ar_list, growth_list, 'bo-', markersize=8, linewidth=2)
ax.axhline(PAAKKONEN_TARGET, color='r', linestyle='--', linewidth=1.5,
           label=f'Pääkkönen target: {PAAKKONEN_TARGET} μm/day')
ax.axhspan(PAAKKONEN_TARGET * 0.53, PAAKKONEN_TARGET * 1.47, alpha=0.15, color='red',
           label='±47% exp. uncertainty')
ax.set_xlabel('$A_r$ [mol/(m² s)]', fontsize=12)
ax.set_ylabel('Growth rate [μm/day]', fontsize=12)
ax.set_title('A_r Recalibration: Growth Rate', fontsize=13)
ax.legend(fontsize=10)
ax.grid(True, alpha=0.3)

# --- Plot 2: Time series ---
ax = axes[1]
for ar in ar_list:
    r = results[ar]
    growth_ts = rate_to_um_day(r['rates'])
    ax.plot(r['times'], growth_ts, label=f'$A_r$ = {ar}')
ax.axhline(PAAKKONEN_TARGET, color='r', linestyle='--', linewidth=1.5, alpha=0.5)
ax.set_xlabel('Time [s]', fontsize=12)
ax.set_ylabel('Growth rate [μm/day]', fontsize=12)
ax.set_title('Rate Evolution', fontsize=13)
ax.legend(fontsize=10)
ax.grid(True, alpha=0.3)
ax.set_xlim(left=0)

plt.tight_layout()
plt.savefig('ar_recalibration.png', dpi=150)
print(f"\nPlot saved: ar_recalibration.png")

# --- Find A_r that matches target ---
if len(ar_list) >= 2:
    from scipy.interpolate import interp1d
    try:
        f_interp = interp1d(growth_list, ar_list, kind='linear', fill_value='extrapolate')
        ar_target = float(f_interp(PAAKKONEN_TARGET))
        print(f"\nInterpolated A_r for {PAAKKONEN_TARGET} μm/day: {ar_target:.3f} mol/(m² s)")
        print(f"  (= {ar_target/1.366:.2f}× current A_r)")
    except Exception as e:
        print(f"Interpolation failed: {e}")

# --- Summary table ---
print("\n=== Summary ===")
print(f"{'A_r':>8s} {'Rate [mol/m³/s]':>16s} {'Growth [μm/day]':>16s} {'% of target':>12s} {'A_r ratio':>10s}")
for ar in ar_list:
    r = results[ar]
    print(f"{ar:8.3f} {r['rate_ss']:16.4f} {r['growth']:16.1f} {r['growth']/PAAKKONEN_TARGET*100:11.0f}% {ar/1.366:10.2f}×")
