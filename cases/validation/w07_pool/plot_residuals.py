#!/usr/bin/env python3
"""Plot residuals from scaleFoam log file."""
import re
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path

CASE = Path(__file__).parent
LOG = CASE / 'log.scaleFoam.phase2_nofreeze'

# Parse residuals
times = []
residuals = {
    'Ux': [], 'Uy': [], 'h': [], 'p_rgh': [],
    'C_Ca': [], 'C_C4': [], 'C_Na': [], 'C_Cl': []
}

cur_t = None
cur_res = {}

with open(LOG) as f:
    for line in f:
        m = re.match(r'^Time = ([\d.]+)', line)
        if m:
            if cur_t is not None and cur_res:
                times.append(cur_t)
                for k in residuals:
                    residuals[k].append(cur_res.get(k, np.nan))
            cur_t = float(m.group(1))
            cur_res = {}

        # Match solver lines: "DILUPBiCGStab:  Solving for Ux, Initial residual = 0.001, Final residual = 1e-9, No Iterations 1"
        m = re.match(r'\w+:\s+Solving for (\w+), Initial residual = ([\d.eE+-]+)', line)
        if m:
            name = m.group(1)
            val = float(m.group(2))
            if name in residuals:
                cur_res[name] = val  # keep last (final corrector) per timestep

# Append last
if cur_t is not None and cur_res:
    times.append(cur_t)
    for k in residuals:
        residuals[k].append(cur_res.get(k, np.nan))

times = np.array(times)

# Also parse scale thickness and precipitation rate
scale_times = []
scale_vals = []
precip_vals = []
si_vals = []

with open(LOG) as f:
    cur_t2 = None
    for line in f:
        m = re.match(r'^Time = ([\d.]+)', line)
        if m:
            cur_t2 = float(m.group(1))
        if 'scaleThickness on fluid_to_solid' in line:
            m2 = re.search(r'\[[\d.eE+-]+, ([\d.eE+-]+)\]', line)
            if m2 and cur_t2 is not None:
                scale_times.append(cur_t2)
                scale_vals.append(float(m2.group(1)))
        if 'precipitationRate:' in line:
            m2 = re.search(r'\[[\d.eE+-]+, ([\d.eE+-]+)\]', line)
            if m2:
                precip_vals.append(float(m2.group(1)))
        if 'SI_calcite:' in line:
            m2 = re.search(r'\[([-\d.eE+]+), ([\d.eE+-]+)\]', line)
            if m2:
                si_vals.append(float(m2.group(2)))

scale_times = np.array(scale_times)
scale_vals = np.array(scale_vals)
precip_vals = np.array(precip_vals[:len(scale_times)])
si_vals = np.array(si_vals[:len(scale_times)])

# --- Figure 1: Residuals ---
fig, axes = plt.subplots(2, 1, figsize=(12, 8), sharex=True)

ax = axes[0]
for name in ['Ux', 'Uy', 'h', 'p_rgh']:
    vals = np.array(residuals[name])
    mask = ~np.isnan(vals)
    if mask.sum() > 0:
        ax.semilogy(times[mask], vals[mask], label=name, linewidth=0.5)
ax.set_ylabel('Initial Residual')
ax.set_title('Flow + Energy Residuals')
ax.legend(loc='upper right', fontsize=8)
ax.grid(True, alpha=0.3)

ax = axes[1]
for name in ['C_Ca', 'C_C4', 'C_Na', 'C_Cl']:
    vals = np.array(residuals[name])
    mask = ~np.isnan(vals)
    if mask.sum() > 0:
        ax.semilogy(times[mask], vals[mask], label=name, linewidth=0.5)
ax.set_xlabel('Time (s)')
ax.set_ylabel('Initial Residual')
ax.set_title('Species Transport Residuals')
ax.legend(loc='upper right', fontsize=8)
ax.grid(True, alpha=0.3)

plt.suptitle('W-07 Pool Phase 2 (live flow, no acceleration): Residuals', fontsize=13)
plt.tight_layout()
plt.savefig(CASE / 'w07_residuals.png', dpi=150, bbox_inches='tight')
print(f"Saved: w07_residuals.png")

# --- Figure 2: Chemistry diagnostics ---
if len(scale_times) > 0:
    fig, axes = plt.subplots(3, 1, figsize=(12, 10), sharex=True)

    ax = axes[0]
    ax.plot(scale_times, np.array(scale_vals) * 1e6, 'b-', linewidth=0.8)
    ax.set_ylabel('Max scale thickness (um)')
    ax.set_title('Scale Growth')
    ax.grid(True, alpha=0.3)

    ax = axes[1]
    if len(precip_vals) > 0:
        ax.plot(scale_times[:len(precip_vals)], precip_vals, 'r-', linewidth=0.8)
    ax.set_ylabel('Max precip. rate (mol/m3/s)')
    ax.set_title('Precipitation Rate')
    ax.grid(True, alpha=0.3)

    ax = axes[2]
    if len(si_vals) > 0:
        ax.plot(scale_times[:len(si_vals)], si_vals, 'g-', linewidth=0.8)
    ax.set_ylabel('Max SI_calcite')
    ax.set_xlabel('Time (s)')
    ax.set_title('Saturation Index')
    ax.grid(True, alpha=0.3)

    plt.suptitle('W-07 Pool Phase 2 (live flow, no acceleration): Chemistry', fontsize=13)
    plt.tight_layout()
    plt.savefig(CASE / 'w07_chemistry_diagnostics.png', dpi=150, bbox_inches='tight')
    print(f"Saved: w07_chemistry_diagnostics.png")

print(f"\nParsed {len(times)} time steps, {len(scale_times)} chemistry steps")
print(f"Time range: [{times[0]:.2f}, {times[-1]:.2f}] s")
if len(scale_vals) > 0:
    print(f"Scale range: [0, {scale_vals[-1]*1e6:.2f}] um")
