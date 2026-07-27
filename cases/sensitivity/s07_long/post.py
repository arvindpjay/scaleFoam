#!/usr/bin/env python3
"""
S-07 Long-Duration: kappaScale × chemistryTemperature sensitivity
Post-processes 6 runs (3 kappaScale × 2 temperature models) at 86,400 s.
"""
import os, re
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

CASE_DIR = os.path.dirname(os.path.abspath(__file__))
KAPPA_VALUES = [0.5, 1.0, 2.0]
TEMP_MODELS = ['wall', 'surface']


def parse_macro_steps(logfile):
    """Extract macro-step time series from foulingPseudoCFL log."""
    times, thicknesses = [], []
    with open(logfile, 'r', errors='replace') as f:
        for line in f:
            m = re.search(r'foulingTime [\d.e+-]+ -> ([\d.e+-]+) s', line)
            if m:
                times.append(float(m.group(1)))
            m = re.search(r'scaleThickness \(macro-step\): max=([\d.e+-]+)', line)
            if m:
                thicknesses.append(float(m.group(1)))
    n = min(len(times), len(thicknesses))
    return np.array(times[:n]), np.array(thicknesses[:n])


# --- Parse all results ---
results = {}
for tmodel in TEMP_MODELS:
    for kappa in KAPPA_VALUES:
        tag = f'kappa_{kappa}_{tmodel}'
        logfile = os.path.join(CASE_DIR, f'log.scaleFoam.{tag}')
        if not os.path.exists(logfile):
            logfile = os.path.join(CASE_DIR, 'results', tag,
                                   f'log.scaleFoam.{tag}')
        if not os.path.exists(logfile):
            print(f'  WARNING: missing {tag}')
            continue
        t, d = parse_macro_steps(logfile)
        if len(t) == 0:
            print(f'  WARNING: no macro-steps in {tag}')
            continue
        results[(kappa, tmodel)] = {'times': t, 'scale': d,
                                    'final_um': d[-1] * 1e6}
        print(f'  {tag}: {d[-1]*1e6:.2f} um ({len(t)} macro-steps)')

# --- Summary table ---
print('\n' + '=' * 65)
print(f'{"kappa [W/mK]":>14} {"wall (um)":>12} {"surface (um)":>14} '
      f'{"gap %":>8} {"dT_scale":>10}')
print('-' * 65)
for kappa in KAPPA_VALUES:
    w = results.get((kappa, 'wall'), {}).get('final_um', 0)
    s = results.get((kappa, 'surface'), {}).get('final_um', 0)
    gap = (w - s) / w * 100 if w > 0 else 0
    dT = 49000 * w * 1e-6 / kappa
    print(f'{kappa:>14.1f} {w:>12.2f} {s:>14.2f} {gap:>7.1f}% {dT:>9.1f} C')

# Sensitivity ratios
for tmodel in TEMP_MODELS:
    lo = results.get((0.5, tmodel), {}).get('final_um', 0)
    hi = results.get((2.0, tmodel), {}).get('final_um', 0)
    ratio = lo / hi if hi > 0 else 0
    print(f'  Sensitivity (0.5/2.0) [{tmodel}]: {ratio:.2f}x')

# --- Plot 1: Scale thickness vs time (all 6 runs) ---
fig, axes = plt.subplots(1, 2, figsize=(14, 5.5))
fig.suptitle(r'S-07 Long-Duration: $\kappa_{scale}$ $\times$ chemistryTemperature '
             '(86,400 s)', fontsize=13, fontweight='bold')

colors = {0.5: '#d62728', 1.0: '#ff7f0e', 2.0: '#1f77b4'}
linestyles = {'wall': '-', 'surface': '--'}

ax = axes[0]
for tmodel in TEMP_MODELS:
    for kappa in KAPPA_VALUES:
        r = results.get((kappa, tmodel))
        if r is None:
            continue
        label = (rf'$\kappa$={kappa}, {tmodel}')
        ax.plot(r['times'] / 3600, r['scale'] * 1e6,
                color=colors[kappa], linestyle=linestyles[tmodel],
                linewidth=1.5, label=label)

ax.set_xlabel('Time [h]')
ax.set_ylabel(r'Max scale thickness [$\mu$m]')
ax.set_title('(a) Scale thickness evolution')
ax.legend(fontsize=7.5, ncol=2, loc='upper left')
ax.grid(True, alpha=0.3)
ax.set_xlim(0, 24)

# --- Plot 2: Bar chart wall vs surface ---
ax = axes[1]
x = np.arange(len(KAPPA_VALUES))
width = 0.35

wall_vals = [results.get((k, 'wall'), {}).get('final_um', 0) for k in KAPPA_VALUES]
surf_vals = [results.get((k, 'surface'), {}).get('final_um', 0) for k in KAPPA_VALUES]

bars1 = ax.bar(x - width/2, wall_vals, width, label='wall (T_bottom)',
               color='#2ca02c', edgecolor='black', linewidth=0.5)
bars2 = ax.bar(x + width/2, surf_vals, width, label='surface (T_top)',
               color='#9467bd', edgecolor='black', linewidth=0.5)

for bar, val in zip(bars1, wall_vals):
    ax.text(bar.get_x() + bar.get_width()/2, bar.get_height() + 0.3,
            f'{val:.1f}', ha='center', va='bottom', fontsize=9)
for bar, val in zip(bars2, surf_vals):
    ax.text(bar.get_x() + bar.get_width()/2, bar.get_height() + 0.3,
            f'{val:.1f}', ha='center', va='bottom', fontsize=9)

ax.set_xlabel(r'$\kappa_{scale}$ [W/(m K)]')
ax.set_ylabel(r'Final scale thickness [$\mu$m]')
ax.set_title('(b) Wall vs surface model at 24 h')
ax.set_xticks(x)
ax.set_xticklabels([str(k) for k in KAPPA_VALUES])
ax.legend(fontsize=9)
ax.grid(True, alpha=0.3, axis='y')

plt.tight_layout()
outfile = os.path.join(CASE_DIR, 's07_long_results.png')
plt.savefig(outfile, dpi=150, bbox_inches='tight')
print(f'\nPlot saved: {outfile}')
