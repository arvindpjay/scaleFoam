#!/usr/bin/env python3
"""
W-05: Constant T_wall — 2x2 behavior matrix completion
Post-processes 6 runs (3 kappaScale x 2 temperature models) at 86,400 s.
Compares with S-07 long-duration (constant q'' / CHT) results.
"""
import os, re
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

CASE_DIR = os.path.dirname(os.path.abspath(__file__))
S07_DIR = os.path.join(CASE_DIR, '..', '..', '..', 'sensitivity', 's07_long')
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


# --- Parse W-05 results (constant T_wall) ---
print('=== W-05: Constant T_wall (323 K) ===')
w05 = {}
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
        w05[(kappa, tmodel)] = {'times': t, 'scale': d,
                                'final_um': d[-1] * 1e6}
        print(f'  {tag}: {d[-1]*1e6:.2f} um ({len(t)} macro-steps)')

# --- Parse S-07 results (constant q'' / CHT) ---
print('\n=== S-07: Constant q'' (CHT) ===')
s07 = {}
for tmodel in TEMP_MODELS:
    for kappa in KAPPA_VALUES:
        tag = f'kappa_{kappa}_{tmodel}'
        logfile = os.path.join(S07_DIR, f'log.scaleFoam.{tag}')
        if not os.path.exists(logfile):
            logfile = os.path.join(S07_DIR, 'results', tag,
                                   f'log.scaleFoam.{tag}')
        if not os.path.exists(logfile):
            print(f'  WARNING: missing S-07 {tag}')
            continue
        t, d = parse_macro_steps(logfile)
        if len(t) == 0:
            print(f'  WARNING: no macro-steps in S-07 {tag}')
            continue
        s07[(kappa, tmodel)] = {'times': t, 'scale': d,
                                'final_um': d[-1] * 1e6}
        print(f'  {tag}: {d[-1]*1e6:.2f} um ({len(t)} macro-steps)')


# --- Summary table: W-05 ---
print('\n' + '=' * 70)
print('W-05 Constant T_wall (323 K)')
print(f'{"kappa [W/mK]":>14} {"wall (um)":>12} {"surface (um)":>14} '
      f'{"gap %":>8} {"dT_scale (C)":>12}')
print('-' * 70)
for kappa in KAPPA_VALUES:
    w = w05.get((kappa, 'wall'), {}).get('final_um', 0)
    s = w05.get((kappa, 'surface'), {}).get('final_um', 0)
    gap = (w - s) / w * 100 if w > 0 else 0
    # dT_scale for surface model: q'' * delta / kappa
    # Need to estimate q'' from the fixedValue case; approximate from T gradient
    # Use h*(T_wall - T_bulk) with h~770 W/m2K, T_wall=323, T_bulk~303-310
    q_est = 770 * (323 - 305)  # ~13860 W/m2 (rough); actual from simulation
    dT = q_est * s * 1e-6 / kappa if kappa > 0 else 0
    print(f'{kappa:>14.1f} {w:>12.2f} {s:>14.2f} {gap:>7.1f}% {dT:>11.2f}')

# Sensitivity ratios
for tmodel in TEMP_MODELS:
    lo = w05.get((0.5, tmodel), {}).get('final_um', 0)
    hi = w05.get((2.0, tmodel), {}).get('final_um', 0)
    ratio = lo / hi if hi > 0 else 0
    print(f'  Sensitivity (kappa 0.5/2.0) [{tmodel}]: {ratio:.2f}x')


# ==============================================================
# Figure 1: 2x2 Behavior Matrix (4-panel)
# ==============================================================
fig, axes = plt.subplots(2, 2, figsize=(14, 10))
fig.suptitle(r'2$\times$2 Behavior Matrix: Thermal BC $\times$ Chemistry Temperature Model',
             fontsize=14, fontweight='bold')

colors = {0.5: '#d62728', 1.0: '#ff7f0e', 2.0: '#1f77b4'}
ls_map = {'wall': '-', 'surface': '--'}
panel_labels = [
    ('(a) Const q\'\' + wall (accelerating)', 'wall', s07),
    ('(b) Const q\'\' + surface (linear)', 'surface', s07),
    ('(c) Const T_wall + wall (linear)', 'wall', w05),
    ('(d) Const T_wall + surface (asymptotic)', 'surface', w05),
]

for idx, (title, tmodel, data) in enumerate(panel_labels):
    ax = axes[idx // 2][idx % 2]
    for kappa in KAPPA_VALUES:
        r = data.get((kappa, tmodel))
        if r is None:
            continue
        label = rf'$\kappa_s$={kappa} W/(mK)'
        ax.plot(r['times'] / 3600, r['scale'] * 1e6,
                color=colors[kappa], linewidth=1.8, label=label)
    ax.set_xlabel('Time [h]')
    ax.set_ylabel(r'Max scale thickness [$\mu$m]')
    ax.set_title(title, fontsize=11)
    ax.legend(fontsize=8, loc='upper left')
    ax.grid(True, alpha=0.3)
    ax.set_xlim(0, 24)
    ax.set_ylim(bottom=0)

plt.tight_layout()
outfile = os.path.join(CASE_DIR, 'w05_2x2_matrix.png')
plt.savefig(outfile, dpi=150, bbox_inches='tight')
print(f'\nPlot saved: {outfile}')

# ==============================================================
# Figure 2: Direct W-04 vs W-05 comparison (kappa=2.19 or 2.0)
# ==============================================================
fig2, axes2 = plt.subplots(1, 2, figsize=(14, 5.5))
fig2.suptitle(r'W-05 Constant $T_{wall}$ vs S-07 Constant $q^{\prime\prime}$ '
              r'($\kappa$=2.0 W/mK)', fontsize=13, fontweight='bold')

kref = 2.0
for tmodel, ax, panel in zip(TEMP_MODELS, axes2, ['(a)', '(b)']):
    # S-07 (const q'')
    r_s07 = s07.get((kref, tmodel))
    if r_s07 is not None:
        ax.plot(r_s07['times'] / 3600, r_s07['scale'] * 1e6,
                'b-', linewidth=2, label=f'S-07 const q\'\' ({tmodel})')
    # W-05 (const T_wall)
    r_w05 = w05.get((kref, tmodel))
    if r_w05 is not None:
        ax.plot(r_w05['times'] / 3600, r_w05['scale'] * 1e6,
                'r--', linewidth=2, label=f'W-05 const T_wall ({tmodel})')

    ax.set_xlabel('Time [h]')
    ax.set_ylabel(r'Max scale thickness [$\mu$m]')
    ax.set_title(f'{panel} chemistryTemperature = {tmodel}')
    ax.legend(fontsize=9)
    ax.grid(True, alpha=0.3)
    ax.set_xlim(0, 24)
    ax.set_ylim(bottom=0)

plt.tight_layout()
outfile2 = os.path.join(CASE_DIR, 'w05_vs_s07.png')
plt.savefig(outfile2, dpi=150, bbox_inches='tight')
print(f'Plot saved: {outfile2}')

# ==============================================================
# Figure 3: Asymptotic behavior detail (surface mode only)
# ==============================================================
fig3, ax3 = plt.subplots(figsize=(8, 5))
ax3.set_title(r'Kern-Seaton Asymptote: Constant $T_{wall}$ + Surface Model',
              fontsize=12, fontweight='bold')

for kappa in KAPPA_VALUES:
    r = w05.get((kappa, 'surface'))
    if r is None:
        continue
    # Compute instantaneous growth rate (um/h)
    dt = np.diff(r['times'])
    dd = np.diff(r['scale']) * 1e6
    rate = dd / (dt / 3600)
    t_mid = (r['times'][:-1] + r['times'][1:]) / 2 / 3600
    ax3.plot(t_mid, rate, color=colors[kappa], linewidth=1.5,
             label=rf'$\kappa_s$={kappa} W/(mK)')

ax3.set_xlabel('Time [h]')
ax3.set_ylabel(r'Growth rate [$\mu$m/h]')
ax3.legend(fontsize=9)
ax3.grid(True, alpha=0.3)
ax3.set_xlim(0, 24)
ax3.set_ylim(bottom=0)

plt.tight_layout()
outfile3 = os.path.join(CASE_DIR, 'w05_asymptote_rate.png')
plt.savefig(outfile3, dpi=150, bbox_inches='tight')
print(f'Plot saved: {outfile3}')
