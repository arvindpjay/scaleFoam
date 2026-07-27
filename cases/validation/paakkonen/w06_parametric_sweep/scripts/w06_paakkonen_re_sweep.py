#!/usr/bin/env python3
"""
w06_paakkonen_re_sweep.py
--------------------------
Post-processing for W-06 cross-validation suite:
  W-03t  (Re=6000,  q''=49 kW/m2) — calibration
  W-06a  (Re=12000, q''=49 kW/m2) — Re cross-validation
  W-06b  (Re=6000,  q''=62 kW/m2) — q'' cross-validation

Extracts scaleThickness vs time from scaleFoam phase2 logs,
computes growth rate (µm/day) from linear fit, and plots:
  (1) Scale thickness vs time for all three cases
  (2) Growth rate summary bar chart vs Paakkonen conditions

Usage:
    cd ~/scaleFoam/cases
    python3 scripts/w06_paakkonen_re_sweep.py
"""

import re
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path

SWEEP = Path(__file__).parent.parent  # .../w06_parametric_sweep/
PAAK  = SWEEP.parent                 # .../validation/paakkonen/

CASES = {
    'W-03t\n(Re=6000, q\'\'=49)':   PAAK  / 'w03t_recalibrated'  / 'log.scaleFoam.phase2',
    'W-06d\n(Re=7000, q\'\'=49)':   SWEEP / 're7000_q49'         / 'log.scaleFoam.phase2',
    'W-06c\n(Re=9000, q\'\'=49)':   SWEEP / 're9000_q49'         / 'log.scaleFoam.phase2',
    'W-06a\n(Re=12000, q\'\'=49)':  SWEEP / 're12000_q49'        / 'log.scaleFoam.phase2',
    'W-06e\n(Re=6000, q\'\'=52.5)': SWEEP / 're6000_q52'         / 'log.scaleFoam.phase2',
    'W-06f\n(Re=6000, q\'\'=59)':   SWEEP / 're6000_q59'         / 'log.scaleFoam.phase2',
    'W-06b\n(Re=6000, q\'\'=62)':   SWEEP / 're6000_q62'         / 'log.scaleFoam.phase2',
}

COLORS = ['#1f77b4', '#aec7e8', '#98df8a', '#ff7f0e', '#c5b0d5', '#ff9896', '#2ca02c']

# Paakkonen experimental reference values (approximate from paper Fig.5)
# Units: µm/day  (converted from mass deposition rate using rho_scale=1104 kg/m3)
# These are indicative values from the paper; use ±47% uncertainty band.
EXP_REF = {
    'W-03t\n(Re=6000, q\'\'=49)':   {'rate': 29.0, 'unc': 0.47},
    'W-06d\n(Re=7000, q\'\'=49)':   {'rate': None,  'unc': 0.45},
    'W-06c\n(Re=9000, q\'\'=49)':   {'rate': None,  'unc': 0.40},
    'W-06a\n(Re=12000, q\'\'=49)':  {'rate': None,  'unc': 0.35},
    'W-06e\n(Re=6000, q\'\'=52.5)': {'rate': None,  'unc': 0.47},
    'W-06f\n(Re=6000, q\'\'=59)':   {'rate': None,  'unc': 0.47},
    'W-06b\n(Re=6000, q\'\'=62)':   {'rate': None,  'unc': 0.47},
}


def parse_log(log_path):
    """Extract (time_s, scaleThickness_m) pairs from scaleFoam phase2 log."""
    times, thicknesses = [], []
    t_current = None
    pat_time  = re.compile(r'^Time = ([\d.eE+\-]+)')
    pat_scale = re.compile(r'scaleThickness.*?\[[\d.eE+\-]+,\s*([\d.eE+\-]+)\]')

    try:
        with open(log_path) as f:
            for line in f:
                m = pat_time.match(line)
                if m:
                    t_current = float(m.group(1))
                    continue
                m = pat_scale.search(line)
                if m and t_current is not None:
                    times.append(t_current)
                    thicknesses.append(float(m.group(1)))
                    t_current = None  # reset to avoid duplicates
    except FileNotFoundError:
        pass

    if not times:
        return None, None
    return np.array(times), np.array(thicknesses) * 1e6  # convert m → µm


def growth_rate_umday(t_s, d_um, t_start=1000):
    """Linear fit to d(t) for t > t_start. Returns rate in µm/day."""
    mask = t_s > t_start
    if mask.sum() < 5:
        return None
    coeffs = np.polyfit(t_s[mask], d_um[mask], 1)
    return coeffs[0] * 86400  # convert from µm/s to µm/day


# ── Collect data ──────────────────────────────────────────────────────────────
data = {}
for label, log_path in CASES.items():
    t, d = parse_log(log_path)
    rate = growth_rate_umday(t, d) if t is not None else None
    data[label] = {'t': t, 'd': d, 'rate': rate}
    status = f"{rate:.1f} µm/day" if rate else "NOT RUN"
    print(f"{label.replace(chr(10),' '):35s}: {status}")

# ── Figure 1: Thickness vs Time ───────────────────────────────────────────────
fig, ax = plt.subplots(figsize=(12, 5))

for (label, d_case), color in zip(data.items(), COLORS):
    t, d = d_case['t'], d_case['d']
    if t is None:
        ax.plot([], [], color=color, label=f"{label.replace(chr(10),' ')} (not run yet)")
        continue
    t_h = t / 3600  # seconds → hours
    ax.plot(t_h, d, color=color, lw=1.8, label=label.replace('\n', ' '))
    # Annotate final thickness
    ax.annotate(f"{d[-1]:.1f} µm", xy=(t_h[-1], d[-1]),
                xytext=(5, 0), textcoords='offset points',
                fontsize=8, color=color, va='center')

ax.set_xlabel('Time (hours)')
ax.set_ylabel('Scale thickness (µm)')
ax.set_title('Pääkkönen Re/q\'\' sweep — scale growth (scaleFoam, A_r=1.366)')
ax.legend(fontsize=8, loc='upper left')
ax.grid(True, alpha=0.3)
fig.tight_layout()
out1 = SWEEP / 'scripts' / 'w06_thickness_vs_time.png'
fig.savefig(out1, dpi=150)
print(f"\nSaved: {out1}")
plt.close(fig)

# ── Figure 2: Growth Rate Bar Chart ──────────────────────────────────────────
fig, ax = plt.subplots(figsize=(12, 5))

labels_clean = [lb.replace('\n', '\n') for lb in data.keys()]
rates = [d_case['rate'] for d_case in data.values()]
x = np.arange(len(labels_clean))
width = 0.5

bars = ax.bar(x, [r if r else 0 for r in rates],
              width, color=COLORS, alpha=0.85, edgecolor='k', linewidth=0.7)

# Experimental reference: W-03t only (calibration target = 29 µm/day)
ax.axhline(29.0, color='k', ls='--', lw=1.2, label='Pääkkönen exp (Re=6000, q\'\'=49): 29 µm/day')
ax.axhspan(29.0 * (1 - 0.47), 29.0 * (1 + 0.47), color='k', alpha=0.08,
           label='±47% uncertainty band')

# Annotate bars
for bar, rate in zip(bars, rates):
    if rate:
        ax.text(bar.get_x() + bar.get_width()/2, bar.get_height() + 0.5,
                f'{rate:.1f}', ha='center', va='bottom', fontsize=9, fontweight='bold')
    else:
        ax.text(bar.get_x() + bar.get_width()/2, 1.0,
                'pending', ha='center', va='bottom', fontsize=8, color='grey')

ax.set_xticks(x)
ax.set_xticklabels(labels_clean, fontsize=9)
ax.set_ylabel('Scale growth rate (µm/day)')
ax.set_title('W-06 cross-validation: growth rate summary\n(A_r=1.366 fixed; no refitting)')
ax.legend(fontsize=8)
ax.set_ylim(0, max([r for r in rates if r] or [30]) * 1.6 + 5)
ax.grid(True, axis='y', alpha=0.3)
fig.tight_layout()
out2 = SWEEP / 'scripts' / 'w06_growth_rate_summary.png'
fig.savefig(out2, dpi=150)
print(f"Saved: {out2}")
plt.close(fig)

# ── Text summary ─────────────────────────────────────────────────────────────
print("\n── W-06 Growth Rate Summary ──────────────────────────────────")
print(f"{'Case':<35} {'Rate (µm/day)':>14}  {'vs W-03t':>10}")
ref_rate = data[list(data.keys())[0]]['rate']
for label, d_case in data.items():
    r = d_case['rate']
    ratio = f"{r/ref_rate:.2f}×" if (r and ref_rate) else "N/A"
    r_str = f"{r:.1f}" if r else "pending"
    print(f"  {label.replace(chr(10),' '):<33} {r_str:>14}  {ratio:>10}")
print(f"\n  Pääkkönen exp (Re=6000, q''=49):            29.0          1.00×  (±47%)")
