#!/usr/bin/env python3
"""
S-06: Reaction Order Sensitivity Study — Post-Processing

Compares precipitation rate, scale thickness, SI, and growth over time
across n = 1.3, 2.0, 2.9 (Zuddas & Mucci 1998 range, 5-70 C).

Acceptance criteria:
  1. All runs converge to steady-state rate (no divergence/oscillation)
  2. Growth rate monotonically increases with n (higher n → steeper Omega dependence)
  3. Sensitivity quantified: rate ratio between n=1.3 and n=2.9

Closes ADR-006 caveat (fixed n approximation).

Usage: python3 post.py
"""
import os
import re
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

# --- Configuration ---
N_VALUES = [1.3, 2.0, 2.9]
CASE_DIR = os.path.dirname(os.path.abspath(__file__))
RESULTS_DIR = os.path.join(CASE_DIR, 'results')

# Physical constants for scale thickness conversion
RHO_CALCITE = 2710.0       # kg/m3
M_CALCITE = 0.10009         # kg/mol
DY1 = 17.08e-6              # first cell height [m] (W-03t mesh)


def parse_log_timeseries(logfile):
    """Extract time series from scaleFoam log file."""
    times, rates, si_vals, scale_vals = [], [], [], []

    with open(logfile, 'r') as f:
        current_time = None
        for line in f:
            m = re.match(r'^Time = ([\d.e+-]+)', line)
            if m:
                current_time = float(m.group(1))
                continue

            m = re.search(
                r'precipitationRate.*\[\s*([\d.e+-]+)\s*,\s*([\d.e+-]+)\s*\]', line)
            if m and current_time is not None:
                times.append(current_time)
                rates.append(float(m.group(2)))

            m = re.search(
                r'SI_calcite.*\[\s*([\d.e+-]+)\s*,\s*([\d.e+-]+)\s*\]', line)
            if m:
                si_vals.append(float(m.group(2)))

            m = re.search(
                r'scaleThickness.*\[\s*([\d.e+-]+)\s*,\s*([\d.e+-]+)\s*\]', line)
            if m:
                scale_vals.append(float(m.group(2)))

    n = min(len(times), len(rates), len(si_vals), len(scale_vals))
    return (np.array(times[:n]), np.array(rates[:n]),
            np.array(si_vals[:n]), np.array(scale_vals[:n]))


# --- Main ---
print("=" * 60)
print("S-06: Reaction Order Sensitivity Study — Post-Processing")
print("=" * 60)

results = {}
for n_val in N_VALUES:
    logfile = os.path.join(RESULTS_DIR, f'n_{n_val}', f'log.scaleFoam.n_{n_val}')
    if not os.path.exists(logfile):
        print(f"  WARNING: missing log for n={n_val}")
        continue

    times, rates, si_vals, scale_vals = parse_log_timeseries(logfile)
    if len(times) == 0:
        print(f"  WARNING: empty log for n={n_val}")
        continue

    # Steady-state values (last 50 steps)
    n_avg = min(50, len(times))
    rate_ss = np.mean(rates[-n_avg:])
    si_ss = np.mean(si_vals[-n_avg:])
    scale_final = scale_vals[-1] if len(scale_vals) > 0 else 0.0

    # Convert rate to um/day
    rate_um_day = rate_ss * M_CALCITE / RHO_CALCITE * DY1 * 86400 * 1e6

    # Scale thickness in um
    scale_um = scale_final * 1e6

    results[n_val] = {
        'times': times, 'rates': rates, 'si': si_vals, 'scale': scale_vals,
        'rate_ss': rate_ss, 'si_ss': si_ss, 'scale_final': scale_final,
        'rate_um_day': rate_um_day, 'scale_um': scale_um
    }
    print(f"  n={n_val}: rate={rate_ss:.4f} mol/m³/s ({rate_um_day:.1f} μm/day), "
          f"SI={si_ss:.3f}, scale={scale_um:.2f} μm")

if len(results) < 2:
    print("\nERROR: Need at least 2 n values for comparison")
    exit(1)

# --- Acceptance Criteria ---
print("\n" + "=" * 60)
print("ACCEPTANCE CRITERIA")
print("=" * 60)

n_sorted = sorted(results.keys())
rates_sorted = [results[n]['rate_ss'] for n in n_sorted]

# Check 1: All runs converge (rate variation < 5% over last 50 steps)
all_converged = True
for n_val in n_sorted:
    r = results[n_val]
    n_avg = min(50, len(r['rates']))
    rate_std = np.std(r['rates'][-n_avg:])
    rate_cv = rate_std / r['rate_ss'] * 100 if r['rate_ss'] > 0 else 0
    if rate_cv > 5:
        all_converged = False
        print(f"  WARNING: n={n_val} rate not converged (CV={rate_cv:.1f}%)")

print(f"\n1. All runs converge to steady-state: ", end="")
print("**PASS**" if all_converged else "**FAIL**")

# Check 2: Monotonic increase with n
monotonic = all(rates_sorted[i] <= rates_sorted[i+1]
                for i in range(len(rates_sorted)-1))
print(f"\n2. Growth rate increases with n: ", end="")
print("**PASS**" if monotonic else "**FAIL**")
for n_val in n_sorted:
    r = results[n_val]
    print(f"   n={n_val}: {r['rate_ss']:.4f} mol/m³/s ({r['rate_um_day']:.1f} μm/day)")

# Check 3: Sensitivity ratio
rate_low_n = results[n_sorted[0]]['rate_ss']
rate_high_n = results[n_sorted[-1]]['rate_ss']
sensitivity_ratio = rate_high_n / rate_low_n if rate_low_n > 0 else float('inf')
print(f"\n3. Sensitivity ratio (n={n_sorted[-1]} / n={n_sorted[0]}): "
      f"{sensitivity_ratio:.2f}×")
print(f"   Rate range: {results[n_sorted[0]]['rate_um_day']:.1f} – "
      f"{results[n_sorted[-1]]['rate_um_day']:.1f} μm/day")
print(f"   Scale range: {results[n_sorted[0]]['scale_um']:.2f} – "
      f"{results[n_sorted[-1]]['scale_um']:.2f} μm (at 24 h)")

# Physical reasonableness
all_physical = True
for n_val in n_sorted:
    r = results[n_val]
    if r['rate_ss'] < 0 or r['si_ss'] < 0:
        all_physical = False
        print(f"   WARNING: n={n_val} has unphysical values")

print(f"\n4. All runs physically reasonable: ", end="")
print("**PASS**" if all_physical else "**FAIL**")

n_pass = sum([all_converged, monotonic, all_physical])
print(f"\n**S-06: {n_pass}/3 CHECKS PASSED** "
      f"(sensitivity ratio {sensitivity_ratio:.2f}×)")

# Pääkkönen comparison
paakkonen_rate = 29.0  # um/day
print(f"\nPääkkönen target: {paakkonen_rate} μm/day (±47%)")
for n_val in n_sorted:
    r = results[n_val]
    pct = (r['rate_um_day'] - paakkonen_rate) / paakkonen_rate * 100
    within = abs(pct) < 47
    marker = "within" if within else "OUTSIDE"
    print(f"   n={n_val}: {r['rate_um_day']:.1f} μm/day ({pct:+.0f}%, {marker} ±47% band)")

# --- Plot: 2x2 panel ---
fig, axes = plt.subplots(2, 2, figsize=(12, 9))
fig.suptitle('S-06: Reaction Order Sensitivity ($n$ in $(\\Omega-1)^n$)',
             fontsize=14, fontweight='bold')
colors = {1.3: '#1f77b4', 2.0: '#ff7f0e', 2.9: '#d62728'}

# Trim initial transient (first 200 s) from time-series panels.
# SNIA operator splitting + thermal startup produces artificial rate/SI spike
# in the first ~100 s before quasi-steady state is reached.
T_TRIM_S = 10

# Panel (a): Rate time series
ax = axes[0, 0]
for n_val in n_sorted:
    r = results[n_val]
    t_hours = (r['times'] - 5) / 3600
    mask = r['times'] >= T_TRIM_S
    ax.plot(t_hours[mask], r['rates'][mask], color=colors[n_val], label=f'n={n_val}')
ax.set_xlabel('Time [h]')
ax.set_ylabel('precipitationRate max [mol/m³/s]')
ax.set_title('(a) Precipitation Rate')
ax.legend(fontsize=9)
ax.grid(True, alpha=0.3)

# Panel (b): Steady-state growth rate (bar chart)
ax = axes[0, 1]
n_arr = np.array(n_sorted)
rate_arr = np.array([results[n]['rate_um_day'] for n in n_sorted])
bars = ax.bar(range(len(n_arr)), rate_arr, color=[colors[n] for n in n_sorted],
              tick_label=[f'{n}' for n in n_sorted], width=0.6,
              edgecolor='black', linewidth=0.5)
for bar, val in zip(bars, rate_arr):
    ax.text(bar.get_x() + bar.get_width()/2, bar.get_height() + 0.3,
            f'{val:.1f}', ha='center', va='bottom', fontsize=10)
ax.set_xlabel('Reaction order $n$')
ax.set_ylabel('Scale growth rate [μm/day]')
ax.set_title('(b) Steady-State Growth Rate')
ax.axhline(y=paakkonen_rate, color='k', linestyle='--', alpha=0.5,
           label=f'Pääkkönen exp ({paakkonen_rate} μm/day)')
ax.axhspan(paakkonen_rate * 0.53, paakkonen_rate * 1.47, alpha=0.08, color='gray',
           label='±47% band')
ax.legend(fontsize=8)
ax.grid(True, alpha=0.3, axis='y')

# Panel (c): SI time series
ax = axes[1, 0]
for n_val in n_sorted:
    r = results[n_val]
    t_hours = (r['times'] - 5) / 3600
    mask = r['times'] >= T_TRIM_S
    ax.plot(t_hours[mask], r['si'][mask], color=colors[n_val], label=f'n={n_val}')
ax.set_xlabel('Time [h]')
ax.set_ylabel('SI$_{\\mathrm{calcite}}$ max')
ax.set_title('(c) Saturation Index at Wall')
ax.legend(fontsize=9)
ax.grid(True, alpha=0.3)

# Panel (d): Scale thickness time series
ax = axes[1, 1]
for n_val in n_sorted:
    r = results[n_val]
    t_hours = (r['times'] - 5) / 3600
    mask = r['times'] >= T_TRIM_S
    ax.plot(t_hours[mask], r['scale'][mask] * 1e6, color=colors[n_val], label=f'n={n_val}')
ax.set_xlabel('Time [h]')
ax.set_ylabel('scaleThickness max [μm]')
ax.set_title('(d) Scale Thickness')
ax.legend(fontsize=9)
ax.grid(True, alpha=0.3)

plt.tight_layout()
outfile = os.path.join(CASE_DIR, 's06_reaction_order.png')
plt.savefig(outfile, dpi=150, bbox_inches='tight')
print(f"\nPlot saved: {outfile}")
