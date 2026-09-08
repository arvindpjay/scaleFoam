#!/usr/bin/env python3
"""
S-07: Scale Thermal Conductivity Sensitivity Study — Post-Processing

Compares precipitation rate, scale thickness, SI, and wall temperature
across kappaScale = 0.5, 1.0, 2.0 W/(mK).

Acceptance criteria:
  1. All runs converge to steady-state rate (CV < 5% over last 50 steps)
  2. Growth rate monotonically increases with decreasing kappaScale
     (lower conductivity → higher thermal resistance → hotter wall → faster fouling)
  3. All runs physically reasonable (no negative rates/SI)

Quantifies ADR-007 (aragonite vs calcite conductivity) impact.

Usage: python3 post.py
"""
import os
import re
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

# --- Configuration ---
KAPPA_VALUES = [0.5, 1.0, 2.0]
CASE_DIR = os.path.dirname(os.path.abspath(__file__))
RESULTS_DIR = os.path.join(CASE_DIR, 'results')

# Physical constants for scale thickness conversion
RHO_CALCITE = 2710.0       # kg/m3
M_CALCITE = 0.10009         # kg/mol
DY1 = 17.08e-6              # first cell height [m] (W-03t mesh)


def basis(key, default, kappa):
    """Read the deposit basis of one leg from the speciesProperties its run
    archived.  The growth rate in um/day is a THICKNESS, so it carries the
    basis: V_m/(1-eps) per mole, not V_m (B-02)."""
    path = os.path.join(RESULTS_DIR, f'kappa_{kappa}', 'speciesProperties')
    try:
        t = open(path).read()
    except OSError:
        return default
    m = re.search(rf'^\s*{key}\s+([-\d.eE+]+)\s*;', t, re.M)
    return float(m.group(1)) if m else default


def parse_log_timeseries(logfile):
    """Extract time series from scaleFoam log file."""
    times, rates, si_vals, scale_vals = [], [], [], []
    twall_max_vals = []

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

            # Extract wall temperature from Scale resistance line
            m = re.search(
                r'Scale resistance on fluid_to_solid.*max_delta=([\d.e+-]+)', line)
            if m:
                pass  # delta tracked via scaleThickness

            # Extract max T from fluid region
            m = re.search(r'Min/max T:([\d.e+-]+)\s+([\d.e+-]+)', line)
            if m:
                twall_max_vals.append(float(m.group(2)))

    n = min(len(times), len(rates), len(si_vals), len(scale_vals))
    # T values come twice per timestep (fluid + solid), keep only up to n
    twall = np.array(twall_max_vals[:2*n:2]) if len(twall_max_vals) >= 2*n else \
            np.array(twall_max_vals[:n]) if len(twall_max_vals) >= n else \
            np.zeros(n)
    return (np.array(times[:n]), np.array(rates[:n]),
            np.array(si_vals[:n]), np.array(scale_vals[:n]),
            twall[:n] if len(twall) >= n else np.zeros(n))


# --- Main ---
print("=" * 60)
print("S-07: Scale Thermal Conductivity Sensitivity — Post-Processing")
print("=" * 60)

results = {}
for kappa in KAPPA_VALUES:
    logfile = os.path.join(RESULTS_DIR, f'kappa_{kappa}',
                           f'log.scaleFoam.kappa_{kappa}')
    if not os.path.exists(logfile):
        print(f"  WARNING: missing log for kappaScale={kappa}")
        continue

    times, rates, si_vals, scale_vals, twall = parse_log_timeseries(logfile)
    if len(times) == 0:
        print(f"  WARNING: empty log for kappaScale={kappa}")
        continue

    # Steady-state values (last 50 steps)
    n_avg = min(50, len(times))
    rate_ss = np.mean(rates[-n_avg:])
    si_ss = np.mean(si_vals[-n_avg:])
    scale_final = scale_vals[-1] if len(scale_vals) > 0 else 0.0
    twall_ss = np.mean(twall[-n_avg:]) - 273.15 if len(twall) >= n_avg else 0.0

    # Convert rate to um/day on the basis this leg declared
    eps = basis('depositPorosity', 0.0, kappa)
    vm = basis('molarVolume', M_CALCITE/RHO_CALCITE, kappa)
    rate_um_day = rate_ss * vm/(1.0 - eps) * DY1 * 86400 * 1e6

    # Scale thickness in um
    scale_um = scale_final * 1e6

    results[kappa] = {
        'times': times, 'rates': rates, 'si': si_vals, 'scale': scale_vals,
        'twall': twall,
        'rate_ss': rate_ss, 'si_ss': si_ss, 'scale_final': scale_final,
        'rate_um_day': rate_um_day, 'scale_um': scale_um,
        'twall_ss': twall_ss
    }
    print(f"  kappaScale={kappa}: rate={rate_ss:.4f} mol/m3/s "
          f"({rate_um_day:.1f} um/day), SI={si_ss:.3f}, "
          f"scale={scale_um:.2f} um, T_wall_max={twall_ss:.1f} C")

if len(results) < 2:
    print("\nERROR: Need at least 2 kappaScale values for comparison")
    exit(1)

# --- Acceptance Criteria ---
print("\n" + "=" * 60)
print("ACCEPTANCE CRITERIA")
print("=" * 60)

kappa_sorted = sorted(results.keys())
rates_sorted = [results[k]['rate_ss'] for k in kappa_sorted]

# Check 1: All runs converge (rate variation < 5% over last 50 steps)
all_converged = True
for kappa in kappa_sorted:
    r = results[kappa]
    n_avg = min(50, len(r['rates']))
    rate_std = np.std(r['rates'][-n_avg:])
    rate_cv = rate_std / r['rate_ss'] * 100 if r['rate_ss'] > 0 else 0
    if rate_cv > 5:
        all_converged = False
        print(f"  WARNING: kappaScale={kappa} rate not converged (CV={rate_cv:.1f}%)")

print(f"\n1. All runs converge to steady-state: ", end="")
print("**PASS**" if all_converged else "**FAIL**")

# Check 2: Growth rate increases with DECREASING kappaScale
# Lower kappa → more thermal resistance → hotter wall → more precipitation
monotonic = all(rates_sorted[i] >= rates_sorted[i+1]
                for i in range(len(rates_sorted)-1))
print(f"\n2. Growth rate increases with decreasing kappaScale: ", end="")
print("**PASS**" if monotonic else "**FAIL**")
for kappa in kappa_sorted:
    r = results[kappa]
    print(f"   kappaScale={kappa}: {r['rate_ss']:.4f} mol/m3/s "
          f"({r['rate_um_day']:.1f} um/day)")

# Check 3: Sensitivity ratio
rate_low_kappa = results[kappa_sorted[0]]['rate_ss']
rate_high_kappa = results[kappa_sorted[-1]]['rate_ss']
sensitivity_ratio = rate_low_kappa / rate_high_kappa \
    if rate_high_kappa > 0 else float('inf')
print(f"\n3. Sensitivity ratio (kappa={kappa_sorted[0]} / kappa={kappa_sorted[-1]}): "
      f"{sensitivity_ratio:.2f}x")
print(f"   Rate range: {results[kappa_sorted[-1]]['rate_um_day']:.1f} - "
      f"{results[kappa_sorted[0]]['rate_um_day']:.1f} um/day")
print(f"   Scale range: {results[kappa_sorted[-1]]['scale_um']:.2f} - "
      f"{results[kappa_sorted[0]]['scale_um']:.2f} um")

# Physical reasonableness
all_physical = True
for kappa in kappa_sorted:
    r = results[kappa]
    if r['rate_ss'] < 0 or r['si_ss'] < 0:
        all_physical = False
        print(f"   WARNING: kappaScale={kappa} has unphysical values")

print(f"\n4. All runs physically reasonable: ", end="")
print("**PASS**" if all_physical else "**FAIL**")

n_pass = sum([all_converged, monotonic, all_physical])
print(f"\n**S-07: {n_pass}/3 CHECKS PASSED** "
      f"(sensitivity ratio {sensitivity_ratio:.2f}x)")

# Reference growth rate.  PROVENANCE UNRESOLVED: the project record could not
# locate 29 um/day in the source it was attributed to, and it is an experimental
# rate at conditions that are not stated beside it here.  The comparison is
# printed as orientation, not as an acceptance test, and no criterion uses it.
paakkonen_rate = 29.0  # um/day
print(f"\nReference growth rate {paakkonen_rate} um/day (+/-47%) — provenance"
      f" unresolved, orientation only, not an acceptance test")
for kappa in kappa_sorted:
    r = results[kappa]
    pct = (r['rate_um_day'] - paakkonen_rate) / paakkonen_rate * 100
    within = abs(pct) < 47
    marker = "within" if within else "OUTSIDE"
    print(f"   kappaScale={kappa}: {r['rate_um_day']:.1f} um/day "
          f"({pct:+.0f}%, {marker} +/-47% band)")

# --- Plot: 2x2 panel ---
fig, axes = plt.subplots(2, 2, figsize=(12, 9))
fig.suptitle(r'S-07: Scale Thermal Conductivity Sensitivity ($\kappa_{scale}$)',
             fontsize=14, fontweight='bold')
colors = {0.5: '#d62728', 1.0: '#ff7f0e', 2.0: '#1f77b4'}
labels = {0.5: r'$\kappa$ = 0.5 (porous/aragonite)',
          1.0: r'$\kappa$ = 1.0 (mixed)',
          2.0: r'$\kappa$ = 2.0 (dense calcite)'}

# Trim initial transient (first 200 s) from time-series panels.
# SNIA operator splitting + thermal startup produces artificial rate/SI spike
# in the first ~100 s before quasi-steady state is reached.
T_TRIM_S = 10

# Panel (a): Rate time series
ax = axes[0, 0]
for kappa in kappa_sorted:
    r = results[kappa]
    t_hours = (r['times'] - 5) / 3600
    mask = r['times'] >= T_TRIM_S
    ax.plot(t_hours[mask], r['rates'][mask], color=colors[kappa], label=labels[kappa])
ax.set_xlabel('Time [h]')
ax.set_ylabel('precipitationRate max [mol/m$^3$/s]')
ax.set_title('(a) Precipitation Rate')
ax.legend(fontsize=8)
ax.grid(True, alpha=0.3)

# Panel (b): Steady-state growth rate (bar chart)
ax = axes[0, 1]
kappa_arr = np.array(kappa_sorted)
rate_arr = np.array([results[k]['rate_um_day'] for k in kappa_sorted])
bars = ax.bar(range(len(kappa_arr)), rate_arr,
              color=[colors[k] for k in kappa_sorted],
              tick_label=[f'{k}' for k in kappa_sorted], width=0.6,
              edgecolor='black', linewidth=0.5)
for bar, val in zip(bars, rate_arr):
    ax.text(bar.get_x() + bar.get_width()/2, bar.get_height() + 0.3,
            f'{val:.1f}', ha='center', va='bottom', fontsize=10)
ax.set_xlabel(r'$\kappa_{scale}$ [W/(m K)]')
ax.set_ylabel(r'Scale growth rate [$\mu$m/day]')
ax.set_title('(b) Steady-State Growth Rate')
ax.axhline(y=paakkonen_rate, color='k', linestyle='--', alpha=0.5,
           label=f'Paakkonen exp ({paakkonen_rate} um/day)')
ax.axhspan(paakkonen_rate * 0.53, paakkonen_rate * 1.47, alpha=0.08,
           color='gray', label=r'$\pm$47% band')
ax.legend(fontsize=8)
ax.grid(True, alpha=0.3, axis='y')

# Panel (c): SI time series
ax = axes[1, 0]
for kappa in kappa_sorted:
    r = results[kappa]
    t_hours = (r['times'] - 5) / 3600
    mask = r['times'] >= T_TRIM_S
    ax.plot(t_hours[mask], r['si'][mask], color=colors[kappa], label=labels[kappa])
ax.set_xlabel('Time [h]')
ax.set_ylabel(r'SI$_{\mathrm{calcite}}$ max')
ax.set_title('(c) Saturation Index at Wall')
ax.legend(fontsize=8)
ax.grid(True, alpha=0.3)

# Panel (d): Scale thickness time series
ax = axes[1, 1]
for kappa in kappa_sorted:
    r = results[kappa]
    t_hours = (r['times'] - 5) / 3600
    mask = r['times'] >= T_TRIM_S
    ax.plot(t_hours[mask], r['scale'][mask] * 1e6, color=colors[kappa], label=labels[kappa])
ax.set_xlabel('Time [h]')
ax.set_ylabel(r'scaleThickness max [$\mu$m]')
ax.set_title('(d) Scale Thickness')
ax.legend(fontsize=8)
ax.grid(True, alpha=0.3)

plt.tight_layout()
outfile = os.path.join(CASE_DIR, 's07_scale_conductivity.png')
plt.savefig(outfile, dpi=150, bbox_inches='tight')
plt.savefig(outfile.replace('.png', '.pdf'), bbox_inches='tight')
print(f"\nPlot saved: {outfile} and .pdf")
