#!/usr/bin/env python3
"""
S-04: Mesh Sensitivity Study — Post-Processing

Compares precipitation rate, scale thickness, and Sh across
wall-normal mesh refinements: Ny=40 (coarse), 80 (baseline), 160 (fine).

Acceptance criteria:
  1. Rate changes < 10% between baseline (Ny=80) and fine (Ny=160)
  2. Monotonic convergence (rate approaches asymptote with refinement)
  3. All runs physically reasonable

Usage: python3 post.py
"""
import os
import re
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

# --- Configuration ---
MESHES = {
    'coarse': {'Ny': 40, 'dy1_um': 32.9, 'color': '#d62728', 'marker': '^'},
    'baseline': {'Ny': 80, 'dy1_um': 17.1, 'color': '#ff7f0e', 'marker': 's'},
    'fine': {'Ny': 160, 'dy1_um': 8.7, 'color': '#2ca02c', 'marker': 'o'},
}

CASE_DIR = os.path.dirname(os.path.abspath(__file__))
RESULTS_DIR = os.path.join(CASE_DIR, 'results')

# Physical constants
RHO_CALCITE = 2710.0      # kg/m3
M_CALCITE = 0.10009        # kg/mol


def parse_log_timeseries(logfile):
    """Extract time series from scaleFoam Phase 2 log."""
    times, rates, si_vals, scale_vals = [], [], [], []

    with open(logfile, 'r') as f:
        current_time = None
        for line in f:
            m = re.match(r'^Time = ([\d.e+-]+)', line)
            if m:
                current_time = float(m.group(1))
                continue

            m = re.search(r'precipitationRate.*\[\s*([\d.e+-]+)\s*,\s*([\d.e+-]+)\s*\]', line)
            if m and current_time is not None:
                times.append(current_time)
                rates.append(float(m.group(2)))

            m = re.search(r'SI_calcite.*\[\s*([\d.e+-]+)\s*,\s*([\d.e+-]+)\s*\]', line)
            if m:
                si_vals.append(float(m.group(2)))

            m = re.search(r'scaleThickness.*\[\s*([\d.e+-]+)\s*,\s*([\d.e+-]+)\s*\]', line)
            if m:
                scale_vals.append(float(m.group(2)))

    n = min(len(times), len(rates), len(si_vals), len(scale_vals))
    return (np.array(times[:n]), np.array(rates[:n]),
            np.array(si_vals[:n]), np.array(scale_vals[:n]))


def parse_phase1_timing(logfile):
    """Get Phase 1 total wall-clock time."""
    last_clock = 0
    with open(logfile, 'r') as f:
        for line in f:
            m = re.match(r'^ExecutionTime = [\d.]+ s\s+ClockTime = (\d+)', line)
            if m:
                last_clock = int(m.group(1))
    return last_clock


# --- Main ---
print("=" * 60)
print("S-04: Mesh Sensitivity Study — Post-Processing")
print("=" * 60)

results = {}
for label, cfg in MESHES.items():
    logfile = os.path.join(RESULTS_DIR, label, f'log.scaleFoam.phase2.{label}')
    p1_log = os.path.join(RESULTS_DIR, label, f'log.scaleFoam.phase1.{label}')

    if not os.path.exists(logfile):
        print(f"  WARNING: missing log for {label}")
        continue

    times, rates, si_vals, scale_vals = parse_log_timeseries(logfile)
    if len(times) == 0:
        print(f"  WARNING: empty log for {label}")
        continue

    # Steady-state (last 50 steps)
    n_avg = min(50, len(times))
    rate_ss = np.mean(rates[-n_avg:])
    si_ss = np.mean(si_vals[-n_avg:])
    scale_ss = scale_vals[-1] if len(scale_vals) > 0 else 0.0

    # Convert to um/day using dy1 for this mesh
    dy1 = cfg['dy1_um'] * 1e-6
    rate_um_day = rate_ss * M_CALCITE / RHO_CALCITE * dy1 * 86400 * 1e6

    # Phase 1 timing
    p1_time = parse_phase1_timing(p1_log) if os.path.exists(p1_log) else 0

    results[label] = {
        'times': times, 'rates': rates, 'si': si_vals, 'scale': scale_vals,
        'rate_ss': rate_ss, 'si_ss': si_ss, 'scale_ss': scale_ss,
        'rate_um_day': rate_um_day, 'phase1_time': p1_time,
        'Ny': cfg['Ny'], 'dy1_um': cfg['dy1_um'],
    }
    print(f"  {label} (Ny={cfg['Ny']}, dy1={cfg['dy1_um']}um): "
          f"rate={rate_ss:.4f} mol/m³/s ({rate_um_day:.1f} μm/day), "
          f"SI={si_ss:.3f}, scale={scale_ss*1e6:.3f} μm")

if len(results) < 2:
    print("\nERROR: Need at least 2 meshes for comparison")
    exit(1)

# --- Acceptance Criteria ---
print("\n" + "=" * 60)
print("ACCEPTANCE CRITERIA")
print("=" * 60)

labels_ordered = ['coarse', 'baseline', 'fine']
labels_present = [l for l in labels_ordered if l in results]

# Check 1: < 10% change in growth rate (μm/day) from baseline → fine
# NOTE: volumetric rate (mol/m³/s) scales as 1/dy1 by construction (a_v = 1/dy1).
# The physically meaningful metric is the surface deposition rate = rate × dy1,
# which equals the growth rate in μm/day.
if 'baseline' in results and 'fine' in results:
    growth_base = results['baseline']['rate_um_day']
    growth_fine = results['fine']['rate_um_day']
    change_pct = abs(growth_fine - growth_base) / growth_base * 100
    check1 = change_pct < 10
    print(f"\n1. Growth rate change (baseline→fine): {change_pct:.1f}% ", end="")
    print("**PASS**" if check1 else "**FAIL**")
    print(f"   Baseline (Ny=80, dy1=17μm): {growth_base:.1f} μm/day")
    print(f"   Fine (Ny=160, dy1=8.7μm):   {growth_fine:.1f} μm/day")
    print(f"   (Volumetric rate differs {abs(results['fine']['rate_ss'] - results['baseline']['rate_ss'])/results['baseline']['rate_ss']*100:.0f}%"
          f" due to a_v=1/dy1 scaling — this is expected, not a mesh error)")
else:
    check1 = False
    print("\n1. Cannot evaluate (missing baseline or fine)")

# Check 2: Monotonic convergence in growth rate
growth_ordered = [results[l]['rate_um_day'] for l in labels_present]
diffs = [growth_ordered[i+1] - growth_ordered[i] for i in range(len(growth_ordered)-1)]
monotonic = all(d >= 0 for d in diffs) or all(d <= 0 for d in diffs)
print(f"\n2. Monotonic convergence (growth rate): ", end="")
print("**PASS**" if monotonic else "**FAIL**")
for l in labels_present:
    r = results[l]
    print(f"   {l} (Ny={r['Ny']}): {r['rate_um_day']:.1f} μm/day (SI={r['si_ss']:.3f})")

# Check 3: Physical reasonableness
all_physical = all(results[l]['rate_ss'] > 0 and results[l]['si_ss'] > 0
                   for l in labels_present)
print(f"\n3. All runs physically reasonable: ", end="")
print("**PASS**" if all_physical else "**FAIL**")

n_pass = sum([check1, monotonic, all_physical])
print(f"\n**S-04: {n_pass}/3 CHECKS PASSED**")

if 'baseline' in results and 'fine' in results:
    print(f"\nGrid independence: {change_pct:.1f}% change (baseline→fine)")
    if check1:
        print("Baseline mesh (Ny=80, dy1=17μm) is adequate for transport analysis.")
    else:
        print("WARNING: Baseline mesh may need refinement.")

# --- Richardson Extrapolation (on growth rate μm/day) ---
if len(labels_present) >= 3:
    h = np.array([results[l]['dy1_um'] for l in labels_present])  # coarse → fine
    f = np.array([results[l]['rate_um_day'] for l in labels_present])
    r = h[0] / h[1]  # refinement ratio
    if abs(f[0] - f[1]) > 1e-6 and abs(f[1] - f[2]) > 1e-6:
        p = np.log(abs((f[0] - f[1]) / (f[1] - f[2]))) / np.log(r)
        f_exact = f[2] + (f[2] - f[1]) / (r**p - 1)
        GCI_fine = 1.25 * abs((f[2] - f[1]) / f[2]) / (r**p - 1) * 100
        print(f"\nRichardson extrapolation on growth rate (p={p:.2f}):")
        print(f"  Coarse: {f[0]:.1f}, Baseline: {f[1]:.1f}, Fine: {f[2]:.1f} μm/day")
        print(f"  Estimated exact: {f_exact:.1f} μm/day")
        print(f"  GCI (fine mesh): {GCI_fine:.1f}%")

# --- Plot ---
fig, axes = plt.subplots(2, 2, figsize=(12, 9))
fig.suptitle('S-04: Wall-Normal Mesh Sensitivity', fontsize=14, fontweight='bold')

# Panel 1: Rate time series
ax = axes[0, 0]
for label in labels_present:
    r = results[label]
    cfg = MESHES[label]
    ax.plot(r['times'] - 5, r['rates'], color=cfg['color'],
            label=f"Ny={r['Ny']} (dy₁={r['dy1_um']}μm)")
ax.set_xlabel('Time [s]')
ax.set_ylabel('precipitationRate max [mol/m³/s]')
ax.set_title('(a) Precipitation Rate')
ax.legend(fontsize=9)
ax.grid(True, alpha=0.3)

# Panel 2: Converged rate vs mesh
ax = axes[0, 1]
ny_arr = [results[l]['Ny'] for l in labels_present]
rate_arr = [results[l]['rate_um_day'] for l in labels_present]
colors_arr = [MESHES[l]['color'] for l in labels_present]
bars = ax.bar(range(len(ny_arr)), rate_arr, color=colors_arr, width=0.6,
              tick_label=[f'Ny={n}\ndy₁={results[l]["dy1_um"]}μm'
                         for n, l in zip(ny_arr, labels_present)])
for bar, val in zip(bars, rate_arr):
    ax.text(bar.get_x() + bar.get_width()/2, bar.get_height() + 0.1,
            f'{val:.1f}', ha='center', va='bottom', fontsize=10)
ax.set_ylabel('Scale growth rate [μm/day]')
ax.set_title('(b) Steady-State Growth Rate')
ax.grid(True, alpha=0.3, axis='y')
ax.axhline(y=29, color='k', linestyle='--', alpha=0.5, label='Pääkkönen (29 μm/day)')
ax.legend(fontsize=9)

# Panel 3: SI time series
ax = axes[1, 0]
for label in labels_present:
    r = results[label]
    cfg = MESHES[label]
    ax.plot(r['times'] - 5, r['si'], color=cfg['color'],
            label=f"Ny={r['Ny']}")
ax.set_xlabel('Time [s]')
ax.set_ylabel('SI_calcite max')
ax.set_title('(c) Saturation Index at Wall')
ax.legend(fontsize=9)
ax.grid(True, alpha=0.3)

# Panel 4: Scale thickness
ax = axes[1, 1]
for label in labels_present:
    r = results[label]
    cfg = MESHES[label]
    ax.plot(r['times'] - 5, r['scale'] * 1e6, color=cfg['color'],
            label=f"Ny={r['Ny']}")
ax.set_xlabel('Time [s]')
ax.set_ylabel('scaleThickness max [μm]')
ax.set_title('(d) Scale Thickness')
ax.legend(fontsize=9)
ax.grid(True, alpha=0.3)

plt.tight_layout()
outfile = os.path.join(CASE_DIR, 's04_mesh_sensitivity.png')
plt.savefig(outfile, dpi=150, bbox_inches='tight')
print(f"\nPlot saved: {outfile}")
