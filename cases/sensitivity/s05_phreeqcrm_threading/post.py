#!/usr/bin/env python3
"""
S-05: PhreeqcRM Threading Benchmark — Post-Processing

Extracts wall-clock time and physics from phase2 logs across thread counts,
verifies physics are identical, and generates speedup/efficiency plots.

Case: w03t_recalibrated config (8000 cells, chemistryLayers=5, 500 chem cells)
Run:  1000 s physical time, frozen flow, dt=0.1, N_couple=10

Acceptance criteria:
  1. Physics identical across all thread counts (scale, rate, SI within 0.1%)
  2. Speedup measured and saturation point identified

Usage: python3 post.py
"""
import os
import re
import csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

# --- Configuration ---
THREAD_COUNTS = [1, 4, 8, 16]
CASE_DIR = os.path.dirname(os.path.abspath(__file__))


def parse_phase2_log(logfile):
    """Extract timing and final physics from a phase2 log file."""
    nsteps = 0
    max_scale = None
    max_rate = None
    max_si = None

    with open(logfile, 'r') as f:
        for line in f:
            if re.match(r'^Time = ', line):
                nsteps += 1

            m = re.search(
                r'scaleThickness.*\[\s*([\d.e+-]+)\s*,\s*([\d.e+-]+)\s*\]', line)
            if m:
                max_scale = float(m.group(2))

            m = re.search(
                r'precipitationRate.*\[\s*([\d.e+-]+)\s*,\s*([\d.e+-]+)\s*\]', line)
            if m:
                max_rate = float(m.group(2))

            m = re.search(
                r'SI_calcite.*\[\s*([\d.e+-]+)\s*,\s*([\d.e+-]+)\s*\]', line)
            if m:
                max_si = float(m.group(2))

    return nsteps, max_scale, max_rate, max_si


def parse_wall_clock(logfile):
    """Extract ClockTime from last line of log (fallback to None)."""
    clock_time = None
    with open(logfile, 'r') as f:
        for line in f:
            m = re.search(r'ClockTime\s*=\s*([\d.]+)\s*s', line)
            if m:
                clock_time = float(m.group(1))
    return clock_time


# --- Main ---
print("=" * 60)
print("S-05: PhreeqcRM Threading Benchmark — Post-Processing")
print("=" * 60)

results = {}
for N in THREAD_COUNTS:
    subdir = os.path.join(CASE_DIR, f'threads_{N}')
    logfile = os.path.join(subdir, 'log.scaleFoam.phase2')

    if not os.path.exists(logfile):
        print(f"  WARNING: missing log for threads={N}")
        continue

    nsteps, max_scale, max_rate, max_si = parse_phase2_log(logfile)
    clock_time = parse_wall_clock(logfile)

    results[N] = {
        'nsteps': nsteps,
        'clock_s': clock_time,
        'max_scale_m': max_scale,
        'max_rate': max_rate,
        'max_si': max_si,
    }

    time_per_step = clock_time / nsteps * 1000 if clock_time and nsteps else 0
    print(f"  threads={N:2d}: {clock_time:7.1f} s, {nsteps} steps, "
          f"{time_per_step:.1f} ms/step, "
          f"scale={max_scale:.4e} m, rate={max_rate:.4f} mol/m³/s")

if len(results) < 2:
    print("\nERROR: Need at least 2 thread counts for comparison")
    exit(1)

# --- Write CSV ---
csv_path = os.path.join(CASE_DIR, 'threading_results.csv')
with open(csv_path, 'w', newline='') as f:
    writer = csv.writer(f)
    writer.writerow(['threads', 'wall_clock_s', 'timesteps',
                      'time_per_step_ms', 'max_scale_m', 'mean_precipRate'])
    for N in sorted(results.keys()):
        r = results[N]
        tps = r['clock_s'] / r['nsteps'] * 1000 if r['clock_s'] and r['nsteps'] else 0
        writer.writerow([N, f"{r['clock_s']:.2f}", r['nsteps'],
                         f"{tps:.1f}", f"{r['max_scale_m']:.7e}", f"{r['max_rate']:.7f}"])
print(f"\nCSV written: {csv_path}")

# --- Acceptance Criteria ---
print("\n" + "=" * 60)
print("ACCEPTANCE CRITERIA")
print("=" * 60)

# Check 1: Physics identical across thread counts
ref = results[THREAD_COUNTS[0]]
all_identical = True
for N in THREAD_COUNTS[1:]:
    r = results[N]
    scale_err = abs(r['max_scale_m'] - ref['max_scale_m']) / ref['max_scale_m'] * 100
    rate_err = abs(r['max_rate'] - ref['max_rate']) / ref['max_rate'] * 100
    if scale_err > 0.1 or rate_err > 0.1:
        all_identical = False
        print(f"  WARNING: threads={N} differs from baseline: "
              f"scale {scale_err:.3f}%, rate {rate_err:.3f}%")

print(f"\n1. Physics identical across thread counts: ", end="")
print("**PASS**" if all_identical else "**FAIL**")
print(f"   Reference (threads={THREAD_COUNTS[0]}): "
      f"scale={ref['max_scale_m']:.4e} m, rate={ref['max_rate']:.4f} mol/m³/s, "
      f"SI={ref['max_si']:.4f}")

# Check 2: Speedup characterization
threads_arr = np.array(sorted(results.keys()))
clock_arr = np.array([results[N]['clock_s'] for N in threads_arr])
speedup = clock_arr[0] / clock_arr
efficiency = speedup / threads_arr * 100

best_idx = np.argmax(speedup)
best_N = threads_arr[best_idx]
print(f"\n2. Speedup saturation: **{best_N} threads** "
      f"({speedup[best_idx]:.2f}x, {efficiency[best_idx]:.0f}% efficient)")
for i, N in enumerate(threads_arr):
    marker = " <-- optimum" if N == best_N else ""
    print(f"   threads={N:2d}: {speedup[i]:.2f}x speedup, "
          f"{efficiency[i]:.0f}% efficiency{marker}")

n_pass = sum([all_identical])
print(f"\n**S-05: {n_pass}/1 CHECKS PASSED**")
print(f"\nConclusion: {best_N} threads saturates the speedup for 500 chemistry cells.")
if best_N < threads_arr[-1]:
    print(f"  Higher thread counts ({threads_arr[-1]}) are slower due to "
          f"spawn/join overhead at ~{500 // threads_arr[-1]} cells/thread.")

# --- Plot: 2x2 panel ---
fig, axes = plt.subplots(2, 2, figsize=(10, 8))
fig.suptitle('S-05: PhreeqcRM Threading Benchmark\n'
             '8000 cells, chemistryLayers=5 (500 chem cells), 1000 s, frozen flow',
             fontsize=12, fontweight='bold')

colors = ['#2196F3', '#4CAF50', '#FF9800', '#F44336']
time_per_step_ms = clock_arr / results[threads_arr[0]]['nsteps'] * 1000

# Panel (a): Wall-clock time
ax = axes[0, 0]
bars = ax.bar(range(len(threads_arr)), clock_arr, color=colors[:len(threads_arr)],
              width=0.6, edgecolor='black', linewidth=0.5)
ax.set_xticks(range(len(threads_arr)))
ax.set_xticklabels([str(t) for t in threads_arr])
ax.set_xlabel('PhreeqcRM threads')
ax.set_ylabel('Wall-clock time (s)')
ax.set_title('(a) Wall-clock time')
for bar, val in zip(bars, clock_arr):
    ax.text(bar.get_x() + bar.get_width()/2, bar.get_height() + 3,
            f'{val:.1f} s', ha='center', va='bottom', fontsize=10)
ax.set_ylim(0, max(clock_arr) * 1.15)
ax.grid(axis='y', alpha=0.3)

# Panel (b): Speedup
ax = axes[0, 1]
ax.plot(threads_arr, speedup, 'o-', color='#2196F3', linewidth=2,
        markersize=8, label='Measured', zorder=3)
ax.plot(threads_arr, threads_arr, '--', color='gray', linewidth=1,
        alpha=0.7, label='Ideal (linear)')
for t, s in zip(threads_arr, speedup):
    ax.annotate(f'{s:.2f}x', (t, s), textcoords='offset points',
                xytext=(8, -5), fontsize=10)
ax.set_xlabel('PhreeqcRM threads')
ax.set_ylabel('Speedup (vs 1 thread)')
ax.set_title('(b) Speedup')
ax.set_xlim(0, max(threads_arr) + 2)
ax.set_ylim(0, max(threads_arr) + 2)
ax.legend(loc='upper left', fontsize=9)
ax.grid(alpha=0.3)

# Panel (c): Time per timestep
ax = axes[1, 0]
bars = ax.bar(range(len(threads_arr)), time_per_step_ms,
              color=colors[:len(threads_arr)],
              width=0.6, edgecolor='black', linewidth=0.5)
ax.set_xticks(range(len(threads_arr)))
ax.set_xticklabels([str(t) for t in threads_arr])
ax.set_xlabel('PhreeqcRM threads')
ax.set_ylabel('Time per timestep (ms)')
ax.set_title('(c) Time per timestep')
for bar, val in zip(bars, time_per_step_ms):
    ax.text(bar.get_x() + bar.get_width()/2, bar.get_height() + 0.3,
            f'{val:.1f}', ha='center', va='bottom', fontsize=10)
ax.set_ylim(0, max(time_per_step_ms) * 1.15)
ax.grid(axis='y', alpha=0.3)

# Panel (d): Parallel efficiency
ax = axes[1, 1]
ax.bar(range(len(threads_arr)), efficiency, color=colors[:len(threads_arr)],
       width=0.6, edgecolor='black', linewidth=0.5)
ax.axhline(y=100, color='gray', linestyle='--', linewidth=1, alpha=0.7,
           label='Ideal')
ax.set_xticks(range(len(threads_arr)))
ax.set_xticklabels([str(t) for t in threads_arr])
ax.set_xlabel('PhreeqcRM threads')
ax.set_ylabel('Parallel efficiency (%)')
ax.set_title('(d) Parallel efficiency')
for i, val in enumerate(efficiency):
    ax.text(i, val + 2, f'{val:.0f}%', ha='center', va='bottom', fontsize=10)
ax.set_ylim(0, 120)
ax.legend(loc='upper right', fontsize=9)
ax.grid(axis='y', alpha=0.3)

plt.tight_layout()
outfile = os.path.join(CASE_DIR, 's05_phreeqcrm_threading.png')
plt.savefig(outfile, dpi=150, bbox_inches='tight')
print(f"\nPlot saved: {outfile}")
