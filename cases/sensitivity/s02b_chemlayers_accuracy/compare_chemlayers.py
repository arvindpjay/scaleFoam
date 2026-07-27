#!/usr/bin/env python3
"""Compare W-03t chemistryLayers variants: N=0 (baseline), N=5, N=2.

Extracts timing and accuracy data from Phase 2 logs, produces:
  1. Wall-clock time comparison (speedup)
  2. SI, rate, scale thickness evolution
  3. Summary table
"""

import os
import re
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

CASES = {
    'N=0 (8000 cells)': {
        'log': 'w03t_paakkonen_turbulent/log.scaleFoam.w03t_production',
        'color': '#DC2626',
        'marker': 'o',
    },
    'N=5 (500 cells)': {
        'log': 'w03t_chemlayers/log.scaleFoam.phase2',
        'color': '#2563EB',
        'marker': 's',
    },
    'N=2 (200 cells)': {
        'log': 'w03t_chemlayers_n2/log.scaleFoam.phase2',
        'color': '#059669',
        'marker': '^',
    },
}

# Maximum simulation time to compare (all cases run at least this long)
T_MAX = 3600  # 1 hour


def parse_log(filepath, t_max=T_MAX):
    """Parse scaleFoam log for time-series data."""
    times = []
    exec_times = []
    si_max = []
    rate_max = []
    scale_max = []
    ph_range = []

    current_time = None
    current_si = None
    current_rate = None
    current_scale = None
    current_ph = None

    with open(filepath) as f:
        for line in f:
            m = re.match(r'^Time = (\S+)', line)
            if m:
                # Save previous timestep data
                if current_time is not None and current_time <= t_max:
                    times.append(current_time)
                    si_max.append(current_si if current_si is not None else 0)
                    rate_max.append(current_rate if current_rate is not None else 0)
                    scale_max.append(current_scale if current_scale is not None else 0)
                    ph_range.append(current_ph if current_ph is not None else (7, 7))

                current_time = float(m.group(1))
                if current_time > t_max:
                    break
                current_si = None
                current_rate = None
                current_scale = None
                current_ph = None

            m = re.match(r'^ExecutionTime = ([\d.]+) s\s+ClockTime = (\d+)', line)
            if m and current_time is not None and current_time <= t_max:
                exec_times.append((current_time, float(m.group(1))))

            m = re.search(r'SI_calcite: \[([\d.e+-]+), ([\d.e+-]+)\]', line)
            if m:
                current_si = float(m.group(2))

            m = re.search(r'precipitationRate: \[([\d.e+-]+), ([\d.e+-]+)\]', line)
            if m:
                current_rate = float(m.group(2))

            m = re.search(r'scaleThickness on .+?: \[([\d.e+-]+), ([\d.e+-]+)\]', line)
            if m:
                current_scale = float(m.group(2))

            m = re.search(r'pH: \[([\d.e+-]+), ([\d.e+-]+)\]', line)
            if m:
                current_ph = (float(m.group(1)), float(m.group(2)))

    # Save last timestep
    if current_time is not None and current_time <= t_max:
        times.append(current_time)
        si_max.append(current_si if current_si is not None else 0)
        rate_max.append(current_rate if current_rate is not None else 0)
        scale_max.append(current_scale if current_scale is not None else 0)
        ph_range.append(current_ph if current_ph is not None else (7, 7))

    return {
        'times': np.array(times),
        'exec_times': exec_times,
        'si_max': np.array(si_max),
        'rate_max': np.array(rate_max),
        'scale_max': np.array(scale_max),
        'ph_range': ph_range,
    }


def compute_timing(exec_times):
    """Compute time per step from cumulative ExecutionTime."""
    if len(exec_times) < 2:
        return 0, 0, 0

    # Extract time deltas between consecutive entries
    dt_steps = []
    for i in range(1, len(exec_times)):
        dt_sim = exec_times[i][0] - exec_times[i-1][0]
        dt_wall = exec_times[i][1] - exec_times[i-1][1]
        if dt_sim > 0 and dt_wall > 0:
            dt_steps.append(dt_wall)

    if not dt_steps:
        return 0, 0, 0

    arr = np.array(dt_steps)
    return np.mean(arr), np.median(arr), exec_times[-1][1] - exec_times[0][1]


def main():
    script_dir = os.path.dirname(os.path.abspath(__file__))
    os.chdir(script_dir)

    results = {}
    for name, cfg in CASES.items():
        logpath = cfg['log']
        if not os.path.exists(logpath):
            print(f"WARNING: {logpath} not found, skipping {name}")
            continue
        print(f"Parsing {name}: {logpath}")
        results[name] = parse_log(logpath)

    if not results:
        print("No logs found!")
        return

    # =========================================================
    # FIGURE: 2x2 comparison
    # =========================================================
    fig, axes = plt.subplots(2, 2, figsize=(14, 10))
    fig.suptitle('chemistryLayers Speedup Study — W-03t (Re=6000, q\'\'=49 kW/m²)',
                 fontsize=13, fontweight='bold')

    # --- Panel 1: Wall-clock time per step ---
    ax1 = axes[0, 0]
    timing_data = {}
    for name, cfg in CASES.items():
        if name not in results:
            continue
        data = results[name]
        mean_dt, median_dt, total = compute_timing(data['exec_times'])
        timing_data[name] = {'mean': mean_dt, 'median': median_dt, 'total': total}

    if timing_data:
        names = list(timing_data.keys())
        means = [timing_data[n]['mean'] for n in names]
        totals = [timing_data[n]['total'] for n in names]
        colors = [CASES[n]['color'] for n in names]

        x = np.arange(len(names))
        bars = ax1.bar(x, means, color=colors, alpha=0.8, edgecolor='black', linewidth=0.5)
        ax1.set_xticks(x)
        ax1.set_xticklabels([n.split(' (')[0] for n in names], fontsize=10)
        ax1.set_ylabel('Mean wall-clock time per step [s]')
        ax1.set_title('Timing (Phase 2, frozen flow)')
        ax1.grid(True, alpha=0.3, axis='y')

        # Add speedup labels
        if means[0] > 0:
            for i, (bar, val) in enumerate(zip(bars, means)):
                speedup = means[0] / val if val > 0 else 0
                label = f'{val:.3f}s\n({speedup:.1f}×)' if i > 0 else f'{val:.3f}s\n(baseline)'
                ax1.text(bar.get_x() + bar.get_width()/2, bar.get_height() + 0.001,
                         label, ha='center', va='bottom', fontsize=9)

    # --- Panel 2: SI_calcite max vs time ---
    ax2 = axes[0, 1]
    for name, cfg in CASES.items():
        if name not in results:
            continue
        data = results[name]
        # Downsample for clarity (every 10th point)
        mask = data['si_max'] > 0
        t = data['times'][mask]
        si = data['si_max'][mask]
        step = max(1, len(t) // 200)
        ax2.plot(t[::step]/3600, si[::step], cfg['marker'], color=cfg['color'],
                 markersize=3, linewidth=1, alpha=0.7, label=name.split(' (')[0])
    ax2.set_xlabel('Time [hours]')
    ax2.set_ylabel('Max SI_calcite')
    ax2.set_title('Saturation Index (wall)')
    ax2.legend(fontsize=9)
    ax2.grid(True, alpha=0.3)

    # --- Panel 3: Precipitation rate max vs time ---
    ax3 = axes[1, 0]
    for name, cfg in CASES.items():
        if name not in results:
            continue
        data = results[name]
        mask = data['rate_max'] > 0
        t = data['times'][mask]
        rate = data['rate_max'][mask]
        step = max(1, len(t) // 200)
        ax3.plot(t[::step]/3600, rate[::step], cfg['marker'], color=cfg['color'],
                 markersize=3, linewidth=1, alpha=0.7, label=name.split(' (')[0])
    ax3.set_xlabel('Time [hours]')
    ax3.set_ylabel('Max precipitation rate [mol/m³/s]')
    ax3.set_title('Precipitation Rate')
    ax3.legend(fontsize=9)
    ax3.grid(True, alpha=0.3)

    # --- Panel 4: Scale thickness vs time ---
    ax4 = axes[1, 1]
    for name, cfg in CASES.items():
        if name not in results:
            continue
        data = results[name]
        mask = data['scale_max'] > 0
        t = data['times'][mask]
        scale = data['scale_max'][mask] * 1e6  # m -> μm
        step = max(1, len(t) // 200)
        ax4.plot(t[::step]/3600, scale[::step], cfg['marker'], color=cfg['color'],
                 markersize=3, linewidth=1, alpha=0.7, label=name.split(' (')[0])
    ax4.set_xlabel('Time [hours]')
    ax4.set_ylabel('Max scale thickness [μm]')
    ax4.set_title('Scale Growth')
    ax4.legend(fontsize=9)
    ax4.grid(True, alpha=0.3)

    plt.tight_layout()
    outfile = os.path.join(script_dir, 'chemlayers_comparison.png')
    plt.savefig(outfile, dpi=200, bbox_inches='tight')
    print(f"\nSaved: {outfile}")

    # =========================================================
    # Summary table
    # =========================================================
    print(f"\n{'='*75}")
    print(f"  chemistryLayers Comparison (first {T_MAX/3600:.0f} hour)")
    print(f"{'='*75}")
    print(f"  {'Case':<25} {'Cells':>6} {'Time/step':>10} {'Speedup':>8} "
          f"{'SI_max':>8} {'Rate_max':>12} {'Scale':>10}")
    print(f"  {'':<25} {'':>6} {'[s]':>10} {'':>8} "
          f"{'':>8} {'[mol/m³/s]':>12} {'[μm]':>10}")
    print(f"  {'-'*25} {'-'*6} {'-'*10} {'-'*8} {'-'*8} {'-'*12} {'-'*10}")

    baseline_dt = None
    for name, cfg in CASES.items():
        if name not in results:
            continue
        data = results[name]
        mean_dt, _, total = compute_timing(data['exec_times'])

        cells = name.split('(')[1].rstrip(')')
        si = data['si_max'][-1] if len(data['si_max']) > 0 else 0
        rate = data['rate_max'][-1] if len(data['rate_max']) > 0 else 0
        scale = data['scale_max'][-1] * 1e6 if len(data['scale_max']) > 0 else 0

        if baseline_dt is None:
            baseline_dt = mean_dt
            speedup_str = 'baseline'
        else:
            speedup = baseline_dt / mean_dt if mean_dt > 0 else 0
            speedup_str = f'{speedup:.1f}×'

        short_name = name.split(' (')[0]
        print(f"  {short_name:<25} {cells:>6} {mean_dt:>10.4f} {speedup_str:>8} "
              f"{si:>8.3f} {rate:>12.4e} {scale:>10.4f}")

    print(f"{'='*75}")


if __name__ == '__main__':
    main()
