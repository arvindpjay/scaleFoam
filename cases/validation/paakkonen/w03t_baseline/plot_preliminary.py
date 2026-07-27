#!/usr/bin/env python3
"""W-03t preliminary plots — compare with Pääkkönen (2016) experimental data.

Generates:
  1. Scale thickness vs time (compared with Pääkkönen Re=6000 data)
  2. Wall temperature and SI profiles along channel
  3. Precipitation rate and Ca profiles along channel
  4. Cross-section at mid-channel: T, rate, Ca vs y
"""

import os
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

# --- Pääkkönen experimental reference data ---
# From Pääkkönen et al. (2016), Table 3, Run condition:
#   Re=6000, q''=49 kW/m², T_in=30°C, T_wall~92°C
#   Ca=3.4 mmol/L, C(4)=5.95 mmol/L
# Approximate deposition rate: 79 g/(m²·day) = 9.14e-7 kg/(m²·s)
# CaCO3 density = 2710 kg/m³ → thickness rate = 9.14e-7/2710 = 3.37e-10 m/s
# Over 24h: ~29 μm
PAAKKONEN_RATE_KG = 79e-3 / 86400  # kg/(m²·s)
PAAKKONEN_THICKNESS_RATE = PAAKKONEN_RATE_KG / 2710  # m/s
RHO_CACO3 = 2710  # kg/m³
MW_CACO3 = 0.10009  # kg/mol


def read_openfoam_scalar_field(filepath):
    """Read an OpenFOAM volScalarField (internal field only)."""
    with open(filepath, 'r') as f:
        content = f.read()
    idx = content.find('internalField')
    if idx == -1:
        raise ValueError(f"No internalField found in {filepath}")
    rest = content[idx:]
    boundary_idx = rest.find('boundaryField')
    if boundary_idx > 0:
        rest = rest[:boundary_idx]
    if 'nonuniform' in rest:
        idx2 = rest.find('(')
        idx3 = rest.find(')', idx2)
        values = rest[idx2+1:idx3].split()
        return np.array([float(v) for v in values])
    elif 'uniform' in rest:
        val_str = rest.split('uniform')[1].split(';')[0].strip()
        return np.array([float(val_str)])
    else:
        raise ValueError(f"Cannot parse internalField in {filepath}")


def find_time_dirs(case_dir, min_time=1.0):
    """Find all time directories above min_time."""
    times = []
    for d in os.listdir(case_dir):
        try:
            t = float(d)
            if t > min_time and os.path.isdir(os.path.join(case_dir, d, 'fluid')):
                times.append((t, d))
        except ValueError:
            pass
    times.sort()
    return times


def extract_log_data(logfile):
    """Extract time, rate, and scale data from the solver log."""
    import re
    times, rates, scales = [], [], []
    current_time = None
    with open(logfile) as f:
        for line in f:
            m = re.match(r'^Time = (\S+)', line)
            if m:
                current_time = float(m.group(1))
            if 'Wall precip rate' in line and current_time is not None:
                m2 = re.search(r'rate.*?=\s*([\d.eE+-]+)', line)
                if m2:
                    rates.append((current_time, float(m2.group(1))))
            if 'scaleThickness' in line and 'max' in line.lower() and current_time is not None:
                m2 = re.search(r'max[=:\s]*([\d.eE+-]+)', line)
                if m2:
                    scales.append((current_time, float(m2.group(1))))
    return times, rates, scales


def main():
    case_dir = os.path.dirname(os.path.abspath(__file__))
    os.chdir(case_dir)

    # Find time directories
    time_dirs = find_time_dirs('.')
    if not time_dirs:
        print("No time directories found")
        sys.exit(1)

    print(f"Found {len(time_dirs)} time directories")

    # Read cell centres from first available time
    cx_file = os.path.join(time_dirs[0][1], 'fluid', 'Cx')
    cy_file = os.path.join(time_dirs[0][1], 'fluid', 'Cy')
    if not os.path.exists(cx_file):
        # Run writeCellCentres
        print("Need Cx/Cy — running writeCellCentres...")
        os.system(f"source /usr/lib/openfoam/openfoam2312/etc/bashrc && "
                  f"writeCellCentres -time {time_dirs[0][1]} -region fluid > /dev/null 2>&1")

    if os.path.exists(cx_file):
        cx = read_openfoam_scalar_field(cx_file)
        cy = read_openfoam_scalar_field(cy_file)
    else:
        print("WARNING: Cannot read cell centres")
        cx, cy = None, None

    # Collect time-series data from saved directories
    t_list, delta_max_list, rate_max_list = [], [], []
    SI_wall_list, Twall_list, Ca_mean_list = [], [], []

    for t_val, t_dir in time_dirs:
        fluid_dir = os.path.join(t_dir, 'fluid')

        # Scale thickness
        st_file = os.path.join(fluid_dir, 'scaleThickness')
        if os.path.exists(st_file):
            st = read_openfoam_scalar_field(st_file)
            if len(st) > 1:
                delta_max_list.append(np.max(st))
            else:
                delta_max_list.append(st[0])
        else:
            delta_max_list.append(0)

        # Precipitation rate
        pr_file = os.path.join(fluid_dir, 'precipitationRate')
        if os.path.exists(pr_file):
            pr = read_openfoam_scalar_field(pr_file)
            rate_max_list.append(np.max(pr))
        else:
            rate_max_list.append(0)

        # SI at wall
        si_file = os.path.join(fluid_dir, 'SI_calcite')
        if os.path.exists(si_file) and cy is not None:
            si = read_openfoam_scalar_field(si_file)
            wall_mask = cy < np.percentile(cy, 5)
            SI_wall_list.append(np.mean(si[wall_mask]))
        else:
            SI_wall_list.append(0)

        # Wall temperature
        t_file = os.path.join(fluid_dir, 'T')
        if os.path.exists(t_file):
            T = read_openfoam_scalar_field(t_file)
            Twall_list.append(np.max(T) - 273.15)
        else:
            Twall_list.append(0)

        # Mean Ca
        ca_file = os.path.join(fluid_dir, 'C_Ca')
        if os.path.exists(ca_file):
            Ca = read_openfoam_scalar_field(ca_file)
            Ca_mean_list.append(np.mean(Ca))
        else:
            Ca_mean_list.append(0)

        t_list.append(t_val)

    t_arr = np.array(t_list)
    t_hr = t_arr / 3600

    # =========================================================
    # FIGURE 1: Scale thickness vs time + Pääkkönen reference
    # =========================================================
    fig, axes = plt.subplots(2, 2, figsize=(14, 10))
    fig.suptitle('W-03t Preliminary Results — Re=6000, q\'\'=49 kW/m², T_in=30°C',
                 fontsize=13, fontweight='bold')

    ax1 = axes[0, 0]
    delta_um = np.array(delta_max_list) * 1e6
    ax1.plot(t_hr, delta_um, 'o-', color='#D97706', linewidth=2, markersize=6,
             label='scaleFoam (max $\\delta$)')

    # Pääkkönen linear reference
    t_ref = np.linspace(0, 24, 50)
    delta_ref = PAAKKONEN_THICKNESS_RATE * t_ref * 3600 * 1e6
    ax1.plot(t_ref, delta_ref, '--', color='#DC2626', linewidth=1.5,
             label=f'Pääkkönen (2016): {PAAKKONEN_THICKNESS_RATE*86400*1e6:.0f} μm/day')

    ax1.set_xlabel('Time [hours]')
    ax1.set_ylabel('Max scale thickness [μm]')
    ax1.set_title('Scale Growth')
    ax1.legend(fontsize=9)
    ax1.set_xlim(0, max(t_hr[-1]*1.1, 6))
    ax1.grid(True, alpha=0.3)

    # =========================================================
    # FIGURE 2: Wall temperature and SI vs time
    # =========================================================
    ax2 = axes[0, 1]
    ax2.plot(t_hr, Twall_list, 's-', color='#DC2626', linewidth=2, markersize=6,
             label='$T_{wall,max}$')
    ax2.set_xlabel('Time [hours]')
    ax2.set_ylabel('Wall temperature [°C]', color='#DC2626')
    ax2.tick_params(axis='y', labelcolor='#DC2626')
    ax2.set_title('Wall Temperature & SI')
    ax2.grid(True, alpha=0.3)

    ax2b = ax2.twinx()
    ax2b.plot(t_hr, SI_wall_list, 'D-', color='#059669', linewidth=2, markersize=5,
              label='$\\overline{SI}_{wall}$')
    ax2b.set_ylabel('Mean wall SI', color='#059669')
    ax2b.tick_params(axis='y', labelcolor='#059669')

    lines1, labels1 = ax2.get_legend_handles_labels()
    lines2, labels2 = ax2b.get_legend_handles_labels()
    ax2.legend(lines1 + lines2, labels1 + labels2, fontsize=9)

    # =========================================================
    # FIGURE 3: Axial profiles at latest time
    # =========================================================
    ax3 = axes[1, 0]
    latest_t, latest_dir = time_dirs[-1]

    if cx is not None and cy is not None:
        # Wall-adjacent cells (bottom 5% of y)
        y_thresh = np.percentile(cy, 5)
        wall_mask = cy < y_thresh

        T_latest = read_openfoam_scalar_field(os.path.join(latest_dir, 'fluid', 'T'))
        SI_latest = read_openfoam_scalar_field(os.path.join(latest_dir, 'fluid', 'SI_calcite'))
        Ca_latest = read_openfoam_scalar_field(os.path.join(latest_dir, 'fluid', 'C_Ca'))

        cx_wall = cx[wall_mask]
        sort_idx = np.argsort(cx_wall)

        ax3.plot(cx_wall[sort_idx]*1000, (T_latest[wall_mask])[sort_idx] - 273.15,
                 '-', color='#DC2626', linewidth=1.5, label='$T_{wall}$ [°C]')
        ax3.set_xlabel('x [mm]')
        ax3.set_ylabel('Wall temperature [°C]', color='#DC2626')
        ax3.tick_params(axis='y', labelcolor='#DC2626')

        ax3b = ax3.twinx()
        ax3b.plot(cx_wall[sort_idx]*1000, Ca_latest[wall_mask][sort_idx],
                  '-', color='#2563EB', linewidth=1.5, label='$C_{Ca,wall}$')
        ax3b.set_ylabel('Wall Ca [mol/m³]', color='#2563EB')
        ax3b.tick_params(axis='y', labelcolor='#2563EB')

        ax3.set_title(f'Axial Wall Profiles (t = {latest_t/3600:.1f} h)')
        lines1, labels1 = ax3.get_legend_handles_labels()
        lines2, labels2 = ax3b.get_legend_handles_labels()
        ax3.legend(lines1 + lines2, labels1 + labels2, fontsize=9, loc='center right')
        ax3.grid(True, alpha=0.3)

    # =========================================================
    # FIGURE 4: Precipitation rate and Ca vs time
    # =========================================================
    ax4 = axes[1, 1]
    ax4.plot(t_hr, rate_max_list, '^-', color='#7C3AED', linewidth=2, markersize=6,
             label='Max precip rate')
    ax4.set_xlabel('Time [hours]')
    ax4.set_ylabel('Max precipitation rate [mol/m³/s]', color='#7C3AED')
    ax4.tick_params(axis='y', labelcolor='#7C3AED')
    ax4.set_title('Precipitation Rate & Mean Ca')
    ax4.grid(True, alpha=0.3)

    ax4b = ax4.twinx()
    ax4b.plot(t_hr, Ca_mean_list, 'v-', color='#2563EB', linewidth=2, markersize=5,
              label='Mean $C_{Ca}$')
    ax4b.set_ylabel('Mean Ca [mol/m³]', color='#2563EB')
    ax4b.tick_params(axis='y', labelcolor='#2563EB')

    lines1, labels1 = ax4.get_legend_handles_labels()
    lines2, labels2 = ax4b.get_legend_handles_labels()
    ax4.legend(lines1 + lines2, labels1 + labels2, fontsize=9)

    plt.tight_layout()
    outfile = os.path.join(case_dir, 'w03t_preliminary.png')
    plt.savefig(outfile, dpi=200, bbox_inches='tight')
    print(f"\nSaved: {outfile}")

    # Print summary table
    print(f"\n{'='*60}")
    print(f"W-03t Preliminary Summary at t = {latest_t:.0f} s ({latest_t/3600:.1f} h)")
    print(f"{'='*60}")
    print(f"  Max scale thickness:  {delta_max_list[-1]*1e6:.2f} μm")
    print(f"  Max wall temperature: {Twall_list[-1]:.1f} °C")
    print(f"  Mean wall SI:         {SI_wall_list[-1]:.3f}")
    print(f"  Max precip rate:      {rate_max_list[-1]:.3e} mol/m³/s")
    print(f"  Mean Ca:              {Ca_mean_list[-1]:.4f} mol/m³")
    if delta_max_list[-1] > 0 and len(delta_max_list) > 1:
        # Estimate growth rate from last two points
        dt = t_list[-1] - t_list[-2]
        d_delta = delta_max_list[-1] - delta_max_list[-2]
        growth_rate = d_delta / dt
        print(f"  Growth rate (last interval): {growth_rate*86400*1e6:.1f} μm/day")
        print(f"  Pääkkönen reference:         {PAAKKONEN_THICKNESS_RATE*86400*1e6:.1f} μm/day")
        if PAAKKONEN_THICKNESS_RATE > 0:
            ratio = growth_rate / PAAKKONEN_THICKNESS_RATE
            print(f"  Ratio (scaleFoam/exp):       {ratio:.2f}")


if __name__ == '__main__':
    main()
