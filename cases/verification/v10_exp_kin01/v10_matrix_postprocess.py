#!/usr/bin/env python3
"""
V-10 matrix post-processing: extract axial profiles from 9 cases
and generate comparison plots.
"""
import os, re, sys
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path

MATDIR = Path(__file__).parent / "matrix"
RE_LIST = [200, 400, 800]
T_LIST  = [50, 70, 90]
TK_LIST = [323, 343, 363]
COUPON_X0 = 0.300   # m, coupon start
COUPON_X1 = 0.380   # m, coupon end
NY = 40             # wall-normal cells
NX_ENTRY = 150
NX_COUPON = 80
NX_EXIT = 10
NX_TOTAL = NX_ENTRY + NX_COUPON + NX_EXIT

def read_of_field(fpath):
    """Read an OpenFOAM scalar field (nonuniform List<scalar>)."""
    with open(fpath) as f:
        txt = f.read()
    m = re.search(r'internalField\s+nonuniform\s+List<scalar>\s*\n(\d+)\s*\n\(', txt)
    if m:
        n = int(m.group(1))
        start = m.end()
        end = txt.find(')', start)
        vals = [float(x) for x in txt[start:end].split()]
        return np.array(vals)
    # Try uniform
    m2 = re.search(r'internalField\s+uniform\s+([\d.eE+-]+)', txt)
    if m2:
        return None  # can't determine size
    return None

def extract_coupon_axial(casedir, time="3600"):
    """Extract axial profiles along the coupon wall (first row of cells)."""
    tdir = casedir / time / "fluid"
    if not tdir.exists():
        return None

    # Read cell centres
    cx_path = casedir / "0" / "fluid" / "Cx"
    cy_path = casedir / "0" / "fluid" / "Cy"
    if not cx_path.exists():
        # Try to generate
        os.system(f"cd {casedir} && postProcess -func writeCellCentres -region fluid -time 0 > /dev/null 2>&1")

    cx = read_of_field(cx_path)
    cy = read_of_field(cy_path)
    if cx is None or cy is None:
        return None

    # Read fields at the final time
    scale = read_of_field(tdir / "scaleThickness")
    c_ca  = read_of_field(tdir / "C_Ca")
    temp  = read_of_field(tdir / "T")

    n = len(cx)
    if scale is None:
        scale = np.zeros(n)

    # Identify wall-adjacent cells on the coupon (bottom wall, y ~ 0)
    # Wall cells: y is minimum per x-column
    # The mesh has expansion ratio 30 toward bottom wall
    # Coupon cells: x in [0.300, 0.380]

    # Build structured indices: cells are ordered by block
    # Entry block: 150 x 40, then coupon block: 80 x 40, then exit: 10 x 40
    # In blockMesh, cells are ordered (i, j, k) with i=x fastest

    # Get unique x positions in coupon range
    coupon_mask = (cx >= COUPON_X0 - 1e-6) & (cx <= COUPON_X1 + 1e-6)

    # For each x in the coupon, find the cell with minimum y (wall-adjacent)
    coupon_cx = cx[coupon_mask]
    coupon_cy = cy[coupon_mask]
    coupon_scale = scale[coupon_mask]
    coupon_ca = c_ca[coupon_mask]
    coupon_t = temp[coupon_mask]

    # Get unique x values (should be NX_COUPON = 80)
    x_unique = np.unique(np.round(coupon_cx, 8))

    x_axial = []
    scale_axial = []
    ca_axial = []
    t_axial = []

    for xu in x_unique:
        col_mask = np.abs(coupon_cx - xu) < 1e-7
        col_cy = coupon_cy[col_mask]
        col_scale = coupon_scale[col_mask]
        col_ca = coupon_ca[col_mask]
        col_t = coupon_t[col_mask]

        # Wall-adjacent = minimum y
        imin = np.argmin(col_cy)
        x_axial.append((xu - COUPON_X0) * 1000)  # mm from coupon edge
        scale_axial.append(col_scale[imin] * 1e6)  # µm
        ca_axial.append(col_ca[imin])               # mmol/L
        t_axial.append(col_t[imin] - 273.15)        # °C

    return {
        'x_mm': np.array(x_axial),
        'scale_um': np.array(scale_axial),
        'Ca_wall': np.array(ca_axial),
        'T_wall': np.array(t_axial),
    }


def main():
    results = {}
    summary = []

    for re_val in RE_LIST:
        for tc in T_LIST:
            name = f"Re{re_val}_T{tc}"
            casedir = MATDIR / name
            if not casedir.exists():
                print(f"  SKIP {name}: directory not found")
                continue

            data = extract_coupon_axial(casedir)
            if data is None:
                print(f"  SKIP {name}: could not extract data")
                continue

            results[name] = data

            # Summary stats
            s = data['scale_um']
            nonzero = s[s > 0]
            if len(nonzero) > 0:
                s_max = s.max()
                s_mean = nonzero.mean()
                s_ratio = s.max() / s.min() if s.min() > 0 else float('inf')
                ca_exit = data['Ca_wall'][-1]
                ca_depl = (3.5 - ca_exit) / 3.5 * 100
                # Fraction of deposit in first 12 mm
                mask_12 = data['x_mm'] <= 12
                frac_12 = s[mask_12].sum() / s.sum() * 100 if s.sum() > 0 else 0
            else:
                s_max = s_mean = s_ratio = ca_depl = frac_12 = 0
                ca_exit = 3.5

            summary.append({
                'name': name, 'Re': re_val, 'T': tc,
                'scale_max': s_max, 'scale_mean': s_mean,
                'ratio': s_ratio, 'Ca_exit': ca_exit,
                'Ca_depl': ca_depl, 'frac_12mm': frac_12
            })
            print(f"  {name}: max={s_max:.2f} µm, mean={s_mean:.2f} µm, "
                  f"ratio={s_ratio:.1f}×, Ca_depl={ca_depl:.1f}%, "
                  f"first 12mm={frac_12:.0f}%")

    if not results:
        print("No results found. Run Allrun_matrix first.")
        sys.exit(1)

    # ================================================================
    # Figure 1: 3x3 panel — axial scale profiles
    # ================================================================
    fig1, axes1 = plt.subplots(3, 3, figsize=(14, 10), sharex=True)
    fig1.suptitle("V-10 Matrix: Axial Scale Thickness Profiles (1 h)", fontsize=14, y=0.98)

    for i, re_val in enumerate(RE_LIST):
        for j, tc in enumerate(T_LIST):
            ax = axes1[i, j]
            name = f"Re{re_val}_T{tc}"
            if name in results:
                d = results[name]
                ax.plot(d['x_mm'], d['scale_um'], 'b-', lw=1.5)
                ax.set_title(f"Re={re_val}, T={tc}°C", fontsize=10)

                # Annotate max and mean
                s = d['scale_um']
                ax.axhline(s[s > 0].mean() if any(s > 0) else 0,
                          color='gray', ls='--', lw=0.8, alpha=0.7)
                ax.text(0.95, 0.92, f"max={s.max():.2f} µm",
                       transform=ax.transAxes, fontsize=8, ha='right', va='top')
                ax.text(0.95, 0.80, f"mean={s[s>0].mean():.2f} µm" if any(s>0) else "",
                       transform=ax.transAxes, fontsize=8, ha='right', va='top')
            else:
                ax.text(0.5, 0.5, "No data", transform=ax.transAxes,
                       ha='center', va='center')

            if j == 0:
                ax.set_ylabel(f"Re={re_val}\nScale [µm]", fontsize=9)
            if i == 2:
                ax.set_xlabel("Distance from coupon edge [mm]", fontsize=9)
            ax.set_xlim(0, 80)

    fig1.tight_layout(rect=[0, 0, 1, 0.96])
    fig1.savefig(str(MATDIR / "v10_matrix_axial_profiles.png"), dpi=150, bbox_inches='tight')
    print(f"\n  Saved: matrix/v10_matrix_axial_profiles.png")

    # ================================================================
    # Figure 2: Normalized profiles — shape comparison
    # ================================================================
    fig2, axes2 = plt.subplots(1, 3, figsize=(14, 4.5), sharey=True)
    fig2.suptitle("Normalized Deposition Rate Shape: Effect of T at Fixed Re", fontsize=13, y=1.02)

    colors_t = {50: 'C0', 70: 'C1', 90: 'C2'}
    for i, re_val in enumerate(RE_LIST):
        ax = axes2[i]
        for tc in T_LIST:
            name = f"Re{re_val}_T{tc}"
            if name in results:
                d = results[name]
                s = d['scale_um']
                s_mean = s[s > 0].mean() if any(s > 0) else 1
                ax.plot(d['x_mm'], s / s_mean, color=colors_t[tc],
                       lw=1.5, label=f"T={tc}°C")
        ax.set_title(f"Re = {re_val}", fontsize=11)
        ax.set_xlabel("Distance from coupon edge [mm]")
        ax.set_xlim(0, 80)
        ax.axhline(1.0, color='gray', ls=':', lw=0.8)
        if i == 0:
            ax.set_ylabel("Scale / mean scale [-]")
        ax.legend(fontsize=9)

    fig2.tight_layout()
    fig2.savefig(str(MATDIR / "v10_matrix_normalized_profiles.png"), dpi=150, bbox_inches='tight')
    print(f"  Saved: matrix/v10_matrix_normalized_profiles.png")

    # ================================================================
    # Figure 3: Effect of Re at fixed T — overlay
    # ================================================================
    fig3, axes3 = plt.subplots(1, 3, figsize=(14, 4.5), sharey=True)
    fig3.suptitle("Effect of Re on Axial Profile at Fixed T", fontsize=13, y=1.02)

    colors_re = {200: 'C3', 400: 'C1', 800: 'C4'}
    for j, tc in enumerate(T_LIST):
        ax = axes3[j]
        for re_val in RE_LIST:
            name = f"Re{re_val}_T{tc}"
            if name in results:
                d = results[name]
                ax.plot(d['x_mm'], d['scale_um'], color=colors_re[re_val],
                       lw=1.5, label=f"Re={re_val}")
        ax.set_title(f"T = {tc}°C", fontsize=11)
        ax.set_xlabel("Distance from coupon edge [mm]")
        ax.set_xlim(0, 80)
        if j == 0:
            ax.set_ylabel("Scale thickness [µm]")
        ax.legend(fontsize=9)

    fig3.tight_layout()
    fig3.savefig(str(MATDIR / "v10_matrix_Re_effect.png"), dpi=150, bbox_inches='tight')
    print(f"  Saved: matrix/v10_matrix_Re_effect.png")

    # ================================================================
    # Figure 4: Summary bar chart — max/mean scale and Ca depletion
    # ================================================================
    fig4, (ax4a, ax4b) = plt.subplots(1, 2, figsize=(12, 5))
    fig4.suptitle("V-10 Matrix Summary (1 h simulation)", fontsize=13, y=1.01)

    labels = [s['name'] for s in summary]
    x_pos = np.arange(len(labels))
    maxvals = [s['scale_max'] for s in summary]
    meanvals = [s['scale_mean'] for s in summary]
    depls = [s['Ca_depl'] for s in summary]

    ax4a.bar(x_pos - 0.15, maxvals, 0.3, label='Max', color='steelblue')
    ax4a.bar(x_pos + 0.15, meanvals, 0.3, label='Mean', color='coral')
    ax4a.set_xticks(x_pos)
    ax4a.set_xticklabels(labels, rotation=45, ha='right', fontsize=8)
    ax4a.set_ylabel("Scale thickness [µm]")
    ax4a.legend()
    ax4a.set_title("Scale thickness after 1 h")

    ax4b.bar(x_pos, depls, 0.5, color='forestgreen')
    ax4b.set_xticks(x_pos)
    ax4b.set_xticklabels(labels, rotation=45, ha='right', fontsize=8)
    ax4b.set_ylabel("Ca depletion at wall exit [%]")
    ax4b.set_title("Calcium depletion")

    fig4.tight_layout()
    fig4.savefig(str(MATDIR / "v10_matrix_summary.png"), dpi=150, bbox_inches='tight')
    print(f"  Saved: matrix/v10_matrix_summary.png")

    # ================================================================
    # Figure 5: Max/min ratio and first-12mm fraction
    # ================================================================
    fig5, (ax5a, ax5b) = plt.subplots(1, 2, figsize=(12, 5))
    fig5.suptitle("V-10 Matrix: Non-uniformity Metrics", fontsize=13, y=1.01)

    ratios = [min(s['ratio'], 100) for s in summary]  # cap at 100 for display
    fracs = [s['frac_12mm'] for s in summary]

    ax5a.bar(x_pos, ratios, 0.5, color='darkorange')
    ax5a.set_xticks(x_pos)
    ax5a.set_xticklabels(labels, rotation=45, ha='right', fontsize=8)
    ax5a.set_ylabel("Max/min scale ratio [-]")
    ax5a.set_title("Deposit non-uniformity (max/min)")

    ax5b.bar(x_pos, fracs, 0.5, color='mediumpurple')
    ax5b.set_xticks(x_pos)
    ax5b.set_xticklabels(labels, rotation=45, ha='right', fontsize=8)
    ax5b.set_ylabel("Fraction in first 12 mm [%]")
    ax5b.axhline(15, color='red', ls='--', lw=0.8, label='Uniform = 15%')
    ax5b.set_title("Leading-edge deposit concentration")
    ax5b.legend(fontsize=9)

    fig5.tight_layout()
    fig5.savefig(str(MATDIR / "v10_matrix_nonuniformity.png"), dpi=150, bbox_inches='tight')
    print(f"  Saved: matrix/v10_matrix_nonuniformity.png")

    # ================================================================
    # Print summary table
    # ================================================================
    print("\n" + "="*90)
    print(f"{'Case':<12} {'max[µm]':>8} {'mean[µm]':>9} {'ratio':>7} "
          f"{'Ca_depl%':>9} {'1st12mm%':>9}")
    print("-"*90)
    for s in summary:
        print(f"{s['name']:<12} {s['scale_max']:>8.2f} {s['scale_mean']:>9.2f} "
              f"{s['ratio']:>7.1f} {s['Ca_depl']:>9.1f} {s['frac_12mm']:>9.0f}")
    print("="*90)


if __name__ == "__main__":
    main()
