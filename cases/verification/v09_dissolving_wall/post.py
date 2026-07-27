#!/usr/bin/env python3
"""
V-09: Dissolving wall — Leveque mass transfer verification

Compares scaleFoam concentration field against the analytical Leveque solution
for mass transfer from a wall with constant concentration into laminar channel flow.

Leveque solution (entry region, Gz >> 1):
    h_m(x) = D^(2/3) * (gamma_w / (9*x))^(1/3) / Gamma(4/3)
    Sh(x)  = h_m * D_h / D

where gamma_w = 6*U_mean/h is the wall shear rate for fully developed
parabolic flow between parallel plates.

For developing flow (Re=500, L/D_h=6.7), we use the local gamma_w
extracted from the simulation velocity field.
"""
import os
import sys
import numpy as np
from scipy.special import gamma as gamma_func
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


# ── Parameters ──────────────────────────────────────────────────────────
C_wall = 3.5        # mol/m³ (wall concentration)
C_inlet = 0.0       # mol/m³ (inlet concentration)
D_Ca = 7.9e-10      # m²/s (Ca diffusivity at 25 C)
h = 0.015           # m (channel height)
D_h = 2 * h         # m (hydraulic diameter, parallel plates)
U_mean = 0.01339    # m/s (mean inlet velocity)
nu = 8.0e-4 / 996.0 # m²/s (kinematic viscosity)
Re = U_mean * D_h / nu
Sc = nu / D_Ca
Gamma43 = gamma_func(4.0 / 3.0)  # = 0.8930


def read_of_scalar_field(filepath):
    """Parse an OpenFOAM volScalarField and return values as numpy array."""
    with open(filepath, 'r') as f:
        content = f.read()

    # Find the internalField section
    idx = content.find('internalField')
    if idx == -1:
        raise ValueError(f"No internalField in {filepath}")

    # Find the number of entries
    rest = content[idx:]
    paren_start = rest.find('(')
    # Get the number before the parenthesis
    before_paren = rest[:paren_start]
    lines = before_paren.strip().split('\n')
    n = int(lines[-1].strip())

    # Extract values between ( and )
    paren_end = rest.find(')', paren_start)
    values_str = rest[paren_start + 1:paren_end]
    values = [float(v) for v in values_str.split()]

    if len(values) != n:
        raise ValueError(f"Expected {n} values, got {len(values)}")

    return np.array(values)


def read_of_vector_field(filepath):
    """Parse an OpenFOAM volVectorField and return Nx3 numpy array."""
    import re
    with open(filepath, 'r') as f:
        content = f.read()

    idx = content.find('internalField')
    rest = content[idx:]
    paren_start = rest.find('(')
    before_paren = rest[:paren_start]
    lines = before_paren.strip().split('\n')
    n = int(lines[-1].strip())

    # Find matching closing paren for the list (not rfind which hits boundary data)
    inner = rest[paren_start + 1:]
    # Use regex to extract all (vx vy vz) tuples efficiently
    pattern = re.compile(r'\(([^()]+)\)')
    matches = pattern.findall(inner)
    vectors = []
    for m in matches[:n]:
        components = m.split()
        vectors.append([float(c) for c in components])

    if len(vectors) != n:
        raise ValueError(f"Expected {n} vectors, got {len(vectors)}")

    return np.array(vectors)


def leveque_Sh(x, gamma_w, D, D_h):
    """
    Local Sherwood number from the Leveque solution.
    Sh(x) = D_h / Gamma(4/3) * (gamma_w / (9*D*x))^(1/3)
    """
    return D_h / Gamma43 * (gamma_w / (9.0 * D * x)) ** (1.0 / 3.0)


def main():
    # ── Find latest time directory ─────────────────────────────────────
    fluid_dir = '120/fluid'
    if not os.path.isdir(fluid_dir):
        # Try to find any time directory
        for d in sorted(os.listdir('.'), key=lambda x: float(x) if x.replace('.','',1).isdigit() else -1, reverse=True):
            if os.path.isdir(os.path.join(d, 'fluid')) and d not in ('0', 'constant'):
                fluid_dir = os.path.join(d, 'fluid')
                break
        else:
            print("ERROR: No time directory found")
            sys.exit(1)

    print(f"Reading from {fluid_dir}")

    # ── Read fields ─────────────────────────────────────────────────────
    Cx = read_of_scalar_field('0/fluid/Cx')
    Cy = read_of_scalar_field('0/fluid/Cy')
    C_Ca_field = read_of_scalar_field(os.path.join(fluid_dir, 'C_Ca'))
    U_field = read_of_vector_field(os.path.join(fluid_dir, 'U'))
    Ux = U_field[:, 0]

    n_cells = len(Cx)
    print(f"  Cells: {n_cells}")
    print(f"  Re = {Re:.1f},  Sc = {Sc:.1f}")
    print(f"  C_Ca range: [{C_Ca_field.min():.4f}, {C_Ca_field.max():.4f}] mol/m3")

    # ── Identify wall-adjacent cells ────────────────────────────────────
    # Wall is at y = 0. First cell layer has the smallest y values.
    y_unique = np.sort(np.unique(np.round(Cy, 10)))
    dy1 = y_unique[0]  # smallest unique y = cell center of first layer
    wall_mask = np.abs(Cy - dy1) < 1e-10
    n_wall = np.sum(wall_mask)
    print(f"  Wall-adjacent cells: {n_wall} at y = {dy1*1e6:.1f} um")

    # Sort wall cells by x-coordinate
    wall_idx = np.where(wall_mask)[0]
    x_wall = Cx[wall_idx]
    sort_order = np.argsort(x_wall)
    wall_idx = wall_idx[sort_order]
    x_wall = x_wall[sort_order]

    C_Ca_wall_cells = C_Ca_field[wall_idx]

    # ── Compute wall shear rate from velocity field ─────────────────────
    # gamma_w(x) = dU/dy |_wall ~ Ux(first cell) / y_center
    Ux_wall = Ux[wall_idx]
    gamma_w_sim = Ux_wall / dy1  # wall shear rate from simulation

    # Theoretical for fully developed parabolic: gamma_w = 6*U_mean/h
    gamma_w_theory = 6.0 * U_mean / h
    print(f"  gamma_w (theory, FD): {gamma_w_theory:.3f} /s")
    print(f"  gamma_w (sim, avg):   {np.mean(gamma_w_sim):.3f} /s")
    print(f"  gamma_w (sim, range): [{gamma_w_sim.min():.3f}, {gamma_w_sim.max():.3f}] /s")

    # ── Compute local Sherwood number from simulation ───────────────────
    # Wall flux: j_w = D * (C_wall_BC - C_cell) / y_cell
    # (face at y=0 has fixedValue = C_wall, cell center at y = dy1)
    j_w = D_Ca * (C_wall - C_Ca_wall_cells) / dy1

    # For C_mix: since Gz >> 1, the bulk concentration is ~C_inlet = 0
    # So h_m = j_w / (C_wall - C_inlet) = j_w / C_wall
    h_m = j_w / (C_wall - C_inlet)
    Sh_sim = h_m * D_h / D_Ca

    # ── Compute analytical Leveque Sherwood ──────────────────────────────
    # Using local gamma_w from simulation (accounts for developing flow)
    Sh_lev_local = np.zeros_like(x_wall)
    valid = x_wall > 1e-6  # avoid x=0 singularity
    Sh_lev_local[valid] = leveque_Sh(x_wall[valid], gamma_w_sim[valid], D_Ca, D_h)

    # Also compute with theoretical FD gamma_w for reference
    Sh_lev_fd = np.zeros_like(x_wall)
    Sh_lev_fd[valid] = leveque_Sh(x_wall[valid], gamma_w_theory, D_Ca, D_h)

    # ── Compute error ───────────────────────────────────────────────────
    # Skip first few cells (entry effects, x close to 0)
    analysis_mask = (x_wall > 0.005) & valid
    if np.sum(analysis_mask) == 0:
        print("ERROR: No cells with x > 5 mm")
        sys.exit(1)

    Sh_sim_valid = Sh_sim[analysis_mask]
    Sh_lev_valid = Sh_lev_local[analysis_mask]
    x_valid = x_wall[analysis_mask]

    rel_error = (Sh_sim_valid - Sh_lev_valid) / Sh_lev_valid * 100
    mean_error = np.mean(np.abs(rel_error))
    max_error = np.max(np.abs(rel_error))

    print(f"\n=== Leveque Comparison (x > 5 mm) ===")
    print(f"  Mean |error|: {mean_error:.2f}%")
    print(f"  Max  |error|: {max_error:.2f}%")
    print(f"  Sh range (sim):     [{Sh_sim_valid.min():.1f}, {Sh_sim_valid.max():.1f}]")
    print(f"  Sh range (Leveque): [{Sh_lev_valid.min():.1f}, {Sh_lev_valid.max():.1f}]")

    # ── Acceptance checks ───────────────────────────────────────────────
    print(f"\n{'='*50}")
    print("V-09 RESULTS SUMMARY")
    print(f"{'='*50}")

    checks_pass = 0
    checks_total = 3

    # Check 1: Ca diffuses from wall into fluid
    if C_Ca_wall_cells.max() > 0.1 * C_wall:
        print(f"  1. Ca diffusion from wall:     PASS")
        print(f"     Max C_Ca (wall cell) = {C_Ca_wall_cells.max():.3f} mol/m3 (wall BC = {C_wall})")
        checks_pass += 1
    else:
        print(f"  1. Ca diffusion from wall:     FAIL")
        print(f"     Max C_Ca (wall cell) = {C_Ca_wall_cells.max():.3f} mol/m3")

    # Check 2: Sh matches Leveque within 15%
    if mean_error < 15:
        print(f"  2. Sh matches Leveque (<15%):  PASS")
        print(f"     Mean error = {mean_error:.1f}%")
        checks_pass += 1
    else:
        print(f"  2. Sh matches Leveque (<15%):  FAIL")
        print(f"     Mean error = {mean_error:.1f}%")

    # Check 3: Sh decreases with x (entry region behavior)
    first_q = x_wall < 0.05
    last_q = x_wall > 0.15
    Sh_first_quarter = np.mean(Sh_sim[first_q]) if np.sum(first_q) > 0 else 0
    Sh_last_quarter = np.mean(Sh_sim[last_q]) if np.sum(last_q) > 0 else 0
    if Sh_first_quarter > Sh_last_quarter and Sh_last_quarter > 0:
        print(f"  3. Sh decreases with x:        PASS")
        print(f"     Sh(x<50mm) = {Sh_first_quarter:.1f}, Sh(x>150mm) = {Sh_last_quarter:.1f}")
        checks_pass += 1
    else:
        print(f"  3. Sh decreases with x:        FAIL")

    print(f"\nV-09: {checks_pass}/{checks_total} CHECKS PASSED")
    if checks_pass == checks_total:
        print("V-09: ALL CHECKS PASSED")
    else:
        print("V-09: SOME CHECKS FAILED")

    # ── Plot ────────────────────────────────────────────────────────────
    fig, axes = plt.subplots(2, 2, figsize=(12, 9))

    # Panel 1: Sh(x) comparison
    ax = axes[0, 0]
    ax.plot(x_wall[valid] * 1000, Sh_sim[valid], 'b-', lw=2, label='scaleFoam')
    ax.plot(x_wall[valid] * 1000, Sh_lev_local[valid], 'r--', lw=2,
            label=r'L$\mathrm{\acute{e}}$v$\mathrm{\hat{e}}$que (local $\gamma_w$)')
    ax.plot(x_wall[valid] * 1000, Sh_lev_fd[valid], 'g:', lw=1.5,
            label=r'L$\mathrm{\acute{e}}$v$\mathrm{\hat{e}}$que (FD $\gamma_w$)')
    ax.set_xlabel('x (mm)')
    ax.set_ylabel('Local Sh')
    ax.set_title('Sherwood number comparison')
    ax.legend(fontsize=9)
    ax.set_xlim([0, 200])
    ax.grid(True, alpha=0.3)

    # Panel 2: Relative error
    ax = axes[0, 1]
    ax.plot(x_valid * 1000, rel_error, 'k-', lw=1.5)
    ax.axhline(0, color='gray', ls='-', lw=0.5)
    ax.axhline(10, color='r', ls='--', lw=0.5, alpha=0.5)
    ax.axhline(-10, color='r', ls='--', lw=0.5, alpha=0.5)
    ax.set_xlabel('x (mm)')
    ax.set_ylabel('Relative error (%)')
    ax.set_title(f'Sh error vs Leveque (mean |e| = {mean_error:.1f}%)')
    ax.set_xlim([0, 200])
    ax.grid(True, alpha=0.3)

    # Panel 3: Concentration profile C_Ca(y) at x = 100 mm
    ax = axes[1, 0]
    x_target = 0.1  # 100 mm
    x_tol = 0.003   # +/- 3 mm
    col_mask = np.abs(Cx - x_target) < x_tol
    if np.sum(col_mask) > 0:
        y_col = Cy[col_mask]
        C_col = C_Ca_field[col_mask]
        sort_y = np.argsort(y_col)
        ax.plot(C_col[sort_y], y_col[sort_y] * 1000, 'b-o', ms=3, lw=1.5,
                label='scaleFoam')
        ax.axvline(C_wall, color='r', ls='--', lw=1, label=f'C_wall = {C_wall}')
        ax.set_xlabel('C_Ca (mol/m3)')
        ax.set_ylabel('y (mm)')
        ax.set_title(f'Concentration profile at x = {x_target*1000:.0f} mm')
        ax.legend(fontsize=9)
        ax.set_xlim([-0.1, C_wall + 0.5])
        ax.grid(True, alpha=0.3)

    # Panel 4: Wall shear rate
    ax = axes[1, 1]
    ax.plot(x_wall * 1000, gamma_w_sim, 'b-', lw=1.5, label='Simulation')
    ax.axhline(gamma_w_theory, color='r', ls='--', lw=1.5,
               label=f'FD theory = {gamma_w_theory:.2f} /s')
    ax.set_xlabel('x (mm)')
    ax.set_ylabel(r'Wall shear rate $\gamma_w$ (/s)')
    ax.set_title('Wall shear rate (developing flow)')
    ax.legend(fontsize=9)
    ax.set_xlim([0, 200])
    ax.grid(True, alpha=0.3)

    fig.suptitle(f'V-09: Dissolving Wall (Re={Re:.0f}, Sc={Sc:.0f})',
                 fontsize=13, fontweight='bold')
    plt.tight_layout()
    plt.savefig('v09_leveque_comparison.png', dpi=150, bbox_inches='tight')
    print(f"\nSaved: v09_leveque_comparison.png")

    return checks_pass == checks_total


if __name__ == '__main__':
    success = main()
    sys.exit(0 if success else 1)
