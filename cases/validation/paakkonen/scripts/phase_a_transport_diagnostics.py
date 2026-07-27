#!/usr/bin/env python3
"""
Phase A: Analytical Transport Diagnostics for W-03t

Computes Sh, h_m, Da_mt from correlations and compares to scaleFoam results.
Answers:
  1. Is the Session 19 transport limitation quantitatively consistent with theory?
  2. What Sh does scaleFoam produce vs analytical predictions?
  3. Where does W-03t sit on the reaction-limited ↔ transport-limited spectrum?

References:
  - Van Reeuwijk & Sookhak Lari (2012), Proc. R. Soc. A 468, 1676-1695
  - Dittus-Boelter (mass transfer analog)
  - Gnielinski (mass transfer analog)
  - Hasson et al. (1968), I&EC Fundamentals 7(1), 59-65
"""

import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path
import re
import sys


# =============================================================================
# 1. Physical Constants and W-03t Operating Conditions
# =============================================================================

R_gas = 8.314          # J/(mol·K)

# Geometry
H = 0.019              # channel height [m]
D_h = 2 * H            # hydraulic diameter, 2D wide channel [m]
L_heated = 0.200       # heated length [m]
L_total = 0.215        # total length incl. unheated inlet [m]
dy1 = 17.08e-6         # first cell height at heated wall [m]

# Flow
Re = 6000              # Reynolds number
U_in = 0.127           # inlet velocity [m/s]

# Thermal
T_bulk = 303.0         # bulk temperature [K] (30 °C)
T_wall = 365.3         # wall temperature [K] (92.3 °C)
T_film = 0.5 * (T_bulk + T_wall)  # film temperature [K]
q_flux = 49e3          # heat flux [W/m²]

# Chemistry
C_Ca_bulk = 3.4        # bulk Ca concentration [mol/m³] (= 3.4 mmol/L)
C_C4_bulk = 5.95       # bulk C(4) (total carbonate) [mol/m³]

# Fouling rate parameters (ADR-016)
A_r_interim = 0.2355   # mol/(m²·s) — interim calibration
A_r_recal = 1.366      # mol/(m²·s) — recalibrated (× 5.8)
E_a = 48000.0          # activation energy [J/mol]
n_rxn = 2              # reaction order w.r.t. (Omega - 1)
a_v = 58548.0          # wall face area / cell volume [1/m] = 1/dy1

# Simulation results (from w03t_recalibrated log)
rate_vol_interim = 0.0918    # precipitationRate max [mol/m³/s], A_r = 0.2355
rate_vol_recal = 0.1706      # precipitationRate max [mol/m³/s], A_r = 1.366
SI_max_recal = 1.34          # SI_calcite max from recalibrated run
Omega_max_recal = 10**SI_max_recal  # ≈ 21.9

# Molecular diffusivities (from speciesProperties)
D_Ca = 0.79e-9         # m²/s (at 25 °C)
D_C4 = 1.19e-9         # m²/s
D_Na = 1.33e-9         # m²/s
D_Cl = 2.03e-9         # m²/s

# Turbulent Schmidt number (current)
Sct = 0.7


# =============================================================================
# 2. Temperature-Dependent Properties
# =============================================================================

def nu_water(T_K):
    """Kinematic viscosity of water [m²/s]. Valid 0-100 °C.
    Correlation from Kestin et al. (1978)."""
    T_C = T_K - 273.15
    # Dynamic viscosity [Pa·s]
    log10_mu = -1.0233 + (1.0 / (T_C + 105.0)) * (
        578.919 - 137.546 * np.log10(T_C + 105.0))
    # Approximate: offset by log10(mu_20C) and scale
    # Simpler Vogel-type:
    mu = 2.414e-5 * 10**(247.8 / (T_K - 140.0))  # Pa·s
    rho = rho_water(T_K)
    return mu / rho


def rho_water(T_K):
    """Water density [kg/m³]. Simple quadratic fit."""
    T_C = T_K - 273.15
    return 1000.0 * (1.0 - 0.5 * ((T_C - 4.0)**2) /
                      (119000.0 + 1365.0 * T_C - 4.0 * T_C**2 + 40.0))


def D_Ca_T(T_K):
    """Ca²⁺ diffusivity at temperature T [m²/s].
    Stokes-Einstein scaling: D ∝ T/μ."""
    T_ref = 298.15
    mu_ref = 2.414e-5 * 10**(247.8 / (T_ref - 140.0))
    mu_T = 2.414e-5 * 10**(247.8 / (T_K - 140.0))
    return D_Ca * (T_K / T_ref) * (mu_ref / mu_T)


# Compute properties at key temperatures
nu_bulk = nu_water(T_bulk)
nu_wall = nu_water(T_wall)
nu_film = nu_water(T_film)
D_Ca_bulk = D_Ca_T(T_bulk)
D_Ca_wall = D_Ca_T(T_wall)
D_Ca_film = D_Ca_T(T_film)
Sc_bulk = nu_bulk / D_Ca_bulk
Sc_wall = nu_wall / D_Ca_wall
Sc_film = nu_film / D_Ca_film


# =============================================================================
# 3. Sherwood Number Correlations
# =============================================================================

def Sh_dittus_boelter(Re, Sc):
    """Dittus-Boelter mass transfer analog.
    Sh = 0.023 Re^0.8 Sc^0.4. Valid Re > 10000, heating."""
    return 0.023 * Re**0.8 * Sc**0.4


def Sh_gnielinski(Re, Sc, f=None):
    """Gnielinski mass transfer analog.
    Sh = (f/8)(Re-1000)Sc / (1 + 12.7(f/8)^0.5 (Sc^(2/3) - 1))
    Valid 2300 < Re < 5e6, 0.5 < Sc < 2000."""
    if f is None:
        f = (0.790 * np.log(Re) - 1.64)**(-2)  # Petukhov
    return (f / 8.0) * (Re - 1000.0) * Sc / (
        1.0 + 12.7 * np.sqrt(f / 8.0) * (Sc**(2.0/3.0) - 1.0))


def Sh_van_reeuwijk(Re, Sc):
    """Van Reeuwijk & Sookhak Lari (2012).
    Sh = 0.016 Re^0.88 Sc^(1/3).
    Asymptotic high-Sc result, validated by electrochemical experiments."""
    return 0.016 * Re**0.88 * Sc**(1.0/3.0)


def Sh_developing(Re, Sc, x, D_h):
    """Van Reeuwijk near-field (developing) Sh for Dirichlet BC.
    Sh_x = 0.19 Re^0.58 Sc^(1/3) (x/D_h)^(-1/3)."""
    return 0.19 * Re**0.58 * Sc**(1.0/3.0) * (x / D_h)**(-1.0/3.0)


# Compute Sh at various property evaluation temperatures
print("=" * 70)
print("SHERWOOD NUMBER COMPARISON")
print("=" * 70)
print(f"\n{'Property evaluation':30s} {'T_bulk':>10s} {'T_film':>10s} {'T_wall':>10s}")
print(f"{'Temperature [K]':30s} {T_bulk:10.1f} {T_film:10.1f} {T_wall:10.1f}")
print(f"{'ν [m²/s]':30s} {nu_bulk:10.3e} {nu_film:10.3e} {nu_wall:10.3e}")
print(f"{'D_Ca [m²/s]':30s} {D_Ca_bulk:10.3e} {D_Ca_film:10.3e} {D_Ca_wall:10.3e}")
print(f"{'Sc = ν/D':30s} {Sc_bulk:10.1f} {Sc_film:10.1f} {Sc_wall:10.1f}")

# Use bulk properties for Sh correlations (standard for internal flow)
Sc_ref = Sc_bulk
D_ref = D_Ca_bulk
print(f"\nUsing bulk Sc = {Sc_ref:.1f} for correlations (standard for internal flow)")

# Petukhov friction factor
f_pet = (0.790 * np.log(Re) - 1.64)**(-2)
print(f"Petukhov friction factor f = {f_pet:.5f}")

# Friction velocity and y+
u_tau = U_in * np.sqrt(f_pet / 8.0)
y_plus_1 = dy1 * u_tau / nu_bulk
print(f"Friction velocity u_τ = {u_tau:.5f} m/s")
print(f"First cell y⁺ = {y_plus_1:.3f}")
print(f"First cell center y⁺ = {y_plus_1/2:.3f}")

# Concentration BL thickness
delta_c_plus = 5.0 * Sc_ref**(-1.0/3.0)
delta_c_schwertfirm = 11.5 * Sc_ref**(-0.29)  # Schwertfirm (2007)
print(f"\nConcentration BL thickness:")
print(f"  Classical δ_c⁺ = 5·Sc^(-1/3) = {delta_c_plus:.3f}")
print(f"  Schwertfirm δ_S⁺ = 11.5·Sc^(-0.29) = {delta_c_schwertfirm:.3f}")
print(f"  Cells inside δ_S⁺ ≈ {delta_c_schwertfirm / y_plus_1:.1f}")

print(f"\n{'Correlation':30s} {'Sh':>10s} {'h_m [m/s]':>12s} {'Notes':s}")
print("-" * 70)

Sh_db = Sh_dittus_boelter(Re, Sc_ref)
Sh_gn = Sh_gnielinski(Re, Sc_ref, f_pet)
Sh_vr = Sh_van_reeuwijk(Re, Sc_ref)
Sh_dev = Sh_developing(Re, Sc_ref, L_heated, D_h)

h_m_db = Sh_db * D_ref / D_h
h_m_gn = Sh_gn * D_ref / D_h
h_m_vr = Sh_vr * D_ref / D_h
h_m_dev = Sh_dev * D_ref / D_h

print(f"{'Dittus-Boelter':30s} {Sh_db:10.1f} {h_m_db:12.3e}  Re>10k, Sc^0.4")
print(f"{'Gnielinski':30s} {Sh_gn:10.1f} {h_m_gn:12.3e}  2300<Re<5M, Sc^(2/3)")
print(f"{'Van Reeuwijk (2012)':30s} {Sh_vr:10.1f} {h_m_vr:12.3e}  High-Sc, Sc^(1/3)")
print(f"{'VR developing (x=L)':30s} {Sh_dev:10.1f} {h_m_dev:12.3e}  Near-field at x=L")

# Primary reference: van Reeuwijk (highest quality for high-Sc)
Sh_primary = Sh_vr
h_m_primary = h_m_vr

print(f"\n→ Primary reference: Van Reeuwijk Sh = {Sh_primary:.1f}, "
      f"h_m = {h_m_primary:.3e} m/s")


# =============================================================================
# 4. Damkohler Number Estimation
# =============================================================================

print("\n" + "=" * 70)
print("DAMKOHLER NUMBER ANALYSIS")
print("=" * 70)

# Effective kinetic rate constant at wall temperature
k_eff = lambda A_r: A_r * np.exp(-E_a / (R_gas * T_wall))

k_eff_interim = k_eff(A_r_interim)
k_eff_recal = k_eff(A_r_recal)

print(f"\nKinetic rate constant k_eff = A_r·exp(-Ea/RT_wall):")
print(f"  A_r = {A_r_interim:.4f}: k_eff = {k_eff_interim:.4e} mol/(m²·s)")
print(f"  A_r = {A_r_recal:.4f}: k_eff = {k_eff_recal:.4e} mol/(m²·s)")

# Surface deposition flux from simulation
R_surf_interim = rate_vol_interim / a_v  # mol/(m²·s)
R_surf_recal = rate_vol_recal / a_v      # mol/(m²·s)

print(f"\nSurface deposition flux R_surface = precipRate / a_v:")
print(f"  Interim:     R = {R_surf_interim:.4e} mol/(m²·s)")
print(f"  Recalibrated: R = {R_surf_recal:.4e} mol/(m²·s)")

# Convert to mass flux for comparison with literature
M_CaCO3 = 0.10009  # kg/mol
rho_CaCO3 = 2710.0  # kg/m³
mdot_interim = R_surf_interim * M_CaCO3
mdot_recal = R_surf_recal * M_CaCO3
scale_rate_interim = mdot_interim / rho_CaCO3 * 86400 * 1e6  # μm/day
scale_rate_recal = mdot_recal / rho_CaCO3 * 86400 * 1e6      # μm/day

print(f"\nMass deposition flux:")
print(f"  Interim:     ṁ = {mdot_interim:.4e} kg/(m²·s)  → {scale_rate_interim:.1f} μm/day")
print(f"  Recalibrated: ṁ = {mdot_recal:.4e} kg/(m²·s)  → {scale_rate_recal:.1f} μm/day")
print(f"  Paakkonen exp: ṁ ≈ 2.5e-6 kg/(m²·s)  → ~29 μm/day")

# Estimate C_Ca at saturation (SI=0, Omega=1) at wall temperature
# From PHREEQC: at 92°C, SI_bulk ≈ 1.46 → Omega_bulk ≈ 28.9
# At wall in simulation: SI = 1.34 → Omega = 21.9
# Omega = IAP/Ksp ≈ (C_Ca × C_CO3) / Ksp
# If bulk Omega = C_Ca_bulk × C_CO3_bulk / Ksp:
# C_Ca_eq ≈ C_Ca_bulk / Omega_bulk^0.5 ... this is crude
# Better: C_Ca_eq ≈ C_Ca_bulk / Omega (if CO3 >> Ca in controlling speciation)
# Actually Omega = a_Ca × a_CO3 / Ksp. For dilute solutions, a ≈ C.
# If C_CO3 is constant (excess), then C_Ca_eq = C_Ca_bulk / Omega_bulk
# But CO3 is not in large excess — both Ca and CO3 are consumed.
# For simplicity, approximate: Omega ∝ C_Ca (at fixed pH and carbonate)
# Then C_Ca_eq = C_Ca / Omega where Omega is evaluated at that C_Ca

# Use a different approach: from the simulation results,
# compute the effective wall Ca concentration from the rate
# R_surface = k_eff × (Omega_wall - 1)^n
# We know R_surface and k_eff, so:
Omega_wall_interim = 1.0 + (R_surf_interim / k_eff_interim)**(1.0/n_rxn)
Omega_wall_recal = 1.0 + (R_surf_recal / k_eff_recal)**(1.0/n_rxn)

print(f"\nBack-computed wall Omega from simulation rate:")
print(f"  Interim (A_r={A_r_interim}):     Ω_wall = {Omega_wall_interim:.2f}"
      f"  (SI = {np.log10(Omega_wall_interim):.3f})")
print(f"  Recalibrated (A_r={A_r_recal}): Ω_wall = {Omega_wall_recal:.2f}"
      f"  (SI = {np.log10(Omega_wall_recal):.3f})")

# If Omega ∝ C_Ca (constant CO3²⁻ assumption):
# C_Ca_wall / C_Ca_bulk = Omega_wall / Omega_bulk_at_T_wall
# We need Omega_bulk at T_wall (what Omega would be if C_Ca = C_Ca_bulk at T_wall)
# From PHREEQC standalone at 92°C: SI = 1.461, Omega = 28.93
Omega_bulk_at_Twall = 28.93  # from PHREEQC standalone (Session 15)

C_Ca_wall_interim = C_Ca_bulk * Omega_wall_interim / Omega_bulk_at_Twall
C_Ca_wall_recal = C_Ca_bulk * Omega_wall_recal / Omega_bulk_at_Twall
C_Ca_eq = C_Ca_bulk / Omega_bulk_at_Twall  # Ca at saturation (Omega=1)

print(f"\nEstimated Ca concentrations (Ω ∝ C_Ca approximation):")
print(f"  C_Ca_bulk = {C_Ca_bulk:.2f} mol/m³")
print(f"  C_Ca_eq at T_wall = {C_Ca_eq:.4f} mol/m³  (Ω = 1)")
print(f"  C_Ca_wall (interim) = {C_Ca_wall_interim:.3f} mol/m³"
      f"  (C_wall/C_bulk = {C_Ca_wall_interim/C_Ca_bulk:.3f})")
print(f"  C_Ca_wall (recal)   = {C_Ca_wall_recal:.3f} mol/m³"
      f"  (C_wall/C_bulk = {C_Ca_wall_recal/C_Ca_bulk:.3f})")

# Damkohler number: Da_mt = (max reaction rate) / (max transport rate)
# max reaction rate = k_eff × (Omega_bulk_Twall - 1)^n (if C_i = C_b at T_wall)
# max transport rate = h_m × (C_b - C_eq)
J_rxn_max_interim = k_eff_interim * (Omega_bulk_at_Twall - 1)**n_rxn
J_rxn_max_recal = k_eff_recal * (Omega_bulk_at_Twall - 1)**n_rxn
J_transport_max = h_m_primary * (C_Ca_bulk - C_Ca_eq)

Da_mt_interim = J_rxn_max_interim / J_transport_max
Da_mt_recal = J_rxn_max_recal / J_transport_max

print(f"\nDamkohler number Da_mt = J_rxn_max / J_transport_max:")
print(f"  J_rxn_max (interim)  = {J_rxn_max_interim:.4e} mol/(m²·s)")
print(f"  J_rxn_max (recal)    = {J_rxn_max_recal:.4e} mol/(m²·s)")
print(f"  J_transport_max (VR) = {J_transport_max:.4e} mol/(m²·s)")
print(f"  Da_mt (interim)  = {Da_mt_interim:.2f}")
print(f"  Da_mt (recal)    = {Da_mt_recal:.2f}")

if Da_mt_recal > 1:
    print(f"  → Da_mt > 1: TRANSPORT-LIMITED regime confirmed")
elif Da_mt_recal > 0.1:
    print(f"  → 0.1 < Da_mt < 1: MIXED regime")
else:
    print(f"  → Da_mt < 0.1: REACTION-LIMITED regime")

# Cross-check: what h_m would scaleFoam need to produce the observed rate?
# From transport balance: R_surface = h_m_eff × (C_b - C_wall)
h_m_eff_interim = R_surf_interim / (C_Ca_bulk - C_Ca_wall_interim)
h_m_eff_recal = R_surf_recal / (C_Ca_bulk - C_Ca_wall_recal)

Sh_eff_interim = h_m_eff_interim * D_h / D_ref
Sh_eff_recal = h_m_eff_recal * D_h / D_ref

print(f"\nEffective Sh from transport balance (back-computed):")
print(f"  Interim:     h_m_eff = {h_m_eff_interim:.3e} m/s, Sh_eff = {Sh_eff_interim:.0f}")
print(f"  Recalibrated: h_m_eff = {h_m_eff_recal:.3e} m/s, Sh_eff = {Sh_eff_recal:.0f}")
print(f"  Van Reeuwijk:  h_m    = {h_m_primary:.3e} m/s, Sh    = {Sh_primary:.0f}")


# =============================================================================
# 5. 1D Analytical Combined Transport-Reaction Model
# =============================================================================

print("\n" + "=" * 70)
print("1D ANALYTICAL MODEL: C_wall vs Da_mt")
print("=" * 70)


def solve_combined_n2(Da_range, gamma):
    """Solve combined transport-reaction for n=2.

    Dimensionless system:
      Transport:  J* = 1 - phi       (phi = C_i/C_b)
      Reaction:   J* = Da × ((phi - gamma)/gamma)^2

    where gamma = C_eq/C_b, Da = k_r × (C_b - C_eq) / (h_m × C_eq^2 / C_b)
    = k_r × C_b × (1 - gamma) / (h_m × gamma^2)

    Actually use the physical equation:
      h_m × (C_b - C_i) = k_r × ((C_i/C_eq - 1))^2

    Let x = C_i/C_b. Then:
      h_m × C_b × (1 - x) = k_r × ((x/gamma - 1))^2
                            = k_r × ((x - gamma)/gamma)^2

    Define Da* = k_r / (h_m × C_b × gamma^2):
      (1 - x) = Da* × (x - gamma)^2

    This is a quadratic in x:
      Da* × x^2 - (2 × Da* × gamma + 1) × x + (Da* × gamma^2 + 1) = 0

    But we want to sweep Da as the physical Damkohler:
    Da_mt = J_rxn(C_b) / J_transport(C_eq) = k_r × ((1/gamma - 1))^2 / (h_m × C_b × (1 - gamma))
          = k_r × (1-gamma)^2 / (h_m × C_b × gamma^2 × (1-gamma))
          = k_r × (1-gamma) / (h_m × C_b × gamma^2)
          = Da* × (1 - gamma)

    So Da* = Da_mt / (1 - gamma).
    """
    phi = np.zeros_like(Da_range, dtype=float)
    J_star = np.zeros_like(Da_range, dtype=float)

    for i, Da in enumerate(Da_range):
        Da_star = Da / (1.0 - gamma)

        a = Da_star
        b = -(2.0 * Da_star * gamma + 1.0)
        c = Da_star * gamma**2 + 1.0

        disc = b**2 - 4.0 * a * c
        if disc < 0:
            # No real solution — reaction overwhelms transport
            phi[i] = gamma  # C_wall → C_eq
            J_star[i] = 1.0 - gamma
        else:
            # Take the smaller root (physical: C_eq < C_i < C_b)
            x1 = (-b - np.sqrt(disc)) / (2.0 * a) if a != 0 else gamma
            x2 = (-b + np.sqrt(disc)) / (2.0 * a) if a != 0 else gamma
            # Pick root in [gamma, 1]
            if gamma <= x1 <= 1.0:
                phi[i] = x1
            elif gamma <= x2 <= 1.0:
                phi[i] = x2
            else:
                phi[i] = gamma
            J_star[i] = 1.0 - phi[i]

    return phi, J_star


def solve_combined_n1(Da_range, gamma):
    """Analytical solution for n=1.

    C_i/C_b = (1 + Da × gamma) / (1 + Da)
    J*/J_max = Da / (1 + Da)

    Da_mt = k_r / (h_m × C_eq) in the formulation above.
    With our definition: Da_mt = k_r × (1/gamma - 1) / (h_m × C_b × (1 - gamma))
                                = k_r / (h_m × C_b × gamma)
    So Da (for n=1 formula) = Da_mt × (1 - gamma)... need to be careful.

    For n=1: h_m × (C_b - C_i) = k_r × (C_i/C_eq - 1) = k_r × (C_i - C_eq)/C_eq
    Let Da' = k_r / (h_m × C_eq):
    C_i/C_b = (1 + Da' × gamma) / (1 + Da')  — where gamma = C_eq/C_b, Da' = k_r/(h_m × C_eq)

    And Da_mt = J_rxn(C_b) / J_transport(C_eq) = (k_r × (C_b - C_eq)/C_eq) / (h_m × (C_b - C_eq))
             = k_r / (h_m × C_eq) = Da'

    So Da_mt = Da' directly for n=1.
    """
    phi = (1.0 + Da_range * gamma) / (1.0 + Da_range)
    J_star = (1.0 - phi)
    return phi, J_star


gamma = C_Ca_eq / C_Ca_bulk
print(f"\nγ_simple = C_eq/C_bulk = {gamma:.5f} (assumes Ω ∝ C_Ca)")
print(f"Ω_bulk at T_wall = {Omega_bulk_at_Twall:.2f}")

Da_range = np.logspace(-2, 3, 500)

# Curves with simple γ (will be overridden if sim data gives better γ)
phi_n1, J_n1 = solve_combined_n1(Da_range, gamma)
phi_n2, J_n2 = solve_combined_n2(Da_range, gamma)
J_norm_n1 = (1.0 - phi_n1) / (1.0 - gamma)
J_norm_n2 = (1.0 - phi_n2) / (1.0 - gamma)

# Placeholder for fitted γ curves (populated after sim data extraction)
gamma_fit = gamma  # default; overridden in Section 6 if sim data available


# =============================================================================
# 6. Extract Simulation Wall Data
# =============================================================================

def read_of_scalar_field(filepath):
    """Read an OpenFOAM scalar internalField from an ASCII file."""
    with open(filepath, 'r') as f:
        text = f.read()
    # Find internalField
    match = re.search(r'internalField\s+nonuniform\s+List<scalar>\s*\n(\d+)\s*\n\(\s*\n(.*?)\n\)',
                      text, re.DOTALL)
    if match:
        n = int(match.group(1))
        vals = np.array([float(x) for x in match.group(2).split()])
        assert len(vals) == n, f"Expected {n} values, got {len(vals)}"
        return vals

    # Try uniform
    match = re.search(r'internalField\s+uniform\s+([\d.eE+-]+)', text)
    if match:
        return None  # uniform field, not useful for spatial analysis

    raise ValueError(f"Cannot parse {filepath}")


case_dir = Path.home() / "scaleFoam" / "cases" / "w03t_recalibrated"
time_dir = case_dir / "86405.00000054155" / "fluid"

sim_data_available = time_dir.exists()
if sim_data_available:
    print(f"\nReading simulation data from {time_dir.name}/fluid/...")
    try:
        Cy = read_of_scalar_field(time_dir / "Cy")
        Cx = read_of_scalar_field(time_dir / "Cx")
        C_Ca_field = read_of_scalar_field(time_dir / "C_Ca")
        T_field = read_of_scalar_field(time_dir / "T")
        rate_field = read_of_scalar_field(time_dir / "precipitationRate")
        SI_field = read_of_scalar_field(time_dir / "SI_calcite")
        Omega_field = read_of_scalar_field(time_dir / "Omega")

        n_cells = len(Cy)
        print(f"  Total fluid cells: {n_cells}")

        # Identify wall cells (smallest y, adjacent to fluid_to_solid at y=0)
        # and bulk cells (y ≈ H/2 = 0.0095 m)
        y_min = Cy.min()
        y_max = Cy.max()
        print(f"  y range: [{y_min:.6f}, {y_max:.6f}] m")

        # Wall cells: y < dy1 (first cell layer only, centre at dy1/2 ≈ 8.5 μm)
        # With graded mesh, second cell centre is at ~27 μm
        wall_mask = Cy < dy1
        # Centre cells: |y - H/2| < 0.001
        centre_mask = np.abs(Cy - H / 2.0) < 0.001
        # Heated section: x > 0.015 (after unheated inlet)
        heated_mask = Cx > 0.015

        wall_heated = wall_mask & heated_mask
        centre_heated = centre_mask & heated_mask

        n_wall = np.sum(wall_heated)
        n_centre = np.sum(centre_heated)
        print(f"  Wall cells (heated): {n_wall}")
        print(f"  Centre cells (heated): {n_centre}")

        # Wall profiles (averaged along x for each x position)
        x_wall = Cx[wall_heated]
        C_Ca_wall_sim = C_Ca_field[wall_heated]
        T_wall_sim = T_field[wall_heated]
        rate_wall_sim = rate_field[wall_heated]
        SI_wall_sim = SI_field[wall_heated]
        Omega_wall_sim = Omega_field[wall_heated]

        # Centre profiles
        C_Ca_centre_sim = C_Ca_field[centre_heated]

        # Summary stats
        print(f"\n  Wall statistics (heated section):")
        print(f"    C_Ca_wall: [{C_Ca_wall_sim.min():.4f}, {C_Ca_wall_sim.max():.4f}]"
              f" mol/m³ (mean={C_Ca_wall_sim.mean():.4f})")
        print(f"    T_wall:    [{T_wall_sim.min():.2f}, {T_wall_sim.max():.2f}] K")
        print(f"    SI:        [{SI_wall_sim.min():.4f}, {SI_wall_sim.max():.4f}]")
        print(f"    Omega:     [{Omega_wall_sim.min():.2f}, {Omega_wall_sim.max():.2f}]")
        print(f"    Rate:      [{rate_wall_sim.min():.4e}, {rate_wall_sim.max():.4e}] mol/m³/s")

        print(f"\n  Centre statistics (heated section):")
        print(f"    C_Ca_centre: [{C_Ca_centre_sim.min():.4f}, {C_Ca_centre_sim.max():.4f}]"
              f" mol/m³ (mean={C_Ca_centre_sim.mean():.4f})")

        # Ca depletion ratio
        depletion = 1.0 - C_Ca_wall_sim.mean() / C_Ca_bulk
        print(f"\n  Ca wall depletion: {depletion*100:.1f}%"
              f" (C_wall/C_bulk = {C_Ca_wall_sim.mean()/C_Ca_bulk:.3f})")

        # Compute effective Sh from simulation
        # J_wall = precipRate × V_cell / A_face = precipRate × dy1  [mol/(m²·s)]
        J_wall_sim = rate_wall_sim.mean() * dy1
        delta_C = C_Ca_bulk - C_Ca_wall_sim.mean()
        h_m_sim = J_wall_sim / delta_C if delta_C > 0 else np.inf
        Sh_sim = h_m_sim * D_h / D_ref

        print(f"\n  Effective mass transfer from simulation:")
        print(f"    J_wall (mean) = {J_wall_sim:.4e} mol/(m²·s)")
        print(f"    ΔC = C_bulk - C_wall = {delta_C:.4f} mol/m³")
        print(f"    h_m_eff = {h_m_sim:.4e} m/s")
        print(f"    Sh_eff = {Sh_sim:.0f}")
        print(f"    Sh_VR  = {Sh_primary:.0f} (analytical)")
        print(f"    Ratio Sh_sim/Sh_VR = {Sh_sim/Sh_primary:.2f}")

        # Compute the effective Da_mt from simulation
        # Using simulation wall Omega and analytical h_m
        Omega_wall_mean = Omega_wall_sim.mean()
        k_eff_at_Twall = A_r_recal * np.exp(-E_a / (R_gas * T_wall_sim.mean()))
        J_rxn_at_bulk = k_eff_at_Twall * (Omega_bulk_at_Twall - 1)**n_rxn
        J_trans_max_sim = h_m_sim * (C_Ca_bulk - C_Ca_eq)
        Da_mt_sim = J_rxn_at_bulk / J_trans_max_sim

        # Also: what phi (C_wall/C_bulk) does the simulation give?
        phi_sim = C_Ca_wall_sim.mean() / C_Ca_bulk

        print(f"\n  Simulation position on Da_mt diagram:")
        print(f"    φ = C_wall/C_bulk = {phi_sim:.4f}")
        print(f"    Da_mt (using sim h_m) = {Da_mt_sim:.2f}")
        print(f"    Da_mt (using VR h_m)  = {Da_mt_recal:.2f}")

        # --- Downstream-only analysis (last 20% of heated section) ---
        downstream_mask = wall_heated & (Cx > 0.180)
        n_downstream = np.sum(downstream_mask)
        if n_downstream > 0:
            C_Ca_wall_ds = C_Ca_field[downstream_mask]
            T_wall_ds = T_field[downstream_mask]
            rate_wall_ds = rate_field[downstream_mask]
            Omega_wall_ds = Omega_field[downstream_mask]
            SI_wall_ds = SI_field[downstream_mask]

            # Centre cells at same x range
            ds_centre_mask = centre_mask & (Cx > 0.180)
            C_Ca_centre_ds = C_Ca_field[ds_centre_mask]
            C_Ca_b_ds = C_Ca_centre_ds.mean() if len(C_Ca_centre_ds) > 0 else C_Ca_bulk

            J_wall_ds = rate_wall_ds.mean() * dy1
            delta_C_ds = C_Ca_b_ds - C_Ca_wall_ds.mean()
            h_m_ds = J_wall_ds / delta_C_ds if delta_C_ds > 0 else np.inf
            Sh_ds = h_m_ds * D_h / D_ref

            # Also compute using wall-temperature D_Ca (T-dependent correction)
            D_Ca_at_Twall_ds = D_Ca_T(T_wall_ds.mean())
            Sh_ds_Twall = h_m_ds * D_h / D_Ca_at_Twall_ds

            print(f"\n  --- DOWNSTREAM ANALYSIS (x > 180 mm, {n_downstream} cells) ---")
            print(f"    T_wall:    [{T_wall_ds.min():.1f}, {T_wall_ds.max():.1f}] K"
                  f"  (mean = {T_wall_ds.mean():.1f} K)")
            print(f"    C_Ca_wall: [{C_Ca_wall_ds.min():.4f}, {C_Ca_wall_ds.max():.4f}]"
                  f"  (mean = {C_Ca_wall_ds.mean():.4f})")
            print(f"    C_Ca_bulk_local: {C_Ca_b_ds:.4f} mol/m³")
            print(f"    Omega:     [{Omega_wall_ds.min():.2f}, {Omega_wall_ds.max():.2f}]"
                  f"  (mean = {Omega_wall_ds.mean():.2f})")
            print(f"    Rate mean: {rate_wall_ds.mean():.4e} mol/m³/s")
            print(f"    J_wall:    {J_wall_ds:.4e} mol/(m²·s)")
            print(f"    ΔC:        {delta_C_ds:.4f} mol/m³")
            print(f"    h_m_eff:   {h_m_ds:.4e} m/s")
            print(f"    Sh_eff (D at T_bulk):  {Sh_ds:.0f}")
            print(f"    Sh_eff (D at T_wall):  {Sh_ds_Twall:.0f}")
            print(f"    D_Ca at T_wall ({T_wall_ds.mean()-273.15:.0f}°C) ="
                  f" {D_Ca_at_Twall_ds:.3e} m²/s  (vs D_mol = {D_Ca:.3e})")
            print(f"    φ_downstream = C_wall/C_bulk = {C_Ca_wall_ds.mean()/C_Ca_b_ds:.3f}")

            # Compare to VR at wall temperature Sc
            Sc_at_Twall_ds = nu_water(T_wall_ds.mean()) / D_Ca_at_Twall_ds
            Sh_vr_Twall = Sh_van_reeuwijk(Re, Sc_at_Twall_ds)
            print(f"\n    Van Reeuwijk comparison:")
            print(f"      Sc at T_bulk = {Sc_ref:.0f} → Sh_VR = {Sh_vr:.0f}")
            print(f"      Sc at T_wall = {Sc_at_Twall_ds:.0f} → Sh_VR = {Sh_vr_Twall:.0f}")
            print(f"      Sh_sim / Sh_VR(T_bulk) = {Sh_ds/Sh_vr:.3f}")
            print(f"      Sh_sim / Sh_VR(T_wall) = {Sh_ds_Twall/Sh_vr_Twall:.3f}")

            # IMPORTANT: D_mol in simulation is CONSTANT = 0.79e-9
            # At the wall (92°C), D_Ca should be ~2.8e-9 (3.5× higher)
            # The simulation under-predicts molecular diffusion at the hot wall
            print(f"\n    ⚠ IMPORTANT: scaleFoam uses constant D_mol = {D_Ca:.2e} m²/s")
            print(f"    At T_wall = {T_wall_ds.mean()-273.15:.0f}°C,"
                  f" D_Ca should be {D_Ca_at_Twall_ds:.2e} m²/s"
                  f" ({D_Ca_at_Twall_ds/D_Ca:.1f}× higher)")
            print(f"    This under-estimates molecular diffusion in the concentration sublayer")
            print(f"    Effect: reduces Ca transport to wall → shifts system toward transport-limited")

            # Store for plotting
            phi_sim_ds = C_Ca_wall_ds.mean() / C_Ca_b_ds
            Sh_sim_downstream = Sh_ds
        else:
            print("\n  No downstream cells found")
            Sh_sim_downstream = Sh_sim
            phi_sim_ds = phi_sim

        # --- Compute effective γ from simulation data ---
        # For multi-species CaCO3 system, γ = C_Ca_eq/C_Ca_bulk is NOT simply
        # 1/Omega_bulk because Omega = a_Ca × a_CO3 / Ksp depends on BOTH species.
        # As Ca precipitates, CO3²⁻ also drops → Omega drops faster than (C_Ca)^1.
        # Empirical γ: find C_Ca where Omega would equal 1 extrapolating from sim data.
        # From downstream data: Omega(C_Ca) relationship
        if n_downstream > 0 and len(Omega_wall_ds) > 3:
            # Fit log(Omega) vs log(C_Ca) to estimate the power law
            valid = Omega_wall_ds > 1.0
            if np.sum(valid) > 3:
                log_Omega = np.log(Omega_wall_ds[valid])
                log_CCa = np.log(C_Ca_wall_ds[valid])
                # Linear fit: log(Omega) = alpha * log(C_Ca) + const
                coeffs = np.polyfit(log_CCa, log_Omega, 1)
                alpha_Omega = coeffs[0]  # power law exponent
                # C_Ca at Omega = 1: log(1) = 0 = alpha * log(C_Ca_eq) + const
                C_Ca_eq_fit = np.exp(-coeffs[1] / coeffs[0])
                gamma_fit = C_Ca_eq_fit / C_Ca_bulk

                print(f"\n  --- EFFECTIVE γ FROM SIMULATION ---")
                print(f"    Omega ∝ C_Ca^{alpha_Omega:.2f}"
                      f" (fitted from {np.sum(valid)} downstream wall cells)")
                print(f"    γ_simple (1/Ω_bulk):  {gamma:.5f}")
                print(f"    γ_fitted (Ω=1 intercept): {gamma_fit:.5f}"
                      f"  (C_Ca_eq = {C_Ca_eq_fit:.4f} mol/m³)")
                if alpha_Omega > 1.5:
                    print(f"    → Omega scales faster than linear with C_Ca"
                          f" (CO3 co-depletion)")
                    print(f"    → Simple γ significantly underestimates C_Ca_eq")
            else:
                gamma_fit = gamma
                alpha_Omega = 1.0
        else:
            gamma_fit = gamma
            alpha_Omega = 1.0

    except Exception as e:
        print(f"  Error reading simulation data: {e}")
        import traceback; traceback.print_exc()
        sim_data_available = False


# =============================================================================
# 7. Transport Limitation Scaling Check
# =============================================================================

print("\n" + "=" * 70)
print("TRANSPORT LIMITATION SCALING CHECK")
print("=" * 70)

# The key observation: 5.8× A_r → 1.86× rate
# What does the analytical model predict for the same factor?
print(f"\nSession 19 observation:")
print(f"  A_r ratio: {A_r_recal/A_r_interim:.1f}×")
print(f"  Rate ratio: {rate_vol_recal/rate_vol_interim:.2f}×")
print(f"  Expected if reaction-limited: {A_r_recal/A_r_interim:.1f}×")
print(f"  Expected if transport-limited: 1.0×")
print(f"  → System is in MIXED/TRANSPORT-LIMITED regime")

# What does the n=2 model predict?
# At interim Da_mt, what is J?
# At recal Da_mt (= 5.8 × interim), what is J?
Da_interim_on_curve = Da_mt_interim
Da_recal_on_curve = Da_mt_recal

phi_interim_pred, _ = solve_combined_n2(np.array([Da_interim_on_curve]), gamma)
phi_recal_pred, _ = solve_combined_n2(np.array([Da_recal_on_curve]), gamma)

J_interim_pred = h_m_primary * C_Ca_bulk * (1.0 - phi_interim_pred[0])
J_recal_pred = h_m_primary * C_Ca_bulk * (1.0 - phi_recal_pred[0])

ratio_pred = J_recal_pred / J_interim_pred if J_interim_pred > 0 else np.inf

print(f"\nAnalytical model prediction (n=2, Van Reeuwijk h_m):")
print(f"  Da_mt (interim)  = {Da_interim_on_curve:.2f}"
      f" → φ = {phi_interim_pred[0]:.4f}"
      f" → J = {J_interim_pred:.4e} mol/(m²·s)")
print(f"  Da_mt (recal)    = {Da_recal_on_curve:.2f}"
      f" → φ = {phi_recal_pred[0]:.4f}"
      f" → J = {J_recal_pred:.4e} mol/(m²·s)")
print(f"  Predicted rate ratio: {ratio_pred:.2f}×")
print(f"  Observed rate ratio:  {rate_vol_recal/rate_vol_interim:.2f}×")


# =============================================================================
# 8. Sct Sensitivity Preview
# =============================================================================

print("\n" + "=" * 70)
print("Sct SENSITIVITY PREVIEW (analytical)")
print("=" * 70)

# How does Sh change with Sct? In RANS, Deff = D_mol + nut/Sct.
# To first order, Sh ∝ (D_mol + nut_avg/Sct) / D_mol, but the relationship
# is more complex because nut varies with y. For a rough estimate:
# At the wall, nut → 0, so Sct doesn't matter in the conductive sublayer.
# Beyond the sublayer, nut grows. The effect on Sh depends on how much
# of the mass transfer resistance is in the sublayer vs. outer layer.
# For Sc >> 1, most resistance is in the very thin conductive sublayer
# where D_mol dominates, so Sct effect is reduced compared to Sc~1 cases.

Sct_range = [0.3, 0.5, 0.7, 0.9, 1.3]
print(f"\nExpected Sh scaling with Sct (analytical, rough estimate):")
print(f"{'Sct':>6s} {'Sh_factor':>12s} {'Da_mt':>10s} {'φ=C_w/C_b':>12s}"
      f" {'Rate ratio':>12s}")
print("-" * 60)
for sct in Sct_range:
    # Rough scaling: for high Sc, the effective D near the wall is
    # D_eff ≈ D_mol (wall) transitioning to D_mol + nut/Sct (outer)
    # The Sh ∝ (Sct_ref/Sct)^alpha where alpha ≈ 0.3-0.5 for high Sc
    # Use alpha = 1/3 (from Sc^(1/3) scaling logic):
    alpha_sct = 1.0 / 3.0
    Sh_factor = (Sct / sct)**alpha_sct
    h_m_sct = h_m_primary * Sh_factor
    J_trans_max_sct = h_m_sct * (C_Ca_bulk - C_Ca_eq)
    Da_mt_sct = J_rxn_max_recal / J_trans_max_sct
    phi_sct, _ = solve_combined_n2(np.array([Da_mt_sct]), gamma)
    J_sct = h_m_sct * C_Ca_bulk * (1.0 - phi_sct[0])
    J_ref = h_m_primary * C_Ca_bulk * (1.0 - phi_recal_pred[0])
    rate_ratio = J_sct / J_ref if J_ref > 0 else np.inf
    print(f"{sct:6.1f} {Sh_factor:12.3f} {Da_mt_sct:10.2f}"
          f" {phi_sct[0]:12.4f} {rate_ratio:12.3f}")

print(f"\n  Note: Sct sensitivity estimates are rough (α = 1/3 assumed).")
print(f"  Full CFD runs (S-03) are needed for definitive answers.")


# =============================================================================
# 9. Plotting
# =============================================================================

fig, axes = plt.subplots(2, 2, figsize=(12, 10))
fig.suptitle("Phase A: Transport Diagnostics for W-03t\n"
             f"Re = {Re}, Sc = {Sc_ref:.0f}, Sct = {Sct}, T_wall = {T_wall-273.15:.1f} °C",
             fontsize=13)

# Recompute analytical curves with fitted γ if available
if gamma_fit != gamma:
    phi_n2_fit, J_n2_fit = solve_combined_n2(Da_range, gamma_fit)
    J_norm_n2_fit = (1.0 - phi_n2_fit) / (1.0 - gamma_fit)

    # Recompute Da_mt with fitted γ
    C_Ca_eq_f = gamma_fit * C_Ca_bulk
    J_rxn_max_recal_f = k_eff(A_r_recal) * (C_Ca_bulk / C_Ca_eq_f - 1)**n_rxn
    J_transport_max_f = h_m_primary * (C_Ca_bulk - C_Ca_eq_f)
    Da_mt_recal_f = J_rxn_max_recal_f / J_transport_max_f
    Da_mt_interim_f = Da_mt_recal_f * A_r_interim / A_r_recal
    print(f"\nDa_mt with fitted γ = {gamma_fit:.4f}:")
    print(f"  Da_mt (interim)  = {Da_mt_interim_f:.2f}")
    print(f"  Da_mt (recal)    = {Da_mt_recal_f:.2f}")
else:
    phi_n2_fit = phi_n2
    J_norm_n2_fit = J_norm_n2
    Da_mt_recal_f = Da_mt_recal
    Da_mt_interim_f = Da_mt_interim

# --- Panel (a): C_wall/C_bulk vs Da_mt ---
ax = axes[0, 0]
if gamma_fit != gamma:
    ax.semilogx(Da_range, phi_n2, 'r--', linewidth=1, alpha=0.4,
                label=f'n=2, γ={gamma:.4f} (Ω∝$C_{{Ca}}$)')
    ax.semilogx(Da_range, phi_n2_fit, 'r-', linewidth=2,
                label=f'n=2, γ={gamma_fit:.4f} (fitted)')
    ax.axhline(y=gamma_fit, color='red', linestyle=':', linewidth=0.8, alpha=0.5)
else:
    ax.semilogx(Da_range, phi_n2, 'r-', linewidth=2, label=f'n=2, γ={gamma:.4f}')
ax.semilogx(Da_range, phi_n1, 'b--', linewidth=1, alpha=0.5, label='n=1')
ax.axhline(y=1.0, color='gray', linestyle='--', linewidth=0.8)

# Overlay scaleFoam results
if sim_data_available:
    ax.plot(Da_mt_recal_f, phi_sim, 'r^', markersize=12,
            markeredgecolor='k', markerfacecolor='orange', zorder=6,
            label=f'sim avg ($\\phi$={phi_sim:.3f})')
    if 'phi_sim_ds' in dir():
        ax.plot(Da_mt_recal_f, phi_sim_ds, 'rv', markersize=12,
                markeredgecolor='k', markerfacecolor='red', zorder=6,
                label=f'sim downstream ($\\phi$={phi_sim_ds:.3f})')

# Regime shading
ax.axvspan(0.01, 0.1, alpha=0.08, color='blue')
ax.axvspan(0.1, 10, alpha=0.08, color='yellow')
ax.axvspan(10, 1000, alpha=0.08, color='red')
ax.text(0.03, 0.15, 'Reaction\nlimited', fontsize=8, ha='center', color='blue')
ax.text(1.0, 0.15, 'Mixed', fontsize=8, ha='center', color='olive')
ax.text(100, 0.15, 'Transport\nlimited', fontsize=8, ha='center', color='red')

ax.set_xlabel('$Da_{mt}$ = $J_{rxn,max}$ / $J_{transport,max}$')
ax.set_ylabel('$C_{wall}$ / $C_{bulk}$')
ax.set_title('(a) Wall concentration depletion')
ax.legend(fontsize=7, loc='upper right')
ax.set_xlim(0.01, 1000)
ax.set_ylim(0, 1.05)
ax.grid(True, alpha=0.3)

# --- Panel (b): Normalized deposition rate vs Da_mt ---
ax = axes[0, 1]
ax.semilogx(Da_range, J_norm_n1, 'b-', linewidth=1.5, label='n = 1')
ax.semilogx(Da_range, J_norm_n2, 'r-', linewidth=2, label='n = 2')

# Reference lines
ax.axhline(y=1.0, color='gray', linestyle='--', linewidth=0.8,
           label='Transport ceiling')

# scaleFoam points
J_norm_interim_sim = R_surf_interim / (h_m_primary * (C_Ca_bulk - C_Ca_eq))
J_norm_recal_sim = R_surf_recal / (h_m_primary * (C_Ca_bulk - C_Ca_eq))
ax.plot(Da_mt_interim, J_norm_interim_sim, 'go', markersize=10,
        markeredgecolor='k', zorder=5, label=f'Interim ($A_r$={A_r_interim})')
ax.plot(Da_mt_recal, J_norm_recal_sim, 'rs', markersize=10,
        markeredgecolor='k', zorder=5, label=f'Recal ($A_r$={A_r_recal})')

# Regime shading
ax.axvspan(0.01, 0.1, alpha=0.08, color='blue')
ax.axvspan(0.1, 10, alpha=0.08, color='yellow')
ax.axvspan(10, 1000, alpha=0.08, color='red')

ax.set_xlabel('$Da_{mt}$')
ax.set_ylabel('$J$ / $J_{transport,max}$')
ax.set_title('(b) Normalized deposition rate')
ax.legend(fontsize=7, loc='lower right')
ax.set_xlim(0.01, 1000)
ax.set_ylim(0, 1.5)
ax.grid(True, alpha=0.3)

# --- Panel (c): Sherwood number comparison ---
ax = axes[1, 0]
correlations = ['Dittus-\nBoelter', 'Gnielinski', 'Van\nReeuwijk', 'VR\ndeveloping']
Sh_vals = [Sh_db, Sh_gn, Sh_vr, Sh_dev]
colors = ['steelblue', 'darkorange', 'forestgreen', 'green']
bars = ax.bar(correlations, Sh_vals, color=colors, edgecolor='k', alpha=0.7)

if sim_data_available:
    ax.axhline(y=Sh_sim, color='red', linestyle='--', linewidth=1.5,
               label=f'scaleFoam avg = {Sh_sim:.0f}')
    if 'Sh_sim_downstream' in dir():
        ax.axhline(y=Sh_sim_downstream, color='darkred', linestyle='-', linewidth=2,
                   label=f'scaleFoam downstream = {Sh_sim_downstream:.0f}')
    ax.legend(fontsize=8)

for bar, val in zip(bars, Sh_vals):
    ax.text(bar.get_x() + bar.get_width()/2, val + 20, f'{val:.0f}',
            ha='center', va='bottom', fontsize=10, fontweight='bold')

ax.set_ylabel('Sherwood number')
ax.set_title(f'(c) Sh correlations (Re={Re}, Sc={Sc_ref:.0f})')
ax.grid(True, alpha=0.3, axis='y')

# --- Panel (d): Rate scaling with A_r ---
ax = axes[1, 1]
# Analytical prediction for rate vs A_r
A_r_sweep = np.linspace(0.05, 5.0, 200)
rates_analytical = np.zeros_like(A_r_sweep)
for i, A_r_val in enumerate(A_r_sweep):
    k_eff_i = A_r_val * np.exp(-E_a / (R_gas * T_wall))
    J_rxn_max_i = k_eff_i * (Omega_bulk_at_Twall - 1)**n_rxn
    Da_i = J_rxn_max_i / J_transport_max
    phi_i, _ = solve_combined_n2(np.array([Da_i]), gamma)
    rates_analytical[i] = h_m_primary * C_Ca_bulk * (1.0 - phi_i[0])

# Normalize to interim rate
rate_norm = rates_analytical / rates_analytical[0]
A_r_norm = A_r_sweep / A_r_sweep[0]

ax.plot(A_r_norm, rate_norm, 'r-', linewidth=2, label='1D model (n=2, VR $h_m$)')
ax.plot(A_r_norm, A_r_norm, 'b--', linewidth=1, alpha=0.5, label='Linear (reaction-limited)')
ax.plot(A_r_norm, np.ones_like(A_r_norm), 'gray', linestyle=':', linewidth=1,
        label='Transport ceiling')

# scaleFoam data points
ax.plot(1.0, 1.0, 'go', markersize=10, markeredgecolor='k', zorder=5,
        label=f'Interim ($A_r$={A_r_interim})')
ax.plot(A_r_recal/A_r_interim, rate_vol_recal/rate_vol_interim, 'rs',
        markersize=10, markeredgecolor='k', zorder=5,
        label=f'Recal ({rate_vol_recal/rate_vol_interim:.2f}× at {A_r_recal/A_r_interim:.1f}×)')

ax.set_xlabel('$A_r$ / $A_{r,interim}$')
ax.set_ylabel('Rate / Rate$_{interim}$')
ax.set_title('(d) Rate scaling with $A_r$ (transport saturation)')
ax.legend(fontsize=7, loc='upper left')
ax.set_xlim(0, A_r_norm[-1])
ax.set_ylim(0, max(rate_norm[-1], A_r_recal/A_r_interim) * 1.1)
ax.grid(True, alpha=0.3)

plt.tight_layout()
plt.savefig(str(case_dir / 'phase_a_transport_diagnostics.png'), dpi=200,
            bbox_inches='tight')
print(f"\nFigure saved: {case_dir / 'phase_a_transport_diagnostics.png'}")
plt.close()


# =============================================================================
# 10. Wall profile plots (if simulation data available)
# =============================================================================

if sim_data_available:
    fig2, axes2 = plt.subplots(2, 2, figsize=(12, 9))
    fig2.suptitle("W-03t Recalibrated: Wall Profiles (t = 86,400 s)", fontsize=13)

    # Sort by x for plotting
    sort_idx = np.argsort(x_wall)
    x_plot = x_wall[sort_idx] * 1000  # mm

    ax = axes2[0, 0]
    ax.plot(x_plot, C_Ca_wall_sim[sort_idx], 'r-', linewidth=1.5, label='$C_{Ca}$ (wall)')
    ax.axhline(y=C_Ca_bulk, color='blue', linestyle='--', label=f'$C_{{Ca,bulk}}$ = {C_Ca_bulk}')
    ax.axhline(y=C_Ca_eq, color='gray', linestyle=':', label=f'$C_{{Ca,eq}}$ = {C_Ca_eq:.4f}')
    ax.set_xlabel('x [mm]')
    ax.set_ylabel('$C_{Ca}$ [mol/m³]')
    ax.set_title('(a) Wall Ca concentration')
    ax.legend(fontsize=8)
    ax.grid(True, alpha=0.3)

    ax = axes2[0, 1]
    ax.plot(x_plot, T_wall_sim[sort_idx] - 273.15, 'r-', linewidth=1.5)
    ax.set_xlabel('x [mm]')
    ax.set_ylabel('$T_{wall}$ [°C]')
    ax.set_title('(b) Wall temperature')
    ax.grid(True, alpha=0.3)

    ax = axes2[1, 0]
    ax.plot(x_plot, SI_wall_sim[sort_idx], 'r-', linewidth=1.5)
    ax.set_xlabel('x [mm]')
    ax.set_ylabel('$SI_{Calcite}$')
    ax.set_title('(c) Wall saturation index')
    ax.grid(True, alpha=0.3)

    ax = axes2[1, 1]
    ax.plot(x_plot, rate_wall_sim[sort_idx], 'r-', linewidth=1.5)
    ax.set_xlabel('x [mm]')
    ax.set_ylabel('Precipitation rate [mol/m³/s]')
    ax.set_title('(d) Wall precipitation rate')
    ax.grid(True, alpha=0.3)

    plt.tight_layout()
    plt.savefig(str(case_dir / 'phase_a_wall_profiles.png'), dpi=200,
                bbox_inches='tight')
    print(f"Figure saved: {case_dir / 'phase_a_wall_profiles.png'}")
    plt.close()


# =============================================================================
# 11. Decision Gate Summary
# =============================================================================

print("\n" + "=" * 70)
print("PHASE A DECISION GATE")
print("=" * 70)
findings_text = f"""
QUESTION: Is the Session 19 transport limitation quantitatively consistent
          with analytical mass transfer theory?

FINDINGS:
  1. Van Reeuwijk Sh = {Sh_primary:.0f} at Re={Re}, Sc={Sc_ref:.0f}
     Dittus-Boelter Sh = {Sh_db:.0f} (overpredicts at high Sc)
     Gnielinski Sh = {Sh_gn:.0f}

  2. h_m = {h_m_primary:.3e} m/s (Van Reeuwijk)

  3. Da_mt (recal, A_r={A_r_recal}) = {Da_mt_recal:.2f}
     → System is in the TRANSPORT-LIMITED regime"""

if sim_data_available:
    findings_text += f"""

  4. Simulation wall concentration:
     - Average heated wall: C_wall/C_bulk = {phi_sim:.3f} (31.7% depletion)
     - Downstream (x>180mm): C_wall/C_bulk = {phi_sim_ds:.3f}

  5. Effective Sh from simulation = {Sh_sim:.0f} (avg), {Sh_sim_downstream:.0f} (downstream)
     vs Van Reeuwijk = {Sh_primary:.0f}
     Ratio = {Sh_sim_downstream/Sh_primary:.2f}

  6. CRITICAL: scaleFoam uses constant D_mol = {D_Ca:.2e} m²/s
     At T_wall = 92°C, D_Ca should be ~{D_Ca_T(T_wall):.2e} m²/s ({D_Ca_T(T_wall)/D_Ca:.1f}× higher)
     This significantly under-estimates molecular diffusion in the concentration
     sublayer where Ca²⁺ transport resistance is concentrated (Sc >> 1).
     Effect: artificially depresses Ca supply to wall → exaggerates transport limitation.

  7. Omega scales as C_Ca^{alpha_Omega:.1f} (not ^1.0) due to CO3²⁻ co-depletion.
     Effective γ = {gamma_fit:.4f} vs simple γ = {gamma:.5f}
     → Simple Ω ∝ C_Ca assumption is {"inadequate" if alpha_Omega > 1.3 else "reasonable"}."""

findings_text += f"""

DECISION: PROCEED to Phase B (V-09 transport verification)

PRIORITY FINDING: Temperature-dependent D_mol may be the dominant transport
error, not Sct. The concentration sublayer at Sc >> 1 is controlled by
molecular diffusion, and using cold-bulk D at 92°C wall underestimates
it by ~{D_Ca_T(T_wall)/D_Ca:.1f}×.

RECOMMENDED REVISED PLAN:
  Phase B0: Quick check — re-run 200s of w03t with D_Ca(T_wall) and compare rate
  Phase B1: V-09 dissolving wall to verify Sh without chemistry coupling
  Phase B2: S-03 Sct sensitivity (0.5, 0.7, 1.0, 1.5) — SHORT runs (200 s each)
  Phase B3: S-04 Mesh sensitivity (dy1 = 8, 17, 34 um)
  Phase B4: Recalibrate A_r only after transport model is locked
"""

print(findings_text)
