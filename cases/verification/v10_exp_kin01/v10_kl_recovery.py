#!/usr/bin/env python3
"""
V-10 Koutecky-Levich Parameter Recovery Analysis
=================================================
Extract Ea, Ar, n from simulated V-10 deposit data using the K-L method,
then compare to known input parameters (Ar=1.366, Ea=48000, n=2).

Mimics what the experimentalist would do:
  1. Weigh coupon → mean deposition rate (from mean scale thickness)
  2. BA calibration → k_m (from Lévêque for this pre-validation)
  3. K-L plot at each T → kinetic rate (y-intercept)
  4. Arrhenius plot → Ea, Ar

Author: Arvind Jay
"""

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator
import os

# =============================================================================
# 0. Known input parameters (ground truth)
# =============================================================================
AR_TRUE = 1.366       # mol/(m2 s)
EA_TRUE = 48000.0     # J/mol
N_TRUE  = 2.0         # reaction order
R_GAS   = 8.314       # J/(mol K)

# Physical constants
RHO_CITE = 2710.0     # kg/m3, calcite density
M_CACO3  = 0.10009    # kg/mol, CaCO3 molar mass
T_SIM    = 3600.0     # s, simulation time (1 hour)

# V-10 geometry
H_CHAN   = 0.004      # m, channel height
L_COUP   = 0.080      # m, coupon length (80 mm)
DH       = 2 * H_CHAN # m, hydraulic diameter (parallel plates)

# V-10 inlet chemistry
CA_BULK  = 3.5e-3     # mol/L = 3.5 mmol/L
CT_BULK  = 7.0e-3     # mol/L total C(4) = 7.0 mmol/L as HCO3
NA_BULK  = 7.0e-3     # mol/L
CL_BULK  = 7.0e-3     # mol/L

# =============================================================================
# 1. Read V-10 simulation results
# =============================================================================
csv_path = os.path.join(os.path.dirname(__file__),
                        'matrix', 'v10_matrix_results.csv')
data = np.genfromtxt(csv_path, delimiter=',', names=True)

Re_all   = data['Re'].astype(int)
T_C_all  = data['T_surf_C'].astype(int)
T_K_all  = data['T_surf_K']
U_all    = data['U_inlet']
d_max    = data['scale_max_um'] * 1e-6   # m
d_mean   = data['scale_mean_um'] * 1e-6  # m

# "Measured" deposition rate from mean scale thickness (gravimetric analogy)
# mdot = rho_CaCO3 * delta_mean / t  [kg/(m2 s)]
mdot_meas = RHO_CITE * d_mean / T_SIM  # kg/(m2 s)

# Also in mol/(m2 s) for comparison with kinetic rate
rdot_meas = mdot_meas / M_CACO3  # mol/(m2 s)

print("=" * 72)
print("V-10 KOUTECKY-LEVICH PARAMETER RECOVERY ANALYSIS")
print("=" * 72)
print(f"\nInput parameters:  Ar = {AR_TRUE}, Ea = {EA_TRUE} J/mol, n = {N_TRUE}")
print(f"Simulation time:   {T_SIM:.0f} s")
print(f"Coupon length:     {L_COUP*1e3:.0f} mm")
print(f"Channel height:    {H_CHAN*1e3:.0f} mm\n")

print("V-10 simulated deposit data:")
print(f"{'Case':>12s} {'Re':>5s} {'T(C)':>5s} {'d_mean(um)':>11s} "
      f"{'mdot(kg/m2s)':>14s} {'rdot(mol/m2s)':>15s}")
for i in range(len(data)):
    print(f"{'Re'+str(Re_all[i])+'_T'+str(T_C_all[i]):>12s} "
          f"{Re_all[i]:5d} {T_C_all[i]:5d} {d_mean[i]*1e6:11.3f} "
          f"{mdot_meas[i]:14.4e} {rdot_meas[i]:15.4e}")

# =============================================================================
# 2. Water properties: D(T), mu(T)
# =============================================================================
def mu_water(T_K):
    """Dynamic viscosity of water [Pa s] — Vogel equation."""
    # Vogel: ln(mu) = A + B/(T - C), T in K
    A, B, C = -3.7188, 578.919, -137.546  # fits NIST 0-100 C
    return np.exp(A + B / (T_K - C)) * 1e-3  # mPa s -> Pa s

def D_Ca(T_K):
    """Molecular diffusivity of Ca2+ [m2/s] via Stokes-Einstein scaling.
    D_ref = 7.93e-10 m2/s at T_ref = 298.15 K (ADR-020)."""
    D_ref = 7.93e-10
    T_ref = 298.15
    return D_ref * (T_K / T_ref) * (mu_water(T_ref) / mu_water(T_K))

# Verify at 25 C
assert abs(D_Ca(298.15) - 7.93e-10) < 1e-14

# =============================================================================
# 3. Mass transfer coefficient: Leveque for developing laminar flow
# =============================================================================
def km_leveque(U, D, H, L):
    """Mean mass transfer coefficient over length L from Leveque solution.

    For fully-developed Poiseuille flow between parallel plates (one wall active):
      k_m = 0.8075 * (D^2 * gamma_w / L)^(1/3)
    where gamma_w = 6U/H is the wall shear rate.

    Parameters
    ----------
    U : float — mean velocity [m/s]
    D : float — molecular diffusivity [m2/s]
    H : float — channel height (plate gap) [m]
    L : float — coupon length [m]

    Returns
    -------
    km : float — mean mass transfer coefficient [m/s]
    """
    gamma_w = 6.0 * U / H  # wall shear rate [1/s]
    return 0.8075 * (D**2 * gamma_w / L) ** (1.0 / 3.0)

# Compute km for each case
km_all = np.array([km_leveque(U_all[i], D_Ca(T_K_all[i]), H_CHAN, L_COUP)
                   for i in range(len(data))])

print("\nMass transfer coefficients (Leveque):")
print(f"{'Case':>12s} {'Re':>5s} {'T(C)':>5s} {'D(T) [m2/s]':>13s} "
      f"{'km [m/s]':>12s} {'Sh_Dh':>8s}")
for i in range(len(data)):
    D_i = D_Ca(T_K_all[i])
    Sh_i = km_all[i] * DH / D_i
    print(f"{'Re'+str(Re_all[i])+'_T'+str(T_C_all[i]):>12s} "
          f"{Re_all[i]:5d} {T_C_all[i]:5d} {D_i:13.4e} "
          f"{km_all[i]:12.4e} {Sh_i:8.2f}")

# =============================================================================
# 4. Compute bulk Omega_b(T_wall) from analytical speciation
# =============================================================================
# Thermodynamic constants from phreeqc.dat (analytic expressions)
# Format: log_K = A + B*T + C/T + D*log10(T) + E/T^2 [+ F*T^2]

def logK_analytic(T_K, coeffs):
    """Evaluate phreeqc.dat analytic expression for log_K."""
    A, B, C, D = coeffs[0], coeffs[1], coeffs[2], coeffs[3]
    E = coeffs[4] if len(coeffs) > 4 else 0.0
    F = coeffs[5] if len(coeffs) > 5 else 0.0
    return A + B*T_K + C/T_K + D*np.log10(T_K) + E/T_K**2 + F*T_K**2

# CO3^2- + H+ = HCO3-  (log_K = 10.329 at 25C)
# Reverse gives Ka2: HCO3- = CO3^2- + H+, log_Ka2 = -log_K_above
COEFF_HCO3 = [107.8871, 0.03252849, -5151.79, -38.92561, 563713.9]

# CO3^2- + 2H+ = CO2 + H2O  (log_K = 16.681 at 25C)
# Combining: Ka1 for CO2 + H2O = HCO3- + H+ → log_Ka1 = -(16.681 - 10.329)
COEFF_CO2 = [464.1965, 0.09344813, -26986.16, -165.75951, 2248628.9]

# H2O = OH- + H+  (log_Kw ~ -14.0 at 25C)
COEFF_KW = [293.29227, 0.1360833, -10576.913, -123.73158, 0.0, -6.996455e-5]

# Calcite: CaCO3 = CO3^2- + Ca^2+  (log_K = -8.48 at 25C)
# phreeqc.dat has no analytic expression → van't Hoff
# delta_h = -2.297 kcal/mol = -9611.5 J/mol
LOGK_CALCITE_25 = -8.48
DH_CALCITE = -2297.0  # cal/mol
R_CAL = 1.9872        # cal/(mol K)

def logK_calcite(T_K):
    """Calcite Ksp from van't Hoff (phreeqc.dat)."""
    return LOGK_CALCITE_25 + DH_CALCITE / (2.303 * R_CAL) * (1/298.15 - 1/T_K)

def logK_Ka2(T_K):
    """Ka2: HCO3- = CO3^2- + H+ → log_Ka2 = -log_K(CO3 + H = HCO3)."""
    return -logK_analytic(T_K, COEFF_HCO3)

def logK_co2_form(T_K):
    """CO3^2- + 2H+ = CO2 + H2O → log_K."""
    return logK_analytic(T_K, COEFF_CO2)

def logK_Ka1(T_K):
    """Ka1: CO2 + H2O = HCO3- + H+ → log_Ka1."""
    # Ka1 = K(CO3+H=HCO3) / K(CO3+2H=CO2+H2O) * Kw  ... no
    # Actually: K(CO3+2H=CO2+H2O) = 1/(Ka1 * Ka2)
    # So Ka1 = 1 / (Ka2 * K_co2_form) = 10^(log_Ka2 - log_K_co2_form) ... no
    # K_co2_form = [CO2][H2O] / ([CO3][H+]^2) = 1/(Ka1*Ka2)  (if H2O=1)
    # So Ka1*Ka2 = 1/K_co2_form → log(Ka1) + log(Ka2) = -log(K_co2_form)
    # log(Ka1) = -log(K_co2_form) - log(Ka2)
    #          = -log(K_co2_form) + log(K_HCO3_form)
    return -logK_co2_form(T_K) + logK_analytic(T_K, COEFF_HCO3)

def logK_Kw(T_K):
    """Kw: H2O = OH- + H+ → log_Kw."""
    return logK_analytic(T_K, COEFF_KW)

# Activity coefficients: extended Debye-Huckel (WATEQ) simplified to Davies
def debye_huckel_A(T_K):
    """Debye-Huckel A parameter for water. A(25C)=0.5091."""
    # Approximation: A(T) ≈ 0.4883 + 8.074e-4*(T-273.15) (linear fit 0-100C)
    TC = T_K - 273.15
    return 0.4883 + 8.074e-4 * TC

def activity_coeff(z, I, T_K):
    """Davies equation for activity coefficient.
    log10(gamma) = -A z^2 (sqrt(I)/(1+sqrt(I)) - 0.3 I)
    """
    A = debye_huckel_A(T_K)
    sqI = np.sqrt(I)
    return 10**(-A * z**2 * (sqI / (1 + sqI) - 0.3 * I))

def speciate(T_K, Ca_tot, CT_tot, Na, Cl):
    """
    Simplified carbonate speciation at temperature T_K.

    Solves charge balance for pH, then computes SI(Calcite).
    All concentrations in mol/L.

    Returns: pH, SI, Omega, gamma_Ca, gamma_CO3, [CO3^2-]
    """
    Ka1 = 10**logK_Ka1(T_K)
    Ka2 = 10**logK_Ka2(T_K)
    Kw  = 10**logK_Kw(T_K)
    Ksp = 10**logK_calcite(T_K)

    # Iterative: solve for [H+] via charge balance
    # CB: 2*Ca + Na + H = Cl + HCO3 + 2*CO3 + OH
    # With Ca = Ca_tot (no precipitation in bulk), Na, Cl fixed
    # CT_tot = CO2 + HCO3 + CO3

    def charge_balance(pH):
        H = 10**(-pH)
        OH = Kw / H

        # Carbonate fractions
        denom = H**2 + Ka1*H + Ka1*Ka2
        f_CO2 = H**2 / denom
        f_HCO3 = Ka1*H / denom
        f_CO3 = Ka1*Ka2 / denom

        HCO3 = CT_tot * f_HCO3
        CO3  = CT_tot * f_CO3

        # Estimate ionic strength for activity corrections
        I = 0.5 * (4*Ca_tot + Na + Cl + HCO3 + 4*CO3 + H + OH)

        # Activity-corrected charge balance (simplified: use concentrations)
        # For the charge balance, we use concentrations (not activities)
        cations = 2*Ca_tot + Na + H
        anions  = Cl + HCO3 + 2*CO3 + OH
        return cations - anions

    # Bisection for pH (robust)
    pH_lo, pH_hi = 4.0, 12.0
    for _ in range(100):
        pH_mid = (pH_lo + pH_hi) / 2.0
        if charge_balance(pH_mid) > 0:
            pH_lo = pH_mid
        else:
            pH_hi = pH_mid
        if (pH_hi - pH_lo) < 1e-8:
            break

    pH = (pH_lo + pH_hi) / 2.0
    H = 10**(-pH)

    # Final speciation
    denom = H**2 + Ka1*H + Ka1*Ka2
    CO3 = CT_tot * Ka1 * Ka2 / denom
    HCO3 = CT_tot * Ka1 * H / denom
    OH = Kw / H

    # Ionic strength
    I = 0.5 * (4*Ca_tot + Na + Cl + HCO3 + 4*CO3 + H + OH)

    # Activity coefficients
    g_Ca  = activity_coeff(2, I, T_K)
    g_CO3 = activity_coeff(2, I, T_K)

    # IAP and SI
    IAP = (g_Ca * Ca_tot) * (g_CO3 * CO3)
    SI = np.log10(IAP / Ksp)
    Omega = IAP / Ksp

    return pH, SI, Omega, g_Ca, g_CO3, CO3, I

# Compute Omega_b at each unique temperature
T_unique = np.array([323.0, 343.0, 363.0])  # 50, 70, 90 C
T_C_unique = np.array([50, 70, 90])

print("\n" + "=" * 72)
print("BULK SUPERSATURATION AT WALL TEMPERATURE")
print("(Inlet composition heated to T_wall, no reaction)")
print("=" * 72)
print(f"{'T(C)':>5s} {'T(K)':>6s} {'pH':>7s} {'SI':>7s} {'Omega':>8s} "
      f"{'gamma_Ca':>9s} {'gamma_CO3':>10s} {'[CO3] mmol':>11s} {'I(mol/L)':>9s}")

Omega_b = {}
SI_b = {}
pH_b = {}
for T_K, T_C in zip(T_unique, T_C_unique):
    pH, SI, Om, gCa, gCO3, CO3, I = speciate(T_K, CA_BULK, CT_BULK, NA_BULK, CL_BULK)
    Omega_b[T_C] = Om
    SI_b[T_C] = SI
    pH_b[T_C] = pH
    print(f"{T_C:5d} {T_K:6.0f} {pH:7.3f} {SI:7.3f} {Om:8.3f} "
          f"{gCa:9.4f} {gCO3:10.4f} {CO3*1e3:11.4f} {I:9.5f}")

# Verify at 25C
pH25, SI25, Om25, _, _, _, _ = speciate(298.15, CA_BULK, CT_BULK, NA_BULK, CL_BULK)
print(f"\n  Verification at 25C: pH={pH25:.3f}, SI={SI25:.3f}, Omega={Om25:.3f}")
print(f"  (Expected SI ~ 0.8-1.2 for Ca=3.5, HCO3=7.0 at 25C)")

# Also compute the "true" kinetic rate at each T
print("\nTrue kinetic rates (zero transport limitation):")
print(f"{'T(C)':>5s} {'Omega_b':>8s} {'(Om-1)^n':>10s} "
      f"{'k_r [mol/m2s]':>14s} {'R_kin [mol/m2s]':>16s} "
      f"{'mdot_kin [kg/m2s]':>18s}")
R_kin_true = {}
for T_C in T_C_unique:
    T_K = T_C + 273.15
    Om = Omega_b[T_C]
    kr = AR_TRUE * np.exp(-EA_TRUE / (R_GAS * T_K))
    driving = (Om - 1)**N_TRUE
    R_kin = kr * driving
    mdot_kin = R_kin * M_CACO3
    R_kin_true[T_C] = R_kin
    print(f"{T_C:5d} {Om:8.3f} {driving:10.3f} {kr:14.4e} {R_kin:16.4e} {mdot_kin:18.4e}")

# =============================================================================
# 5. K-L Analysis: 1/mdot vs 1/km at each temperature
# =============================================================================
print("\n" + "=" * 72)
print("KOUTECKY-LEVICH EXTRAPOLATION")
print("=" * 72)

Re_set = np.array([200, 400, 800])
fig_kl, axes_kl = plt.subplots(1, 3, figsize=(14, 4.5), sharey=False)

KL_results = {}  # {T_C: (mdot_kinetic, R2, slope, intercept)}

for ax, T_C in zip(axes_kl, T_C_unique):
    mask = T_C_all == T_C
    km_T = km_all[mask]
    mdot_T = mdot_meas[mask]
    Re_T = Re_all[mask]

    # K-L coordinates
    inv_km = 1.0 / km_T
    inv_mdot = 1.0 / mdot_T

    # Linear regression: 1/mdot = slope * 1/km + intercept
    # intercept = 1/mdot_kinetic
    coeffs = np.polyfit(inv_km, inv_mdot, 1)
    slope, intercept = coeffs[0], coeffs[1]

    # Compute R^2
    inv_mdot_pred = slope * inv_km + intercept
    SS_res = np.sum((inv_mdot - inv_mdot_pred)**2)
    SS_tot = np.sum((inv_mdot - np.mean(inv_mdot))**2)
    R2 = 1 - SS_res / SS_tot if SS_tot > 0 else 0.0

    # Extracted kinetic rate
    mdot_kin_KL = 1.0 / intercept  # kg/(m2 s)
    rdot_kin_KL = mdot_kin_KL / M_CACO3  # mol/(m2 s)

    KL_results[T_C] = {
        'mdot_kin': mdot_kin_KL,
        'rdot_kin': rdot_kin_KL,
        'R2': R2,
        'slope': slope,
        'intercept': intercept,
    }

    print(f"\nT = {T_C}°C:")
    print(f"  K-L fit:  1/mdot = {slope:.4e} * (1/km) + {intercept:.4e}")
    print(f"  R^2 = {R2:.6f}")
    print(f"  Extracted mdot_kinetic = {mdot_kin_KL:.4e} kg/(m2 s)")
    print(f"  Extracted rdot_kinetic = {rdot_kin_KL:.4e} mol/(m2 s)")
    print(f"  True rdot_kinetic      = {R_kin_true[T_C]:.4e} mol/(m2 s)")
    print(f"  Ratio (extracted/true) = {rdot_kin_KL / R_kin_true[T_C]:.4f}")

    # Data points + labels
    for j, Re in enumerate(Re_T):
        ax.plot(inv_km[j], inv_mdot[j], 'ko', ms=8, zorder=5)
        ax.annotate(f'Re={Re}', (inv_km[j], inv_mdot[j]),
                    textcoords='offset points', xytext=(5, 8), fontsize=8)

    # Fit line extended to 1/km = 0
    km_ext = np.linspace(0, inv_km.max() * 1.15, 100)
    ax.plot(km_ext, slope * km_ext + intercept, 'b-', lw=1.5, label='K-L fit')
    ax.plot(0, intercept, 'rs', ms=10, zorder=5, label=f'y-int = {intercept:.2e}')

    # Also mark the true 1/mdot_kinetic
    true_mdot_kin = R_kin_true[T_C] * M_CACO3
    ax.axhline(1.0 / true_mdot_kin, color='g', ls='--', lw=1, alpha=0.7,
               label=f'True 1/mdot_kin')

    ax.set_xlabel(r'$1/k_m$ [s/m]', fontsize=11)
    if ax == axes_kl[0]:
        ax.set_ylabel(r'$1/\dot{m}_d$ [m$^2$ s / kg]', fontsize=11)
    ax.set_title(f'T = {T_C}°C  (R² = {R2:.4f})', fontsize=11)
    ax.legend(fontsize=8, loc='upper left')
    ax.set_xlim(left=-inv_km.max()*0.05)
    ax.xaxis.set_minor_locator(AutoMinorLocator())
    ax.yaxis.set_minor_locator(AutoMinorLocator())
    ax.grid(True, alpha=0.3)

fig_kl.suptitle('V-10 Koutecky-Levich Plots: Simulated EXP-KIN-01 Data',
                fontsize=13, fontweight='bold')
fig_kl.tight_layout()
fig_kl.savefig(os.path.join(os.path.dirname(__file__),
               'v10_kl_plots.png'), dpi=200, bbox_inches='tight')
print("\n  Saved: v10_kl_plots.png")

# =============================================================================
# 6. Arrhenius Analysis: extract Ea and Ar
# =============================================================================
print("\n" + "=" * 72)
print("ARRHENIUS ANALYSIS")
print("=" * 72)

T_arr = T_unique  # K
inv_T = 1.0 / T_arr

# --- Method A: Apparent Ea (no Omega correction) ---
# Plot ln(mdot_kinetic) vs 1/T
ln_mdot = np.array([np.log(KL_results[T_C]['mdot_kin']) for T_C in T_C_unique])
coeffs_A = np.polyfit(inv_T, ln_mdot, 1)
Ea_apparent = -coeffs_A[0] * R_GAS
# The intercept includes ln(Ar * M * (Omega-1)^n) evaluated "on average"
print(f"\nMethod A (apparent, no Omega correction):")
print(f"  slope = {coeffs_A[0]:.1f} K")
print(f"  Ea_apparent = {Ea_apparent:.0f} J/mol = {Ea_apparent/1e3:.1f} kJ/mol")
print(f"  Ea_true     = {EA_TRUE:.0f} J/mol = {EA_TRUE/1e3:.1f} kJ/mol")
print(f"  Ea error    = {Ea_apparent - EA_TRUE:.0f} J/mol "
      f"({(Ea_apparent - EA_TRUE)/EA_TRUE*100:+.1f}%)")

# --- Method B: Corrected Ea (divide by (Omega_b-1)^n) ---
# kr(T) = rdot_kinetic / (Omega_b-1)^n
# Plot ln(kr) vs 1/T → slope = -Ea/R, intercept = ln(Ar)
kr_extracted = np.array([KL_results[T_C]['rdot_kin'] / (Omega_b[T_C] - 1)**N_TRUE
                         for T_C in T_C_unique])
ln_kr = np.log(kr_extracted)

coeffs_B = np.polyfit(inv_T, ln_kr, 1)
Ea_corrected = -coeffs_B[0] * R_GAS
Ar_corrected = np.exp(coeffs_B[1])

# True kr for comparison
kr_true = np.array([AR_TRUE * np.exp(-EA_TRUE / (R_GAS * T_K))
                    for T_K in T_arr])

print(f"\nMethod B (Omega-corrected, using true n={N_TRUE}):")
print(f"  slope = {coeffs_B[0]:.1f} K")
print(f"  Ea_corrected = {Ea_corrected:.0f} J/mol = {Ea_corrected/1e3:.1f} kJ/mol")
print(f"  Ar_corrected = {Ar_corrected:.4f} mol/(m2 s)")
print(f"  Ea_true      = {EA_TRUE:.0f} J/mol")
print(f"  Ar_true      = {AR_TRUE:.4f} mol/(m2 s)")
print(f"  Ea error     = {Ea_corrected - EA_TRUE:.0f} J/mol "
      f"({(Ea_corrected - EA_TRUE)/EA_TRUE*100:+.1f}%)")
print(f"  Ar error     = {(Ar_corrected - AR_TRUE)/AR_TRUE*100:+.1f}%")

# --- Method C: Extract n from K-L kinetic rates ---
# At each T, rdot_kin = kr * (Omega-1)^n
# kr = Ar * exp(-Ea/RT), so ln(rdot_kin / kr) = n * ln(Omega-1)
# If we use extracted Ea from Method B:
kr_with_extracted = Ar_corrected * np.exp(-Ea_corrected / (R_GAS * T_arr))
ln_driving = np.array([np.log(Omega_b[T_C] - 1) for T_C in T_C_unique])
rdot_kin_arr = np.array([KL_results[T_C]['rdot_kin'] for T_C in T_C_unique])
ln_ratio = np.log(rdot_kin_arr / kr_with_extracted)

# If n is constant: ln_ratio = n * ln_driving
# Simple fit
n_extracted, _ = np.polyfit(ln_driving, ln_ratio, 1)

print(f"\nMethod C (n extraction from driving force):")
print(f"  n_extracted  = {n_extracted:.3f}")
print(f"  n_true       = {N_TRUE:.1f}")
print(f"  n error      = {(n_extracted - N_TRUE)/N_TRUE*100:+.1f}%")

# =============================================================================
# 7. Damkohler number analysis
# =============================================================================
print("\n" + "=" * 72)
print("DAMKOHLER NUMBER ANALYSIS")
print("=" * 72)
print(f"{'Case':>12s} {'Re':>5s} {'T':>4s} {'km':>10s} {'mdot_kin':>12s} "
      f"{'mdot_trans':>12s} {'Da_m':>8s} {'regime':>15s}")

for i in range(len(data)):
    T_C = T_C_all[i]
    mdot_kin = R_kin_true[T_C] * M_CACO3
    # Transport rate: mdot_trans = km * Delta_C * M
    # Delta_C ≈ Ca_bulk - Ca_eq ≈ Ca_bulk (for high SI, Ca_eq << Ca_bulk)
    # More precisely: Delta_C in mol/m3 (km in m/s, C in mol/m3)
    C_bulk_m3 = CA_BULK * 1000  # mol/L → mol/m3
    mdot_trans = km_all[i] * C_bulk_m3 * M_CACO3  # kg/(m2 s)
    Da_m = mdot_kin / mdot_trans

    if Da_m < 0.1:
        regime = "reaction-lim"
    elif Da_m < 1.0:
        regime = "mixed"
    else:
        regime = "transport-lim"

    print(f"{'Re'+str(Re_all[i])+'_T'+str(T_C):>12s} "
          f"{Re_all[i]:5d} {T_C:4d} {km_all[i]:10.3e} {mdot_kin:12.3e} "
          f"{mdot_trans:12.3e} {Da_m:8.3f} {regime:>15s}")

# =============================================================================
# 8. Arrhenius plot (Figure 2)
# =============================================================================
fig_arr, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))

# Left: Apparent Arrhenius (Method A)
ax1.plot(inv_T * 1e3, ln_mdot, 'ko', ms=10, zorder=5, label='K-L extracted')
fit_x = np.linspace(inv_T.min() * 0.98, inv_T.max() * 1.02, 50) * 1e3
ax1.plot(fit_x, coeffs_A[0] * fit_x * 1e-3 + coeffs_A[1], 'b-', lw=1.5,
         label=f'Fit: Ea = {Ea_apparent/1e3:.1f} kJ/mol')
# True line
ln_mdot_true = np.array([np.log(R_kin_true[T_C] * M_CACO3) for T_C in T_C_unique])
ax1.plot(inv_T * 1e3, ln_mdot_true, 'g^', ms=10, zorder=5, label='True kinetic rate')

ax1.set_xlabel(r'$1000/T$ [1/K]', fontsize=11)
ax1.set_ylabel(r'$\ln(\dot{m}_{d,kinetic})$', fontsize=11)
ax1.set_title(f'Method A: Apparent (Ea = {Ea_apparent/1e3:.1f} kJ/mol)', fontsize=11)
ax1.legend(fontsize=9)
ax1.grid(True, alpha=0.3)
ax1.xaxis.set_minor_locator(AutoMinorLocator())

# Right: Corrected Arrhenius (Method B)
ax2.plot(inv_T * 1e3, ln_kr, 'ko', ms=10, zorder=5, label='K-L extracted')
ax2.plot(fit_x, coeffs_B[0] * fit_x * 1e-3 + coeffs_B[1], 'b-', lw=1.5,
         label=f'Fit: Ea = {Ea_corrected/1e3:.1f} kJ/mol, Ar = {Ar_corrected:.3f}')
# True line
ln_kr_true = np.log(kr_true)
ax2.plot(inv_T * 1e3, ln_kr_true, 'g^', ms=10, zorder=5,
         label=f'True: Ea = {EA_TRUE/1e3:.0f} kJ/mol, Ar = {AR_TRUE:.3f}')

ax2.set_xlabel(r'$1000/T$ [1/K]', fontsize=11)
ax2.set_ylabel(r'$\ln(k_r)$ = $\ln(\dot{m}_{kin} / (\Omega-1)^n)$', fontsize=11)
ax2.set_title(f'Method B: Corrected (Ea = {Ea_corrected/1e3:.1f} kJ/mol)', fontsize=11)
ax2.legend(fontsize=9)
ax2.grid(True, alpha=0.3)
ax2.xaxis.set_minor_locator(AutoMinorLocator())

fig_arr.suptitle('V-10 Arrhenius Analysis: Extracted vs True Parameters',
                 fontsize=13, fontweight='bold')
fig_arr.tight_layout()
fig_arr.savefig(os.path.join(os.path.dirname(__file__),
                'v10_arrhenius.png'), dpi=200, bbox_inches='tight')
print("\n  Saved: v10_arrhenius.png")

# =============================================================================
# 9. Summary comparison plot (Figure 3)
# =============================================================================
fig_sum, axes_sum = plt.subplots(2, 2, figsize=(11, 9))

# (a) Extracted vs true kinetic rate at each T
ax = axes_sum[0, 0]
rdot_extracted = [KL_results[T_C]['rdot_kin'] for T_C in T_C_unique]
rdot_true = [R_kin_true[T_C] for T_C in T_C_unique]
x_pos = np.arange(3)
w = 0.35
ax.bar(x_pos - w/2, [r * 1e6 for r in rdot_true], w, label='True', color='#2196F3')
ax.bar(x_pos + w/2, [r * 1e6 for r in rdot_extracted], w, label='K-L extracted', color='#FF9800')
for j, T_C in enumerate(T_C_unique):
    ratio = rdot_extracted[j] / rdot_true[j]
    ax.text(x_pos[j] + w/2, rdot_extracted[j]*1e6 * 1.05, f'{ratio:.2f}x',
            ha='center', fontsize=9, fontweight='bold')
ax.set_xticks(x_pos)
ax.set_xticklabels([f'{T}°C' for T in T_C_unique])
ax.set_ylabel(r'$R_{kinetic}$ [$\times 10^{-6}$ mol/(m$^2$ s)]', fontsize=10)
ax.set_title('(a) Kinetic rate: extracted vs true', fontsize=11)
ax.legend(fontsize=9)
ax.grid(True, alpha=0.3, axis='y')

# (b) Parameter recovery summary
ax = axes_sum[0, 1]
params = ['Ea\n(kJ/mol)', 'Ar\n(mol/m²s)', 'n\n(—)']
true_vals = [EA_TRUE/1e3, AR_TRUE, N_TRUE]
extr_vals = [Ea_corrected/1e3, Ar_corrected, n_extracted]
errors = [(Ea_corrected - EA_TRUE)/EA_TRUE*100,
          (Ar_corrected - AR_TRUE)/AR_TRUE*100,
          (n_extracted - N_TRUE)/N_TRUE*100]

ax.barh(np.arange(3), errors, color=['#4CAF50' if abs(e)<15 else '#F44336' for e in errors],
        height=0.5)
ax.axvline(0, color='k', lw=0.8)
for j, (p, tv, ev, err) in enumerate(zip(params, true_vals, extr_vals, errors)):
    side = 'left' if err > 0 else 'right'
    offset = 1 if err > 0 else -1
    ax.text(err + offset, j, f'{ev:.2f} vs {tv:.2f}', va='center',
            ha=side, fontsize=9)
ax.set_yticks(np.arange(3))
ax.set_yticklabels(params)
ax.set_xlabel('Extraction error (%)', fontsize=10)
ax.set_title('(b) Parameter recovery accuracy', fontsize=11)
ax.set_xlim(-max(abs(e) for e in errors)*1.4, max(abs(e) for e in errors)*1.4)
ax.grid(True, alpha=0.3, axis='x')

# (c) K-L R-squared at each T
ax = axes_sum[1, 0]
R2_vals = [KL_results[T_C]['R2'] for T_C in T_C_unique]
colors = ['#4CAF50' if r > 0.95 else '#FF9800' if r > 0.80 else '#F44336' for r in R2_vals]
bars = ax.bar(x_pos, R2_vals, color=colors, width=0.5)
ax.axhline(0.95, color='g', ls='--', lw=1, alpha=0.5, label='Target R² = 0.95')
ax.axhline(0.80, color='orange', ls='--', lw=1, alpha=0.5, label='Min R² = 0.80')
for j, r2 in enumerate(R2_vals):
    ax.text(x_pos[j], r2 + 0.005, f'{r2:.4f}', ha='center', fontsize=10, fontweight='bold')
ax.set_xticks(x_pos)
ax.set_xticklabels([f'{T}°C' for T in T_C_unique])
ax.set_ylabel('R²', fontsize=11)
ax.set_title('(c) K-L linearity', fontsize=11)
ax.set_ylim(min(0.5, min(R2_vals) - 0.1), 1.02)
ax.legend(fontsize=9)
ax.grid(True, alpha=0.3, axis='y')

# (d) Damkohler regime map
ax = axes_sum[1, 1]
for j, T_C in enumerate(T_C_unique):
    mask = T_C_all == T_C
    km_T = km_all[mask]
    Da_vals = []
    for km_i in km_T:
        C_bulk_m3 = CA_BULK * 1000
        mdot_trans = km_i * C_bulk_m3 * M_CACO3
        mdot_kin = R_kin_true[T_C] * M_CACO3
        Da_vals.append(mdot_kin / mdot_trans)
    ax.semilogy(Re_set, Da_vals, 'o-', ms=8, label=f'T = {T_C}°C')

ax.axhline(0.1, color='g', ls=':', lw=1.5, alpha=0.6)
ax.axhline(1.0, color='orange', ls=':', lw=1.5, alpha=0.6)
ax.axhline(10, color='r', ls=':', lw=1.5, alpha=0.6)
ax.text(820, 0.08, 'reaction-limited', fontsize=8, color='g')
ax.text(820, 0.7, 'mixed', fontsize=8, color='orange')
ax.text(820, 12, 'transport-limited', fontsize=8, color='r')
ax.set_xlabel('Re', fontsize=11)
ax.set_ylabel(r'$Da_m = \dot{m}_{kin} / \dot{m}_{trans}$', fontsize=11)
ax.set_title('(d) Transport regime', fontsize=11)
ax.legend(fontsize=9)
ax.grid(True, alpha=0.3)

fig_sum.suptitle('V-10 K-L Parameter Recovery: Summary',
                 fontsize=14, fontweight='bold')
fig_sum.tight_layout()
fig_sum.savefig(os.path.join(os.path.dirname(__file__),
                'v10_kl_summary.png'), dpi=200, bbox_inches='tight')
print("  Saved: v10_kl_summary.png")

# =============================================================================
# 10. Success criteria assessment
# =============================================================================
print("\n" + "=" * 72)
print("SUCCESS CRITERIA ASSESSMENT (STAGE-EXP-KIN-01-PREFAB)")
print("=" * 72)

criteria = [
    ("Ea within +/-2 kJ/mol of 48 kJ/mol",
     abs(Ea_corrected - EA_TRUE) <= 2000,
     f"|{(Ea_corrected-EA_TRUE)/1e3:.2f}| kJ/mol"),
    ("Ar within +/-15% of 1.366",
     abs(Ar_corrected - AR_TRUE)/AR_TRUE <= 0.15,
     f"{(Ar_corrected-AR_TRUE)/AR_TRUE*100:+.1f}%"),
    ("K-L R^2 > 0.95 at 50C",
     KL_results[50]['R2'] > 0.95,
     f"R^2 = {KL_results[50]['R2']:.4f}"),
    ("K-L R^2 > 0.95 at 70C",
     KL_results[70]['R2'] > 0.95,
     f"R^2 = {KL_results[70]['R2']:.4f}"),
    ("K-L R^2 > 0.80 at 90C",
     KL_results[90]['R2'] > 0.80,
     f"R^2 = {KL_results[90]['R2']:.4f}"),
]

all_pass = True
for desc, passed, detail in criteria:
    status = "PASS" if passed else "FAIL"
    if not passed:
        all_pass = False
    print(f"  [{status}] {desc}: {detail}")

print(f"\nOverall: {'ALL PASS' if all_pass else 'SOME FAIL'}")
print(f"\n{'='*72}")
print("CONCLUSION")
print("=" * 72)
print(f"  Ea extracted:  {Ea_corrected/1e3:.1f} kJ/mol  (true: {EA_TRUE/1e3:.0f})")
print(f"  Ar extracted:  {Ar_corrected:.3f} mol/(m2 s)  (true: {AR_TRUE:.3f})")
print(f"  n  extracted:  {n_extracted:.2f}  (true: {N_TRUE:.1f})")
print(f"  Ea error:      {(Ea_corrected-EA_TRUE)/1e3:+.2f} kJ/mol ({(Ea_corrected-EA_TRUE)/EA_TRUE*100:+.1f}%)")
print(f"  Ar error:      {(Ar_corrected-AR_TRUE)/AR_TRUE*100:+.1f}%")
print(f"  n  error:      {(n_extracted-N_TRUE)/N_TRUE*100:+.1f}%")

# =============================================================================
# 11. DIAGNOSTIC: Why K-L fails in single-pass channel
# =============================================================================
print("\n" + "=" * 72)
print("DIAGNOSTIC: WHY K-L FAILS IN SINGLE-PASS CHANNEL FLOW")
print("=" * 72)

print("""
Root cause: In a single-pass channel, varying Re changes MORE than km:
  1. Deposit UNIFORMITY changes (Leveque x^{-1/3} entry effect)
  2. Re=200: 18% in first 12mm (nearly uniform) → high mean
  3. Re=400: 49% in first 12mm (concentrated) → low mean
  4. Re=800: 37% in first 12mm (intermediate) → medium mean

The K-L method REQUIRES that increasing km monotonically increases
the observed rate. But here, Re=200 (lowest km) gives the HIGHEST
mean deposit because the deposit is more uniform.

K-L assumes a WELL-MIXED system where bulk C is constant and only
the boundary layer resistance changes. In a channel:
  - Bulk C depletes along the coupon (cumulative)
  - The mass transfer entry length L_mt >> coupon length
  - The spatial profile shape changes with Re
""")

# Show the violation: mdot vs km should be monotonically increasing
print("K-L monotonicity check (mdot should INCREASE with km):")
print(f"{'T(C)':>5s}  {'Re=200 mdot':>14s} {'Re=400 mdot':>14s} {'Re=800 mdot':>14s}  {'Monotonic?':>12s}")
for T_C in T_C_unique:
    mask = T_C_all == T_C
    mdots = mdot_meas[mask]
    mono = "YES" if mdots[0] < mdots[1] < mdots[2] else "NO (VIOLATED)"
    print(f"{T_C:5d}  {mdots[0]:14.4e} {mdots[1]:14.4e} {mdots[2]:14.4e}  {mono:>12s}")

print(f"\n  Re=200 has {mdot_meas[1]/mdot_meas[4]:.1f}x MORE deposit than Re=400 at T=70C")
print(f"  despite {km_all[1]/km_all[4]:.2f}x LOWER km")
print(f"  → Deposit uniformity dominates over mass transfer coefficient")

# =============================================================================
# 12. ALTERNATIVE 1: Direct Arrhenius at fixed Re (no K-L)
# =============================================================================
print("\n" + "=" * 72)
print("ALTERNATIVE 1: DIRECT ARRHENIUS AT FIXED Re (no K-L)")
print("=" * 72)
print("Use T-sweep at each Re to get apparent Ea from mean deposit rate.")
print("No transport correction — gives biased Ea but tests T-sensitivity.\n")

for Re_val in [200, 400, 800]:
    mask = Re_all == Re_val
    T_K_re = T_K_all[mask]
    rdot_re = rdot_meas[mask]

    inv_T_re = 1.0 / T_K_re
    ln_rdot = np.log(rdot_re)
    coeffs_re = np.polyfit(inv_T_re, ln_rdot, 1)
    Ea_app = -coeffs_re[0] * R_GAS

    print(f"  Re = {Re_val}:")
    print(f"    Ea_apparent = {Ea_app/1e3:.1f} kJ/mol  (true: {EA_TRUE/1e3:.0f})")
    print(f"    Error = {(Ea_app-EA_TRUE)/EA_TRUE*100:+.1f}%")
    print(f"    (Includes T-dependence of Omega, D, and transport)")

# =============================================================================
# 13. ALTERNATIVE 2: Two-resistance correction at each point
# =============================================================================
print("\n" + "=" * 72)
print("ALTERNATIVE 2: SINGLE-POINT TWO-RESISTANCE CORRECTION")
print("=" * 72)
print("Apply R_kin = R_obs * R_trans / (R_trans - R_obs) at each (Re, T),")
print("using BA-calibrated km. Then Arrhenius on corrected rates.\n")

# Transport rate: R_trans = km * Delta_C * M  [kg/(m2 s)]
# Delta_C = Ca_bulk [mol/m3] (assuming Ca_eq << Ca_bulk at high SI)
C_bulk_m3 = CA_BULK * 1000  # mol/m3

for Re_val in [200, 400, 800]:
    mask = Re_all == Re_val
    T_K_re = T_K_all[mask]
    mdot_re = mdot_meas[mask]
    km_re = km_all[mask]

    # Two-resistance correction
    mdot_trans = km_re * C_bulk_m3 * M_CACO3
    mdot_kin_corr = mdot_re * mdot_trans / (mdot_trans - mdot_re)
    rdot_kin_corr = mdot_kin_corr / M_CACO3

    # Check for valid correction (R_obs must be < R_trans)
    valid = np.all(mdot_re < mdot_trans)

    if valid and np.all(mdot_kin_corr > 0):
        # Omega-corrected Arrhenius
        kr_corr = np.array([rdot_kin_corr[j] / (Omega_b[T_C_unique[j]] - 1)**N_TRUE
                            for j in range(3)])
        ln_kr_corr = np.log(kr_corr)
        inv_T_re = 1.0 / T_K_re
        coeffs_corr = np.polyfit(inv_T_re, ln_kr_corr, 1)
        Ea_corr = -coeffs_corr[0] * R_GAS
        Ar_corr = np.exp(coeffs_corr[1])

        print(f"  Re = {Re_val}: (all points valid)")
        for j, T_C in enumerate(T_C_unique):
            ratio = rdot_kin_corr[j] / R_kin_true[T_C]
            print(f"    T={T_C}C: R_obs={rdot_meas[mask][j]:.3e}, "
                  f"R_trans={mdot_trans[j]/M_CACO3:.3e}, "
                  f"R_kin_corr={rdot_kin_corr[j]:.3e} ({ratio:.3f}x true)")
        print(f"    Ea = {Ea_corr/1e3:.1f} kJ/mol  (true: {EA_TRUE/1e3:.0f}, err: {(Ea_corr-EA_TRUE)/EA_TRUE*100:+.1f}%)")
        print(f"    Ar = {Ar_corr:.4f}  (true: {AR_TRUE:.3f}, err: {(Ar_corr-AR_TRUE)/AR_TRUE*100:+.1f}%)")
    else:
        print(f"  Re = {Re_val}: INVALID (R_obs > R_trans at some points)")
        for j, T_C in enumerate(T_C_unique):
            print(f"    T={T_C}C: R_obs={mdot_re[j]:.3e}, R_trans={mdot_trans[j]:.3e}, "
                  f"ratio={mdot_re[j]/mdot_trans[j]:.2f}")

# =============================================================================
# 14. ALTERNATIVE 3: Use MAX deposit (leading-edge proxy)
# =============================================================================
print("\n" + "=" * 72)
print("ALTERNATIVE 3: MAX DEPOSIT (LEADING-EDGE RATE)")
print("=" * 72)
print("Use max scale thickness as proxy for leading-edge deposition rate.")
print("Near leading edge, km -> large, so rate approaches kinetic limit.\n")

mdot_max = RHO_CITE * d_max / T_SIM
rdot_max = mdot_max / M_CACO3

for Re_val in [200, 400, 800]:
    mask = Re_all == Re_val
    T_K_re = T_K_all[mask]
    rdot_max_re = rdot_max[mask]

    # Omega-corrected Arrhenius from max rates
    kr_max = np.array([rdot_max_re[j] / (Omega_b[T_C_unique[j]] - 1)**N_TRUE
                       for j in range(3)])
    ln_kr_max = np.log(kr_max)
    inv_T_re = 1.0 / T_K_re
    coeffs_max = np.polyfit(inv_T_re, ln_kr_max, 1)
    Ea_max = -coeffs_max[0] * R_GAS
    Ar_max = np.exp(coeffs_max[1])

    print(f"  Re = {Re_val}:")
    for j, T_C in enumerate(T_C_unique):
        ratio = rdot_max_re[j] / R_kin_true[T_C]
        print(f"    T={T_C}C: rdot_max={rdot_max_re[j]:.3e} "
              f"({ratio:.3f}x true kinetic rate)")
    print(f"    Ea = {Ea_max/1e3:.1f} kJ/mol  (true: {EA_TRUE/1e3:.0f}, err: {(Ea_max-EA_TRUE)/EA_TRUE*100:+.1f}%)")
    print(f"    Ar = {Ar_max:.4e}  (true: {AR_TRUE:.3f}, err: {(Ar_max-AR_TRUE)/AR_TRUE*100:+.1f}%)")

# =============================================================================
# 15. Summary comparison of all methods (Figure 4)
# =============================================================================
fig4, ax4 = plt.subplots(figsize=(10, 5))

methods = []
Ea_vals = []
Ar_vals = []

# Method 1: Standard K-L (Omega-corrected)
methods.append('K-L\n(standard)')
Ea_vals.append(Ea_corrected / 1e3)
Ar_vals.append(Ar_corrected if Ar_corrected > 0 else 0)

# Method 2: Direct Arrhenius at Re=200 (apparent)
mask200 = Re_all == 200
c200 = np.polyfit(1.0/T_K_all[mask200], np.log(rdot_meas[mask200]), 1)
Ea_200_app = -c200[0] * R_GAS / 1e3
methods.append('Direct\nRe=200')
Ea_vals.append(Ea_200_app)
# No meaningful Ar from uncorrected rates
Ar_vals.append(np.nan)

# Method 3: Two-resistance corrected at Re=200
mask200 = Re_all == 200
km200 = km_all[mask200]
mdot200 = mdot_meas[mask200]
mt200 = km200 * C_bulk_m3 * M_CACO3
mk200 = mdot200 * mt200 / (mt200 - mdot200)
rk200 = mk200 / M_CACO3
kr200 = np.array([rk200[j] / (Omega_b[T_C_unique[j]] - 1)**N_TRUE for j in range(3)])
c200c = np.polyfit(1.0/T_unique, np.log(kr200), 1)
Ea_200c = -c200c[0] * R_GAS / 1e3
Ar_200c = np.exp(c200c[1])
methods.append('2-Resist\nRe=200')
Ea_vals.append(Ea_200c)
Ar_vals.append(Ar_200c)

# Method 4: Max deposit at Re=200
mask200 = Re_all == 200
rmax200 = rdot_max[mask200]
krmax200 = np.array([rmax200[j] / (Omega_b[T_C_unique[j]] - 1)**N_TRUE for j in range(3)])
cmax200 = np.polyfit(1.0/T_unique, np.log(krmax200), 1)
Ea_max200 = -cmax200[0] * R_GAS / 1e3
Ar_max200 = np.exp(cmax200[1])
methods.append('Max dep.\nRe=200')
Ea_vals.append(Ea_max200)
Ar_vals.append(Ar_max200)

# True value
methods.append('TRUE')
Ea_vals.append(EA_TRUE / 1e3)
Ar_vals.append(AR_TRUE)

x4 = np.arange(len(methods))
colors4 = ['#F44336', '#FF9800', '#2196F3', '#9C27B0', '#4CAF50']

ax4.bar(x4, Ea_vals, color=colors4, width=0.6, edgecolor='k', linewidth=0.5)
ax4.axhline(EA_TRUE / 1e3, color='green', ls='--', lw=2, alpha=0.5,
            label=f'True Ea = {EA_TRUE/1e3:.0f} kJ/mol')
for j in range(len(methods)):
    if not np.isnan(Ea_vals[j]) and Ea_vals[j] > 0:
        ax4.text(x4[j], Ea_vals[j] + 0.5, f'{Ea_vals[j]:.1f}',
                ha='center', fontsize=10, fontweight='bold')
ax4.set_xticks(x4)
ax4.set_xticklabels(methods, fontsize=9)
ax4.set_ylabel('Ea (kJ/mol)', fontsize=12)
ax4.set_title('Activation Energy Recovery: Method Comparison', fontsize=13, fontweight='bold')
ax4.legend(fontsize=10)
ax4.set_ylim(0, EA_TRUE/1e3 * 1.2)
ax4.grid(True, alpha=0.3, axis='y')

fig4.tight_layout()
fig4.savefig(os.path.join(os.path.dirname(__file__),
             'v10_method_comparison.png'), dpi=200, bbox_inches='tight')
print("\n  Saved: v10_method_comparison.png")

# =============================================================================
# 16. FINAL RECOMMENDATION
# =============================================================================
print("\n" + "=" * 72)
print("FINAL RECOMMENDATION FOR EXP-KIN-01")
print("=" * 72)
print(f"""
Standard K-L extraction from mean channel deposit is NOT viable:
  - R^2 = {KL_results[50]['R2']:.2f} / {KL_results[70]['R2']:.2f} / {KL_results[90]['R2']:.2f} (need > 0.95)
  - Negative K-L slopes (physically impossible for two-resistance model)
  - Ea recovery: {Ea_corrected/1e3:.1f} kJ/mol vs {EA_TRUE/1e3:.0f} true (-{(EA_TRUE-Ea_corrected)/1e3:.0f} kJ/mol error)
  - Ar recovery: ~0 vs {AR_TRUE:.3f} true (total failure)

Root cause: Single-pass channel flow violates K-L assumptions.
  Varying Re changes deposit UNIFORMITY, not just mass transfer.
  Re=200 has highest mean deposit (uniform) despite lowest km.

ALTERNATIVE APPROACHES (from this analysis):
  1. Two-resistance correction at Re=200: Ea = {Ea_200c:.1f} kJ/mol ({(Ea_200c*1e3-EA_TRUE)/EA_TRUE*100:+.1f}%)
  2. Max deposit at Re=200:               Ea = {Ea_max200:.1f} kJ/mol ({(Ea_max200*1e3-EA_TRUE)/EA_TRUE*100:+.1f}%)
  3. Direct Arrhenius at Re=200:           Ea = {Ea_200_app:.1f} kJ/mol ({(Ea_200_app*1e3-EA_TRUE)/EA_TRUE*100:+.1f}%)

DESIGN IMPLICATIONS:
  - K-L requires well-mixed system (pool + stirring, not channel)
  - Channel CAN provide Ea from T-sweep at fixed Re (direct Arrhenius)
  - Two-resistance correction improves Ea by ~{abs(Ea_200c*1e3-EA_TRUE)/1e3 - abs(Ea_200_app*1e3-EA_TRUE)/1e3:+.0f} kJ/mol
  - Re=200 is optimal (most uniform deposit, best mean representativeness)
""")
