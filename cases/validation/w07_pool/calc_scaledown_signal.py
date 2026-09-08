#!/usr/bin/env python3
"""Calculate deposit mass signal for various scale-down scenarios."""
import numpy as np

# ============================================================
# Known/estimated deposition rates from literature + W-07
# ============================================================
# From EXP-POOL-01-APPARATUS: ṁ_d at baseline 70°C ≈ 5e-6 kg/(m²·s)
# From W-07 simulation: growth rate ~0.89 µm/hr at max (stagnation, 70°C)
# Low-T estimate at 50°C: ~0.4 mg/(cm²·day) = 4.6e-8 kg/(m²·s)

# Arrhenius: rate ~ exp(-Ea/RT), Ea = 48 kJ/mol
Ea = 48000  # J/mol
R = 8.314

def rate_ratio(T1, T2):
    """Rate at T2 relative to T1 (K)."""
    return np.exp(-Ea/R * (1/T2 - 1/T1))

T_ref = 273.15 + 70  # reference
mdot_ref = 5e-6  # kg/(m²·s) at 70°C (from apparatus estimate)

rho_CaCO3 = 2710  # kg/m³
M_CaCO3 = 0.100  # kg/mol
balance_precision = 0.01e-6  # 0.01 mg in kg
SNR_min = 10  # minimum signal-to-noise ratio

print("=" * 80)
print("DEPOSIT SIGNAL ANALYSIS FOR SCALE-DOWN SCENARIOS")
print("=" * 80)

# ============================================================
# Temperature sweep rates
# ============================================================
T_surfaces = [50, 60, 70, 80, 90]  # °C

print("\n--- Deposition rates across T-sweep ---")
print(f"{'T_surface':>10} {'ṁ_d (kg/m²/s)':>16} {'ṁ_d (mg/cm²/day)':>18} {'Thickness rate (µm/hr)':>22}")
rates = {}
for T in T_surfaces:
    TK = T + 273.15
    mdot = mdot_ref * rate_ratio(T_ref, TK)
    rates[T] = mdot
    thickness_rate = mdot / rho_CaCO3 * 1e6 * 3600  # µm/hr
    mg_cm2_day = mdot * 1e4 * 86400 * 1e3  # mg/cm²/day
    print(f"{T:>8}°C {mdot:>16.2e} {mg_cm2_day:>18.2f} {thickness_rate:>22.3f}")

# ============================================================
# Scenario comparison
# ============================================================
scenarios = [
    {"name": "Current (EXP-POOL-01)", "D_mm": 30, "t_hr": 24, "Ca_mmol": 3.5},
    {"name": "Shorter test",          "D_mm": 30, "t_hr": 8,  "Ca_mmol": 3.5},
    {"name": "Smaller coupon",        "D_mm": 15, "t_hr": 24, "Ca_mmol": 3.5},
    {"name": "Small + short",         "D_mm": 15, "t_hr": 4,  "Ca_mmol": 3.5},
    {"name": "Small + short + 2×Ca",  "D_mm": 15, "t_hr": 4,  "Ca_mmol": 7.0},
    {"name": "Tiny + short",          "D_mm": 10, "t_hr": 4,  "Ca_mmol": 3.5},
    {"name": "Medium + 8hr",          "D_mm": 20, "t_hr": 8,  "Ca_mmol": 3.5},
    {"name": "Medium + 12hr",         "D_mm": 20, "t_hr": 12, "Ca_mmol": 3.5},
]

print("\n" + "=" * 80)
print("SCENARIO COMPARISON")
print("=" * 80)

for sc in scenarios:
    D = sc["D_mm"] * 1e-3  # m
    A = np.pi / 4 * D**2   # m²
    t = sc["t_hr"] * 3600   # s
    Ca_init = sc["Ca_mmol"] * 1e-3 * 1e3  # mol/m³ (mmol/L → mol/m³)

    print(f"\n--- {sc['name']} ---")
    print(f"    Coupon: {sc['D_mm']} mm dia ({A*1e4:.2f} cm²)")
    print(f"    Duration: {sc['t_hr']} hr")
    print(f"    Ca initial: {sc['Ca_mmol']} mmol/L")

    print(f"\n    {'T(°C)':>6} {'Mass (mg)':>10} {'Thickness (µm)':>16} {'SNR':>8} {'Detectable?':>12}")

    worst_SNR = float('inf')
    worst_T = None

    for T in T_surfaces:
        mdot = rates[T]
        mass = mdot * A * t  # kg
        mass_mg = mass * 1e6  # mg
        thickness = mdot / rho_CaCO3 * t * 1e6  # µm
        snr = mass / balance_precision
        ok = "YES" if snr >= SNR_min else "** NO **"
        print(f"    {T:>4}   {mass_mg:>10.3f} {thickness:>16.3f} {snr:>8.0f} {ok:>12}")

        if snr < worst_SNR:
            worst_SNR = snr
            worst_T = T

    # Ca depletion (need volume)
    # Volume for 20% depletion at worst case (highest rate = 90°C)
    mdot_max = rates[90]
    n_Ca_consumed = mdot_max * A * t / M_CaCO3  # mol consumed
    V_needed_20pct = n_Ca_consumed / (0.20 * Ca_init)  # m³

    print(f"\n    Worst SNR: {worst_SNR:.0f}× at {worst_T}°C")
    print(f"    Volume for 20% depletion (at 90°C): {V_needed_20pct*1e3:.2f} L")

    # SEM viability: need > 1 µm for cross-section
    thick_70 = rates[70] / rho_CaCO3 * t * 1e6
    thick_50 = rates[50] / rho_CaCO3 * t * 1e6
    print(f"    Thickness at 70°C: {thick_70:.2f} µm {'(SEM OK)' if thick_70 > 1 else '(too thin for SEM)'}")
    print(f"    Thickness at 50°C: {thick_50:.2f} µm {'(SEM OK)' if thick_50 > 1 else '(too thin for SEM)'}")

# ============================================================
# What the W-07 simulation actually shows
# ============================================================
print("\n" + "=" * 80)
print("W-07 SIMULATION ACTUAL DATA (for calibration)")
print("=" * 80)
print(f"  Growth rate from sim: 0.63-0.89 µm/hr (at stagnation, 70°C)")
print(f"  At 4 hr:  {0.89*4:.1f} µm max thickness")
print(f"  At 8 hr:  {0.89*8:.1f} µm max thickness")
print(f"  At 12 hr: {0.89*12:.1f} µm max thickness")
print(f"  At 24 hr: {0.89*24:.1f} µm max thickness")
print()
print(f"  NOTE: W-07 uses channel-calibrated kinetics (A_r=1.366).")
print(f"  The actual pool deposition rate is unknown until EXP-POOL-01 runs.")
print(f"  Literature estimate: 5e-6 kg/(m²·s) at 70°C → {5e-6/2710*3600*1e6:.2f} µm/hr")

# ============================================================
# Minimum duration for gravimetric detection at each T
# ============================================================
print("\n" + "=" * 80)
print("MINIMUM TEST DURATION FOR SNR ≥ 10 (0.01 mg balance)")
print("=" * 80)

for D_mm in [10, 15, 20, 30]:
    D = D_mm * 1e-3
    A = np.pi / 4 * D**2
    print(f"\n  Coupon diameter: {D_mm} mm ({A*1e4:.2f} cm²)")
    print(f"  {'T(°C)':>6} {'Min time (hr)':>14} {'Deposit at min time (µm)':>26}")
    for T in T_surfaces:
        mdot = rates[T]
        # mass = mdot * A * t ≥ SNR_min * balance_precision
        t_min = SNR_min * balance_precision / (mdot * A)
        t_min_hr = t_min / 3600
        thickness_min = mdot / rho_CaCO3 * t_min * 1e6
        print(f"  {T:>4}   {t_min_hr:>14.1f} {thickness_min:>26.4f}")
