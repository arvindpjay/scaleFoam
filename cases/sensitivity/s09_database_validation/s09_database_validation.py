#!/usr/bin/env python3
"""
s09_database_validation.py

Validate PHREEQC thermodynamic databases for calcite log K_sp vs temperature.
Compares phreeqc.dat, llnl.dat, stimela.dat, diagenesis.dat, geothermal.dat
against the Plummer & Busenberg (1982) reference expression over 5-200 C.

Scientific basis
----------------
The standard solubility product reaction is:
    CaCO3(s)  =  Ca2+  +  CO3-2        (CO3 form)

Some databases define calcite via the H+-coupled dissolution reaction:
    CaCO3 + H+  =  Ca2+  +  HCO3-     (H+ form)

To convert:  log K_sp  =  log K_{H+}  +  log K_a2(T)
where K_a2 is the bicarbonate dissociation constant (HCO3- = H+ + CO3-2),
computed here from the Plummer & Busenberg (1982) polynomial (Table 1).

References
----------
Plummer, L.N. & Busenberg, E. (1982). The solubilities of calcite, aragonite
  and vaterite in CO2-H2O solutions between 0 and 90 C, and an evaluation of
  the aqueous model for the system CaCO3-CO2-H2O. Geochim. Cosmochim. Acta,
  46(6), 1011-1040.

Zhang, G., Lu, P., Zhang, Y., Tu, K. & Zhu, C. (2021). SUPPHREEQC: A program
  for generating customized PHREEQC thermodynamic datasets from SUPCRTBL and
  extending calculations to elevated pressures and temperatures. Computers &
  Geosciences, 149, 104554. doi:10.1016/j.cageo.2020.104554

Haase, C. et al. (2021). Comparison of thermodynamic data files for PHREEQC.
  Earth-Science Reviews, 224, 103843.

Usage
-----
  python3 s09_database_validation.py
  (run from cases/s09_database_validation/)

Output
------
  s09_database_validation.pdf/png  — saved in this case directory
  writing/figures/ copy            — also saved for dissertation
  Printed table: log K_sp at validation temperatures
"""

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path

# ---------------------------------------------------------------------------
# Paths — save locally (case dir) and to writing/figures/
# ---------------------------------------------------------------------------
CASE_DIR = Path(__file__).parent
FIG_DIR  = Path.home() / 'Agents/Claude/PhdResearch/writing/figures'
FIG_DIR.mkdir(parents=True, exist_ok=True)

# ---------------------------------------------------------------------------
# Temperature grids
# ---------------------------------------------------------------------------
T_C_fine  = np.linspace(5, 200, 500)
T_K_fine  = T_C_fine + 273.15
T_C_check = np.array([25.0, 60.0, 95.0, 120.0, 155.0])
T_K_check = T_C_check + 273.15

# ---------------------------------------------------------------------------
# Plummer & Busenberg (1982) reference expressions  (T in Kelvin)
# ---------------------------------------------------------------------------
# Calcite solubility product: CaCO3 = Ca2+ + CO3-2
# log K_sp = A + B*T + C/T + D*log10(T)
_PB82_CALC = (-171.9065, -0.077993, 2839.319, 71.595)

# HCO3- dissociation: HCO3- = H+ + CO3-2
# log K_a2 = A + B*T + C/T + D*log10(T) + E/T^2
_PB82_KA2  = (-107.8871, -0.03252849, 5151.79, 38.92561, -563713.9)


def pb82_logKsp(T_K: np.ndarray) -> np.ndarray:
    """Plummer & Busenberg (1982) calcite log K_sp, T in Kelvin."""
    A, B, C, D = _PB82_CALC
    return A + B*T_K + C/T_K + D*np.log10(T_K)


def pb82_logKa2(T_K: np.ndarray) -> np.ndarray:
    """Plummer & Busenberg (1982) HCO3- dissociation log K_a2, T in Kelvin."""
    A, B, C, D, E = _PB82_KA2
    return A + B*T_K + C/T_K + D*np.log10(T_K) + E/T_K**2


# ---------------------------------------------------------------------------
# General PHREEQC -analytic evaluator
# log K = A + B*T + C/T + D*log10(T) + E/T^2 [+ F*T^2]   (T in Kelvin)
# ---------------------------------------------------------------------------
def analytic_logK(coeffs: list, T_K: np.ndarray) -> np.ndarray:
    n = len(coeffs)
    A, B, C, D = coeffs[0:4]
    E = coeffs[4] if n > 4 else 0.0
    F = coeffs[5] if n > 5 else 0.0
    return A + B*T_K + C/T_K + D*np.log10(T_K) + E/T_K**2 + F*T_K**2



# ---------------------------------------------------------------------------
# Database catalogue
# Coefficients extracted directly from database files (Session 65, 2026-03-23)
# Database path: ~/scaleFoam/deps/PhreeqcRM/install/share/doc/PhreeqcRM/database/
# All -analytic coefficients use T in Kelvin (PHREEQC convention)
# ---------------------------------------------------------------------------
DATABASES = {
    'phreeqc.dat': {
        'label'   : 'phreeqc.dat (Ellis 1959, 3-coeff)',
        'color'   : 'steelblue',
        'ls'      : '--',
        'lw'      : 1.6,
        'T_max'   : 250.0,     # stated range in database comment "0 - 250 C"
        'reaction': 'CO3',     # CaCO3 = Ca2+ + CO3-2
        'method'  : 'analytic',
        # PHASES Calcite -analytic (Ellis 1959 / Plummer & Busenberg 1982, 3-coeff)
        # Retrieved from case-local constant/phreeqc.dat (the install copy has binary
        # encoding that truncates grep output; the content is the same)
        # log K = 17.118 - 0.046528*T + (-3496)/T   (T in Kelvin, D=E=F=0)
        'coeffs'  : [17.118, -0.046528, -3496.0, 0.0],
    },
    'stimela.dat': {
        'label'   : 'stimela.dat (Delft TU, P&B 1982)',
        'color'   : 'seagreen',
        'ls'      : '-.',
        'lw'      : 1.6,
        'T_max'   : 90.0,
        'reaction': 'CO3',
        'method'  : 'analytic',
        # PHASES Calcite -analytic (v3.7.0, March 2021) — identical to P&B (1982)
        'coeffs'  : [-171.9065, -0.077993, 2839.319, 71.595],
    },
    'llnl.dat': {
        'label'   : 'llnl.dat (LLNL, 0–300°C)',
        'color'   : 'darkorange',
        'ls'      : ':',
        'lw'      : 1.8,
        'T_max'   : 300.0,
        'reaction': 'Hplus',   # CaCO3 + H+ = Ca2+ + HCO3-  (converted via P&B K_a2)
        'method'  : 'analytic',
        # PHASES Calcite -analytic (LLNL thermodynamic database)
        'coeffs'  : [-1.4978e2, -4.837e-2, 4.8974e3, 6.0458e1, 7.6464e1],
        # SOLUTION_SPECIES HCO3- = CO3-2 + H+  (llnl.dat line 2097)
        'ka2_coeffs': [-6.9958e1, -3.3526e-2, -7.0846e1, 2.8224e1, -1.0849e0],
    },
    'diagenesis.dat': {
        'label'   : 'diagenesis.dat (SupPHREEQC, 0–200°C)',
        'color'   : 'crimson',
        'ls'      : '-',
        'lw'      : 2.0,
        'T_max'   : 200.0,
        'reaction': 'Hplus',
        'method'  : 'analytic',
        # PHASES CALCITE -analytic (SupPHREEQC 6-coeff form, Bychkov 2020 regression)
        'coeffs'  : [-6.155026e2, -1.307549e-1, 3.179155e4,
                      2.293171e2, -1.715986e6,  1.694774e-5],
        # SOLUTION_SPECIES HCO3- = CO3-2 + H+  (diagenesis.dat line 980-981)
        'ka2_coeffs': [-8.886470e2, -2.048758e-1, 4.308820e4,
                        3.312907e2, -2.534923e6,  4.097481e-5],
    },
    'geothermal.dat': {
        'label'   : 'geothermal.dat (SupPHREEQC, 0–300°C)',
        'color'   : 'mediumpurple',
        'ls'      : (0, (3, 1, 1, 1)),
        'lw'      : 2.0,
        'T_max'   : 300.0,
        'reaction': 'Hplus',
        'method'  : 'analytic',
        # PHASES CALCITE -analytic (SupPHREEQC 6-coeff form)
        'coeffs'  : [ 2.116959e3,  7.006893e-1, -8.120352e4,
                     -8.352975e2,  3.403707e6,  -2.603043e-4],
        # SOLUTION_SPECIES HCO3- = CO3-2 + H+  (geothermal.dat line 1005-1007)
        'ka2_coeffs': [ 1.472852e3,  5.104721e-1, -5.484698e4,
                       -5.882186e2,  1.916325e6,  -1.965511e-4],
    },
}


def compute_logKsp(db: dict, T_K: np.ndarray) -> np.ndarray:
    """Return log K_sp (CO3 form), NaN beyond validated range. Uses P&B K_a2 for H+-coupled."""
    logK = analytic_logK(db['coeffs'], T_K)
    if db['reaction'] == 'Hplus':
        logK = logK + pb82_logKa2(T_K)
    T_C = T_K - 273.15
    return np.where(T_C <= db['T_max'], logK, np.nan)


def compute_logKsp_full(db: dict, T_K: np.ndarray) -> np.ndarray:
    """Return log K_sp over full T range (no NaN masking). Uses P&B K_a2 for H+-coupled."""
    logK = analytic_logK(db['coeffs'], T_K)
    if db['reaction'] == 'Hplus':
        logK = logK + pb82_logKa2(T_K)
    return logK


def compute_logKsp_selfcon(db: dict, T_K: np.ndarray) -> np.ndarray:
    """Return log K_sp using each database's own K_a2, NaN beyond validated range.
    For CO3-form databases, identical to compute_logKsp.
    For H+-coupled databases, uses 'ka2_coeffs' stored in db dict.
    This gives the effective K_sp that PHREEQC uses internally when running
    with this database (since speciation uses the database's own K_a2)."""
    logK = analytic_logK(db['coeffs'], T_K)
    if db['reaction'] == 'Hplus':
        logK = logK + analytic_logK(db['ka2_coeffs'], T_K)
    T_C = T_K - 273.15
    return np.where(T_C <= db['T_max'], logK, np.nan)


def compute_logKsp_selfcon_full(db: dict, T_K: np.ndarray) -> np.ndarray:
    """Same as compute_logKsp_selfcon but no NaN masking."""
    logK = analytic_logK(db['coeffs'], T_K)
    if db['reaction'] == 'Hplus':
        logK = logK + analytic_logK(db['ka2_coeffs'], T_K)
    return logK


# ---------------------------------------------------------------------------
# Summary table
# ---------------------------------------------------------------------------
ref_check = pb82_logKsp(T_K_check)

print("\nCalcite log K_sp at validation temperatures")
print("Reaction: CaCO3 = Ca2+ + CO3-2")
print("(H+-coupled databases converted via P&B 1982 K_a2)")
print()
header = f"{'Database':<30}" + "".join(f"  {T:>6.0f}°C" for T in T_C_check)
print(header)
print("-" * len(header))
print(f"{'P&B (1982) reference':<30}" +
      "".join(f"  {v:>7.3f}" for v in ref_check))
print()

for name, db in DATABASES.items():
    vals  = compute_logKsp_full(db, T_K_check)
    delta = vals - ref_check
    print(f"{name:<30}" + "".join(f"  {v:>7.3f}" for v in vals))
    print(f"  (Delta: " + " ".join(f"{d:+.3f}" for d in delta) + ")")

print()
print("Delta = database - P&B (1982).")
print("Positive Delta: overestimates K_sp => underestimates SI => underpredicts deposition.")
print("Negative Delta: underestimates K_sp => overestimates SI => overpredicts deposition.")
print("Validated CFD envelope: T_bulk=30 C, T_wall<=95 C (shaded region on figure).")

# ---------------------------------------------------------------------------
# Figure 1 — log K_sp vs Temperature
# ---------------------------------------------------------------------------
ref_curve = pb82_logKsp(T_K_fine)

fig1, ax1 = plt.subplots(figsize=(8.5, 5.5))

ax1.axvspan(0, 95, color='lightgrey', alpha=0.35, zorder=0,
            label='Validated envelope ($T_{wall}\\leq95$°C)')
ax1.plot(T_C_fine, ref_curve, 'k-', lw=2.5, label='P&B (1982) reference', zorder=5)

for name, db in DATABASES.items():
    ax1.plot(T_C_fine, compute_logKsp(db, T_K_fine),
             color=db['color'], ls=db['ls'], lw=db['lw'],
             label=db['label'], zorder=4)

ax1.scatter(T_C_check, ref_check, color='black', s=40, zorder=6, clip_on=False)
ax1.axvline(95, color='dimgrey', lw=1.0, ls=':', zorder=3)
ax1.set_xlim(5, 200)
ax1.set_ylim(-11.5, -7.5)
ax1.set_xlabel('Temperature (°C)', fontsize=11)
ax1.set_ylabel(r'$\log K_{sp}$ (calcite, CaCO$_3$ = Ca$^{2+}$ + CO$_3^{2-}$)',
               fontsize=11)
ax1.legend(fontsize=8.5, loc='lower left', framealpha=0.9)
ax1.grid(True, alpha=0.3)
ax1.text(150, -8.7,
         'H$^+$-coupled databases\nconverted via P&B $K_{a2}$',
         fontsize=7.5, color='grey', ha='center', va='center',
         bbox=dict(boxstyle='round,pad=0.3', fc='white', ec='lightgrey', alpha=0.9))

fig1.tight_layout()

for out_dir in [CASE_DIR, FIG_DIR]:
    fig1.savefig(out_dir / 's09_logKsp_vs_T.pdf', dpi=150, bbox_inches='tight')
    fig1.savefig(out_dir / 's09_logKsp_vs_T.png', dpi=150, bbox_inches='tight')

# ---------------------------------------------------------------------------
# Figure 2 — deviation Δ(log K_sp) from P&B reference
# ---------------------------------------------------------------------------
fig2, ax2 = plt.subplots(figsize=(8.5, 4.5))

ax2.axvspan(0, 95, color='lightgrey', alpha=0.35, zorder=0,
            label='Validated envelope ($T_{wall}\\leq95$°C)')
ax2.axhline(0,     color='black', lw=1.5, zorder=5)
ax2.axhline( 0.05, color='black', lw=0.8, ls='--', alpha=0.5)
ax2.axhline(-0.05, color='black', lw=0.8, ls='--', alpha=0.5)
ax2.text(198, 0.055, '±0.05', fontsize=7, ha='right', va='bottom', color='grey')

for name, db in DATABASES.items():
    dev = compute_logKsp_full(db, T_K_fine) - ref_curve
    ax2.plot(T_C_fine, dev, color=db['color'],
             ls=db['ls'], lw=db['lw'], label=db['label'], zorder=4)

ax2.axvline(95, color='dimgrey', lw=1.0, ls=':', zorder=3)
ax2.set_xlim(5, 200)
ax2.set_ylim(-0.8, 0.8)
ax2.set_xlabel('Temperature (°C)', fontsize=11)
ax2.set_ylabel(r'$\Delta\log K_{sp}$ (database $-$ P&B 1982)', fontsize=10)
ax2.legend(fontsize=8.5, loc='lower left', framealpha=0.9)
ax2.grid(True, alpha=0.3)
ax2.text(7,  0.68, 'overestimates $K_{sp}$ (underestimates SI)',
         fontsize=7.5, color='grey', va='top')
ax2.text(7, -0.68, 'underestimates $K_{sp}$ (overestimates SI)',
         fontsize=7.5, color='grey', va='bottom')

fig2.tight_layout()

for out_dir in [CASE_DIR, FIG_DIR]:
    fig2.savefig(out_dir / 's09_logKsp_deviation.pdf', dpi=150, bbox_inches='tight')
    fig2.savefig(out_dir / 's09_logKsp_deviation.png', dpi=150, bbox_inches='tight')

print(f"\nFigures saved to: {CASE_DIR}")
print(f"               and: {FIG_DIR}")

# ---------------------------------------------------------------------------
# Self-consistent K_a2 comparison
# Each H+-coupled database converted using its OWN K_a2, not P&B's.
# This reflects what PHREEQC actually computes internally when speciation
# uses the database's own HCO3- dissociation constant.
# CO3-form databases (phreeqc.dat, stimela.dat) are unchanged.
# ---------------------------------------------------------------------------
print("\n" + "="*70)
print("Self-consistent K_sp: each database uses its own K_a2")
print("(H+-coupled databases converted with their own HCO3- dissociation K)")
print("="*70)
header2 = f"{'Database':<30}" + "".join(f"  {T:>6.0f}°C" for T in T_C_check)
print(header2)
print("-" * len(header2))
print(f"{'P&B (1982) reference':<30}" +
      "".join(f"  {v:>7.3f}" for v in ref_check))
print()

for name, db in DATABASES.items():
    vals  = compute_logKsp_selfcon_full(db, T_K_check)
    delta = vals - ref_check
    print(f"{name:<30}" + "".join(f"  {v:>7.3f}" for v in vals))
    print(f"  (Delta: " + " ".join(f"{d:+.3f}" for d in delta) + ")")

print()
print("Note: for CO3-form databases (phreeqc.dat, stimela.dat) this is")
print("identical to the P&B-K_a2 table above (no conversion required).")
print("For H+-coupled databases, the K_a2 difference vs P&B is now visible")
print("as a systematic offset absorbed into the K_sp prediction.")

# ---------------------------------------------------------------------------
# Figure 3 — log K_sp vs T using each database's own K_a2
# ---------------------------------------------------------------------------
fig3, ax3 = plt.subplots(figsize=(8.5, 5.5))

ax3.axvspan(0, 95, color='lightgrey', alpha=0.35, zorder=0,
            label='Validated envelope ($T_{wall}\\leq95$°C)')
ax3.plot(T_C_fine, ref_curve, 'k-', lw=2.5, label='P&B (1982) reference', zorder=5)

for name, db in DATABASES.items():
    ax3.plot(T_C_fine, compute_logKsp_selfcon(db, T_K_fine),
             color=db['color'], ls=db['ls'], lw=db['lw'],
             label=db['label'], zorder=4)

ax3.scatter(T_C_check, ref_check, color='black', s=40, zorder=6, clip_on=False)
ax3.axvline(95, color='dimgrey', lw=1.0, ls=':', zorder=3)
ax3.set_xlim(5, 200)
ax3.set_ylim(-11.5, -7.5)
ax3.set_xlabel('Temperature (°C)', fontsize=11)
ax3.set_ylabel(r'$\log K_{sp}$ (calcite, CaCO$_3$ = Ca$^{2+}$ + CO$_3^{2-}$)',
               fontsize=11)
ax3.legend(fontsize=8.5, loc='lower left', framealpha=0.9)
ax3.grid(True, alpha=0.3)
ax3.text(150, -8.7,
         'H$^+$-coupled databases\nuse each db own $K_{a2}$',
         fontsize=7.5, color='grey', ha='center', va='center',
         bbox=dict(boxstyle='round,pad=0.3', fc='white', ec='lightgrey', alpha=0.9))

fig3.tight_layout()

for out_dir in [CASE_DIR, FIG_DIR]:
    fig3.savefig(out_dir / 's09_logKsp_selfconsistent.pdf', dpi=150, bbox_inches='tight')
    fig3.savefig(out_dir / 's09_logKsp_selfconsistent.png', dpi=150, bbox_inches='tight')

# ---------------------------------------------------------------------------
# Figure 4 — deviation from P&B using each database's own K_a2
# ---------------------------------------------------------------------------
fig4, ax4 = plt.subplots(figsize=(8.5, 4.5))

ax4.axvspan(0, 95, color='lightgrey', alpha=0.35, zorder=0,
            label='Validated envelope ($T_{wall}\\leq95$°C)')
ax4.axhline(0,     color='black', lw=1.5, zorder=5)
ax4.axhline( 0.05, color='black', lw=0.8, ls='--', alpha=0.5)
ax4.axhline(-0.05, color='black', lw=0.8, ls='--', alpha=0.5)
ax4.text(198, 0.055, '±0.05', fontsize=7, ha='right', va='bottom', color='grey')

for name, db in DATABASES.items():
    dev = compute_logKsp_selfcon_full(db, T_K_fine) - ref_curve
    ax4.plot(T_C_fine, dev, color=db['color'],
             ls=db['ls'], lw=db['lw'], label=db['label'], zorder=4)

ax4.axvline(95, color='dimgrey', lw=1.0, ls=':', zorder=3)
ax4.set_xlim(5, 200)
ax4.set_ylim(-0.8, 0.8)
ax4.set_xlabel('Temperature (°C)', fontsize=11)
ax4.set_ylabel(r'$\Delta\log K_{sp}$ (database $-$ P&B 1982, self-consistent $K_{a2}$)',
               fontsize=10)
ax4.legend(fontsize=8.5, loc='lower left', framealpha=0.9)
ax4.grid(True, alpha=0.3)
ax4.text(7,  0.68, 'overestimates $K_{sp}$ (underestimates SI)',
         fontsize=7.5, color='grey', va='top')
ax4.text(7, -0.68, 'underestimates $K_{sp}$ (overestimates SI)',
         fontsize=7.5, color='grey', va='bottom')

fig4.tight_layout()

for out_dir in [CASE_DIR, FIG_DIR]:
    fig4.savefig(out_dir / 's09_logKsp_selfcon_deviation.pdf', dpi=150, bbox_inches='tight')
    fig4.savefig(out_dir / 's09_logKsp_selfcon_deviation.png', dpi=150, bbox_inches='tight')

print(f"\nSelf-consistent figures saved (Figures 3 & 4).")
