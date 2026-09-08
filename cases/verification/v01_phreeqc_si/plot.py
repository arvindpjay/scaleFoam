#!/usr/bin/env python3
"""V-01: PHREEQC database verification plot.

Generates a publication-quality figure showing:
  Left:  SI_calcite vs temperature (retrograde solubility)
  Right: log_Ksp from PhreeqcRM vs the database's own four-term analytical
         expression (Tier 1, machine-precision check) and against Plummer
         and Busenberg (1982) Table 14 primary data (Tier 2, database
         accuracy check; RMS residual annotated, computed by post.py).
"""

import csv
import os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

CASE_DIR = os.path.dirname(os.path.abspath(__file__))
TABLE14_CSV = os.path.normpath(os.path.join(
    CASE_DIR, '..', '..', 'sensitivity', 's09_database_validation',
    'data', 'plummer_busenberg_1982_table14.csv'))


def pb82_four_term(T_C):
    """Database's calcite -analytic line, chemistry/phreeqc.dat:970,
    adopted 2026-09-02 (programme row B-05)."""
    T_K = np.asarray(T_C, dtype=float) + 273.15
    return (-171.9065 - 0.077993 * T_K + 2839.319 / T_K
            + 71.595 * np.log10(T_K))


def ellis_three_term(T_C):
    """The line the database carried before 2026-09-02, kept here only for
    context (not used in any pass/fail criterion)."""
    T_K = np.asarray(T_C, dtype=float) + 273.15
    return 17.118 - 0.046528 * T_K - 3496.0 / T_K


def load_table14(path=TABLE14_CSV):
    rows = []
    with open(path, newline='') as fh:
        for row in csv.DictReader(l for l in fh if not l.startswith('#')):
            rows.append((float(row['T_degC']), float(row['log_Kc_exp']),
                         float(row['std_dev'])))
    return rows


def main():
    csv_file = os.path.join(CASE_DIR, 'v01_results.csv')

    data = np.genfromtxt(csv_file, delimiter=',', names=True)
    T = data['T_C']
    SI = data['SI_Calcite']
    logKsp_phreeqc = data['log_Ksp_PHREEQC']
    Omega = data['Omega']

    table14 = load_table14()
    t14 = np.array([t for t, e, s in table14])
    e14 = np.array([e for t, e, s in table14])
    s14 = np.array([s for t, e, s in table14])
    band = (t14 >= 50.0) & (t14 <= 90.0)
    resid = e14[band] - pb82_four_term(t14[band])
    rms_5090 = float(np.sqrt(np.mean(resid ** 2)))

    T_cont = np.linspace(20, 95, 200)
    logKsp_db = pb82_four_term(T_cont)
    logKsp_ellis = ellis_three_term(T_cont)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 3.8))

    # --- Left panel: SI vs T ---
    ax1.plot(T, SI, 'ko-', markersize=8, linewidth=1.5, label='PhreeqcRM')
    ax1.axhline(y=0, color='0.7', linewidth=0.5, linestyle='--')

    for i in range(len(T)):
        ax1.annotate(f'  $\\Omega$ = {Omega[i]:.0f}',
                     xy=(T[i], SI[i]), fontsize=7.5, color='0.3',
                     xytext=(5, -2), textcoords='offset points')

    ax1.set_xlabel('Temperature ($^\\circ$C)')
    ax1.set_ylabel('$SI_{calcite}$')
    ax1.set_xlim(20, 95)
    ax1.set_ylim(0.8, 2.3)
    ax1.set_title('Calcite Saturation Index vs Temperature', fontsize=11)
    ax1.annotate('Retrograde solubility:\n$SI$ increases with $T$',
                 xy=(0.05, 0.85), xycoords='axes fraction', fontsize=8,
                 fontstyle='italic', color='0.3')

    # --- Right panel: log_Ksp verification ---
    ax2.errorbar(t14, e14, yerr=s14, fmt='s', ms=3.5, color='#888888',
                 ecolor='#bbbbbb', elinewidth=0.8, capsize=2,
                 label='Plummer and Busenberg (1982) Table 14 (primary data)',
                 zorder=3)
    ax2.plot(T_cont, logKsp_ellis, ':', linewidth=1.2, color='#C0392B',
             label='previous line (Ellis 1959, superseded)',
             zorder=2)
    ax2.plot(T_cont, logKsp_db, 'k-', linewidth=1.8,
             label='database (Plummer and Busenberg 1982, four-term)',
             zorder=4)
    ax2.plot(T, logKsp_phreeqc, 'ko', markersize=8, mfc='white',
             mew=1.4, label='PhreeqcRM output', zorder=5)

    ax2.axvspan(50, 90, color='#F3F4F6', alpha=0.7, lw=0, zorder=1)
    ax2.text(70, -8.45, f'RMS = {rms_5090:.4f} log units\n(50-90 $^\\circ$C, vs Table 14)',
              fontsize=7.2, color='#374151', ha='center')

    ax2.set_xlabel('Temperature ($^\\circ$C)')
    ax2.set_ylabel('$\\log_{10} K_{sp}$ (calcite)')
    ax2.set_xlim(20, 95)
    ax2.set_ylim(-9.55, -8.35)
    ax2.legend(loc='lower left', fontsize=6.6, framealpha=0.9)
    ax2.set_title('Solubility Product Verification', fontsize=11)

    fig.tight_layout()
    outpath = os.path.join(CASE_DIR, 'v01_si_verification.pdf')
    fig.savefig(outpath, dpi=300)
    fig.savefig(outpath.replace('.pdf', '.png'), dpi=200)
    print(f"Saved: {outpath}")
    print(f"RMS residual vs Table 14, 50-90 C: {rms_5090:.4f} log units")
    plt.close()


if __name__ == '__main__':
    main()
