#!/usr/bin/env python3
"""V-01: PHREEQC database verification plot.

Generates a publication-quality figure showing:
  Left:  SI_calcite vs temperature (retrograde solubility)
  Right: log_Ksp from PhreeqcRM vs analytical expression from phreeqc.dat
"""

import os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def main():
    case_dir = os.path.dirname(os.path.abspath(__file__))
    csv_file = os.path.join(case_dir, 'v01_results.csv')

    # Read CSV
    data = np.genfromtxt(csv_file, delimiter=',', names=True)
    T = data['T_C']
    SI = data['SI_Calcite']
    logKsp_phreeqc = data['log_Ksp_PHREEQC']
    logKsp_analytic = data['log_Ksp_analytic']
    Omega = data['Omega']

    # Analytical Ksp curves (continuous)
    T_cont = np.linspace(20, 95, 200)
    T_K_cont = T_cont + 273.15
    # Ellis (1959) / phreeqc.dat 3-coefficient expression
    logKsp_Ellis = 17.118 + (-0.046528) * T_K_cont + (-3496.0) / T_K_cont
    # Plummer & Busenberg (1982) 4-coefficient reference (experimental)
    logKsp_PB82 = (-171.9065 + (-0.077993) * T_K_cont
                   + 2839.319 / T_K_cont
                   + 71.595 * np.log10(T_K_cont))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 3.8))

    # --- Left panel: SI vs T ---
    ax1.plot(T, SI, 'ko-', markersize=8, linewidth=1.5, label='PhreeqcRM')
    ax1.fill_between([20, 95], 0, 0, alpha=0.1, color='grey')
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

    # --- Right panel: log_Ksp comparison ---
    ax2.plot(T_cont, logKsp_PB82, 'k-', linewidth=1.8,
             label='P&B (1982) reference (4-coeff)')
    ax2.plot(T_cont, logKsp_Ellis, 'r--', linewidth=1.5,
             label='phreeqc.dat: Ellis (1959) (3-coeff)')
    ax2.plot(T, logKsp_phreeqc, 'ko', markersize=8, label='PhreeqcRM output')

    # Annotate divergence at 90 C
    T_K_90 = 90 + 273.15
    pb_90  = -171.9065 - 0.077993*T_K_90 + 2839.319/T_K_90 + 71.595*np.log10(T_K_90)
    el_90  = 17.118 - 0.046528*T_K_90 - 3496.0/T_K_90
    ax2.annotate('', xy=(90, el_90), xytext=(90, pb_90),
                 arrowprops=dict(arrowstyle='<->', color='dimgrey', lw=1.2))
    ax2.text(91.5, (el_90 + pb_90) / 2,
             f'$\\Delta$ = {el_90 - pb_90:.2f}',
             fontsize=7.5, color='dimgrey', va='center')

    ax2.set_xlabel('Temperature ($^\\circ$C)')
    ax2.set_ylabel('$\\log_{10} K_{sp}$ (calcite)')
    ax2.set_xlim(20, 95)
    ax2.legend(loc='upper right', fontsize=8, framealpha=0.9)
    ax2.set_title('Solubility Product Verification', fontsize=11)


    fig.tight_layout()
    outpath = os.path.join(case_dir, 'v01_si_verification.pdf')
    fig.savefig(outpath, dpi=300)
    fig.savefig(outpath.replace('.pdf', '.png'), dpi=200)
    print(f"Saved: {outpath}")
    plt.close()


if __name__ == '__main__':
    main()
