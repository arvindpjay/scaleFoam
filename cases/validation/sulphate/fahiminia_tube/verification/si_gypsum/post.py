#!/usr/bin/env python3
"""F-18 verification 1: check the gypsum and anhydrite saturation indices
PhreeqcRM returns against each database's own analytical expression, and
report the ionic strength that decides which activity model is admissible.

    python3 post.py

Reads   si_gypsum_{phreeqc,pitzer}[_1atm].csv written by ./si_batch
Writes  si_gypsum_residuals.csv, and prints the acceptance table.

The check is: log_Ksp(returned) = log_IAP - SI must equal
    log_K(T) = A1 + A2*T + A3/T + A4*log10(T) + A5/T^2 + A6*T^2
with the coefficients of the PHASES entry, at 1 atm, where no volume
correction applies.  At 6.45 atm the two differ by the -Vm correction, which
is reported rather than treated as an error.
"""
import csv
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))

# -analytical_expression coefficients, read from the PHASES blocks of the two
# databases.  A1 + A2*T + A3/T + A4*log10(T) + A5/T^2 + A6*T^2, T in kelvin.
LINES = {
    ('phreeqc', 'Gypsum'):    (72.244, -1.474e-2, -4040.0, -23.7823, 0.0, 0.0),
    ('phreeqc', 'Anhydrite'): (5.725, -2.478e-2, -790.4, 0.0, 0.0, 0.0),
    ('pitzer', 'Gypsum'):     (82.381, 0.0, -3804.5, -29.9952, 0.0, 0.0),
    ('pitzer', 'Anhydrite'):  (5.009, -2.21e-2, -796.4, 0.0, 0.0, 0.0),
}

# Where each coefficient set came from, so the number carries its source.
SOURCES = {
    'phreeqc': "chemistry/phreeqc.dat PHASES; Gypsum fits the appendix data of "
               "Appelo (2015), Appl. Geochem. 55, 62; Anhydrite is Blount and "
               "Dickson (1973), Am. Mineral. 58, 323, 50 to 160 degC",
    'pitzer':  "PhreeqcRM's pitzer.dat PHASES, both marked ref. 3 = Appelo "
               "(2015), Appl. Geochem. 55, 62-71",
}


def logk(coef, T):
    a1, a2, a3, a4, a5, a6 = coef
    return (a1 + a2*T + a3/T + a4*math.log10(T)
            + (a5/(T*T) if a5 else 0.0) + (a6*T*T if a6 else 0.0))


def read(path):
    rows = []
    with open(path) as fh:
        lines = [ln for ln in fh if not ln.startswith('#')]
    for r in csv.DictReader(lines):
        rows.append({k: float(v) for k, v in r.items()})
    return rows


def interp_zero(xs, ys):
    """Linear interpolation for the temperature at which ys crosses zero."""
    for i in range(len(xs) - 1):
        if ys[i]*ys[i+1] <= 0 and ys[i] != ys[i+1]:
            return xs[i] + (xs[i+1] - xs[i])*(-ys[i])/(ys[i+1] - ys[i])
    return float('nan')


def main():
    out = []
    print()
    print("=== F-18 verification 1: gypsum saturation against the database "
          "line ===")
    for db in ('phreeqc', 'pitzer'):
        for tag, pat in (('1 atm', '_1atm'), ('6.45 atm', '')):
            path = os.path.join(HERE, f"si_gypsum_{db}{pat}.csv")
            if not os.path.exists(path):
                continue
            rows = read(path)
            print()
            print(f"--- {db}.dat at {tag} "
                  f"({'the database line applies exactly' if pat else 'with the -Vm volume correction'}) ---")
            print(f"    coefficients from: {SOURCES[db]}")
            print("      T_C      I     SI_gyp   SI_anh   Omega_gyp  "
                  "logKsp_gyp   line     resid      logKsp_anh    line"
                  "      resid")
            worst = 0.0
            for r in rows:
                T = r['T_C'] + 273.15
                lg = logk(LINES[(db, 'Gypsum')], T)
                la = logk(LINES[(db, 'Anhydrite')], T)
                rg = r['log_Ksp_gyp'] - lg
                ra = r['log_Ksp_anh'] - la
                if not pat:
                    pass
                else:
                    worst = max(worst, abs(rg), abs(ra))
                print(f"    {r['T_C']:6.1f} {r['mu']:7.4f} "
                      f"{r['si_Gypsum']:8.4f} {r['si_Anhydrite']:8.4f} "
                      f"{r['Omega_gyp']:9.4f} "
                      f"{r['log_Ksp_gyp']:11.5f} {lg:9.5f} {rg:9.2e}  "
                      f"{r['log_Ksp_anh']:11.5f} {la:9.5f} {ra:9.2e}")
                out.append(dict(database=db, pressure_atm=(1.0 if pat else 6.45),
                                T_C=r['T_C'], I=r['mu'],
                                SI_gypsum=r['si_Gypsum'],
                                SI_anhydrite=r['si_Anhydrite'],
                                Omega_gypsum=r['Omega_gyp'],
                                logKsp_gypsum=r['log_Ksp_gyp'],
                                line_gypsum=lg, residual_gypsum=rg,
                                logKsp_anhydrite=r['log_Ksp_anh'],
                                line_anhydrite=la, residual_anhydrite=ra))
            Ts = [r['T_C'] for r in rows]
            dSI = [r['si_Anhydrite'] - r['si_Gypsum'] for r in rows]
            anh0 = interp_zero(Ts, [r['si_Anhydrite'] for r in rows])
            cross = interp_zero(Ts, dSI)
            print(f"    ionic strength range          : "
                  f"{min(r['mu'] for r in rows):.4f} to "
                  f"{max(r['mu'] for r in rows):.4f} mol/kgw")
            print(f"    anhydrite becomes supersaturated at : {anh0:.1f} degC")
            print(f"    anhydrite overtakes gypsum in SI at  : {cross:.1f} degC")
            if pat:
                print(f"    worst |logKsp - line|          : {worst:.3e}"
                      f"   [{'PASS' if worst < 1e-6 else 'FAIL'}] "
                      f"(criterion 1e-6)")

    with open(os.path.join(HERE, 'si_gypsum_residuals.csv'), 'w',
              newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0].keys()))
        w.writeheader()
        w.writerows(out)
    print()
    print("wrote si_gypsum_residuals.csv")


if __name__ == '__main__':
    main()
