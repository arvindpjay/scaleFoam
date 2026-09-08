#!/usr/bin/env python3
"""Does a constant wall temperature plateau exist for this water?

A plateau from driving-force extinction needs a temperature T* at which the
bulk water is exactly saturated, and it needs that temperature to lie between
the bulk temperature and the temperature of the surface the water touches:

    T_b < T* < T_surface(0),   equivalently   Omega(T_b) < 1 < Omega(T_surface).

Calcite is retrograde, so Omega RISES with temperature and the deposit, which
cools the surface toward the bulk, moves the surface AWAY from saturation
unless the bulk is undersaturated to begin with.  This script evaluates
Omega(T) for the water the case runs, against the same database the solver
uses, and writes data/omega_vs_T.csv.

Needs phreeqpython.  The database is copied and two keyword blocks the bundled
IPhreeqc cannot parse are removed; neither is used by this calculation and
every data line is otherwise identical.
"""
import os, re, sys
from pathlib import Path

DB_SRC = Path(__file__).resolve().parents[4] / 'chemistry' / 'phreeqc.dat'
WATER = dict(units='mmol/kgw', Ca=3.40, Cl=6.80, Na=5.95)   # w03_fouling.pqi SOLUTION 1
DIC = 5.95                                                   # mmol/kgw, as HCO3
PH = '8.0 charge'
TEMPS = [0.5, 10, 20, 25, 30, 40, 50, 60, 70, 80, 90]
T_BULK, T_METAL = 30.0, 50.0


def stripped_db(dest):
    src = DB_SRC.read_text(encoding='latin-1')
    out, skip = [], False
    for line in src.split('\n'):
        if re.match(r'^(GAS_BINARY_PARAMETERS|MEAN_GAMMAS)\b', line):
            skip = True
            continue
        if skip and re.match(r'^[A-Z][A-Z_ ]+$', line.strip()) \
           and not line.startswith(('\t', ' ')):
            skip = False
        if not skip:
            out.append(line)
    dest.write_text('\n'.join(out))


def main():
    import phreeqpython
    from scipy.optimize import brentq
    os.makedirs('data', exist_ok=True)
    tmp = Path('data/_phreeqc_stripped.dat')
    stripped_db(tmp)
    pp = phreeqpython.PhreeqPython(database=tmp.name, database_directory=tmp.parent.resolve())

    def omega(T):
        q = pp.add_solution({'temp': T, 'pH': PH, 'C(4)': DIC, **WATER})
        v = 10**q.si('Calcite')
        q.forget()
        return v

    rows = [(T, omega(T)) for T in TEMPS]
    with open('data/omega_vs_T.csv', 'w') as f:
        f.write('# saturation ratio of the case water against temperature,\n')
        f.write('# Ca 3.40, C(4) 5.95 as HCO3, Na 5.95, Cl 6.80 mmol/kgw, pH 8 charge balanced,\n')
        f.write(f'# against {DB_SRC.name} as the solver runs it\n')
        f.write('T_degC,Omega\n')
        for T, v in rows:
            f.write(f'{T},{v:.6f}\n')

    ob, om = omega(T_BULK), omega(T_METAL)
    print(f'  Omega at the bulk temperature   {T_BULK:.0f} degC : {ob:.4f}')
    print(f'  Omega at the metal temperature  {T_METAL:.0f} degC : {om:.4f}')
    try:
        Tstar = brentq(lambda T: omega(T) - 1.0, 0.5, 90.0, xtol=1e-8)
        print(f'  T* (Omega = 1) = {Tstar:.3f} degC')
        ok = T_BULK < Tstar < T_METAL
    except ValueError:
        Tstar, ok = None, False
        print(f'  no T* between 0.5 and 90 degC: Omega is {omega(0.5):.4f} at 0.5 degC')
        print(f'  and {omega(90.0):.4f} at 90 degC, supersaturated across the whole range')
    print(f'  existence condition T_b < T* < T_metal : '
          f'{"HOLDS" if ok else "FAILS"} -> '
          f'{"a plateau exists" if ok else "no plateau exists at any thickness"}')
    tmp.unlink(missing_ok=True)
    return 0


if __name__ == '__main__':
    sys.exit(main())
