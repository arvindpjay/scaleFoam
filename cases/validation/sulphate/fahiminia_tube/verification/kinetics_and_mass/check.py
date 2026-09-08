#!/usr/bin/env python3
"""F-18 verification 2 and 3: read the closed box's time directories and check
kinetic precipitation and the element balances.

    python3 check.py

Prints the acceptance table.  Every number is read from a written field, never
from a log line.
"""
import glob
import math
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
TOL = 1.0e-6          # acceptance on every balance, as a fraction of the
                      # initial inventory


def read_field(path):
    """Return the internal field of an OpenFOAM volScalarField as a list."""
    t = open(path).read()
    m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s*\n(\d+)\s*\n\(\s*\n?(.*?)\n?\)\s*;",
                  t, re.S)
    if m:
        return [float(x) for x in m.group(2).split()]
    m = re.search(r"internalField\s+uniform\s+([-\d.eE+]+)\s*;", t)
    if m:
        return [float(m.group(1))]
    raise SystemExit(f"cannot read internalField from {path}")


def cell_volumes(d):
    """The mesh's own cell volumes, written by
        postProcess -func writeCellVolumes -region fluid -time 0
    so that neither the cell ordering nor the grading is reconstructed here."""
    return read_field(os.path.join(d, "0", "fluid", "V"))


def main():
    sys.path.insert(0, HERE)
    times = sorted((float(t), t) for t in os.listdir(HERE)
                   if re.fullmatch(r"\d+(\.\d+)?", t)
                   and os.path.isdir(os.path.join(HERE, t, "fluid")))
    if len(times) < 2:
        raise SystemExit("fewer than two time directories: run Allrun first")

    V = cell_volumes(HERE)
    ok = True
    rows = []
    for tv, tn in times:
        d = os.path.join(HERE, tn, "fluid")
        f = {}
        for n in ("C_Ca", "C_S", "C_Hex", "C_Oex", "calciteMoles",
                  "precipitationRate", "Omega", "scaleThickness"):
            p = os.path.join(d, n)
            f[n] = read_field(p) if os.path.exists(p) else None
        def total(name):
            a = f[name]
            if a is None:
                return float("nan")
            if len(a) == 1:
                a = a*len(V)
            return sum(c*v for c, v in zip(a, V))
        rows.append(dict(
            t=tv,
            NCa=total("C_Ca"), NS=total("C_S"),
            NHex=total("C_Hex"), NOex=total("C_Oex"),
            Ndep=total("calciteMoles"),
            rmax=max(f["precipitationRate"]) if f["precipitationRate"] else 0.0,
            rmin=min(f["precipitationRate"]) if f["precipitationRate"] else 0.0,
            omin=min(f["Omega"]) if f["Omega"] else float("nan"),
            omax=max(f["Omega"]) if f["Omega"] else float("nan"),
            dmax=max(f["scaleThickness"]) if f["scaleThickness"] else 0.0))

    # PhreeqcRM re-equilibrates the hand-written initial composition on its
    # first call, and the deposit fields do not exist at t = 0, so the balance
    # is taken from the first written time at which every field is present.
    rows = [r for r in rows if not math.isnan(r["Ndep"])
            and not math.isnan(r["omin"])]
    if len(rows) < 2:
        raise SystemExit("fewer than two complete time directories")
    r0 = rows[0]
    print()
    print("=== F-18 verification 2 and 3: gypsum in a closed isothermal box ===")
    print()
    print("  t(s)   Omega_min  Omega_max   rate_max      N_Ca(mol)     "
          "N_dep(mol)   delta(um)")
    for r in rows:
        print(f"  {r['t']:5.1f}  {r['omin']:9.5f}  {r['omax']:9.5f}  "
              f"{r['rmax']:.4e}  {r['NCa']:.12e}  {r['Ndep']:.12e}  "
              f"{r['dmax']*1e6:9.5f}")

    print()
    # --- Check 1: rate sign and monotone extent -----------------------------
    pos = all(r["rmax"] > 0 for r in rows[1:])
    nonneg = all(r["rmin"] >= 0 for r in rows)
    mono = all(rows[i]["Ndep"] >= rows[i-1]["Ndep"] - 1e-18
               for i in range(1, len(rows)))
    supers = all(r["omin"] > 1.0 for r in rows)
    c1 = pos and nonneg and mono and supers
    ok &= c1
    print(f"  [{'PASS' if c1 else 'FAIL'}] check 1  the rate is positive "
          f"wherever Omega > 1 (min Omega {min(r['omin'] for r in rows):.5f}), "
          f"never negative, and the reaction extent is monotone")

    # --- Check 2: calcium and sulphur balances -----------------------------
    # The species fields are moles per unit CELL volume, obtained from the
    # library's moles per litre of SOLUTION.  Gypsum takes two waters per mole
    # out of that solution, so the solution shrinks while the cell does not,
    # and a fixed-cell-volume inventory therefore drifts upward even when moles
    # are conserved exactly.  Calcite removes no water and cannot show this.
    # The correction is the fractional water volume the deposit has taken:
    #     f_w(t) = 2 (n_dep(t) - n_dep(t0)) M_w / (rho_w V_fluid)
    # and the true inventory is the apparent one times (1 - f_w).
    M_W = 0.018015          # kg/mol, water
    RHO_W = 971.8           # kg/m3, water at 80 degC
    Vf = sum(V)
    for r in rows:
        r["fw"] = 2.0*(r["Ndep"] - r0["Ndep"])*M_W/(RHO_W*Vf)

    for el, key in (("calcium", "NCa"), ("sulphur", "NS")):
        base = r0[key] + r0["Ndep"]
        raw = max(abs((r[key] + r["Ndep"] - base)/base) for r in rows)
        cor = max(abs((r[key]*(1.0 - r["fw"]) + r["Ndep"] - base)/base)
                  for r in rows)
        c = cor < TOL
        ok &= c
        print(f"  [{'PASS' if c else 'FAIL'}] check 2  {el:8s} solution plus "
              f"deposit closes to {cor:.3e} of the initial inventory once the "
              f"water of crystallisation is accounted for (criterion "
              f"{TOL:.0e}); {raw:.3e} without it")

    # --- Check 3: the two waters gypsum removes ----------------------------
    # The uncorrected drift of check 2 IS the water of crystallisation, and
    # this check says so quantitatively: the drift the deposit predicts against
    # the drift the run shows.
    dep = rows[-1]["Ndep"] - r0["Ndep"]
    if dep <= 0:
        print("  [FAIL] check 3  no deposit formed")
        ok = False
    else:
        base = r0["NCa"] + r0["Ndep"]
        obs = (rows[-1]["NCa"] + rows[-1]["Ndep"] - base)/base
        pred = rows[-1]["fw"]*rows[-1]["NCa"]/base
        rel = abs(obs - pred)/abs(pred)
        c = rel < 0.10
        ok &= c
        print(f"  [{'PASS' if c else 'FAIL'}] check 3  the water of "
              f"crystallisation: the calcium inventory drifts {obs:+.4e} "
              f"against {pred:+.4e} predicted from two waters per mole of "
              f"gypsum, relative {rel:.3e} (criterion 1e-01)")
        print(f"         {dep:.6e} mol of gypsum removes "
              f"{2*dep*M_W/RHO_W:.4e} m3 of water from a "
              f"{Vf:.4e} m3 domain, that is {rows[-1]['fw']:.4e} of it")

    # --- Stoichiometry, reported and not scored ----------------------------
    dCa = rows[-1]["NCa"] - r0["NCa"]
    dS = rows[-1]["NS"] - r0["NS"]
    dO = rows[-1]["NOex"] - r0["NOex"]
    dH = rows[-1]["NHex"] - r0["NHex"]
    print(f"  [INFO] per mole of gypsum deposited: calcium {-dCa/dep:.6f}, "
          f"sulphur {-dS/dep:.6f}, excess oxygen {-dO/dep:.4f} "
          f"(4 from the sulphate), excess hydrogen {dH/dep:+.4f}")
    print("         the excess hydrogen and oxygen are charge-balance and "
          "speciation quantities, not stoichiometric ones, and are reported "
          "rather than scored")

    print()
    print("=== OVERALL:", "PASS" if ok else "FAIL", "===")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
