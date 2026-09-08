#!/usr/bin/env python3
"""V-18 Q2 post-processing: the per-chemistry-call drift at a bare wall face."""
import os, re, sys, glob, math

CASE = os.path.dirname(os.path.abspath(__file__))
LEGS = ["base60", "match30", "noreset", "thread1", "interval10", "hot90",
        "soln60", "soln60w30", "noh2oreset"]
FIELDS = ["C_Ca", "C_C4", "C_Na", "C_Cl", "Omega", "T"]


def read_internal(path):
    """Return the internalField of an OpenFOAM volScalarField as a list."""
    with open(path) as f:
        txt = f.read()
    m = re.search(r"internalField\s+uniform\s+([-0-9.eE+]+)\s*;", txt)
    if m:
        return [float(m.group(1))]
    m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s*\n?\s*(\d+)\s*\(", txt)
    if not m:
        return None
    n = int(m.group(1))
    start = txt.index("(", m.end() - 1) + 1
    end = txt.index(")", start)
    vals = [float(v) for v in txt[start:end].split()]
    assert len(vals) == n, (path, len(vals), n)
    return vals


def times(leg):
    ds = []
    for d in os.listdir(os.path.join(CASE, "leg_" + leg)):
        try:
            ds.append((float(d), d))
        except ValueError:
            pass
    return [d for _, d in sorted(ds)]


def series(leg, field, cell):
    out = []
    for d in times(leg):
        p = os.path.join(CASE, "leg_" + leg, d, "fluid", field)
        if not os.path.exists(p):
            out.append((float(d), None))
            continue
        v = read_internal(p)
        out.append((float(d), v[cell] if v else None))
    return out


def n_chem_calls(leg):
    """Chemistry calls performed, counted in the log."""
    p = os.path.join(CASE, "leg_" + leg, "log.scaleFoam." + leg)
    if not os.path.exists(p):
        p = os.path.join(CASE, "log.scaleFoam." + leg)
    n = 0
    with open(p) as f:
        for line in f:
            if line.startswith("PhreeqcRM chemistry step for region fluid"):
                n += 1
    return n


WALL = 0   # cell 0 of the fluid region is the wall-adjacent cell

# The SOLUTION temperature the initial equilibration was made at, and the cell
# temperature, per leg [degC].  These are the two arguments of the Allrun.
LEG_TSOL = dict(base60=30.0, match30=30.0, noreset=30.0, thread1=30.0,
                interval10=30.0, hot90=30.0, soln60=60.0, soln60w30=60.0,
                noh2oreset=30.0)
LEG_TCELL = dict(base60=60.0, match30=30.0, noreset=60.0, thread1=60.0,
                 interval10=60.0, hot90=90.0, soln60=60.0, soln60w30=30.0,
                 noh2oreset=60.0)
# chemistryInterval x deltaT, the physical time one chemistry call covers [s]
LEG_CHEMDT = dict(base60=2.0, match30=2.0, noreset=2.0, thread1=2.0,
                  interval10=20.0, hot90=2.0, soln60=2.0, soln60w30=2.0,
                  noh2oreset=2.0)


def rho_w(t):
    """Density of air-free water at 1 atm, Kell (1975), t in degC, kg/m3."""
    num = (999.83952 + 16.945176 * t - 7.9870401e-3 * t ** 2
           - 46.170461e-6 * t ** 3 + 105.56302e-9 * t ** 4
           - 280.54253e-12 * t ** 5)
    return num / (1.0 + 16.879850e-3 * t)

print("=" * 78)
print("V-18 Q2: the bare-face drift.  A_r = 0, D = 1e-30 m2/s, no flow.")
print("Wall cell (fluid cell 0) totals over 600 s.")
print("=" * 78)
print()
hdr = ("leg", "calls", "Ca_0", "Ca_end", "Ca ratio", "C_0", "C_end",
       "C ratio", "%/call Ca", "%/call C")
print("| " + " | ".join(hdr) + " |")
print("|" + "---|" * len(hdr))

rows = {}
for leg in LEGS:
    if not os.path.isdir(os.path.join(CASE, "leg_" + leg)):
        continue
    ca = series(leg, "C_Ca", WALL)
    c4 = series(leg, "C_C4", WALL)
    nc = n_chem_calls(leg)
    ca0, cae = ca[0][1], ca[-1][1]
    c40, c4e = c4[0][1], c4[-1][1]
    rca = cae / ca0
    rc4 = c4e / c40
    pca = 100.0 * (1.0 - rca ** (1.0 / nc)) if nc else float("nan")
    pc4 = 100.0 * (1.0 - rc4 ** (1.0 / nc)) if nc else float("nan")
    rows[leg] = dict(calls=nc, ca=ca, c4=c4, rca=rca, rc4=rc4,
                     pca=pca, pc4=pc4)
    print(f"| {leg} | {nc} | {ca0:.6e} | {cae:.6e} | {rca:.6f} | "
          f"{c40:.6e} | {c4e:.6e} | {rc4:.6f} | {pca:.4f} | {pc4:.4f} |")

print()
print("Per-call factor over four early chemistry calls, against the")
print("density ratio of liquid water between the cell temperature and the")
print("SOLUTION temperature the initial equilibration was made at")
print("(Kell 1975 correlation for air-free water at 1 atm):")
print()
hdr2 = ("leg", "T_sol /degC", "T_cell /degC", "measured f",
        "rho_w(T_cell)/rho_w(T_sol)", "measured/predicted")
print("| " + " | ".join(hdr2) + " |")
print("|" + "---|" * len(hdr2))
for leg in rows:
    r = rows[leg]
    ca = dict(r["ca"])
    # Four chemistry calls, taken early enough that the composition has not
    # moved far from the equilibrated state, and late enough to be clear of the
    # one-time jump at t = 0 when PhreeqcRM first overwrites the initial field.
    dtc = LEG_CHEMDT[leg]
    t1, t2 = 2.0 * dtc, 6.0 * dtc
    f = (ca[t2] / ca[t1]) ** 0.25
    Tsol = LEG_TSOL[leg]
    Tcell = LEG_TCELL[leg]
    pred = rho_w(Tcell) / rho_w(Tsol)
    print(f"| {leg} | {Tsol:.1f} | {Tcell:.1f} | {f:.6f} | {pred:.6f} | "
          f"{f/pred:.4f} |")

print()
print("Ratio of the absolute losses, C to Ca (calcite stoichiometry would be 1;")
print("the ratio of the initial concentrations is "
      f"{rows['base60']['c4'][0][1] / rows['base60']['ca'][0][1]:.1f}):")
for leg, r in rows.items():
    dca = r["ca"][0][1] - r["ca"][-1][1]
    dc4 = r["c4"][0][1] - r["c4"][-1][1]
    ratio = dc4 / dca if abs(dca) > 0 else float("nan")
    print(f"  {leg:11s}  dCa = {dca:.6e}  dC = {dc4:.6e}  dC/dCa = {ratio:.1f}")

print()
print("Omega at the wall cell, first written value and last:")
for leg in rows:
    om = [p for p in series(leg, "Omega", WALL) if p[1] is not None]
    if len(om) < 2:
        continue
    o0, oe = om[1][1], om[-1][1]
    rel = f"{100.0 * (oe / o0 - 1.0):+.2f} %" if o0 else "n/a"
    print(f"  {leg:11s}  Omega {o0:.6f} -> {oe:.6f}   ({rel})")
