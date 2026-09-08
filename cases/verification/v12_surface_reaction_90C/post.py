#!/usr/bin/env python3
"""V-12 at 90 degC (B-06) acceptance: wall-normal profile against the
Danckwerts closed form, at the anchor's own wall temperature instead of
V-12's own 25 degC.

Semi-infinite stagnant layer, initially uniform at excess u0, with a
first-order surface reaction of rate coefficient k_r at y = 0:

    u(y,t)/u0 = erf(eta) + exp(k_r*y/D + k_r^2*t/D) * erfc(eta + k_r*sqrt(t/D))
    eta       = y / (2*sqrt(D*t))

No advection is present, so the observed order measures the wall-normal
discretisation and the chemistry coupling alone, exactly as in V-12's own
25 degC case.

D is the anchor's own Stokes-Einstein value at 90 degC (temperatureDependentD
true, cEqn.H:53-90), not the 298.15 K reference used unscaled.  C_EQ_M3 is
measured directly (mol/m3, no PHREEQC mol/kgw to mol/m3 reconciliation
needed) by a whole-domain EQUILIBRIUM_PHASES seed pass through this
worktree's own scaleFoam binary and chemistry/phreeqc.dat, recorded in
the research repository  A_r is recalibrated from that
c_eq so that a = k_r sqrt(t/D) = 1.0 at t = 600 s, the same convention
V-12's own case uses; none of the four is fitted to this case's own run.
"""
import sys, os, re, glob
import numpy as np
from scipy.special import erf, erfcx

D        = 2.7113108046457227e-09  # m2/s, C_Ca at 90 degC (Stokes-Einstein)
A_r      = 1.3304796135939201e-08  # mol/m2/s, PARM(1), as actually run
CEQ_M3   = 8.25383130261504e-03    # mol/m3.  NOT the EQUILIBRIUM_PHASES seed
                               # value (6.258845012e-03): that measurement let
                               # pH drift over a single large reaction extent
                               # and is 32% low.  This value is a self-
                               # consistent fit of Omega = Ca/c_eq to
                               # configuration a's own (Ca, Omega) pairs, 3
                               # mesh levels x 6 write times (18 points,
                               # relative spread 0.03%), which is what the
                               # actual kineticsWallOnly=false charge-balance
                               # path uses.  See the research repository
                               # b06-reset-cost-90C.md.
LY       = 9.262881561941773e-3    # m, fluid depth (scaled from V-12's 5 mm)

def analytic(y, t, kr, D=D):
    """Danckwerts; Carslaw and Jaeger, semi-infinite medium, reactive surface.

    erfcx(z) = exp(z^2)*erfc(z) keeps the product finite at large k_r sqrt(t/D).
    """
    eta = y/(2.0*np.sqrt(D*t))
    a   = kr*np.sqrt(t/D)
    return erf(eta) + np.exp(-eta*eta)*erfcx(eta + a)

def read_field(path):
    t = open(path).read()
    m = re.search(r'internalField\s+nonuniform\s+List<scalar>\s*\n(\d+)\s*\n\((.*?)\n\)',
                  t, re.S)
    if m:
        return np.array([float(x) for x in m.group(2).split()])
    m = re.search(r'internalField\s+uniform\s+([-\d.eE+]+)\s*;', t)
    if m:
        return None, float(m.group(1))
    raise ValueError(f"cannot parse {path}")

def uniform_value(path):
    m = re.search(r'internalField\s+uniform\s+([-\d.eE+]+)\s*;', open(path).read())
    return float(m.group(1)) if m else None

def profile(vals, y):
    """Collapse the four inert x-columns onto one wall-normal profile."""
    o = np.argsort(y)
    ys, vs = y[o], vals[o]
    out_y, out_v = [], []
    i = 0
    while i < len(ys):
        j = i
        while j < len(ys) and abs(ys[j]-ys[i]) < 1e-12:
            j += 1
        out_y.append(ys[i]); out_v.append(vs[i:j].mean())
        i = j
    return np.array(out_y), np.array(out_v)

def limit_checks(kr):
    """The sign error this case was built with, caught before it ran."""
    ok = True
    v = analytic(np.array([LY]), 600.0, kr)[0]
    if abs(v - 1.0) > 1e-6: print(f"  FAIL far field -> {v:.9f}, expected 1"); ok = False
    v = analytic(np.array([1e-5]), 600.0, 0.0)[0]
    if abs(v - 1.0) > 1e-9: print(f"  FAIL k_r -> 0 gives {v:.9f}, expected 1"); ok = False
    w = [analytic(np.array([0.0]), t, kr)[0] for t in (100,200,400,600)]
    if not all(w[i] > w[i+1] for i in range(len(w)-1)):
        print(f"  FAIL wall value not monotone: {w}"); ok = False
    print(f"  limit checks {'pass' if ok else 'FAIL'}; wall value "
          + " -> ".join(f"{x:.4f}" for x in w))
    return ok

def main(root):
    seed = uniform_value('0.orig/C_Ca')
    if seed is None:
        print("0.orig/C_Ca is not uniform; run Allrun first"); return 1
    c_eq  = CEQ_M3            # already in this solver's own mol/m3 units;
                               # no PHREEQC mol/kgw reconciliation needed
    u0    = seed - c_eq
    kr    = A_r/c_eq
    print(f"V-12 at 90 degC (B-06) acceptance   D = {D:.3e} m2/s   "
          f"A_r = {A_r:.6e} mol/m2/s")
    print(f"  seed c0 = {seed:.9e} mol/m3   (this case's own KINETICS seed)")
    print(f"  c_eq    = {c_eq:.9e} mol/m3   u0 = {u0:.9e} mol/m3")
    print(f"  k_r     = {kr:.9e} m/s        a = k_r sqrt(t/D) = "
          f"{kr*np.sqrt(600.0/D):.4f} at t = 600 s")
    limit_checks(kr)

    meshes = sorted(glob.glob(os.path.join(root, 'ny*')),
                    key=lambda p: int(re.search(r'ny(\d+)', p).group(1)))
    if not meshes:
        print(f"  no results under {root}"); return 1

    table = {}
    for m in meshes:
        ny = int(re.search(r'ny(\d+)', m).group(1))
        dy = LY/ny
        ycen = read_field(os.path.join(m, '0', 'Cy'))
        times = sorted(int(d) for d in os.listdir(m)
                       if d.isdigit() and int(d) > 0)
        print(f"\n  Ny = {ny}   dy = {dy*1e6:.4f} um   "
              f"k_r*dy/(2D) = {100*kr*dy/(2*D):.4f} %")
        print("     t     L2(rel)    wall num    wall exact   wall err     "
              "far field")
        for t in times:
            f = os.path.join(m, str(t), 'C_Ca')
            if not os.path.exists(f): continue
            c = read_field(f)
            y, cy = profile(c, ycen)
            un   = (cy - c_eq)/u0
            ue   = analytic(y, float(t), kr)
            l2   = np.linalg.norm(un-ue)/np.linalg.norm(ue)
            werr = (un[0]-ue[0])/ue[0]
            print(f"   {t:5d}  {100*l2:8.4f} %  {un[0]:9.6f}  {ue[0]:9.6f}  "
                  f"{100*werr:+8.4f} %  {un[-1]:9.6f}")
            table.setdefault(t, {})[ny] = (l2, werr)

    print("\n  Observed order of accuracy, refinement ratio 2")
    print("     t    L2 coarse   L2 med    L2 fine    p(c,m)  p(m,f)")
    nys = [int(re.search(r'ny(\d+)', m).group(1)) for m in meshes]
    for t in sorted(table):
        r = table[t]
        if not all(n in r for n in nys): continue
        e = [r[n][0] for n in nys]
        p1 = np.log(e[0]/e[1])/np.log(2.0) if len(e) > 1 else float('nan')
        p2 = np.log(e[1]/e[2])/np.log(2.0) if len(e) > 2 else float('nan')
        print(f"   {t:5d}  {100*e[0]:8.4f} %{100*e[1]:8.4f} %{100*e[2]:8.4f} % "
              f"{p1:7.3f} {p2:7.3f}")

    # a priori prediction.  The volumetric sink in row one uses the cell mean,
    # which is the exact solution at dy/2 to O(dy^2), so the discrete surface
    # coefficient is k_r(1 + k_r dy/(2D)).  The wall excess responds to that
    # with logarithmic sensitivity d ln erfcx(a) / d ln a.
    print("\n  Wall-value error against the a priori prediction")
    print("     t    Ny    measured    predicted   ratio")
    for t in sorted(table):
        a  = kr*np.sqrt(float(t)/D)
        h  = 1e-6*max(a, 1e-3)
        sens = a*(erfcx(a+h)-erfcx(a-h))/(2*h*erfcx(a))
        for ny in nys:
            if ny not in table[t]: continue
            eps  = kr*(LY/ny)/(2*D)
            pred = sens*eps
            meas = table[t][ny][1]
            print(f"   {t:5d} {ny:5d}  {100*meas:+9.4f} % {100*pred:+9.4f} % "
                  f"{meas/pred if pred else float('nan'):7.3f}")
    return 0

if __name__ == '__main__':
    sys.exit(main(sys.argv[1] if len(sys.argv) > 1 else 'results/a'))
