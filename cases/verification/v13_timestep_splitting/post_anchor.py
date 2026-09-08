#!/usr/bin/env python3
"""V-13 (A-13): wall error and L_infinity at the anchor's own mesh, against the
same Danckwerts closed form V-12 and the original V-13 family use.

Two uses:

    python3 post_anchor.py results/dt_SNIA_chem1.0_i10
        Per-run diagnostic (wall error, L2, L_inf at t = 600 s), used by
        Allrun for the progress log.

    python3 post_anchor.py
        Scans every results/dt_*_i*/ny* directory this case has produced and
        prints the summary table: wall error and L_inf per (scheme, dt_chem,
        chemistryInterval), the SNIA observed order within each interval
        group, and the interval-10-vs-1 difference at fixed dt_chem (the
        asymmetric-Strang question, F-3).

The reference chemistry, A_r and c_eq are V-12/V-13's own (pH 10 water,
n = 1); see v12_surface_reaction_diffusion/README.md for the derivation.
dy is read from the mesh's own cell centres, not assumed from LY/Ny, so the
result does not depend on exactly hitting a target Ny.
"""
import sys, os, re, glob
import numpy as np
from scipy.special import erf, erfcx

D       = 7.9e-10             # m2/s, C_Ca molecular diffusivity (isothermal)
A_r     = 7.629762735e-09     # mol/m2/s, PARM(1)
CEQ_KGW = 6.649256896e-06     # mol/kgw, PHREEQC, SI(Calcite) = 0
CA0_KGW = 3.0e-05             # mol/kgw, SOLUTION 1
TEND    = 600.0

TAG_RE = re.compile(r'dt_(SNIA|Strang)_chem([0-9.]+)_i(\d+)$')


def analytic(y, t, kr, D=D):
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
        return np.array([float(m.group(1))])
    raise ValueError(f"cannot parse {path}")


def uniform_value(path):
    m = re.search(r'internalField\s+uniform\s+([-\d.eE+]+)\s*;', open(path).read())
    return float(m.group(1)) if m else None


def profile(vals, y):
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


def chem_constants():
    seed = uniform_value('0.orig/C_Ca')
    scale = seed/(CA0_KGW*1000.0)
    c_eq  = CEQ_KGW*1000.0*scale
    u0    = seed - c_eq
    kr    = A_r/c_eq
    return seed, c_eq, u0, kr


def wall_and_linf(rdir, kr, c_eq, u0):
    ycen = read_field(os.path.join(rdir, '0', 'Cy'))
    c = read_field(os.path.join(rdir, str(int(TEND)), 'C_Ca'))
    y, cy = profile(c, ycen)
    un = (cy - c_eq)/u0
    ue = analytic(y, TEND, kr)
    werr = (un[0]-ue[0])/ue[0]
    linf = np.max(np.abs(un-ue))/np.max(np.abs(ue))
    l2   = np.linalg.norm(un-ue)/np.linalg.norm(ue)
    dy   = y[1]-y[0]
    return dy, werr, l2, linf


def one(root):
    seed, c_eq, u0, kr = chem_constants()
    print(f"V-13 anchor acceptance   D = {D:.3e} m2/s   A_r = {A_r:.6e} mol/m2/s")
    print(f"  c_eq = {c_eq:.9e} mol/m3   u0 = {u0:.9e} mol/m3   "
          f"k_r = {kr:.9e} m/s")
    nydirs = sorted(glob.glob(os.path.join(root, 'ny*')))
    if not nydirs:
        print(f"  no results under {root}"); return 1
    for m in nydirs:
        ny = int(re.search(r'ny(\d+)', m).group(1))
        dy, werr, l2, linf = wall_and_linf(m, kr, c_eq, u0)
        print(f"\n  Ny = {ny}   dy = {dy*1e6:.4f} um")
        print(f"     t = {TEND:.0f} s   L2(rel) = {100*l2:.4f} %   "
              f"L_inf(rel) = {100*linf:.4f} %   wall err = {100*werr:+.4f} %")
    return 0


def summary(root='results'):
    seed, c_eq, u0, kr = chem_constants()
    rows = []
    for d in sorted(glob.glob(os.path.join(root, 'dt_*_i*'))):
        m = TAG_RE.search(os.path.basename(d))
        if not m:
            continue
        scheme, chemdt, interval = m.group(1), float(m.group(2)), int(m.group(3))
        nydirs = glob.glob(os.path.join(d, 'ny*'))
        if not nydirs:
            continue
        dy, werr, l2, linf = wall_and_linf(nydirs[0], kr, c_eq, u0)
        dt = chemdt/interval
        rows.append(dict(scheme=scheme, chemdt=chemdt, interval=interval,
                          dt=dt, dy=dy, werr=werr, l2=l2, linf=linf))
    if not rows:
        print(f"no anchor results under {root}"); return 1

    dy = rows[0]['dy']
    print(f"V-13 anchor summary   dy1 = {dy*1e6:.4f} um   D = {D:.3e} m2/s")
    print(f"\n{'scheme':7s} {'dt_chem':>8s} {'interval':>8s} {'D dtchem/dy^2':>14s} "
          f"{'wall err %':>11s} {'L2 %':>9s} {'Linf %':>9s}")
    for r in sorted(rows, key=lambda r: (r['scheme'], -r['interval'], -r['chemdt'])):
        dc = D*r['chemdt']/dy**2
        print(f"{r['scheme']:7s} {r['chemdt']:8.3g} {r['interval']:8d} {dc:14.4f} "
              f"{100*r['werr']:11.4f} {100*r['l2']:9.4f} {100*r['linf']:9.4f}")

    def get(scheme, interval, chemdt):
        for r in rows:
            if r['scheme'] == scheme and r['interval'] == interval and abs(r['chemdt']-chemdt) < 1e-9:
                return r
        return None

    print("\nSNIA observed order (successive-difference ratio, theory 2), by interval group")
    for interval in (10, 1):
        errs = [get('SNIA', interval, c)['werr'] for c in (1.0, 0.5, 0.25, 0.1)
                if get('SNIA', interval, c)]
        if len(errs) >= 3:
            d1 = errs[0]-errs[1]; d2 = errs[1]-errs[2]
            r12 = d1/d2 if d2 else float('nan')
            print(f"  interval {interval:2d}: errors {['%.4f'%(100*e) for e in errs]} %   "
                  f"ratio(1.0/0.5 : 0.5/0.25) = {r12:.3f}")
            if len(errs) == 4:
                d3 = errs[2]-errs[3]
                r23 = d2/d3 if d3 else float('nan')
                print(f"             ratio(0.5/0.25 : 0.25/0.1) = {r23:.3f}")

    print("\nStrang: interval 10 (as-built, asymmetric) vs interval 1 (symmetric) at fixed dt_chem")
    for c in (1.0, 0.5, 0.25, 0.1):
        r10 = get('Strang', 10, c); r1 = get('Strang', 1, c)
        if r10 and r1:
            print(f"  dt_chem = {c:4.2g} s   i=10: {100*r10['werr']:+8.4f} %   "
                  f"i=1: {100*r1['werr']:+8.4f} %   "
                  f"difference {100*(r10['werr']-r1['werr']):+8.4f} pp")

    print("\nSNIA: interval 10 vs interval 1 at fixed dt_chem (transport substep effect)")
    for c in (1.0, 0.5, 0.25, 0.1):
        r10 = get('SNIA', 10, c); r1 = get('SNIA', 1, c)
        if r10 and r1:
            print(f"  dt_chem = {c:4.2g} s   i=10: {100*r10['werr']:+8.4f} %   "
                  f"i=1: {100*r1['werr']:+8.4f} %   "
                  f"difference {100*(r10['werr']-r1['werr']):+8.4f} pp")

    prod = get('SNIA', 10, 1.0)
    if prod:
        print(f"\nAnchor production setting (dt_chem = 1 s, SNIA, chemistryInterval 10): "
              f"wall error {100*prod['werr']:+.4f} %,  L_inf {100*prod['linf']:.4f} %")
    return 0


if __name__ == '__main__':
    if len(sys.argv) > 1:
        sys.exit(one(sys.argv[1]))
    else:
        sys.exit(summary())
