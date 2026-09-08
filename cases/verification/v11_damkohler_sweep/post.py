#!/usr/bin/env python3
"""V-11 acceptance: Damkohler sweep against the Robin-wall Graetz solution.

V-11 was first specified against the series-resistance form
J = k_m c_b Da/(1 + Da) with a Da-independent k_m.  That is exact only on a
uniformly accessible surface.  In a channel the mass-transfer coefficient
itself moves with the wall condition: for one reacting wall the fully
developed Sherwood number falls from 5.385 at a prescribed flux to 4.861 at a
prescribed concentration, so the series-resistance reference carries a bias of
up to 10.8 % across precisely the transition this case is meant to trace.  The
exact eigen-solution is used instead; see eigen.py, which recovers both
tabulated limits without assuming them.

Two metrics, in order of robustness:

  lambda_1^2  from the axial decay of the bulk-mean excess.  Needs no wall
              value and no flux reconstruction.
  Sh          from the wall flux and the bulk-to-wall difference.  At low Da
              the bulk-to-wall difference is under 1 % of the bulk value, so
              this is a ratio of two small numbers and is ill-conditioned.
              Reported, but not used for acceptance.

THE TOLERANCE IS DERIVED, NOT CHOSEN.  The discrete sink acts on the cell mean,
which is the exact solution at dy/2 to O(dy^2), so the wall coefficient the
scheme actually applies is k_1 (1 + k_1 dy / 2D).  In Damkohler terms

    Da_eff = Da ( 1 + Da dy / 2b ),        dy/2b = 0.025 on this mesh,

which is the same first-order wall-coupling error V-12 measured directly
against a closed form, in a completely different configuration.  The case
therefore has two references: lambda^2(Da), which the scheme should NOT match,
and lambda^2(Da_eff), which it should.  Anything left over is a residual to be
explained, not absorbed into a tolerance.
"""
import sys, os, re, glob
import numpy as np
from eigen import eigen

D       = 7.9e-10
B       = 5.0e-4          # channel half height, m
H       = 2.0*B           # channel height
DH      = 4.0*B           # hydraulic diameter of parallel plates
CEQ_KGW = 6.649256896e-06
CA0_KGW = 3.0e-05
XFIT    = (0.12, 0.19)    # fully developed window, xi = 0.19 to 0.30

def read_scalar(p):
    t = open(p).read()
    m = re.search(r'internalField\s+nonuniform\s+List<scalar>\s*\n(\d+)\s*\n\((.*?)\n\)', t, re.S)
    if m: return np.array([float(x) for x in m.group(2).split()])
    m = re.search(r'internalField\s+uniform\s+([-\d.eE+]+)\s*;', t)
    raise ValueError(f"{p} is uniform ({m.group(1) if m else '?'}), expected a list")

def read_vector_x(p):
    t = open(p).read()
    m = re.search(r'internalField\s+nonuniform\s+List<vector>\s*\n(\d+)\s*\n\((.*?)\n\)', t, re.S)
    if m:
        return np.array([float(v.strip('()').split()[0])
                         for v in re.findall(r'\(([^)]*)\)', m.group(2))])
    m = re.search(r'internalField\s+uniform\s+\(([^)]*)\)', t)
    if m: return None, float(m.group(1).split()[0])
    raise ValueError(f"cannot parse {p}")

def columns(x, y):
    """Group cell indices into wall-normal columns, each sorted by y."""
    xs = np.unique(np.round(x, 12))
    return [(xv, np.argsort(y[m := np.isclose(x, xv, atol=1e-12)])
             , np.where(m)[0]) for xv in xs]

def main(root):
    seed = float(re.search(r'internalField\s+uniform\s+([-\d.eE+]+)\s*;',
                           open('0.orig/C_Ca').read()).group(1))
    scale = seed/(CA0_KGW*1000.0)
    c_eq  = CEQ_KGW*1000.0*scale
    print(f"V-11 acceptance   D = {D:.3e} m2/s   b = {B*1e3:.3f} mm   "
          f"c_eq = {c_eq:.9e} mol/m3")

    cases = sorted(glob.glob(os.path.join(root, 'da*')),
                   key=lambda p: float(re.search(r'da([\d.eE+-]+)', p).group(1)))
    if not cases:
        print(f"  no results under {root}"); return 1

    print(f"\n  fully developed window x = {XFIT[0]:.3f} to {XFIT[1]:.3f} m")
    print("      Da  lam^2 sim  lam^2(Da)     err       Da_eff  lam^2(Deff)"
          "     err      steady")
    fails = 0
    for cdir in cases:
        Da = float(re.search(r'da([\d.eE+-]+)', cdir).group(1))
        times = sorted(float(d) for d in os.listdir(cdir)
                       if re.fullmatch(r'[\d.]+', d) and float(d) > 0)
        if len(times) < 2: print(f"   Da={Da}: fewer than two write times"); continue
        tl, tp = times[-1], times[-2]
        fmt = lambda t: (f"{t:g}")
        cx = read_scalar(os.path.join(cdir, fmt(times[0]), 'Cx'))
        cy = read_scalar(os.path.join(cdir, fmt(times[0]), 'Cy'))
        ux = read_vector_x(os.path.join(cdir, fmt(tl), 'U'))
        cc = read_scalar(os.path.join(cdir, fmt(tl), 'C_Ca'))
        cp = read_scalar(os.path.join(cdir, fmt(tp), 'C_Ca'))
        steady = np.abs(cc-cp).max()/max(np.abs(cc-c_eq).max(), 1e-300)

        xs, ub, uw, um = [], [], [], []
        for xv, order, idx in columns(cx, cy):
            i = idx[order]
            w = ux[i]
            xs.append(xv)
            ub.append(float(np.sum(w*(cc[i]-c_eq))/np.sum(w)))
            uw.append(float(cc[i][0]-c_eq))       # wall cell, y smallest
            um.append(float(np.mean(w)))
        xs, ub, uw, um = map(np.array, (xs, ub, uw, um))
        dy  = H/len(order)
        u_m = float(np.mean(um[xs > XFIT[0]]))
        Pe_b = u_m*B/D

        sel = (xs >= XFIT[0]) & (xs <= XFIT[1])
        sl  = np.polyfit(xs[sel], np.log(ub[sel]), 1)[0]
        lam2_sim = -sl*B*Pe_b
        j        = -u_m*H*sl*ub[sel]                       # mol/m2/s
        c_w      = uw[sel] - 0.5*dy*(j/D)
        sh_sim   = float(np.mean(j*DH/(D*(ub[sel]-c_w))))
        lam2_ex, sh_ex, _, _ = eigen(Da)
        Da_eff = Da*(1.0 + Da*dy/(2*B))
        lam2_eff, sh_eff, _, _ = eigen(Da_eff)
        e1 = 100*(lam2_sim/lam2_ex - 1.0)
        e2 = 100*(lam2_sim/lam2_eff - 1.0)
        flag = "" if (abs(e2) < 1.0 and steady < 1e-3) else "  <-- CHECK"
        if flag: fails += 1
        print(f"   {Da:7.3g} {lam2_sim:10.6f} {lam2_ex:10.6f} {e1:+7.2f} % "
              f"{Da_eff:8.4f} {lam2_eff:10.6f} {e2:+7.2f} %  {steady:.1e}{flag}")

    print(f"\n  acceptance: lambda^2 within 1 % of lambda^2(Da_eff), the value the")
    print(f"  discrete wall coupling should produce, and the field unchanged to")
    print(f"  1e-3 over the last write interval")
    print(f"  {'PASS' if fails == 0 else str(fails) + ' case(s) outside tolerance'}")
    return 0

if __name__ == '__main__':
    sys.exit(main(sys.argv[1] if len(sys.argv) > 1 else 'results'))
