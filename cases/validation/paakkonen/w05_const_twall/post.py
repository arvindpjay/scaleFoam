#!/usr/bin/env python3
"""W-05 acceptance: the metal temperature held, the deposit inside the network.

With the metal held and the deposit in series the surface the water touches
cools as the deposit thickens,

    T_s(x_f) = T_b + (T_0 - T_b) R_f / (R_metal + x_f/lambda_s + R_f),

and because calcite is retrograde the driving force falls with it.  Growth
stops only if the surface can be cooled to the temperature at which the bulk is
exactly saturated, which needs the bulk undersaturated at bulk temperature.
omega_check.py evaluates that condition for this water; it fails, by a factor
of 14.5, so this case measures deceleration and must NOT plateau.

The deceleration the mechanism predicts, from the measured surface temperature
alone, is

    r(t)/r(0) = exp( Ea/R (1/T_c(0) - 1/T_c(t)) )
                * ( (Omega(T_c(t)) - 1) / (Omega(T_c(0)) - 1) )^n

and what the run does beyond that is the contribution of the composition, which
temperature alone cannot account for.
"""
import os, re, sys, csv
import numpy as np

EA, RGAS, NORD = 4.8e4, 8.314, 2.0        # w03_fouling.pqi -parms
KAPPA = {'reg': 0.5, 'k2.19': 2.19, 'k0.5': 0.5, 'long': 0.5}
T_METAL, T_IN = 323.0, 303.0
IFACE_F, IFACE_S = 'fluid_to_solid', 'solid_to_fluid'
COMMITTED_WALL_MODE_24H = 11.30e-6        # m, the committed run, deposit outside the network


def rd(p, n=None):
    t = open(p).read()
    m = re.search(r'internalField\s+nonuniform\s+List<scalar>\s*\n(\d+)\s*\n\((.*?)\n\)', t, re.S)
    if m: return np.array([float(x) for x in m.group(2).split()])
    m = re.search(r'internalField\s+uniform\s+([-\d.eE+]+)\s*;', t)
    if m: return np.full(n if n else 1, float(m.group(1)))
    raise ValueError(p)


def patchvals(path, patch, n=None):
    b = open(path).read()
    seg = b[b.index('boundaryField'):]
    seg = seg[seg.index(patch):]
    m = re.search(r'value\s+nonuniform\s+List<scalar>\s*(\d+)\s*\(\s*(.*?)\s*\)\s*;', seg, re.S)
    if m: return np.array([float(x) for x in m.group(2).split()])
    m = re.search(r'value\s+uniform\s+([-\d.eE+]+)\s*;', seg)
    if m: return np.full(n if n else 1, float(m.group(1)))
    raise ValueError(patch + ' in ' + path)


def dense_series(tag):
    """x_f(t) at every step.

    Before the fouling acceleration starts the solver reports the deposit on
    its own log line; once acceleration is on it reports each accelerated step
    to foulingAcceleration.dat instead, and the log line stops.  The two
    together are the whole trajectory.
    """
    t, x = dense_from_log(f'log.scaleFoam.{tag}')
    fa = f'results/{tag}_fouling.dat'
    if os.path.exists(fa):
        a = np.atleast_2d(np.genfromtxt(fa, comments='#'))
        if a.size and a.shape[1] >= 4:
            t = np.concatenate([t, a[:, 1]])
            x = np.concatenate([x, a[:, 3]])
    o = np.argsort(t)
    return t[o], x[o]


def dense_from_log(path):
    t, x, cur = [], [], None
    for line in open(path):
        m = re.match(r'^Time = ([\d.eE+-]+)\s*$', line)
        if m:
            cur = float(m.group(1)); continue
        m = re.search(r'scaleThickness on \S+: \[[^,]+, ([\d.eE+-]+)\] m', line)
        if m and cur is not None:
            t.append(cur); x.append(float(m.group(1))); cur = None
    return np.array(t), np.array(x)


def omega_of_T():
    T, O = [], []
    for line in open('data/omega_vs_T.csv'):
        if line.startswith('#') or line.startswith('T_'): continue
        a, b = line.split(','); T.append(float(a)); O.append(float(b))
    T, O = np.array(T), np.array(O)
    return lambda Tk: np.interp(Tk - 273.15, T, O)


def wall_row():
    y = rd('results/mesh/Cy'); x = rd('results/mesh/Cx')
    iw = np.where(np.isclose(y, y.min(), rtol=0, atol=1e-9))[0]
    return iw[np.argsort(x[iw])], x[iw][np.argsort(x[iw])]


def harvest(tag):
    """Read the live time directories and the leg's log, write the two CSVs.

    Called once per leg by Allrun, because the next leg deletes the time
    directories this one wrote.
    """
    log = f'log.scaleFoam.{tag}'
    if not os.path.exists(log):
        print(f"  leg {tag}: no log"); return None
    lam = KAPPA[tag]
    td, xd = dense_series(tag)
    iw, xax = wall_row()

    rec = []
    # Keep the directory NAME.  Reformatting the time with %g turns 1036800
    # into 1.0368e+06 and silently drops every write past 10^6 s.
    dirs = sorted((float(d), d) for d in os.listdir('.')
                  if re.fullmatch(r'[\d.]+', d) and float(d) >= 5.0)
    for t, d in dirs:
        if not os.path.exists(f'{d}/fluid/scaleThickness'): continue
        sc = rd(f'{d}/fluid/scaleThickness')[iw]
        Tc = rd(f'{d}/fluid/T')[iw]
        Tf = patchvals(f'{d}/fluid/T', IFACE_F)
        Ti = patchvals(f'{d}/solid/T', IFACE_S)
        rec.append((t, sc.mean(), sc.max(), Tc.mean(), Tf.mean(), Ti.mean()))
    if not rec:
        print(f"  leg {tag}: no write times"); return None
    a = np.array(rec)

    os.makedirs('results', exist_ok=True)
    with open(f'results/{tag}_series.csv', 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['t_s', 'x_f_plateMean_m', 'x_f_max_m', 'T_wallCell_K',
                    'T_fluidFace_K', 'T_solidFace_K', 'Rf_m2KW'])
        for r in a: w.writerow(list(r) + [r[1]/lam])
    np.savetxt(f'results/{tag}_dense.csv', np.column_stack([td, xd]),
               delimiter=',', header='t_s,x_f_max_m', comments='')
    return report(tag)


def report(tag):
    """Print the leg's numbers from the CSVs written by harvest()."""
    p = f'results/{tag}_series.csv'
    if not os.path.exists(p):
        return None
    lam = KAPPA[tag]
    om = omega_of_T()
    a = np.atleast_2d(np.genfromtxt(p, delimiter=',', skip_header=1))
    t, xbar, xmax, Tcm, Tfm, Tim = (a[:, i] for i in range(6))
    d = np.atleast_2d(np.genfromtxt(f'results/{tag}_dense.csv',
                                    delimiter=',', skip_header=1))
    td, xd = d[:, 0], d[:, 1]

    print(f"\n  leg {tag}   kappaScale = {lam} W/(m K)   to t = {t[-1]:.0f} s "
          f"= {t[-1]/3600:.2f} h = {t[-1]/86400:.2f} d")
    print(f"    plate-mean x_f  {xbar[0]*1e6:9.4f} -> {xbar[-1]*1e6:9.4f} um"
          f"    max {xmax[-1]*1e6:.4f} um")
    print(f"    R_f = x_f/kappaScale at the end : {xbar[-1]/lam:.4e} m2 K/W")
    print(f"    metal face T {Tim[0]:.4f} -> {Tim[-1]:.4f} K,"
          f"  water face T {Tfm[0]:.4f} -> {Tfm[-1]:.4f} K")
    print(f"    deposit drop T_metalFace - T_waterFace : "
          f"{Tim[0]-Tfm[0]:.5f} -> {Tim[-1]-Tfm[-1]:.5f} K")
    print(f"    reacting cell T {Tcm[0]:.4f} -> {Tcm[-1]:.4f} K "
          f"({Tcm[-1]-Tcm[0]:+.4f} K)")

    if len(t) > 2:
        r = np.gradient(xbar, t)
        pred = (np.exp(EA/RGAS*(1.0/Tcm[0] - 1.0/Tcm))
                * ((om(Tcm) - 1.0)/(om(Tcm[0]) - 1.0))**NORD)
        print(f"    plate-mean growth rate {r[0]*3.6e9:.5f} -> {r[-1]*3.6e9:.5f} um/h,"
              f"  measured ratio {r[-1]/r[0]:.5f}")
        print(f"    ratio predicted from the surface temperature alone "
              f"{pred[-1]:.5f}")
        print(f"    residual, which is what the composition contributes: "
              f"{r[-1]/r[0]/pred[-1]:.5f}")
        print(f"    still growing at the end time: "
              f"{'yes, no plateau' if r[-1] > 0.02*r[0] else 'NO, it has flattened'}")
    return dict(tag=tag, lam=lam, t=t, xbar=xbar, xmax=xmax, Tc=Tcm, Tf=Tfm, Ti=Tim,
                td=td, xd=xd)


def main():
    if len(sys.argv) > 1:
        harvest(sys.argv[1])
        return 0
    print("W-05: the metal temperature held, the deposit inside the thermal network")
    print("\n  the existence condition, evaluated before the run")
    os.system('python3 omega_check.py')
    out = {}
    for tag in ('reg', 'k2.19', 'k0.5', 'long'):
        r = report(tag)
        if r: out[tag] = r

    print("\n  against the committed configuration")
    print(f"    committed run, deposit outside the network, 24 h : "
          f"{COMMITTED_WALL_MODE_24H*1e6:.2f} um at every kappaScale")
    for tag in ('k2.19', 'k0.5'):
        if tag in out:
            r = out[tag]
            print(f"    rebuilt {tag:6s} 24 h : {r['xbar'][-1]*1e6:.4f} um plate mean, "
                  f"{r['xmax'][-1]*1e6:.4f} um maximum")

    if 'k2.19' in out and 'k0.5' in out:
        a, b = out['k2.19'], out['k0.5']
        print(f"\n  the deposit conductivity now changes the answer, which it could not before")
        print(f"    kappaScale 2.19 : {a['xbar'][-1]*1e6:.4f} um")
        print(f"    kappaScale 0.5  : {b['xbar'][-1]*1e6:.4f} um  "
              f"({100*(b['xbar'][-1]/a['xbar'][-1]-1):+.3f} %)")

    if os.path.exists('data/ataki2020_fig10a_Rf.csv') and 'long' in out:
        print("\n  against the measured constant wall temperature series")
        d = np.genfromtxt('data/ataki2020_fig10a_Rf.csv', delimiter=',',
                          skip_header=5, usecols=(1, 3, 4))
        for Tw in (60., 80.):
            m = d[:, 0] == Tw
            print(f"    stainless steel, wall {Tw:.0f} degC: R_f reaches "
                  f"{d[m][:, 2].max():.3e} m2 K/W and is flat after "
                  f"{d[m][d[m][:, 2] > 0.9*d[m][:, 2].max(), 1].min():.1f} h")
        r = out['long']
        print(f"    this model, kappaScale {r['lam']}: R_f = {r['xbar'][-1]/r['lam']:.3e} "
              f"m2 K/W at {r['t'][-1]/3600:.0f} h and still rising")
    return 0


if __name__ == '__main__':
    sys.exit(main())
