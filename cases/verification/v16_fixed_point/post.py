#!/usr/bin/env python3
"""V-16 acceptance: the constant wall temperature fixed point.

The metal temperature is held, the deposit is a series resistance, and the
temperature the rate law is handed falls as the deposit thickens:

    T_c(x) = T_b + P_c / (G + x),   G = kappa_s (R_s + R_f),
                                    P_c = (T_0 - T_b) kappa_s R_fc

With the manufactured saturation ratio Omega_m(T) = 1 + b (T - T*) the growth
law is autonomous and separable, so the reference is the exact quadrature

    t(x) = int_0^x ds / [ V_m A_r exp(-a/T_c(s)) (b (T_c(s) - T*))^n ],  a = E_a/R

Growth stops where T_c reaches T*, at

    x_inf = P_c / (T* - T_b) - G,

which contains no kinetic parameter and is positive only if T_b < T* < T_c(0).
Near the fixed point dx/dt = C (x_inf - x)^n, so the approach is exponential
for n = 1 and hyperbolic for n = 2.  The late-time exponent is what separates
driving-force extinction from a removal balance, which approaches its asymptote
exponentially whatever n is.

Usage:  post.py LEG TSTAR N AR DEV        (called by Allrun, one leg at a time)
        post.py                          (re-print the summary from results/)
"""
import sys, os, re, csv
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq, curve_fit

# --- the case, as built ----------------------------------------------------
VM   = 36.93e-6                  # m3/mol, calcite molar volume (solver constant)
RGAS = 8.314
EA   = 6.0e4                     # J/mol, PARM(2)
BSL  = 0.1                       # 1/K, PARM(5)
KSC  = 0.02                      # W/(m K), kappaScale
HF   = 1.0e-3                    # m, water layer
TS   = 2.0e-3                    # m, metal
KS   = 16.3                      # W/(m K), metal
NY   = 40
KF   = 8.0e-4*4182/5.43          # W/(m K), mu Cp / Pr
T0   = 360.0                     # K, held on the outer face of the metal
TB   = 320.0                     # K, held on the outer face of the water layer

DY   = HF/NY
RF   = HF/KF                     # deposit surface to bulk
RFC  = (HF - 0.5*DY)/KF          # wall-adjacent CELL CENTRE to bulk
RS   = TS/KS
G    = KSC*(RS + RF)
PC   = (T0 - TB)*KSC*RFC
PD   = (T0 - TB)*KSC*RF
A    = EA/RGAS
IFACE_F, IFACE_S = 'fluid_to_solid', 'solid_to_fluid'


def Tc(x):   return TB + PC/(G + x)
def Td(x):   return TB + PD/(G + x)
def x_inf(Tstar):  return PC/(Tstar - TB) - G


def rate(x, Ar, n, Tstar):
    T = Tc(x)
    d = BSL*(T - Tstar)
    return VM*Ar*np.exp(-A/T)*(d**n if d > 0.0 else 0.0)


def t_of_x(x, Ar, n, Tstar):
    return quad(lambda s: 1.0/rate(s, Ar, n, Tstar), 0.0, x, limit=500)[0]


def trajectory(Ar, n, Tstar, tmax):
    """x_f(t) of the same equation, by DOP853 with dense output.

    The quadrature t(x_f) is the closed form, but for n = 2 it DIVERGES at the
    plateau, so inverting it by bisection breaks down exactly where the case is
    most interesting.  The trajectory is obtained by integrating the equation
    instead, and the quadrature is used as the independent check on it at a
    thickness away from the singular endpoint (acceptance criterion 1).
    """
    return solve_ivp(lambda t, x: rate(x[0], Ar, n, Tstar), (0.0, tmax), [0.0],
                     rtol=1e-11, atol=1e-18, dense_output=True, method='DOP853')


def x_of_t(t, Ar, n, Tstar, sol=None):
    if t <= 0: return 0.0
    if sol is None:
        sol = trajectory(Ar, n, Tstar, t)
    return float(sol.sol(t)[0])


def C_approach(Ar, n, Tstar):
    """dx/dt -> C (x_inf - x)^n near the fixed point.  Omega_m' = b exactly."""
    xi = x_inf(Tstar)
    return VM*Ar*np.exp(-A/Tstar)*(BSL*PC/(G + xi)**2)**n


# --- readers ---------------------------------------------------------------
def rd(p, n=None):
    t = open(p).read()
    m = re.search(r'internalField\s+nonuniform\s+List<scalar>\s*\n(\d+)\s*\n\((.*?)\n\)', t, re.S)
    if m: return np.array([float(x) for x in m.group(2).split()])
    m = re.search(r'internalField\s+uniform\s+([-\d.eE+]+)\s*;', t)
    if m: return np.full(n if n else 1, float(m.group(1)))
    raise ValueError(p)


def patchvals(path, patch):
    b = open(path).read()
    seg = b[b.index('boundaryField'):]
    seg = seg[seg.index(patch):]
    m = re.search(r'value\s+nonuniform\s+List<scalar>\s*(\d+)\s*\(\s*(.*?)\s*\)\s*;', seg, re.S)
    if m: return np.array([float(x) for x in m.group(2).split()])
    m = re.search(r'value\s+uniform\s+([-\d.eE+]+)\s*;', seg)
    if m: return np.full(1, float(m.group(1)))
    raise ValueError(patch + ' in ' + path)


def dense_from_log(path):
    """(t, x_f) at every chemistry step, from the solver's own report line."""
    t, x, cur = [], [], None
    for line in open(path):
        m = re.match(r'^Time = ([\d.eE+-]+)\s*$', line)
        if m:
            cur = float(m.group(1)); continue
        m = re.search(r'scaleThickness on \S+: \[[^,]+, ([\d.eE+-]+)\] m', line)
        if m and cur is not None:
            t.append(cur); x.append(float(m.group(1))); cur = None
    return np.array(t), np.array(x)


def writes(dev):
    ts = sorted(float(d) for d in os.listdir('.')
                if re.fullmatch(r'[\d.]+', d) and float(d) > dev)
    return ts


# --- one leg ---------------------------------------------------------------
def evaluate(leg, Tstar, n, Ar, data):
    xi = x_inf(Tstar)
    exists = TB < Tstar < Tc(0.0)
    print(f"V-16 leg {leg}:  T* = {Tstar:.1f} K   n = {n:g}   A_r = {Ar:.4g} mol/(m2 s)")
    print(f"  network   R_s = {RS:.6e}  R_f = {RF:.6e}  R_fc = {RFC:.6e} m2 K/W")
    print(f"            G = {G*1e6:.4f} um   P_c = {PC:.9e} K m   P_d = {PD:.9e} K m")
    print(f"            T_c(0) = {Tc(0.0):.4f} K   T_d(0) = {Td(0.0):.4f} K   T_b = {TB:.1f} K")
    print(f"  existence condition  T_b < T* < T_c(0):  "
          f"{TB:.1f} < {Tstar:.1f} < {Tc(0.0):.2f}  ->  "
          f"{'HOLDS, a plateau exists' if exists else 'FAILS, no plateau exists'}")
    if exists:
        print(f"  x_inf = P_c/(T* - T_b) - G = {xi*1e6:.6f} um   "
              f"(kinetics-free: A_r, E_a and n cancel)")
        print(f"  C in dx/dt = C (x_inf - x)^n : {C_approach(Ar, n, Tstar):.6e}")
    else:
        floor = VM*Ar*np.exp(-A/TB)*(BSL*(TB - Tstar))**n
        print(f"  x_inf from the formula = {xi*1e6:.3f} um, not a thickness.  The rate")
        print(f"  falls instead to the floor {floor:.6e} m/s = {floor*3.6e9:.5f} um/h")

    tw, xw, Tcw, Tdw, Tiw, qw, td, xd = data

    # --- criterion 1: the quadrature against the integrated trajectory ------
    # Checked at a thickness away from the plateau, because for n = 2 the
    # quadrature diverges there and the comparison would be meaningless.
    sol = trajectory(Ar, n, Tstar, td[-1])
    xchk = 0.9*xi if exists else float(sol.sol(td[-1])[0])
    t_quad = t_of_x(xchk, Ar, n, Tstar)
    t_ode = brentq(lambda t: float(sol.sol(t)[0]) - xchk, 1e-9, td[-1],
                   xtol=1e-12, rtol=8.9e-16)
    c1 = abs(t_quad - t_ode)/t_ode
    print(f"\n  1. the quadrature t(x_f) against the integrated trajectory, "
          f"at x_f = {xchk*1e6:.6f} um")
    print(f"     quadrature {t_quad:.9f} s, DOP853 {t_ode:.9f} s, "
          f"{c1:.3e} relative   -> {'PASS' if c1 < 1e-8 else 'FAIL'}")

    # --- criterion 2: the trajectory ----------------------------------------
    xcfw = np.array([x_of_t(t, Ar, n, Tstar, sol) for t in tw])
    scale = xi if exists else xcfw[-1]
    err = np.abs(xw - xcfw)/scale
    print(f"\n  2. trajectory against the closed form")
    print("        t (s)      x_f sim (um)   x_f closed (um)   |dx|/x_ref")
    for t, a_, b_, e in zip(tw, xw, xcfw, err):
        print(f"     {t:9.0f}   {a_*1e6:12.6f}   {b_*1e6:14.6f}   {e*100:9.4f} %")
    c2 = err.max()
    print(f"     max = {c2*100:.4f} %   -> {'PASS' if c2 <= 0.01 else 'FAIL'} (<= 1 %)")

    res = {'leg': leg, 'c1': c1 < 1e-8, 'c2': c2 <= 0.01,
           'x_end': xd[-1], 'x_inf': xi, 'exists': exists, 'maxerr': c2}

    # --- criteria 3 to 5: the fixed point and the approach law --------------
    if exists:
        frac = xd[-1]/xi
        late = (td > 0.5*td[-1]) & (xi - xd > 0.0)
        gap = xi - xd[late]
        tl = td[late]
        if n == 2:
            f3 = lambda t, xinf, C, D: xinf - 1.0/(C*t + D)
            p0 = (xi, C_approach(Ar, n, Tstar), 1.0/xi)
        else:
            f3 = lambda t, xinf, C, D: xinf - D*np.exp(-C*t)
            p0 = (xi, C_approach(Ar, n, Tstar), xi)
        popt, _ = curve_fit(f3, tl, xd[late], p0=p0, maxfev=40000)
        xfit = popt[0]; Cfit = popt[1]
        c3a = abs(frac - 1.0); c3b = abs(xfit/xi - 1.0)
        print(f"\n  3. the plateau")
        print(f"     x_f at t = {td[-1]:.0f} s : {xd[-1]*1e6:.6f} um = "
              f"{100*frac:.4f} % of x_inf   -> {'PASS' if c3a <= 0.02 else 'FAIL'} (2 %)")
        print(f"     x_inf fitted from the run alone : {xfit*1e6:.6f} um, "
              f"{100*c3b:+.4f} % from the closed form"
              f"   -> {'PASS' if c3b <= 0.02 else 'FAIL'} (2 %)")

        Cpred = C_approach(Ar, n, Tstar)
        if n == 2:
            yy = 1.0/gap
            sl, ic = np.polyfit(tl, yy, 1)
            R2 = 1 - np.sum((yy - (sl*tl + ic))**2)/np.sum((yy - yy.mean())**2)
            lab = "1/(x_inf - x_f) against t"
        else:
            yy = np.log(gap)
            sl, ic = np.polyfit(tl, yy, 1); sl = -sl
            R2 = 1 - np.sum((yy - (-sl*tl + ic))**2)/np.sum((yy - yy.mean())**2)
            lab = "ln(x_inf - x_f) against t"
        cslope = abs(sl/Cpred - 1.0)
        # local log-log exponent over the last half decade
        half = (td > td[-1]/10**0.5) & (xi - xd > 0.0)
        expo = np.polyfit(np.log(td[half]), np.log(xi - xd[half]), 1)[0]
        expect = -1.0/(n - 1) if n > 1 else None
        print(f"\n  4. the approach law   ({lab})")
        print(f"     fitted rate constant {sl:.6e}, predicted {Cpred:.6e}, "
              f"ratio {sl/Cpred:.5f}   -> {'PASS' if cslope <= 0.05 else 'FAIL'} (5 %)")
        print(f"     R^2 = {R2:.8f}   -> {'PASS' if R2 > 0.999 else 'FAIL'} (> 0.999)")
        if expect is None:
            print(f"     local log-log slope over the last half decade: {expo:.4f} "
                  f"(exponential approach: it falls without bound, no fixed value)")
            c4 = cslope <= 0.05 and R2 > 0.999
        else:
            ok = abs(expo - expect) <= 0.1
            print(f"     local log-log slope over the last half decade: {expo:.4f}, "
                  f"predicted {expect:.1f}   -> {'PASS' if ok else 'FAIL'} (+/- 0.1)")
            c4 = cslope <= 0.05 and R2 > 0.999 and ok
        res.update({'c3': c3a <= 0.02 and c3b <= 0.02, 'c4': c4,
                    'x_fit': xfit, 'slope': sl, 'Cpred': Cpred, 'R2': R2, 'expo': expo})
    else:
        floor = VM*Ar*np.exp(-A/TB)*(BSL*(TB - Tstar))**n
        k = max(3, len(td)//200)
        dxdt = np.gradient(xd, td)
        r0, rend = dxdt[k], dxdt[-k]
        xiA = x_inf(345.0)
        print(f"\n  6. no plateau")
        print(f"     x_f at t = {td[-1]:.0f} s : {xd[-1]*1e6:.4f} um, against leg A's "
              f"x_inf of {xiA*1e6:.4f} um   -> "
              f"{'PASS' if xd[-1] > xiA else 'FAIL'} (growth passes it)")
        print(f"     dx/dt fell from {r0*3.6e9:.5f} to {rend*3.6e9:.5f} um/h, "
              f"a factor of {r0/rend:.2f}")
        print(f"     analytic floor {floor*3.6e9:.5f} um/h; the run is still "
              f"{rend/floor:.2f} times above it and falling"
              f"   -> {'PASS' if rend > floor else 'FAIL'}")
        res.update({'c3': xd[-1] > xiA, 'c4': rend > floor,
                    'rate0': r0, 'rate_end': rend, 'floor': floor})

    # --- criterion 7: the interface conserves the deposit drop --------------
    drop = Tiw - Tdw
    pred = qw*xw/KSC
    ok7 = np.all(np.abs(drop[xw > 1e-9]/pred[xw > 1e-9] - 1.0) <= 0.05)
    print(f"\n  7. the deposit temperature drop at the interface")
    print(f"     T_metalFace - T_fluidFace at the last write: {drop[-1]:.6f} K")
    print(f"     q'' x_f / kappaScale                       : {pred[-1]:.6f} K   "
          f"ratio {drop[-1]/pred[-1]:.6f}   -> {'PASS' if ok7 else 'FAIL'} (5 %)")
    print(f"     flux through the water: {qw[0]:.2f} -> {qw[-1]:.2f} W/m2")
    res['c7'] = bool(ok7)
    print()
    return res


def harvest(leg, dev):
    """Read the live time directories and the leg's log; write the two CSVs."""
    td, xd = dense_from_log(f'log.scaleFoam.{leg}')
    keep = td > dev
    td, xd = td[keep] - dev, xd[keep]

    y = rd('0/fluid/Cy'); iw = int(np.argmin(y)); o = np.argsort(y)
    rec = []
    for t in writes(dev):
        d = f"{t:g}"
        if not os.path.exists(f'{d}/fluid/scaleThickness'): continue
        T = rd(f'{d}/fluid/T')
        q = -KF*np.polyfit(y[o], T[o], 1)[0]
        rec.append((t - dev, rd(f'{d}/fluid/scaleThickness', len(y))[iw], T[iw],
                    patchvals(f'{d}/fluid/T', IFACE_F).mean(),
                    patchvals(f'{d}/solid/T', IFACE_S).mean(), q))
    w = np.array(rec)
    os.makedirs('results', exist_ok=True)
    with open(f'results/{leg}.csv', 'w', newline='') as f:
        c = csv.writer(f)
        c.writerow(['t_s', 'x_f_m', 'T_cell_K', 'T_fluidFace_K', 'T_solidFace_K', 'q_Wm2'])
        for row in w:
            c.writerow(list(row))
    np.savetxt(f'results/{leg}_dense.csv', np.column_stack([td, xd]),
               delimiter=',', header='t_s,x_f_m', comments='')
    return load(leg)


def load(leg):
    """The same arrays, from the CSVs, so the acceptance can be re-evaluated
    after the time directories have been cleared by the next leg."""
    w = np.atleast_2d(np.genfromtxt(f'results/{leg}.csv', delimiter=',', skip_header=1))
    d = np.atleast_2d(np.genfromtxt(f'results/{leg}_dense.csv', delimiter=',', skip_header=1))
    return (w[:, 0], w[:, 1], w[:, 2], w[:, 3], w[:, 4], w[:, 5], d[:, 0], d[:, 1])


def main():
    a = sys.argv[1:]
    if a and a[0] == '--recheck':
        leg, Tstar, n, Ar = a[1], float(a[2]), float(a[3]), float(a[4])
        evaluate(leg, Tstar, n, Ar, load(leg))
        return 0
    if len(a) >= 5:
        leg, Tstar, n, Ar, dev = a[0], float(a[1]), float(a[2]), float(a[3]), float(a[4])
        evaluate(leg, Tstar, n, Ar, harvest(leg, dev))
        return 0
    for f in sorted(os.listdir('results')):
        if f.endswith('.txt'):
            print(open(os.path.join('results', f)).read())
    return 0


if __name__ == '__main__':
    sys.exit(main())
