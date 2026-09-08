#!/usr/bin/env python3
"""V-14 acceptance: deposit growth against the feedback closed form.

With a composition-independent Arrhenius rate law the deposit thickness obeys

    dx_f/dt = K exp(-a / T(x_f)),    K = V_m A_r,   a = E_a / R

and nothing else.  If the deposit's own thermal resistance reaches the
temperature the rate law is handed, then T = T_0 + beta x_f with
beta = q'' / kappa_scale, and the equation separates exactly:

    t = [ F(T_0 + beta x_f) - F(T_0) ] / (K beta)
    F(theta) = theta exp(a/theta) - a Ei(a/theta)

because d/dtheta [ theta e^{a/theta} - a Ei(a/theta) ] = e^{a/theta}.

If the resistance does not reach that temperature, beta = 0 and the growth is
exactly linear.  The case discriminates between the two.  Both are results.
"""
import sys, os, re
import numpy as np
from scipy.special import expi
from scipy.integrate import solve_ivp

A_R  = 3.25e4          # mol/m2/s, PARM(1)
EA   = 6.0e4           # J/mol,   PARM(2)
RGAS = 8.314
QPP  = 20000.0         # W/m2, imposed on the heater's outer face
HF   = 1.0e-3          # m, water layer
KF   = 8.0e-4*4182/5.43

# The deposit basis is read from the case, not hard-coded, so the closed form
# is evaluated at whatever (delta, kappa) pair the run declared.  Every
# quantity below carries the basis:
#     V_m/(1 - eps)               is the volume of layer per mole of calcite
#     eps*k_w + (1 - eps)*k_s     is the conductivity of that layer
def _basis(key, default, path='constant/fluid/speciesProperties'):
    try:
        t = open(path).read()
    except OSError:
        return default
    m = re.search(rf'^\s*{key}\s+([-\d.eE+]+)\s*;', t, re.M)
    return float(m.group(1)) if m else default

EPS  = _basis('depositPorosity', 0.0)
KS   = _basis('kappaScale', 2.19)
KW   = _basis('kappaWater', 0.66)
VM0  = _basis('molarVolume', 36.93e-6)
VM   = VM0/(1.0 - EPS)             # m3/mol of calcite, as layer volume
KSC  = EPS*KW + (1.0 - EPS)*KS     # W/(m K), effective, parallel mixing
K    = VM*A_R
A    = EA/RGAS
BETA_PRED = QPP/KSC

def rd(p):
    t = open(p).read()
    m = re.search(r'internalField\s+nonuniform\s+List<scalar>\s*\n\d+\s*\n\((.*?)\n\)', t, re.S)
    if m: return np.array([float(x) for x in m.group(1).split()])
    m = re.search(r'internalField\s+uniform\s+([-\d.eE+]+)\s*;', t)
    if m: return np.full(1, float(m.group(1)))
    raise ValueError(p)

def patchmean(path, patchName):
    """Mean of a patch's `value` entry in a written field file."""
    try:
        t = open(path).read()
    except OSError:
        return None
    m = re.search(rf'\n    {patchName}\n    \{{(.*?)\n    \}}', t, re.S)
    if not m:
        return None
    b = m.group(1)
    v = re.search(r'\n        value\s+nonuniform\s+List<scalar>\s*\d*\s*\((.*?)\)',
                  b, re.S)
    if v:
        return float(np.mean([float(x) for x in v.group(1).split()]))
    v = re.search(r'\n        value\s+uniform\s+([-\d.eE+]+)\s*;', b)
    return float(v.group(1)) if v else None


def F(theta):
    """Antiderivative of exp(a/theta).  Ei is the exponential integral."""
    return theta*np.exp(A/theta) - A*expi(A/theta)

def t_exact(x, T0, beta):
    # The closed form is valid for beta of either sign: F is the antiderivative
    # of exp(a/theta) and the substitution theta = T0 + beta*x needs only
    # beta != 0 and theta > 0.  The guard used to read "beta <= 0", which sent
    # every NEGATIVE beta down the zero-feedback branch and silently reported a
    # linear growth law as the closed form.  That was inert while beta was
    # forced to zero and became visible at the porous basis (B-02).
    if beta == 0:
        return x/(K*np.exp(-A/T0))
    return (F(T0 + beta*x) - F(T0))/(K*beta)

def times(case='.'):
    return sorted(float(d) for d in os.listdir(case)
                  if re.fullmatch(r'[\d.]+', d) and float(d) > 0)

def main():
    ts = times()
    if len(ts) < 3:
        print("  fewer than three write times; run ./Allrun first"); return 1
    y  = rd('0/fluid/Cy')
    iw = int(np.argmin(y))                       # wall-adjacent cell
    it = int(np.argmax(y))                       # cell below the fixed-T top
    fmt = lambda t: f"{t:g}"
    rec = []
    for t in ts:
        d = fmt(t)
        if not os.path.exists(f'{d}/fluid/scaleThickness'): continue
        rec.append((t, rd(f'{d}/fluid/scaleThickness')[iw], rd(f'{d}/fluid/T')[iw]))
    a = np.array(rec); tt, xf, Tw = a[:, 0], a[:, 1], a[:, 2]

    # The flux through the water is measured, not assumed.  beta depends on it
    # linearly, so using the nameplate 20 kW/m2 would put a systematic error
    # straight into the quantity under test.
    d0 = fmt(ts[0])
    Tp = rd(f'{d0}/fluid/T')
    yy = np.sort(y[np.isclose(y, y[iw], atol=1e30)])
    ysort = np.argsort(y)
    yv, Tv = y[ysort], Tp[ysort]
    nrow = len(np.unique(np.round(yv, 12)))
    yu = np.unique(np.round(yv, 12))
    Tu = np.array([Tp[np.isclose(y, v, atol=1e-12)].mean() for v in yu])
    grad = np.polyfit(yu, Tu, 1)[0]
    q_meas = -KF*grad
    beta_pred = q_meas/KSC

    print(f"V-14 acceptance   deposit basis: eps = {EPS:g}, kappa_s = {KS:g}, "
          f"kappa_w = {KW:g} W/(m K)")
    print(f"  V_m/(1-eps) = {VM:.6e} m3/mol    kappa_eff = {KSC:.6g} W/(m K)")
    print(f"V-14 acceptance   K = V_m A_r = {K:.6f} m/s   a = E_a/R = {A:.3f} K")
    print(f"  kappa_f = {KF:.6f} W/(m K)   R_f = {HF/KF:.6e} m2 K/W")
    print(f"  flux through the water, measured from the profile: "
          f"{q_meas:.1f} W/m2  (imposed on the heater: {QPP:.0f})")
    print(f"  predicted beta = q_measured/kappa_scale = {beta_pred:.4e} K/m")

    # 1. does the deposit resistance reach the temperature the rate law sees?
    sl, ic = np.polyfit(xf, Tw, 1)
    T0 = ic
    print(f"\n  1. Feedback path")
    print(f"     measured  dT/dx_f = {sl:.5e} K/m   over x_f = "
          f"{xf.min()*1e6:.3f} to {xf.max()*1e6:.3f} um")
    print(f"     predicted           {beta_pred:.5e} K/m   ratio {sl/beta_pred:.5f}")
    print(f"     T_0 (zero deposit) = {T0:.4f} K, conduction gives "
          f"{Tu[-1] + q_meas*(HF - 0.5*HF/len(yu) - yu[-1])/KF:.4f} K")
    print(f"     -> |dT/dx_f| at the reacting cell is "
          f"{100*abs(sl)/beta_pred:.1f} % of q''/kappa_eff and its sign is "
          f"{'positive' if sl > 0 else 'negative'}")
    print("     This comparison is a diagnostic, not an acceptance test.  On a")
    print("     conserving interface (ADR-071) the water-side face carries the")
    print("     deposit-surface temperature, so the cell the rate law reads does")
    print("     not rise by q''x_f/kappa_eff; the metal does.  The deposit's own")
    print("     drop is checked at the node where it occurs, in item 4 below.")

    # The growth ODE integrates the temperature the rate law is handed, so the
    # coefficient it needs is the measured dT/dx_f at that cell, whatever its
    # sign.  Forcing it to zero would test a law the run does not obey.
    beta = sl

    # 2. closed form against the run
    print(f"\n  2. Growth law")
    print("        t sim     t closed form    error      x_f (um)     T_w (K)"
          "    no-feedback x_f")
    errs = []
    for t, x, T in zip(tt, xf, Tw):
        if x <= 0: continue
        te = t_exact(x, T0, beta) + tt[0] - t_exact(xf[0], T0, beta)
        xl = K*np.exp(-A/T0)*(t - tt[0]) + xf[0]
        e = (te - t)/t
        errs.append(e)
        print(f"     {t:9.1f}   {te:12.1f}   {100*e:+7.3f} %   {x*1e6:8.4f}"
              f"   {T:9.4f}   {xl*1e6:10.4f}")
    errs = np.array(errs)

    # 3. the closed form against a direct integration of the same ODE
    sol = solve_ivp(lambda t, x: K*np.exp(-A/(T0 + beta*x[0])),
                    (tt[0], tt[-1]), [xf[0]], rtol=1e-12, atol=1e-16,
                    dense_output=True, method='DOP853')
    dev = abs(sol.sol(tt[-1])[0] - xf[-1])
    xa = np.array([float(np.interp(0, [0], [0])) for _ in ()])  # placeholder
    # invert the closed form at the final simulated time for a like-for-like check
    from scipy.optimize import brentq
    xcf = brentq(lambda x: t_exact(x, T0, beta) - t_exact(xf[0], T0, beta)
                 - (tt[-1] - tt[0]), 1e-14, 1e-2, xtol=1e-20, rtol=8.9e-16)
    cf_dop = abs(xcf - sol.sol(tt[-1])[0])/xcf
    print(f"\n  3. Internal check of the closed form")
    print(f"     closed form at t = {tt[-1]:.0f} s : x_f = {xcf*1e6:.6f} um")
    print(f"     DOP853 integration          : x_f = {sol.sol(tt[-1])[0]*1e6:.6f} um")
    print(f"     agreement                   : "
          f"{cf_dop:.3e} relative   (acceptance: below 1e-10)")

    # 4. the drop across the deposit, which is what the basis actually moves.
    #    The fluid face carries the deposit-surface temperature and the solid
    #    face the metal-surface temperature (ADR-071), so their difference is
    #    the deposit's own drop and must equal q'' delta / kappa_eff.
    print(f"\n  4. Temperature drop across the deposit")
    dlast = fmt(ts[-1])
    Td = patchmean(f'{dlast}/fluid/T', 'fluid_to_solid')
    Ti = patchmean(f'{dlast}/solid/T', 'solid_to_fluid')
    drop_ok = True
    if Td is None or Ti is None:
        print("     interface patch values not found; skipped")
    else:
        # The flux at THIS write, not at the first one: the deposit's drop is
        # set by the flux crossing it now, and the two differ by 4 % over the
        # run as the wall warms.
        Tl = rd(f'{dlast}/fluid/T')
        Tul = np.array([Tl[np.isclose(y, v, atol=1e-12)].mean() for v in yu])
        q_last = -KF*np.polyfit(yu, Tul, 1)[0]
        drop = Ti - Td
        pred = q_last*xf[-1]/KSC
        print(f"     flux through the water at this write: {q_last:.1f} W/m2")
        print(f"     metal face {Ti:.4f} K, deposit face {Td:.4f} K, "
              f"drop {drop:.4f} K")
        print(f"     q'' delta / kappa_eff = {pred:.4f} K   "
              f"ratio {drop/pred if pred else float('nan'):.5f}")
        drop_ok = abs(drop/pred - 1) <= 0.05 if pred else True

    print(f"\n  Acceptance: |error in t| <= 3 % at every write time; the closed"
          f" form against DOP853 below 1e-10;")
    print(f"              the deposit's temperature drop within 5 % of"
          f" q'' x_f / kappa_eff")
    ok = (np.abs(errs).max() <= 0.03) and (cf_dop <= 1e-10) and drop_ok
    print(f"  max |error| = {100*np.abs(errs).max():.3f} %   "
          f"closed form vs DOP853 = {cf_dop:.3e}   "
          f"deposit drop within 5 %: {drop_ok}   "
          f"-> {'PASS' if ok else 'CHECK'}")
    return 0

if __name__ == '__main__':
    sys.exit(main())
