#!/usr/bin/env python3
"""V-14 figure: the deposit, its thermal resistance and the interface balance.

(a) x_f(t): the run against the exponential-integral closed form
(b) the temperature drop across the deposit against q'' x_f / kappa_scale,
    together with the temperature the rate law sees
(c) the heat flux through the water against the flux imposed on the heater
"""
import os, re
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.special import expi

A_R, EA, RG = 3.25e4, 6.0e4, 8.314
QPP, HF = 20000.0, 1.0e-3


def _basis(key, default, path='constant/fluid/speciesProperties'):
    """The deposit basis, read from the case rather than hard-coded."""
    try:
        t = open(path).read()
    except OSError:
        return default
    m = re.search(rf'^\s*{key}\s+([-\d.eE+]+)\s*;', t, re.M)
    return float(m.group(1)) if m else default


EPS = _basis('depositPorosity', 0.0)
_KS = _basis('kappaScale', 2.19)
_KW = _basis('kappaWater', 0.66)
VM = _basis('molarVolume', 36.93e-6)/(1.0 - EPS)
KSC = EPS*_KW + (1.0 - EPS)*_KS
KF = 8.0e-4*4182/5.43
K, A = VM*A_R, EA/RG
IFACE_F, IFACE_S = 'fluid_to_solid', 'solid_to_fluid'


def rd(p, n=None):
    t = open(p).read()
    m = re.search(r'internalField\s+nonuniform\s+List<scalar>\s*\n(\d+)\s*\n\((.*?)\n\)', t, re.S)
    if m: return np.array([float(x) for x in m.group(2).split()])
    m = re.search(r'internalField\s+uniform\s+([-\d.eE+]+)\s*;', t)
    if m: return np.full(n if n else 1, float(m.group(1)))
    raise ValueError(p)


def patchvals(path, patch):
    """Face values written by the mixed condition on one patch."""
    b = open(path).read()
    seg = b[b.index('boundaryField'):]
    seg = seg[seg.index(patch):]
    m = re.search(r'value\s+nonuniform\s+List<scalar>\s*(\d+)\s*\(\s*(.*?)\s*\)\s*;', seg, re.S)
    if m: return np.array([float(x) for x in m.group(2).split()])
    m = re.search(r'value\s+uniform\s+([-\d.eE+]+)\s*;', seg)
    if m: return np.full(1, float(m.group(1)))
    raise ValueError(patch + ' in ' + path)


F = lambda th: th*np.exp(A/th) - A*expi(A/th)

ts = sorted(float(d) for d in os.listdir('.') if re.fullmatch(r'[\d.]+', d) and float(d) > 0)
y  = rd('0/fluid/Cy'); iw = int(np.argmin(y)); o = np.argsort(y)
rec = []
for t in ts:
    d = f"{t:g}"
    if not os.path.exists(f'{d}/fluid/scaleThickness'): continue
    T = rd(f'{d}/fluid/T')
    Tf = patchvals(f'{d}/fluid/T', IFACE_F).mean()
    Ts = patchvals(f'{d}/solid/T', IFACE_S).mean()
    rec.append((t, rd(f'{d}/fluid/scaleThickness', len(y))[iw], T[iw],
                -KF*np.polyfit(y[o], T[o], 1)[0], Tf, Ts))
a = np.array(rec)
tt, xf, Tw, q, Tface, Tsolid = a[:, 0], a[:, 1], a[:, 2], a[:, 3], a[:, 4], a[:, 5]
dTdep = Tsolid - Tface                      # drop across the deposit
dTpred = QPP*xf/KSC                         # closed form at fixed flux

fig, ax = plt.subplots(1, 3, figsize=(15.2, 4.5))

# --- (a) growth law -------------------------------------------------------
# The zero-deposit temperature is the fitted intercept of the rate-law
# temperature against thickness over the growth writes, as post.py takes it.
# The first write sits at the end of the thermal pass, 1.5 K above the
# growth writes (the flux through the water is still relaxing there), and
# a closed form evaluated at that value runs 7 % fast for no physical reason.
sl, T0 = np.polyfit(xf, Tw, 1)
tgrid = np.linspace(tt[0], tt[-1], 400)


def x_of_t(tg, beta):
    # beta of either sign uses the closed form; only beta == 0 is linear.
    if beta == 0:
        return xf[0] + K*np.exp(-A/T0)*(tg - tt[0])
    from scipy.optimize import brentq
    out = []
    for t in tg:
        f = lambda x: (F(T0+beta*x)-F(T0))/(K*beta) - (F(T0+beta*xf[0])-F(T0))/(K*beta) - (t-tt[0])
        out.append(brentq(f, 0, 5e-3, xtol=1e-18, rtol=8.9e-16))
    return np.array(out)


ax[0].plot(tt, xf*1e6, 'o', ms=5, mfc='none', color='#1b9e77', label='scaleFoam')
ax[0].plot(tgrid, x_of_t(tgrid, sl)*1e6, '-', lw=1.8, color='#d95f02',
           label=r'closed form at the measured $\beta$')
ax[0].plot(tgrid, x_of_t(tgrid, QPP/KSC)*1e6, '--', lw=1.6, color='#7570b3',
           label=r'closed form if the rate law saw $T_0 + q^{\prime\prime}x_f/\lambda_s$')
ax[0].set_xlabel('$t$  (s)'); ax[0].set_ylabel(r'$x_f$  ($\mu$m)')
ax[0].set_title('(a)  deposit growth', loc='left', fontsize=10)
ax[0].legend(fontsize=7.5, frameon=False, loc='upper left'); ax[0].grid(alpha=.3)

# --- (b) the deposit's own temperature drop -------------------------------
ax[1].plot(xf*1e6, dTdep, 'o', ms=5, mfc='none', color='#1b9e77',
           label=r'$T_{metal}-T_{deposit}$, measured at the interface')
ax[1].plot(xf*1e6, dTpred, '-', lw=1.6, color='#d95f02',
           label=r"$q^{\prime\prime} x_f/\lambda_s$")
ax[1].plot(xf*1e6, Tw - Tw[0], 's', ms=4, mfc='none', color='#7570b3',
           label='rise of the temperature the rate law sees')
ax[1].set_xlabel(r'$x_f$  ($\mu$m)')
ax[1].set_ylabel(r'temperature difference  (K)')
ax[1].set_title(r'(b)  the deposit drop follows $q^{\prime\prime}x_f/\lambda_s$;'
                '\n     the water-side surface does not move', loc='left', fontsize=10)
ax[1].legend(fontsize=7.5, frameon=False); ax[1].grid(alpha=.3)

# --- (c) the interface balance --------------------------------------------
ax[2].plot(tt, q, 'o-', ms=5, color='#1b9e77', label='through the water, measured')
ax[2].axhline(QPP, color='k', ls='--', lw=1.4,
              label=rf"imposed on the heater, {QPP:.0f} W/m$^2$")
ax[2].fill_between([tt[0], tt[-1]], 0.98*QPP, 1.02*QPP, color='k', alpha=0.07,
                   label='2 % acceptance band')
ax[2].set_xlabel('$t$  (s)'); ax[2].set_ylabel(r"heat flux  (W/m$^2$)")
ax[2].set_title('(c)  the interface conserves energy', loc='left', fontsize=10)
ax[2].legend(fontsize=8, frameon=False); ax[2].grid(alpha=.3)
ax[2].set_ylim(0.95*QPP, 1.05*QPP)

fig.tight_layout()
fig.savefig('v14_thermal_feedback.png', dpi=170)
fig.savefig('v14_thermal_feedback.pdf')
print(f"  T_0 = {T0:.4f} K   fitted beta at the reacting cell = {sl:.5e} K/m   "
      f"series-resistance beta = {QPP/KSC:.5e}   ratio {sl/(QPP/KSC):.4f}")
print(f"  deposit drop at {tt[-1]:.0f} s: {dTdep[-1]:.4f} K against "
      f"q''x_f/kappa_s = {dTpred[-1]:.4f} K   ratio {dTdep[-1]/dTpred[-1]:.5f}")
print(f"  flux through the water: {q[0]:.1f} -> {q[-1]:.1f} W/m2 against {QPP:.0f} imposed "
      f"({100*(q[-1]-QPP)/QPP:+.3f} % at the last write)")
print(f"  x_f at {tt[-1]:.0f} s: {xf[-1]*1e6:.3f} um")
print("  wrote v14_thermal_feedback.png and .pdf")
