#!/usr/bin/env python3
"""V-16 figure: the fixed point, its existence condition and its approach law.

(a) the two legs that have a fixed point, against the closed form
(b) the approach law on log-log axes: hyperbolic for n = 2, exponential for n = 1
(c) the leg whose existence condition fails: deceleration to a finite floor
(d) the mechanism itself, the reacting temperature falling with thickness
"""
import os
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

import post as P

GREEN, ORANGE, PURPLE, GREY = '#1b9e77', '#d95f02', '#7570b3', '#555555'
LEGS = {'A': dict(Tstar=345.0, n=2, Ar=3.0e5, c=GREEN,  lab=r'leg A, $n=2$'),
        'B': dict(Tstar=345.0, n=1, Ar=3.0e5, c=PURPLE, lab=r'leg B, $n=1$'),
        'C': dict(Tstar=310.0, n=2, Ar=2.0e3, c=ORANGE, lab=r'leg C, $n=2$, $T^*<T_b$')}

d = {}
for k, v in LEGS.items():
    f = f'results/{k}_dense.csv'
    if os.path.exists(f):
        a = np.loadtxt(f, delimiter=',', skiprows=1)
        d[k] = (a[:, 0], a[:, 1])

fig, ax = plt.subplots(2, 2, figsize=(11.6, 8.4))

# --- (a) the two legs with a fixed point ----------------------------------
xiA = P.x_inf(345.0)
for k in ('A', 'B'):
    if k not in d: continue
    t, x = d[k]
    ax[0, 0].plot(t, x*1e6, '-', lw=1.6, color=LEGS[k]['c'], label=LEGS[k]['lab'] + ', scaleFoam')
    tg = np.unique(np.concatenate([np.linspace(t[0], t[-1], 60),
                                   np.logspace(np.log10(max(t[1], 1)), np.log10(t[-1]), 40)]))
    xg = np.array([P.x_of_t(tt, LEGS[k]['Ar'], LEGS[k]['n'], LEGS[k]['Tstar']) for tt in tg])
    ax[0, 0].plot(tg, xg*1e6, '--', lw=1.2, color='k', alpha=.65,
                  label='closed form' if k == 'A' else None)
ax[0, 0].axhline(xiA*1e6, color=GREY, ls=':', lw=1.4)
ax[0, 0].text(0.98, xiA*1e6, rf'$x_\infty = {xiA*1e6:.3f}\ \mu$m, kinetics-free  ',
              va='bottom', ha='right', fontsize=8, color=GREY,
              transform=ax[0, 0].get_yaxis_transform())
ax[0, 0].set_ylim(-0.6, xiA*1e6*1.16)
ax[0, 0].set_xscale('log'); ax[0, 0].set_xlabel('$t$  (s)')
ax[0, 0].set_ylabel(r'$x_f$  ($\mu$m)')
ax[0, 0].set_title('(a)  the same plateau for both reaction orders', loc='left', fontsize=10)
ax[0, 0].legend(fontsize=8, frameon=False, loc='upper left'); ax[0, 0].grid(alpha=.3)

# --- (b) the approach law -------------------------------------------------
for k in ('A', 'B'):
    if k not in d: continue
    t, x = d[k]
    m = (t > 0) & (xiA - x > 1e-12)
    ax[0, 1].plot(t[m], (xiA - x[m])*1e6, '-', lw=1.6, color=LEGS[k]['c'], label=LEGS[k]['lab'])
if 'A' in d:
    t, x = d['A']
    m = t > t[-1]/10
    ref = (xiA - x[m][0])*1e6*(t[m]/t[m][0])**-1.0
    ax[0, 1].plot(t[m], ref, 'k--', lw=1.2, label=r'slope $-1$  (hyperbolic, $n=2$)')
ax[0, 1].set_xscale('log'); ax[0, 1].set_yscale('log')
ax[0, 1].set_xlabel('$t$  (s)'); ax[0, 1].set_ylabel(r'$x_\infty - x_f$  ($\mu$m)')
ax[0, 1].set_title('(b)  the approach separates the reaction orders', loc='left', fontsize=10)
ax[0, 1].legend(fontsize=8, frameon=False); ax[0, 1].grid(alpha=.3, which='both')

# --- (c) the leg whose existence condition fails --------------------------
if 'C' in d:
    t, x = d['C']
    ax[1, 0].plot(t, x*1e6, '-', lw=1.6, color=ORANGE, label='leg C, scaleFoam')
    tg = np.linspace(t[0], t[-1], 60)
    xg = np.array([P.x_of_t(tt, 2.0e3, 2, 310.0) for tt in tg])
    ax[1, 0].plot(tg, xg*1e6, 'k--', lw=1.2, label='closed form')
    floor = P.VM*2.0e3*np.exp(-P.A/P.TB)*(P.BSL*(P.TB - 310.0))**2
    ax[1, 0].plot(t, x[0]*1e6 + floor*(t - t[0])*1e6, ':', lw=1.4, color=GREY,
                  label='the floor rate, extended from $t=0$')
ax[1, 0].axhline(xiA*1e6, color=GREEN, ls=':', lw=1.2,
                 label=r"leg A's $x_\infty$, passed and left behind")
ax[1, 0].set_xlabel('$t$  (s)'); ax[1, 0].set_ylabel(r'$x_f$  ($\mu$m)')
ax[1, 0].set_title(r'(c)  $T^\ast < T_b$: deceleration, and no plateau', loc='left', fontsize=10)
ax[1, 0].legend(fontsize=8, frameon=False, loc='upper left'); ax[1, 0].grid(alpha=.3)

# --- (d) the mechanism ----------------------------------------------------
xg = np.linspace(0, 80e-6, 400)
ax[1, 1].plot(xg*1e6, P.Tc(xg), '-', lw=1.8, color='k',
              label=r'$T_c(x_f) = T_b + P_c/(G + x_f)$')
ax[1, 1].axhline(345.0, color=GREEN, ls='--', lw=1.3, label=r'$T^\ast = 345$ K (legs A, B)')
ax[1, 1].axhline(310.0, color=ORANGE, ls='--', lw=1.3, label=r'$T^\ast = 310$ K (leg C)')
ax[1, 1].axhline(P.TB, color=GREY, ls=':', lw=1.4, label=r'$T_b = 320$ K')
ax[1, 1].plot([xiA*1e6], [345.0], 'o', ms=7, mfc='none', color=GREEN)
ax[1, 1].annotate(rf'$x_\infty = {xiA*1e6:.2f}\ \mu$m', (xiA*1e6, 345.0),
                  textcoords='offset points', xytext=(12, 10), fontsize=8, color=GREEN)
ax[1, 1].fill_between(xg*1e6, 310.0, P.TB, color=ORANGE, alpha=.08)
ax[1, 1].text(52, 314, 'unreachable: $T_c$ cannot fall below $T_b$',
              fontsize=8, color=ORANGE)
ax[1, 1].set_xlabel(r'$x_f$  ($\mu$m)'); ax[1, 1].set_ylabel(r'$T_c$  (K)')
ax[1, 1].set_title('(d)  the fixed point exists only if $T^\\ast$ lies above $T_b$',
                   loc='left', fontsize=10)
ax[1, 1].legend(fontsize=8, frameon=False); ax[1, 1].grid(alpha=.3)

fig.tight_layout()
fig.savefig('v16_fixed_point.png', dpi=170)
fig.savefig('v16_fixed_point.pdf')
print('  wrote v16_fixed_point.png and .pdf')
