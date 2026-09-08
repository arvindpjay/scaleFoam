#!/usr/bin/env python3
"""W-05 figure: the metal temperature held, the deposit inside the network.

(a) 24 h growth at two deposit conductivities, against the committed run in
    which the deposit sat outside the network and could act on nothing
(b) the 30 day leg: the growth rate falls and does not reach zero
(c) fouling resistance against the measured constant wall temperature series
(d) why there is no plateau: the saturation ratio of this water never reaches
    one, at any temperature the surface can be cooled to
"""
import os
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

GREEN, ORANGE, PURPLE, GREY = '#1b9e77', '#d95f02', '#7570b3', '#555555'
COMMITTED = 11.30      # um, the committed run at 24 h, every kappaScale


def series(tag):
    p = f'results/{tag}_series.csv'
    return np.genfromtxt(p, delimiter=',', names=True) if os.path.exists(p) else None


def dense(tag):
    p = f'results/{tag}_dense.csv'
    return np.genfromtxt(p, delimiter=',', names=True) if os.path.exists(p) else None


fig, ax = plt.subplots(2, 2, figsize=(11.6, 8.4))

# --- (a) the two 24 h legs -------------------------------------------------
for tag, col, lab in (('k2.19', GREEN, r'$\lambda_s = 2.19$ W/(m K)'),
                      ('k0.5', PURPLE, r'$\lambda_s = 0.5$ W/(m K)')):
    s_ = series(tag)
    if s_ is None: continue
    ax[0, 0].plot(s_['t_s']/3600, s_['x_f_max_m']*1e6, '-', lw=1.7, color=col,
                  label=lab + ', maximum')
    ax[0, 0].plot(s_['t_s']/3600, s_['x_f_plateMean_m']*1e6, '--', lw=1.3, color=col,
                  label=lab + ', plate mean')
ax[0, 0].axhline(COMMITTED, color=GREY, ls=':', lw=1.6,
                 label='committed run, 11.30 um at every $\\lambda_s$')
ax[0, 0].set_xlabel('$t$  (h)'); ax[0, 0].set_ylabel(r'$x_f$  ($\mu$m)')
ax[0, 0].set_ylim(0, 15.5)
ax[0, 0].set_title('(a)  the deposit now sits in the network, and 24 h is too\n     short for it to matter much', loc='left', fontsize=10)
ax[0, 0].legend(fontsize=7.5, frameon=False, loc='upper left', ncol=2); ax[0, 0].grid(alpha=.3)

# --- (b) the long leg ------------------------------------------------------
d = dense('long'); sl = series('long')
if d is not None:
    ax[0, 1].plot(d['t_s']/86400, d['x_f_max_m']*1e6, '-', lw=1.7, color=ORANGE,
                  label=r'$x_f$ maximum, $\lambda_s = 0.5$ W/(m K)')
    ax[0, 1].set_xlabel('$t$  (days)'); ax[0, 1].set_ylabel(r'$x_f$  ($\mu$m)')
    ax[0, 1].set_ylim(0, None)
    a2 = ax[0, 1].twinx()
    if sl is not None and len(sl['t_s']) > 2:
        r = np.gradient(sl['x_f_plateMean_m'], sl['t_s'])*3.6e9
        a2.plot(sl['t_s'][1:]/86400, r[1:], 's--', ms=4, color=GREY,
                label='plate-mean growth rate')
        a2.set_ylabel(r'growth rate  ($\mu$m/h)')
        a2.set_ylim(0, max(r[1:])*1.35)
        a2.legend(fontsize=8, frameon=False, loc='center right')
ax[0, 1].set_title('(b)  the rate falls and stays above zero: no plateau',
                   loc='left', fontsize=10)
ax[0, 1].legend(fontsize=8, frameon=False, loc='upper left'); ax[0, 1].grid(alpha=.3)

# --- (c) fouling resistance against the measured series --------------------
if os.path.exists('data/ataki2020_fig10a_Rf.csv'):
    dat = np.genfromtxt('data/ataki2020_fig10a_Rf.csv', delimiter=',',
                        skip_header=5, usecols=(1, 3, 4))
    for Tw, mk, col in ((60., 's', '#333333'), (80., '^', '#888888')):
        m = dat[:, 0] == Tw
        ax[1, 0].plot(dat[m][:, 1], dat[m][:, 2]*1e4, mk, ms=5, mfc='none', color=col,
                      label=f'measured, stainless steel, wall {Tw:.0f} degC')
for tag, col, lab in (('k2.19', GREEN, r'this model, $\lambda_s = 2.19$'),
                      ('k0.5', PURPLE, r'this model, $\lambda_s = 0.5$'),
                      ('long', ORANGE, r'this model, 23 days, $\lambda_s = 0.5$')):
    s = series(tag)
    if s is None: continue
    ax[1, 0].plot(np.atleast_1d(s['t_s'])/3600,
                  np.atleast_1d(s['Rf_m2KW'])*1e4, '-', lw=1.6, color=col, label=lab)
ax[1, 0].set_xscale('log'); ax[1, 0].set_yscale('log')
ax[1, 0].set_xlim(0.2, 700); ax[1, 0].set_ylim(1e-3, 10)
ax[1, 0].set_xlabel('$t$  (h)')
ax[1, 0].set_ylabel(r'$R_f$  ($10^{-4}$ m$^2$ K/W)')
ax[1, 0].set_title('(c)  the measured curve flattens in hours; this model does not',
                   loc='left', fontsize=10)
ax[1, 0].legend(fontsize=7.5, frameon=False, loc='lower right'); ax[1, 0].grid(alpha=.3)

# --- (d) the existence condition -------------------------------------------
if os.path.exists('data/omega_vs_T.csv'):
    o = np.genfromtxt('data/omega_vs_T.csv', delimiter=',', skip_header=3, names=True)
    ax[1, 1].plot(o['T_degC'], o['Omega'], 'o-', lw=1.8, color='k', ms=4,
                  label=r'$\Omega(T)$ of this water')
ax[1, 1].axhline(1.0, color=ORANGE, ls='--', lw=1.5,
                 label=r'$\Omega = 1$, where growth would stop')
ax[1, 1].axvspan(0, 30, color=GREY, alpha=.10)
ax[1, 1].text(1.5, 1.15, 'the deposit can only cool the\nsurface toward 30 degC, and\n$\\Omega$ is 14.5 there',
              fontsize=8, color=GREY, va='bottom')
ax[1, 1].axvline(30, color=GREEN, ls=':', lw=1.4, label='bulk, 30 degC')
ax[1, 1].axvline(50, color=PURPLE, ls=':', lw=1.4, label='metal, 50 degC')
ax[1, 1].set_yscale('log'); ax[1, 1].set_ylim(0.7, 60)
ax[1, 1].set_xlabel('$T$  (degC)'); ax[1, 1].set_ylabel(r'$\Omega$')
ax[1, 1].set_title(r'(d)  no $T^\ast$ exists: the condition $\Omega(T_b)<1$ fails by 14.5$\times$',
                   loc='left', fontsize=10)
ax[1, 1].legend(fontsize=8, frameon=False, loc='upper left'); ax[1, 1].grid(alpha=.3, which='both')

fig.tight_layout()
fig.savefig('w05_const_twall.png', dpi=170)
fig.savefig('w05_const_twall.pdf')
print('  wrote w05_const_twall.png and .pdf')
