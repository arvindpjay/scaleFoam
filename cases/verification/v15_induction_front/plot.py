#!/usr/bin/env python3
"""V-15 figures: the onset front against the closed form the acceptance uses,
and the deposit profile at five times spanning the sweep.

The closed form is the specification's additivity integral,
Psi_f = integral of dt/t_ind(T_s, Omega) reaching one, integrated here in Python
by the trapezoidal rule on the run's own written T and Omega.  It is NOT the
frozen-Omega level set: Omega at a bare face is not steady in this case (the
drift is reported in the README) and a level set built from a frozen Omega is
the wrong reference, not a second opinion.
"""
import os
import sys
import glob
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import foamio

A, B = float(sys.argv[1]), float(sys.argv[2])


def times(p):
    ts = []
    for d in glob.glob(os.path.join(p, '[0-9]*')):
        try:
            ts.append((float(os.path.basename(d)), d))
        except ValueError:
            pass
    return sorted(ts)


tB = [r for r in times('pass_B') if r[0] > 0]
C = foamio.read_vector_x('pass_B/0/fluid/C')
w = np.isclose(C[:, 1], C[:, 1].min())
o = np.argsort(C[w, 0])
x = C[w, 0][o]
dx = float(np.diff(np.unique(np.round(x, 12))).mean())

ht = np.array([t for t, _ in tB])
rate, Tw, psi_obs = [], None, []
for t, d in tB:
    T = foamio.expand(foamio.read_scalar(os.path.join(d, 'fluid/T')), w.size)[w][o]
    Om = foamio.expand(foamio.read_scalar(os.path.join(d, 'fluid/Omega')), w.size)[w][o]
    rate.append(1.0 / 10.0 ** (A + B / (T**3 * np.log(Om)**2)))
    psi_obs.append(foamio.expand(
        foamio.read_scalar(os.path.join(d, 'fluid/inductionProgress')), w.size)[w][o])
    Tw = T
rate = np.array(rate)
psi_obs = np.array(psi_obs)

# closed form: integrate the additivity rule from the written history
psi_cf = np.zeros_like(rate)
psi_cf[0] = rate[0] * ht[0]
for k in range(1, ht.size):
    psi_cf[k] = psi_cf[k-1] + 0.5*(rate[k] + rate[k-1])*(ht[k] - ht[k-1])


def opening(psi):
    out = np.full(x.size, np.nan)
    for j in range(x.size):
        i = np.nonzero(psi[:, j] >= 1.0)[0]
        if i.size:
            k = i[0]
            out[j] = ht[0] if k == 0 else ht[k-1] + (1.0 - psi[k-1, j]) \
                / (psi[k, j] - psi[k-1, j]) * (ht[k] - ht[k-1])
    return out


t_cf = opening(psi_cf)
front_obs = [x[p >= 1.0].max() + 0.5*dx if (p >= 1.0).any() else np.nan
             for p in psi_obs]
front_cf = [x[t_cf <= t].max() + 0.5*dx if (t_cf <= t).any() else np.nan
            for t in ht]

fig, ax = plt.subplots(1, 2, figsize=(11.2, 4.3))

ax[0].plot(ht, np.array(front_cf)*1e3, '-', color='0.45', lw=2.4,
           label=r'closed form: $\Psi_f=\int\mathrm{d}t/t_{ind}=1$')
ax[0].fill_between(ht, (np.array(front_cf) - dx)*1e3,
                   (np.array(front_cf) + dx)*1e3, color='0.45', alpha=0.18,
                   label='one axial cell')
ax[0].plot(ht, np.array(front_obs)*1e3, 'o', color='C3', ms=5.5,
           mfc='none', mew=1.4, label='scaleFoam, per-face gate')
ax[0].set_xlabel('time  [s]')
ax[0].set_ylabel('front position  $x_f$  [mm]')
ax[0].set_title('Onset front: it starts at the hottest end\nand runs down the '
                'temperature gradient', fontsize=10)
ax[0].legend(loc='lower right', fontsize=8, frameon=False)
ax[0].grid(alpha=0.25)

sec = ax[0].twinx()
sec.plot(t_cf, Tw - 273.15, ls=':', color='C0', lw=1.5)
sec.set_ylabel('wall-cell temperature of the opening face  [$^\\circ$C]',
               color='C0', fontsize=9)
sec.tick_params(axis='y', colors='C0', labelsize=8)

# five times spanning the sweep, chosen on the observed front
done = np.nonzero(np.array(front_obs) >= x.max())[0]
kmax = done[0] if done.size else ht.size - 1
idx = sorted(set(int(round(q*kmax)) for q in (0.2, 0.4, 0.6, 0.8, 1.0)))
cmap = plt.get_cmap('viridis')
for n, k in enumerate(idx):
    t, d = tB[k]
    dep = foamio.expand(
        foamio.read_scalar(os.path.join(d, 'fluid/scaleThickness')), w.size)[w][o]
    c = cmap(n/max(len(idx)-1, 1))
    ax[1].plot(x*1e3, dep*1e6, '-', lw=1.9, color=c, label=f't = {t:.0f} s')
    if np.isfinite(front_cf[k]):
        ax[1].axvline(front_cf[k]*1e3, ls='--', lw=0.9, color=c, alpha=0.7)
ax[1].set_xlabel('distance along the wall  $x$  [mm]')
ax[1].set_ylabel('deposit thickness  [$\\mu$m]')
ax[1].set_title('Deposit is exactly zero ahead of the front\n'
                '(dashed: the closed-form front position)', fontsize=10)
ax[1].legend(fontsize=8, frameon=False)
ax[1].grid(alpha=0.25)

fig.suptitle('V-15  fixed-threshold onset: the onset front the model could '
             'not previously produce', fontsize=11)
fig.tight_layout(rect=(0, 0, 1, 0.93))
for ext in ('png', 'pdf'):
    fig.savefig(f'v15_induction_front.{ext}', dpi=160)
print("wrote v15_induction_front.png and .pdf")
