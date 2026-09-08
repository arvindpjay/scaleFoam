#!/usr/bin/env python3
"""V-12 figure: the spatial family against the closed form.

Panel a  wall-normal profiles at t = 600 s against the Danckwerts solution
Panel b  error against dy, with the a priori first-order line

The time-step and splitting halves of the story live in V-13, which shares
this geometry and chemistry; see ../v13_timestep_splitting.

Writes v12_spatial_convergence.png.
"""
import os, re, glob
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.special import erf, erfcx

D, LY   = 7.9e-10, 5.0e-3
A_r     = 7.629762735e-09
CEQ_KGW, CA0_KGW = 6.649256896e-06, 3.0e-05
TEND    = 600

def rd(p):
    t = open(p).read()
    m = re.search(r'internalField\s+nonuniform\s+List<scalar>\s*\n\d+\s*\n\((.*?)\n\)', t, re.S)
    return np.array([float(x) for x in m.group(1).split()])

def uni(p):
    return float(re.search(r'internalField\s+uniform\s+([-\d.eE+]+)\s*;', open(p).read()).group(1))

def prof(v, y):
    o = np.argsort(y); ys, vs = y[o], v[o]
    oy, ov, i = [], [], 0
    while i < len(ys):
        j = i
        while j < len(ys) and abs(ys[j]-ys[i]) < 1e-12: j += 1
        oy.append(ys[i]); ov.append(vs[i:j].mean()); i = j
    return np.array(oy), np.array(ov)

def exact(y, t, kr):
    eta = y/(2*np.sqrt(D*t)); a = kr*np.sqrt(t/D)
    return erf(eta) + np.exp(-eta*eta)*erfcx(eta + a)

seed  = uni('0.orig/C_Ca')
scale = seed/(CA0_KGW*1000.0)
c_eq  = CEQ_KGW*1000.0*scale
u0    = seed - c_eq
kr    = A_r/c_eq

fig, ax = plt.subplots(1, 2, figsize=(10.6, 4.4))

# ---- panel a: profiles ----------------------------------------------------
ye = np.linspace(0, 2.5e-3, 2000)
ax[0].plot(exact(ye, TEND, kr), ye*1e3, 'k-', lw=2.4, label='Danckwerts, exact', zorder=1)
for ny, c, m in zip((200, 400, 800), ('#d95f02', '#7570b3', '#1b9e77'), ('o', 's', '^')):
    d = f'results/a/ny{ny}'
    y, cc = prof(rd(f'{d}/{TEND}/C_Ca'), rd(f'{d}/0/Cy'))
    s = y < 2.5e-3
    ax[0].plot((cc[s]-c_eq)/u0, y[s]*1e3, m, ms=4.0, mfc='none', ls='none',
               color=c, markevery=max(1, s.sum()//28), label=f'$N_y$ = {ny}')
ax[0].set_xlabel(r'$u/u_0$'); ax[0].set_ylabel(r'$y$  (mm)')
ax[0].set_title(r'(a)  profiles at $t$ = 600 s', loc='left', fontsize=10)
ax[0].legend(fontsize=8, frameon=False); ax[0].set_ylim(0, 2.5)

# ---- panel b: error against dy -------------------------------------------
dys, l2s, wes = [], [], []
for ny in (200, 400, 800):
    d = f'results/a/ny{ny}'
    y, cc = prof(rd(f'{d}/{TEND}/C_Ca'), rd(f'{d}/0/Cy'))
    un, ue = (cc-c_eq)/u0, exact(y, TEND, kr)
    dys.append(LY/ny)
    l2s.append(np.linalg.norm(un-ue)/np.linalg.norm(ue))
    wes.append(abs((un[0]-ue[0])/ue[0]))
dys, l2s, wes = map(np.array, (dys, l2s, wes))
ax[1].loglog(dys*1e6, 100*l2s, 'o-', color='#1b9e77', label=r'relative $L_2$')
ax[1].loglog(dys*1e6, 100*wes, 's-', color='#d95f02', label='wall value')
a_pri = 0.639*kr*dys/(2*D)
ax[1].loglog(dys*1e6, 100*a_pri, 'k--', lw=1.2,
             label=r'a priori $0.639\,k_r\Delta y/2D$')
ax[1].set_xlabel(r'$\Delta y$  ($\mu$m)'); ax[1].set_ylabel('error  (%)')
ax[1].set_title(r'(b)  $\Delta t$ fixed at 0.05 s: the wall value does not converge',
                loc='left', fontsize=10)
ax[1].legend(fontsize=8, frameon=False); ax[1].grid(alpha=.3, which='both')
for x, w, n in zip(dys*1e6, 100*wes, (0.063, 0.253, 1.011)):
    ax[1].annotate(rf'$D\Delta t/\Delta y^2$={n:.2f}', (x, w), fontsize=7,
                   textcoords='offset points', xytext=(3, 7), color='#d95f02')

fig.tight_layout()
fig.savefig('v12_spatial_convergence.png', dpi=170)
fig.savefig('v12_spatial_convergence.pdf')
print(f"  k_r = {kr:.6e} m/s   c_eq = {c_eq:.6e} mol/m3   u0 = {u0:.6e} mol/m3")
for ny, l2, we, n in zip((200, 400, 800), 100*l2s, 100*wes, (0.063, 0.253, 1.011)):
    print(f"  Ny={ny:4d}   L2 {l2:.4f} %   wall {we:.4f} %   D dt/dy^2 = {n:.3f}")
print("  wrote v12_spatial_convergence.png and .pdf")
