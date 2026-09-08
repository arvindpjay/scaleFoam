#!/usr/bin/env python3
"""V-13 figure: time-step error and splitting scheme, against the closed form.

Panel a  wall-value error against dt for SNIA and Strang
Panel b  the same as a convergence plot, error above the dt -> 0 limit

Writes v13_timestep_splitting.png.
"""
import os, re
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.special import erf, erfcx

D, LY, NY, TEND = 7.9e-10, 5.0e-3, 800, 600
A_r, CEQ_KGW, CA0_KGW = 7.629762735e-09, 6.649256896e-06, 3.0e-05

def rd(p):
    t = open(p).read()
    m = re.search(r'internalField\s+nonuniform\s+List<scalar>\s*\n\d+\s*\n\((.*?)\n\)', t, re.S)
    return np.array([float(x) for x in m.group(1).split()])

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

seed  = float(re.search(r'internalField\s+uniform\s+([-\d.eE+]+)\s*;',
                        open('0.orig/C_Ca').read()).group(1))
c_eq  = CEQ_KGW*1000.0*seed/(CA0_KGW*1000.0)
u0, kr = seed - c_eq, A_r/c_eq

def wall_err(tag):
    d = f'results/dt_{tag}/ny{NY}'
    y, cc = prof(rd(f'{d}/{TEND}/C_Ca'), rd(f'{d}/0/Cy'))
    un, ue = (cc-c_eq)/u0, exact(y, TEND, kr)
    return (un[0]-ue[0])/ue[0]

runs = {'SNIA':   [0.05, 0.025, 0.0125],
        'Strang': [0.05, 0.0125]}
data = {k: np.array([[dt, wall_err(f'{k}_{dt:g}')] for dt in v]) for k, v in runs.items()}
e    = data['SNIA'][:, 1]
lim  = e[2] + (e[2] - e[1])                 # Richardson, first order, ratio 2
dy   = LY/NY

fig, ax = plt.subplots(1, 2, figsize=(10.6, 4.4))

for k, (c, m) in zip(('SNIA', 'Strang'), (('#d95f02', 'o'), ('#1b9e77', 's'))):
    d = data[k]
    ax[0].semilogx(d[:, 0], 100*d[:, 1], m+'-', color=c, ms=6, label=k)
ax[0].axhline(100*lim, color='k', ls='--', lw=1.2,
              label=rf'SNIA $\Delta t\to0$ limit  {100*lim:.2f} %')
ax[0].set_xlabel(r'$\Delta t$  (s)'); ax[0].set_ylabel('wall-value error  (%)')
ax[0].set_title(r'(a)  $N_y$ = 800, $t$ = 600 s', loc='left', fontsize=10)
ax[0].legend(fontsize=8, frameon=False, loc='center left'); ax[0].grid(alpha=.3)
ax[0].margins(y=0.16)
for dt, v in data['SNIA']:
    ax[0].annotate(rf'$D\Delta t/\Delta y^2$={D*dt/dy**2:.2f}', (dt, 100*v),
                   fontsize=7, textcoords='offset points', xytext=(0, 9),
                   color='#d95f02', ha='center')

for k, (c, m) in zip(('SNIA', 'Strang'), (('#d95f02', 'o'), ('#1b9e77', 's'))):
    d = data[k]
    ax[1].loglog(d[:, 0], 100*np.abs(d[:, 1]-lim), m+'-', color=c, ms=6, label=k)
dts = np.array([0.011, 0.06])
ax[1].loglog(dts, 100*abs(e[0]-lim)*(dts/0.05), 'k--', lw=1.1,
             label=r'first order in $\Delta t$')
ax[1].set_xlabel(r'$\Delta t$  (s)')
ax[1].set_ylabel(r'error above the $\Delta t\to0$ limit  (%)')
ax[1].set_title('(b)  SNIA is first order; Strang has already converged',
                loc='left', fontsize=10)
ax[1].legend(fontsize=8, frameon=False); ax[1].grid(alpha=.3, which='both')

fig.tight_layout(); fig.savefig('v13_timestep_splitting.png', dpi=170)
fig.savefig('v13_timestep_splitting.pdf')
print(f"  SNIA successive-difference ratio {(e[0]-e[1])/(e[1]-e[2]):.3f}  (theory 2)")
print(f"  SNIA dt -> 0 limit  {100*lim:+.4f} %")
print(f"  Strang spread across 4x in dt  "
      f"{100*abs(data['Strang'][0,1]-data['Strang'][1,1]):.4f} pp")
print(f"  Strang at dt = 0.05 vs SNIA limit  "
      f"{100*abs(data['Strang'][0,1]-lim):.4f} pp")
print("  wrote v13_timestep_splitting.png and .pdf")
