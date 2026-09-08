#!/usr/bin/env python3
"""V-11 figure: Damkohler sweep against the Robin-wall Graetz eigen-solution.

(a) axial decay of the bulk-mean excess, against the single-mode exponential
(b) lambda_1^2 against Da: simulation, exact, and the value the discrete wall
    coupling should give, Da_eff = Da (1 + Da dy / 2b)
(c) sensitivity of the fitted lambda_1^2 to the fitting window, which is how
    much of the discrepancy is mode contamination and how much is not
"""
import os, re, sys
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from eigen import eigen

D, B, CEQ = 7.9e-10, 5.0e-4, 6.614749379e-03
DY = 1.0e-3/40

def sc(p):
    t = open(p).read()
    return np.array([float(x) for x in re.search(
        r'internalField\s+nonuniform\s+List<scalar>\s*\n\d+\s*\n\((.*?)\n\)', t, re.S).group(1).split()])
def vx(p):
    t = open(p).read()
    return np.array([float(s.split()[0]) for s in re.findall(r'\(([^)]*)\)', re.search(
        r'internalField\s+nonuniform\s+List<vector>\s*\n\d+\s*\n\((.*?)\n\)', t, re.S).group(1))])

root = sys.argv[1] if len(sys.argv) > 1 else 'results'
DAS = [0.01, 0.1, 1.0, 10.0, 100.0]
cx, cy = sc(f'{root}/da0.01/50/Cx'), sc(f'{root}/da0.01/50/Cy')
xu = np.unique(np.round(cx, 12))

def bulk(da, t=5050):
    c, u = sc(f'{root}/da{da:g}/{t}/C_Ca'), vx(f'{root}/da{da:g}/{t}/U')
    ub, um = [], []
    for xv in xu:
        m = np.isclose(cx, xv, atol=1e-12)
        ub.append(float(np.sum(u[m]*(c[m]-CEQ))/np.sum(u[m]))); um.append(float(u[m].mean()))
    return np.array(ub), float(np.mean(np.array(um)[xu > 0.12]))

WINDOWS = [(0.06, 0.19), (0.12, 0.19), (0.15, 0.195), (0.17, 0.195)]
fig, ax = plt.subplots(1, 3, figsize=(15.2, 4.5))
cols = ['#1b9e77', '#d95f02', '#7570b3', '#e7298a', '#66a61e']

lam_sim, lam_win = [], []
for da, c in zip(DAS, cols):
    ub, u_m = bulk(da)
    Pe = u_m*B/D
    xi = xu/(B*Pe)
    ax[0].semilogy(xi, ub/ub[0], '-', color=c, lw=1.6, label=rf'$Da$ = {da:g}')
    l2e = eigen(da)[0]
    s = (xu >= 0.12) & (xu <= 0.19)
    ax[0].semilogy(xi[s], (ub[0]/ub[0])*np.exp(-l2e*(xi[s]-xi[0])), '--',
                   color=c, lw=1.0, alpha=.8)
    row = []
    for lo, hi in WINDOWS:
        m = (xu >= lo) & (xu <= hi)
        row.append(-np.polyfit(xu[m], np.log(ub[m]), 1)[0]*B*Pe)
    lam_win.append(row); lam_sim.append(row[3])
lam_win = np.array(lam_win); lam_sim = np.array(lam_sim)

ax[0].set_xlabel(r'$\xi = x/(b\,Pe_b)$'); ax[0].set_ylabel(r'$u_b/u_b(0)$')
ax[0].set_title('(a)  axial decay; dashed is the single-mode exponential',
                loc='left', fontsize=10)
ax[0].legend(fontsize=8, frameon=False); ax[0].grid(alpha=.3, which='both')

dag = np.logspace(-2.2, 2.2, 22)
ax[1].semilogx(dag, [eigen(d)[0] for d in dag], 'k-', lw=2, label=r'exact, $\lambda_1^2(Da)$')
ax[1].semilogx(dag, [eigen(d*(1+d*DY/(2*B)))[0] for d in dag], '--', lw=1.5,
               color='#7570b3', label=r'$\lambda_1^2(Da_{\rm eff})$, $Da_{\rm eff}=Da(1+Da\,\Delta y/2b)$')
ax[1].semilogx(DAS, lam_sim, 'o', ms=7, mfc='none', mew=1.8, color='#d95f02',
               label='scaleFoam, latest window')
ax[1].set_xlabel(r'$Da = k_1 b/D$'); ax[1].set_ylabel(r'$\lambda_1^2$')
ax[1].set_title(r'(b)  decay eigenvalue against $Da$', loc='left', fontsize=10)
ax[1].legend(fontsize=8, frameon=False, loc='upper left'); ax[1].grid(alpha=.3)

for i, (da, c) in enumerate(zip(DAS, cols)):
    ex = eigen(da)[0]
    ax[2].plot([w[0] for w in WINDOWS], 100*(lam_win[i]/ex - 1), 'o-', color=c,
               ms=5, label=rf'$Da$ = {da:g}')
ax[2].axhline(0, color='k', lw=1)
ax[2].set_xlabel(r'start of the fitting window, $x$ (m)')
ax[2].set_ylabel(r'error in $\lambda_1^2$ against exact  (%)')
ax[2].set_title('(c)  higher modes decay; the high-$Da$ bias does not',
                loc='left', fontsize=10)
ax[2].legend(fontsize=8, frameon=False); ax[2].grid(alpha=.3)

fig.tight_layout(); fig.savefig('v11_damkohler_sweep.png', dpi=170)
print("      Da    lam^2 sim   lam^2 exact    err       lam^2(Da_eff)   err")
for da, ls in zip(DAS, lam_sim):
    ex = eigen(da)[0]; ef = eigen(da*(1+da*DY/(2*B)))[0]
    print(f"   {da:7.3g} {ls:11.6f} {ex:12.6f} {100*(ls/ex-1):+8.2f} % "
          f"{ef:13.6f} {100*(ls/ef-1):+8.2f} %")
print("  wrote v11_damkohler_sweep.png")
