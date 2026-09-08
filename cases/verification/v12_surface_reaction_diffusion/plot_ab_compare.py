#!/usr/bin/env python3
"""V-12 (A-14) figure: configuration a (kineticsWallOnly false) against
configuration b (kineticsWallOnly true, the ADR-018 drift reset active),
same mesh family, same closed form.

Panel a  wall-value error against dy for both configurations
Panel b  relative L2 against dy for both configurations

Writes v12_config_ab_compare.png and .pdf.
"""
import re
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.special import erf, erfcx

D, LY = 7.9e-10, 5.0e-3
A_r, CEQ_KGW, CA0_KGW = 7.629762735e-09, 6.649256896e-06, 3.0e-05
TEND = 600
NYS = (200, 400, 800)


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


seed = uni('0.orig/C_Ca')
scale = seed/(CA0_KGW*1000.0)
c_eq = CEQ_KGW*1000.0*scale
u0, kr = seed - c_eq, A_r/c_eq


def sweep(config):
    dys, l2s, wes = [], [], []
    for ny in NYS:
        d = f'results/{config}/ny{ny}'
        y, cc = prof(rd(f'{d}/{TEND}/C_Ca'), rd(f'{d}/0/Cy'))
        un, ue = (cc-c_eq)/u0, exact(y, TEND, kr)
        dys.append(LY/ny)
        l2s.append(np.linalg.norm(un-ue)/np.linalg.norm(ue))
        wes.append((un[0]-ue[0])/ue[0])
    return map(np.array, (dys, l2s, wes))


dys_a, l2_a, we_a = sweep('a')
dys_b, l2_b, we_b = sweep('b')

fig, ax = plt.subplots(1, 2, figsize=(10.6, 4.4))

ax[0].semilogx(dys_a*1e6, 100*we_a, 'o-', color='#d95f02', label='a: kineticsWallOnly false')
ax[0].semilogx(dys_b*1e6, 100*we_b, 's--', color='#7570b3', label='b: kineticsWallOnly true (ADR-018 reset)')
ax[0].set_xlabel(r'$\Delta y$  ($\mu$m)'); ax[0].set_ylabel('wall-value error  (%)')
ax[0].set_title(r'(a)  wall value at $t$ = 600 s', loc='left', fontsize=10)
ax[0].legend(fontsize=7.5, frameon=False); ax[0].grid(alpha=.3)

ax[1].loglog(dys_a*1e6, 100*l2_a, 'o-', color='#d95f02', label='a')
ax[1].loglog(dys_b*1e6, 100*l2_b, 's--', color='#7570b3', label='b')
ax[1].set_xlabel(r'$\Delta y$  ($\mu$m)'); ax[1].set_ylabel(r'relative $L_2$  (%)')
ax[1].set_title('(b)  profile error', loc='left', fontsize=10)
ax[1].legend(fontsize=7.5, frameon=False); ax[1].grid(alpha=.3, which='both')

fig.tight_layout()
fig.savefig('v12_config_ab_compare.png', dpi=170)
fig.savefig('v12_config_ab_compare.pdf')

print("  Ny    wall err a    wall err b    diff(b-a)pp    L2 a       L2 b")
for ny, wa, wb, la, lb in zip(NYS, we_a, we_b, l2_a, l2_b):
    print(f"  {ny:4d}  {100*wa:+9.4f} %  {100*wb:+9.4f} %  {100*(wb-wa):+9.4f}   "
          f"{100*la:7.4f} %  {100*lb:7.4f} %")
print("  wrote v12_config_ab_compare.png and .pdf")
