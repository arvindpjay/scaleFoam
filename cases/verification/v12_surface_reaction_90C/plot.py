#!/usr/bin/env python3
"""V-12 at 90 degC (B-06) figure: configuration a (kineticsWallOnly false,
no reset) against configuration b (kineticsWallOnly true, the ADR-018 drift
reset active) against configuration c (kineticsWallOnly true, transported
excess H and O in place of the reset), same mesh family, same closed form,
evaluated at this case's own D and A_r (see post.py header).

Panel a  wall-value error against dy for all three configurations
Panel b  relative L2 against dy for all three configurations

Writes v12_90C_config_abc_compare.png and .pdf.
"""
import os
import re
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.special import erf, erfcx

D, LY = 2.7113108046457227e-09, 9.262881561941773e-3
# CEQ_M3 is a self-consistent fit of Omega = Ca/c_eq to configuration a's own
# (Ca, Omega) pairs (see post.py header and the research repository
# b06-reset-cost-90C.md), not the EQUILIBRIUM_PHASES seed value, which is
# 32% low because it lets pH drift over a single large reaction extent.
A_r, CEQ_M3 = 1.3304796135939201e-08, 8.25383130261504e-03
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
c_eq = CEQ_M3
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
    return tuple(map(np.array, (dys, l2s, wes)))


configs = [c for c in ('a', 'b', 'c') if os.path.isdir(f'results/{c}')]
style = {'a': ('o-', '#d95f02', 'a: kineticsWallOnly false (no reset)'),
         'b': ('s--', '#7570b3', 'b: kineticsWallOnly true (ADR-018 reset)'),
         'c': ('^:', '#1b9e77', 'c: transported excess H/O (B-06)')}
data = {c: sweep(c) for c in configs}

fig, ax = plt.subplots(1, 2, figsize=(10.6, 4.4))

for c in configs:
    dys, l2s, wes = data[c]
    m, col, lab = style[c]
    ax[0].semilogx(dys*1e6, 100*wes, m, color=col, label=lab)
    ax[1].loglog(dys*1e6, 100*l2s, m, color=col, label=lab.split(':')[0])

ax[0].set_xlabel(r'$\Delta y$  ($\mu$m)'); ax[0].set_ylabel('wall-value error  (%)')
ax[0].set_title(r'(a)  wall value at $t$ = 600 s, SOLUTION 90 $^\circ$C', loc='left', fontsize=10)
ax[0].legend(fontsize=7, frameon=False); ax[0].grid(alpha=.3)

ax[1].set_xlabel(r'$\Delta y$  ($\mu$m)'); ax[1].set_ylabel(r'relative $L_2$  (%)')
ax[1].set_title('(b)  profile error', loc='left', fontsize=10)
ax[1].legend(fontsize=7.5, frameon=False); ax[1].grid(alpha=.3, which='both')

fig.tight_layout()
fig.savefig('v12_90C_config_abc_compare.png', dpi=170)
fig.savefig('v12_90C_config_abc_compare.pdf')

hdr = "  Ny  " + "".join(f"   {c}: wall err   {c}: L2   " for c in configs)
print(hdr)
for i, ny in enumerate(NYS):
    row = f"  {ny:4d} "
    for c in configs:
        _, l2s, wes = data[c]
        row += f"   {100*wes[i]:+9.4f} %  {100*l2s[i]:7.4f} % "
    print(row)
if 'a' in configs and 'b' in configs:
    _, l2_a, we_a = data['a']; _, l2_b, we_b = data['b']
    print("  diff (b - a), wall value, pp:", [f"{100*(wb-wa):+.4f}" for wa, wb in zip(we_a, we_b)])
if 'a' in configs and 'c' in configs:
    _, l2_a, we_a = data['a']
    _, l2_c, we_c = data['c']
    print("  diff (c - a), wall value, pp:", [f"{100*(wc-wa):+.4f}" for wa, wc in zip(we_a, we_c)])
print(f"  wrote v12_90C_config_abc_compare.png and .pdf ({len(configs)} configuration(s): {configs})")
