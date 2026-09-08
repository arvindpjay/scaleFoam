#!/usr/bin/env python3
"""V-13 (A-13) figure: splitting error at the calibration anchor's own mesh
(dy1 = 17.08 um), against the closed form, for SNIA and Strang at
chemistryInterval 10 (the anchor's as-built decomposition) and 1 (symmetric).

Panel a  wall-value error against dt_chem, four series
Panel b  L_infinity(rel) against dt_chem, same four series

Writes v13_anchor_splitting.png and .pdf.
"""
import glob, os, re
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.special import erf, erfcx

D = 7.9e-10
A_r, CEQ_KGW, CA0_KGW = 7.629762735e-09, 6.649256896e-06, 3.0e-05
TEND = 600.0
TAG_RE = re.compile(r'dt_(SNIA|Strang)_chem([0-9.]+)_i(\d+)$')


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


seed = float(re.search(r'internalField\s+uniform\s+([-\d.eE+]+)\s*;',
                        open('0.orig/C_Ca').read()).group(1))
c_eq = CEQ_KGW*1000.0*seed/(CA0_KGW*1000.0)
u0, kr = seed - c_eq, A_r/c_eq


def wall_and_linf(d):
    nydir = glob.glob(os.path.join(d, 'ny*'))[0]
    ny = int(re.search(r'ny(\d+)', nydir).group(1))
    y, cy = prof(rd(f'{nydir}/{int(TEND)}/C_Ca'), rd(f'{nydir}/0/Cy'))
    un, ue = (cy-c_eq)/u0, exact(y, TEND, kr)
    werr = (un[0]-ue[0])/ue[0]
    linf = np.max(np.abs(un-ue))/np.max(np.abs(ue))
    dy = y[1]-y[0]
    return dy, werr, linf, ny


rows = []
for d in sorted(glob.glob('results/dt_*_i*')):
    m = TAG_RE.search(os.path.basename(d))
    if not m:
        continue
    scheme, chemdt, interval = m.group(1), float(m.group(2)), int(m.group(3))
    dy, werr, linf, ny = wall_and_linf(d)
    rows.append((scheme, interval, chemdt, werr, linf, dy, ny))

if not rows:
    raise SystemExit("no results/dt_*_i* directories; run ./Allrun anchor first")

dy, ny = rows[0][5], rows[0][6]

series = {}
for scheme, interval, chemdt, werr, linf, _, _ in rows:
    series.setdefault((scheme, interval), []).append((chemdt, werr, linf))
for k in series:
    series[k].sort()

style = {
    ('SNIA', 10):   dict(color='#d95f02', marker='o', ls='-',  label='SNIA, interval 10 (as-built)'),
    ('SNIA', 1):    dict(color='#d95f02', marker='o', ls='--', label='SNIA, interval 1'),
    ('Strang', 10): dict(color='#1b9e77', marker='s', ls='-',  label='Strang, interval 10 (as-built)'),
    ('Strang', 1):  dict(color='#1b9e77', marker='s', ls='--', label='Strang, interval 1 (symmetric)'),
}

fig, ax = plt.subplots(1, 2, figsize=(11.0, 4.4))

for k, pts in sorted(series.items()):
    pts = np.array(pts)
    st = style[k]
    ax[0].semilogx(pts[:, 0], 100*pts[:, 1], color=st['color'], marker=st['marker'],
                    ls=st['ls'], ms=6, label=st['label'])
    ax[1].loglog(pts[:, 0], 100*pts[:, 2], color=st['color'], marker=st['marker'],
                 ls=st['ls'], ms=6, label=st['label'])

ax[0].axvline(1.0, color='k', lw=0.8, ls=':')
ax[0].annotate('production\n(1 s, SNIA, i=10)', (1.0, ax[0].get_ylim()[0]),
               fontsize=7, ha='center', va='bottom', xytext=(0, 3),
               textcoords='offset points')
ax[0].set_xlabel(r'$\Delta t_{chem}$  (s)'); ax[0].set_ylabel('wall-value error  (%)')
ax[0].set_title(rf'(a)  $\Delta y_1$ = {dy*1e6:.2f} $\mu$m ($N_y$ = {ny}), $t$ = 600 s',
                loc='left', fontsize=10)
ax[0].legend(fontsize=7.5, frameon=False, loc='best'); ax[0].grid(alpha=.3)

ax[1].set_xlabel(r'$\Delta t_{chem}$  (s)'); ax[1].set_ylabel(r'$L_\infty$(rel)  (%)')
ax[1].set_title('(b)  profile max-norm error', loc='left', fontsize=10)
ax[1].legend(fontsize=7.5, frameon=False); ax[1].grid(alpha=.3, which='both')

fig.tight_layout()
fig.savefig('v13_anchor_splitting.png', dpi=170)
fig.savefig('v13_anchor_splitting.pdf')

prod = [r for r in rows if r[0] == 'SNIA' and r[1] == 10 and abs(r[2]-1.0) < 1e-9]
if prod:
    print(f"  anchor production setting (SNIA, i=10, dt_chem=1s): "
          f"wall error {100*prod[0][3]:+.4f} %, L_inf {100*prod[0][4]:.4f} %")
print("  wrote v13_anchor_splitting.png and .pdf")
