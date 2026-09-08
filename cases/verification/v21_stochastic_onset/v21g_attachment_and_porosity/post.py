#!/usr/bin/env python3
"""V-21g acceptance: the two persistent per-face fields reach the arithmetic.

Every number is read from a written field.  The molar volume and the two
conductivities are the shipped defaults of the deposit basis, quoted here so
that a face's thickness and conductivity can be predicted from the porosity
the solver wrote for it.

The run stops one chemistry step after the gate opens.  Up to that step the
two passes hold identical solutions, so the reaction extent PhreeqcRM returns
is the same number face by face and the ratio of what the faces kept is the
attachment efficiency and nothing else, which is what makes the second check
exact to round-off.  The baseline for the reported inventory is
read from the write before the gate opened, so the kinetic reactant the case
starts with never enters the arithmetic as an assumed number.
"""
import math
import os
import sys

import numpy as np

import foamio

SIGMA = float(sys.argv[1])
PMIN = float(sys.argv[2])
PMAX = float(sys.argv[3])

VM = 36.93e-6      # molarVolume [m3/mol], the shipped default
KSOLID = 2.19      # kappaScale [W/(m K)], the shipped default
KWATER = 0.66      # kappaWater [W/(m K)], the shipped default
DY = 0.001 / 20    # wall cell height [m]: V_cell/A_face on this mesh

RESULT = []


def record(name, ok, detail):
    RESULT.append((name, ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}\n       {detail}")


def times(pdir):
    return sorted((float(d), d) for d in os.listdir(pdir)
                  if d.replace(".", "", 1).isdigit()
                  and os.path.isdir(os.path.join(pdir, d))
                  and float(d) > 0)


def field(d, name, n):
    return foamio.expand(
        foamio.read_scalar(os.path.join(d, "fluid", name)), n)


print("=== V-21g: attachment efficiency and per-face deposit porosity ===\n")

C = foamio.read_vector_x("pass_soc/0/fluid/C")
wall = np.isclose(C[:, 1], C[:, 1].min())
n = wall.size

tref = times("pass_ref")
tsoc = times("pass_soc")
pre_r, end_r = (os.path.join("pass_ref", d) for _t, d in (tref[0], tref[-1]))
pre_s, end_s = (os.path.join("pass_soc", d) for _t, d in (tsoc[0], tsoc[-1]))
print(f"       baseline write {tref[0][1]} s, depositing write {tref[-1][1]} s\n")

eta = field(end_s, "attachmentEfficiency", n)[wall]
poro = field(end_s, "depositPorosity", n)[wall]
kap = field(end_s, "depositKappaEffField", n)[wall]
thick = field(end_s, "scaleThickness", n)[wall]

dep_s = field(end_s, "scaleDeposited", n)[wall]
dep_r = field(end_r, "scaleDeposited", n)[wall]
ext_s = (field(end_s, "calciteMoles", n) - field(pre_s, "calciteMoles", n))[wall]
ext_r = (field(end_r, "calciteMoles", n) - field(pre_r, "calciteMoles", n))[wall]

# --- the sticking fraction --------------------------------------------------
# eta_f = min(1, p_a exp(sigma z - sigma^2/2)).  The clip at one is what makes
# it a fraction, and it pulls the mean below p_a by a known amount:
#
#   E[eta] = p_a Phi(a - sigma) + 1 - Phi(a),   a = sigma/2 - ln(p_a)/sigma,
#
# which is the number the sample is compared against.  At p_a = 1 the clip
# costs 2 - 2 Phi(sigma/2).
def normal_cdf(x):
    return 0.5 * (1.0 + math.erf(x / math.sqrt(2.0)))


PA = 1.0
if SIGMA > 0:
    a = SIGMA / 2.0 - math.log(PA) / SIGMA
    eta_mean = PA * normal_cdf(a - SIGMA) + 1.0 - normal_cdf(a)
else:
    eta_mean = min(1.0, PA)

sem = SIGMA / math.sqrt(eta.size)
record(
    "the sticking fraction has the mean its own law predicts",
    abs(eta.mean() - eta_mean) < 4.0 * sem,
    f"mean of {eta.size} faces = {eta.mean():.6f} against the law's "
    f"{eta_mean:.6f} at p_a = {PA} and sigma_eta = {SIGMA}, "
    f"{abs(eta.mean() - eta_mean) / sem:.2f} standard errors apart; range "
    f"[{eta.min():.4f}, {eta.max():.4f}].  The clip at one is what pulls the "
    f"mean below p_a, since a face cannot keep more of the reaction than "
    f"happened on it",
)

live = ext_r > 0
ratio = ext_s[live] / ext_r[live]
err = float(np.max(np.abs(ratio / eta[live] - 1.0)))
record(
    "a face keeps exactly its own efficiency of what it would have kept",
    err < 1e-8 and int(np.sum(live)) > 10,
    f"worst relative departure of the kept reaction extent from eta_f is "
    f"{err:.3e} over {int(np.sum(live))} faces; the ratio between the passes "
    f"spans [{ratio.min():.4f}, {ratio.max():.4f}] against an efficiency "
    f"spanning [{eta[live].min():.4f}, {eta[live].max():.4f}]",
)

# --- the per-face porosity --------------------------------------------------
record(
    "every face's porosity lies inside the range it was drawn from",
    bool(np.all((poro >= PMIN) & (poro <= PMAX))),
    f"{poro.size} faces, range [{poro.min():.6f}, {poro.max():.6f}] against "
    f"the requested [{PMIN}, {PMAX}]; mean {poro.mean():.6f} against the "
    f"uniform expectation {(PMIN + PMAX) / 2:.6f}",
)

kap_pred = poro * KWATER + (1.0 - poro) * KSOLID
kerr = float(np.max(np.abs(kap - kap_pred)))
record(
    "the per-face conductivity follows the porous mixing rule at that face's "
    "own porosity",
    kerr < 1e-9,
    f"worst |written - eps*kappa_water - (1 - eps)*kappa_solid| = "
    f"{kerr:.3e} W/(m K) over {kap.size} faces; the written conductivity "
    f"spans [{kap.min():.4f}, {kap.max():.4f}] W/(m K) against the case's "
    f"single {KSOLID:.4f}",
)

# Mass is the conserved quantity: a face's thickness is its own kept extent
# times V_m/(1 - phi_f), so the thickness per mole divided by that basis is
# one on every face, whatever the face's porosity.
basis_s = dep_s[live] * (1.0 - poro[live]) / (ext_s[live] * DY * VM)
basis_r = dep_r[live] / (ext_r[live] * DY * VM)
berr = float(max(np.max(np.abs(basis_s - 1.0)), np.max(np.abs(basis_r - 1.0))))
record(
    "a face's thickness per mole follows its own porosity, with mass the "
    "conserved quantity",
    berr < 1e-8,
    f"worst departure from one of thickness*(1 - phi_f)/(extent*dy*V_m) is "
    f"{berr:.3e} over {int(np.sum(live))} faces on both passes; the thickness "
    f"spans [{thick[live].min() * 1e12:.4f}, {thick[live].max() * 1e12:.4f}] pm "
    f"against [{dep_r[live].min() * 1e12:.4f}, {dep_r[live].max() * 1e12:.4f}] pm "
    f"on the single-porosity pass, so a porous face is thicker for the same mass",
)

print("\n=== summary ===")
for name, ok in RESULT:
    print(f"  {'PASS' if ok else 'FAIL'}  {name}")
print(f"  {sum(ok for _, ok in RESULT)}/{len(RESULT)} passed")
sys.exit(0 if all(ok for _, ok in RESULT) else 1)
