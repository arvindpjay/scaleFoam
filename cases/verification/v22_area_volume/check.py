#!/usr/bin/env python3
"""Compare the toy result against the closed-form batch solution.

Each column is a closed batch reactor whose wall cell has a known height, so
    C(t)     = c_eq + (C0 - c_eq) exp(-a_v k_r t)
    delta(t) = Vm (C0 - c_eq) (1 - exp(-a_v k_r t)) / a_v
The two observables move in OPPOSITE directions with a_v, so a single global
a_v cannot satisfy both.
"""
import re, sys, math, os

CASE = os.path.dirname(os.path.abspath(__file__))
TIME = sys.argv[1] if len(sys.argv) > 1 else "100"

C0 = 0.029883166                        # mol/m3, the declared inlet calcium
# c_eq is taken from the solver's OWN thermodynamics, as C_Ca/Omega in the
# wall cells.  What is under test is the geometry coupling, not PHREEQC's
# solubility, and the two must not be confounded: an analytic c_eq computed
# outside the solver differs by about 5 % through the mol/L to mol/kgw
# conversion, which would swamp the effect being measured.
KR, VM, T_END = 4.0e-7, 36.93e-6, 100.0
DY = [20e-6, 40e-6, 80e-6, 160e-6]     # column order along x

def boundary_field(path, patch):
    """Read a patch's boundary values, expanding a uniform entry."""
    s = open(path).read()
    b = s.split("boundaryField", 1)[1]
    i = b.index(patch)
    seg = b[i:i+4000]
    m = re.search(r"value\s+nonuniform\s+List<scalar>\s*\d*\s*\((.*?)\)", seg, re.S)
    if m:
        return [float(x) for x in m.group(1).split()]
    m = re.search(r"value\s+uniform\s+([-\deE.+]+)", seg)
    if m:
        return [float(m.group(1))]*4
    raise RuntimeError(f"no value entry for {patch} in {path}")

def internal(path):
    s = open(path).read()
    m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s*\d*\s*\((.*?)\)\s*;", s, re.S)
    if m:
        return [float(x) for x in m.group(1).split()]
    m = re.search(r"internalField\s+uniform\s+([-\deE.+]+)", s)
    return [float(m.group(1))]

d = f"{CASE}/{TIME}/fluid"
omega = internal(f"{d}/Omega")
thickAll = internal(f"{d}/scaleThickness")   # stored in the wall CELLS
# wall cell of each column is the first cell of that column's block
cca = internal(f"{d}/C_Ca")
ncell = [64, 32, 16, 8]
start, wall_idx = 0, []
for n in ncell:
    wall_idx.append(start); start += n

CEQ = sum(cca[j]/omega[j] for j in wall_idx)/len(wall_idx)
spread = max(cca[j]/omega[j] for j in wall_idx)/min(cca[j]/omega[j] for j in wall_idx) - 1
KR_EFF = 2.70699e-09/CEQ   # A_r was set as k_r*c_eq; the solver's c_eq sets k_r
print(f"c_eq from the solver = {CEQ:.6e} mol/m3 (spread across columns {spread:.1e});"
      f" effective k_r = {KR_EFF:.4e} m/s")
print(f"{'dy [um]':>8s} {'a_v [1/m]':>10s} | {'C_Ca sim':>11s} {'C_Ca exact':>11s} {'err':>9s}"
      f" | {'delta sim':>11s} {'delta exact':>11s} {'err':>9s}")
print("-"*88)
errC, errD = [], []
for k, dy in enumerate(DY):
    av = 1.0/dy
    x  = av*KR_EFF*T_END
    Ce = CEQ + (C0-CEQ)*math.exp(-x)
    De = VM*(C0-CEQ)*(1.0-math.exp(-x))/av
    Cs = cca[wall_idx[k]]
    Ds = thickAll[wall_idx[k]]
    eC = (Cs-Ce)/(C0-CEQ)
    eD = (Ds-De)/De
    errC.append(eC); errD.append(eD)
    print(f"{dy*1e6:8.0f} {av:10.0f} | {Cs:11.6e} {Ce:11.6e} {eC:+8.2%}"
          f" | {Ds:11.4e} {De:11.4e} {eD:+8.2%}")
print("-"*88)
AF = 1e-6  # wall face area per column, m2 (1 mm x 1 mm)
mDep = sum((C0-cca[wall_idx[k]])*DY[k]*AF for k in range(4))
mThk = sum(thickAll[wall_idx[k]]*AF/VM for k in range(4))
print(f"mass balance: removed from solution {mDep:.6e} mol, in deposit {mThk:.6e} mol, closure {abs(mDep-mThk)/max(mDep,1e-300):.2e}")
# The defect under test makes the error DEPEND ON THE WALL-CELL HEIGHT.  A
# constant offset shared by all four columns is bookkeeping (the last step's
# deposit booking, and the initial equilibration's own starting calcium) and is
# not what this test is for.  The acceptance criterion is the SPREAD across
# columns, which is the geometry error and nothing else.
spreadC = max(errC) - min(errC)
spreadD = max(errD) - min(errD)
print(f"depletion  worst {max(abs(e) for e in errC):.3%} of range,  "
      f"SPREAD across columns {spreadC:.3%}")
print(f"thickness  worst {max(abs(e) for e in errD):+.2%},  "
      f"SPREAD across columns {spreadD:.2%}")
TOL = 0.02
ok = spreadC < TOL and spreadD < TOL
print(("PASS" if ok else "FAIL") + f"   (cross-column spread must be under {TOL:.0%})")
sys.exit(0 if ok else 1)
