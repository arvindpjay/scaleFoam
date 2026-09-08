#!/usr/bin/env python3
"""
T-06: the four graded checks on the deposit macro-step.

  G1  with acceleration disabled the current build writes byte-identical
      fields to the build of this worktree before any change to it
  G2  the deposit ledger closes: the moles this run laid on the wall equal the
      moles booked on the flow clock plus the moles booked by the macro-steps,
      globally and on the worst face
  G3  the plate-mean wall-row calcium at each macro-step landing is within
      0.5 % of the unaccelerated value at the same fouling time
  G4  the thickness a macro-step adds, and therefore the thermal resistance it
      adds, equals (V_m/(1-eps)) * n_dot * dt_foul, with n_dot = R * dy1 the
      molar rate per unit area, and the resistance that thickness over the
      layer conductivity

Spec: the research repository
Run from the case folder after Allrun.
"""

import filecmp
import math
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))

# --- the deposit basis, as constant/fluid/speciesProperties carries it -------
EPS = 0.93                       # depositPorosity
KAPPA_W = 0.66                   # kappaWater
KAPPA_S = 5.0885714              # kappaScale, the solid conductivity
VM = 36.93e-6                    # molarVolume, m3/mol
VM_EFF = VM / (1.0 - EPS)        # m3/mol of porous layer
KAPPA_EFF = EPS * KAPPA_W + (1.0 - EPS) * KAPPA_S

TOL_LEDGER = 1e-9                # relative, round-off
TOL_CA = 5e-3                    # 0.5 %
TOL_G4 = 1e-9                    # relative; the case writes 15 significant
                                 # digits so that this is round-off and not
                                 # the precision of the output


def read_field(path):
    """internalField of an ascii volScalarField, as a list of floats."""
    with open(path) as f:
        txt = f.read()
    m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s*\n(\d+)\s*\n\(", txt)
    if m:
        n = int(m.group(1))
        start = m.end()
        end = txt.index(")", start)
        vals = [float(v) for v in txt[start:end].split()]
        assert len(vals) == n, f"{path}: expected {n} values, read {len(vals)}"
        return vals
    m = re.search(r"internalField\s+uniform\s+([-\d.eE+]+)\s*;", txt)
    if m:
        # A uniform field carries no per-cell values; the checks that need the
        # wall row skip such a time rather than invent them.
        return None
    raise RuntimeError(f"{path}: no internalField found")


def times(case, region="fluid"):
    out = []
    for d in os.listdir(case):
        try:
            t = float(d)
        except ValueError:
            continue
        if os.path.isdir(os.path.join(case, d, region)):
            out.append((t, d))
    return sorted(out)


def wall_cells(cy, dy1_guess=17.1e-6):
    """Indices of the wall-adjacent row: the cells whose centre sits below half
    the first cell height of the heated wall."""
    ymin = min(cy)
    return [i for i, y in enumerate(cy) if y < ymin * 1.5], 2.0 * ymin


def report(tag, ok, msg):
    print(f"  {'PASS' if ok else 'FAIL'}  {tag}: {msg}")
    return 0 if ok else 1


def main():
    rows = []
    fails = 0
    print("=== T-06: the deposit macro-step ===")

    # ---------------- G1 -------------------------------------------------
    a = os.path.join(HERE, "off_master", "45")
    b = os.path.join(HERE, "off_accel", "45")
    if not (os.path.isdir(a) and os.path.isdir(b)):
        fails += report("G1", False, "off_master/45 or off_accel/45 is missing")
        rows.append(("G1", "byte identity with acceleration off", "n/a", "FAIL"))
    else:
        diff = []
        for root, _, files in os.walk(a):
            for fn in files:
                pa = os.path.join(root, fn)
                pb = os.path.join(b, os.path.relpath(pa, a))
                if not os.path.exists(pb) or not filecmp.cmp(pa, pb, shallow=False):
                    diff.append(os.path.relpath(pa, a))
        nfiles = sum(len(f) for _, _, f in os.walk(a))
        ok = not diff
        fails += report("G1", ok,
                        f"{nfiles} files compared, {len(diff)} differ"
                        + ("" if ok else f": {diff[:5]}"))
        rows.append(("G1", "byte identity with acceleration off",
                     f"{len(diff)} of {nfiles} files differ",
                     "PASS" if ok else "FAIL"))

    # ---------------- G2 -------------------------------------------------
    led = os.path.join(HERE, "accel", "foulingLedger.dat")
    if not os.path.exists(led):
        fails += report("G2", False, "accel/foulingLedger.dat is missing")
        rows.append(("G2", "deposit ledger closes", "n/a", "FAIL"))
    else:
        worst_rel = 0.0
        worst_face = 0.0
        with open(led) as f:
            for line in f:
                if line.startswith("#") or not line.strip():
                    continue
                p = line.split()
                worst_rel = max(worst_rel, abs(float(p[5])))
                worst_face = max(worst_face, abs(float(p[6])))
        ok = worst_rel < TOL_LEDGER and worst_face < TOL_LEDGER
        fails += report("G2", ok,
                        f"global residual {worst_rel:.3e}, "
                        f"worst face {worst_face:.3e} (tolerance {TOL_LEDGER:.0e})")
        rows.append(("G2", "deposit ledger closes",
                     f"global {worst_rel:.2e}, worst face {worst_face:.2e}",
                     "PASS" if ok else "FAIL"))

    # ---------------- geometry, shared by G3 and G4 ----------------------
    cyfile = None
    for cand in times(os.path.join(HERE, "warmup")):
        p = os.path.join(HERE, "warmup", cand[1], "fluid", "Cy")
        if os.path.exists(p):
            cyfile = p
    if cyfile is None:
        print("  FAIL  G3, G4: warmup cell centres (Cy) are missing")
        rows.append(("G3", "wall-row calcium at each landing", "n/a", "FAIL"))
        rows.append(("G4", "resistance added by a macro-step", "n/a", "FAIL"))
        write_results(rows)
        return 1

    cy = read_field(cyfile)
    wall, dy1 = wall_cells(cy)

    # ---------------- G3 -------------------------------------------------
    acc = os.path.join(HERE, "accel")
    una = os.path.join(HERE, "unaccel")
    # Only the macro-step landings are compared: the legs also carry the
    # development snapshots they were copied from.
    landing_times = set()
    dat0 = os.path.join(acc, "foulingAcceleration.dat")
    if os.path.exists(dat0):
        with open(dat0) as f:
            for line in f:
                if line.startswith("#") or not line.strip():
                    continue
                landing_times.add(float(line.split()[1]))
    worst = 0.0
    worst_t = None
    npts = 0
    for t, d in times(acc):
        if landing_times and t not in landing_times:
            continue
        du = os.path.join(una, d, "fluid", "C_Ca")
        da = os.path.join(acc, d, "fluid", "C_Ca")
        if not (os.path.exists(du) and os.path.exists(da)):
            continue
        ca_u = read_field(du)
        ca_a = read_field(da)
        if ca_u is None or ca_a is None:
            continue
        mu = sum(ca_u[i] for i in wall) / len(wall)
        ma = sum(ca_a[i] for i in wall) / len(wall)
        rel = abs(ma - mu) / mu
        npts += 1
        if rel > worst:
            worst, worst_t = rel, t
    ok = npts > 0 and worst < TOL_CA
    fails += report("G3", ok,
                    f"{npts} landings compared, worst {worst*100:.4f} % "
                    f"at t = {worst_t} s (tolerance 0.5 %)")
    rows.append(("G3", "wall-row calcium at each landing",
                 f"{npts} landings, worst {worst*100:.4f} %",
                 "PASS" if ok else "FAIL"))

    # ---------------- G4 -------------------------------------------------
    # A macro-step is taken with the precipitation rate the equilibration
    # window before it left behind, and that is the rate written at the landing
    # the step starts from: the report and the write are taken at the end of a
    # window, and nothing touches the rate between then and the macro-step that
    # follows.  So the increment from landing j to landing j+1 is
    #
    #     d(delta) = R(landing j) * dy1 * V_m/(1-eps) * dtFoul(step j+1),
    #
    # and the resistance it adds is that thickness over the layer conductivity.
    # This case is set so that exactly one macro-step lands on each write, which
    # is checked before the comparison is made.
    dat = os.path.join(acc, "foulingAcceleration.dat")
    steps = []
    with open(dat) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            p = line.split()
            steps.append(dict(step=int(p[0]), t=float(p[1]),
                              dtFoul=float(p[3])))
    tdirs = dict((t, d) for t, d in times(acc))
    landed = [s for s in steps if s["t"] in tdirs]
    one_per_landing = (len(landed) == len(steps))

    worst4 = 0.0
    worst4_t = None
    n4 = 0
    for k in range(1, len(landed)):
        t0, t1 = landed[k - 1]["t"], landed[k]["t"]
        x0 = read_field(os.path.join(acc, tdirs[t0], "fluid", "scaleThickness"))
        x1 = read_field(os.path.join(acc, tdirs[t1], "fluid", "scaleThickness"))
        r0 = read_field(os.path.join(acc, tdirs[t0], "fluid",
                                     "precipitationRate"))
        dtf = landed[k]["dtFoul"]
        for i in wall:
            pred = max(r0[i], 0.0) * dy1 * VM_EFF * dtf
            got = x1[i] - x0[i]
            predR = pred / KAPPA_EFF
            gotR = got / KAPPA_EFF
            n4 += 1
            if predR > 1e-18:
                rel = abs(gotR - predR) / predR
                if rel > worst4:
                    worst4, worst4_t = rel, t1
    ok = n4 > 0 and worst4 < TOL_G4 and one_per_landing
    fails += report("G4", ok,
                    f"{n4} face-steps checked, worst {worst4:.3e} "
                    f"at t = {worst4_t} s (tolerance {TOL_G4:.0e}); "
                    f"{len(steps)} macro-steps on {len(landed)} landings; "
                    f"kappa_eff = {KAPPA_EFF:.4f} W/(m K), "
                    f"V_m/(1-eps) = {VM_EFF:.6e} m3/mol")
    rows.append(("G4", "resistance added by a macro-step",
                 f"{n4} face-steps, worst {worst4:.2e}",
                 "PASS" if ok else "FAIL"))

    write_results(rows)
    print("=== T-06:", "ALL CHECKS PASS" if fails == 0 else
          f"{fails} CHECK(S) FAILED", "===")
    return 1 if fails else 0


def write_results(rows):
    with open(os.path.join(HERE, "results.csv"), "w") as f:
        f.write("check,what,measured,verdict\n")
        for r in rows:
            f.write(",".join('"%s"' % c for c in r) + "\n")


if __name__ == "__main__":
    sys.exit(main())
