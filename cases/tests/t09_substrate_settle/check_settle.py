#!/usr/bin/env python3
"""
T-09: the substrate settle phase and its guard.

Six graded checks, written to results.csv and printed.  Returns non-zero if
any fails.

  G1  byte identity with the feature off
  G2  the settle ends on the settled flux, and that flux is the applied power
  G3  acceleration on a warming block is refused, with the drift named
  G4  the first macro-step's landing flux is the settled flux
  G5  the settle advances neither the deposit clock nor the induction clock
  G6  the deposit ledger closes on the accelerated leg after a settle

Spec: the research repository
"""

import csv
import filecmp
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))

Q_APPLIED = 57600.0     # W/m2 on the outer face of the block, and therefore
                        # at the interface once the block has settled
KAPPA_SOLID = 16.3      # W/(m K), AISI 316L
DY_SOLID = 0.020/10     # m, the solid's wall-normal cell height
PSI_SEED = 0.25         # the nucleation clock the clocks leg is seeded with
ACCEL_START = 1025.0
LAND = 400.0
TOL_FLUX = 1e-3         # 0.1 %
TOL_LEDGER = 1e-9

ROWS = []
FAILS = 0


def add(tag, quantity, value, expected, verdict, note=""):
    ROWS.append(dict(check=tag, quantity=quantity, value=value,
                     expected=expected, verdict=verdict, note=note))


def report(tag, ok, msg):
    global FAILS
    print(("  %-4s %-6s %s" % (tag, "PASS" if ok else "FAIL", msg)))
    if not ok:
        FAILS += 1
    return 0 if ok else 1


def read_field(path):
    with open(path) as f:
        txt = f.read()
    m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s*\n?\s*(\d+)"
                  r"\s*\n\(", txt)
    if m:
        n = int(m.group(1))
        start = m.end()
        end = txt.index(")", start)
        vals = [float(v) for v in txt[start:end].split()]
        return vals if len(vals) == n else None
    m = re.search(r"internalField\s+uniform\s+([-\d.eE+]+)\s*;", txt)
    if m:
        return [float(m.group(1))]
    return None


def read_patch_field(path, patch):
    """The per-face `value` of one patch of an ascii volScalarField.

    A mixed boundary condition writes refValue, refGradient, valueFraction and
    value in that order, so a search for the first List<scalar> after the patch
    name returns refValue rather than the face values.  The lower-case keyword
    `value` followed by whitespace matches neither refValue nor valueFraction.
    """
    with open(path) as f:
        txt = f.read()
    i = txt.find("boundaryField")
    if i < 0:
        return None
    j = txt.find(patch, i)
    if j < 0:
        return None
    seg = txt[j:]
    m = re.search(r"\bvalue\s+nonuniform\s+List<scalar>\s*\n?\s*(\d+)"
                  r"\s*\n\(", seg)
    if m:
        n = int(m.group(1))
        start = m.end()
        end = seg.index(")", start)
        vals = [float(v) for v in seg[start:end].split()]
        return vals if len(vals) == n else None
    m = re.search(r"\bvalue\s+uniform\s+([-\d.eE+]+)\s*;", seg)
    if m:
        return [float(m.group(1))]
    return None


def solid_top_row(leg_or_warm):
    """Indices of the solid cells adjacent to the interface."""
    for tn in sorted(os.listdir(leg_or_warm)):
        p = os.path.join(leg_or_warm, tn, "solid", "Cy")
        if os.path.exists(p):
            cy = read_field(p)
            if cy and len(cy) > 1:
                ymax = max(cy)
                return [i for i, y in enumerate(cy) if abs(y - ymax) < 1e-9]
    return None


def interface_flux(tdir, idx):
    """Plate-mean flux arriving at the interface [W/m2].

    The same measure the solver's settle test uses: kappa_s times the
    solid-side surface-normal gradient, which on this orthogonal mesh is
    (T_cell - T_face) / (dy/2), area weighted over faces of equal area.
    """
    p = os.path.join(tdir, "solid", "T")
    if not os.path.exists(p):
        return None
    T = read_field(p)
    Tf = read_patch_field(p, "solid_to_fluid")
    if not T or not Tf:
        return None
    tmean = sum(T[i] for i in idx)/len(idx)
    fmean = sum(Tf)/len(Tf)
    return KAPPA_SOLID*(tmean - fmean)/(DY_SOLID/2.0)


def parse_settle_trailer(path):
    if not os.path.exists(path):
        return None
    trailer = None
    for line in open(path):
        if line.startswith("# settle complete"):
            trailer = line.strip()
    if trailer is None:
        return None
    m = re.search(r"flowTime ([\d.eE+-]+) s, (\d+) steps; flux "
                  r"([\d.eE+-]+) -> ([\d.eE+-]+) W/m2; drift ([\d.eE+-]+); "
                  r"ended on (.*)$", trailer)
    if not m:
        return None
    return dict(duration=float(m.group(1)), steps=int(m.group(2)),
                entry=float(m.group(3)), exit=float(m.group(4)),
                drift=float(m.group(5)), ended=m.group(6).strip())


def main():
    print("\nT-09: the substrate settle phase and its guard\n")

    # ---------------- G1: byte identity ---------------------------------
    ref = os.path.join(HERE, "off_master", "25")
    for leg, label in (("off_settle", "the feature absent from the dict"),
                       ("off_flag", "the dict present, both switches off")):
        b = os.path.join(HERE, leg, "25")
        if not (os.path.isdir(ref) and os.path.isdir(b)):
            report("G1", False, "%s/25 or off_master/25 is missing" % leg)
            add("G1", "byte identity, %s" % label, "n/a", "0 files differ",
                "FAIL")
            continue
        diff = []
        n = 0
        for root, _, files in os.walk(ref):
            for fn in files:
                pa = os.path.join(root, fn)
                pb = os.path.join(b, os.path.relpath(pa, ref))
                n += 1
                if (not os.path.exists(pb)
                        or not filecmp.cmp(pa, pb, shallow=False)):
                    diff.append(os.path.relpath(pa, ref))
        ok = not diff
        report("G1", ok, "%s: %d files compared, %d differ%s"
               % (label, n, len(diff), "" if ok else ": %s" % diff[:5]))
        add("G1", "byte identity, %s" % label,
            "%d of %d files differ" % (len(diff), n), "0 files differ",
            "PASS" if ok else "FAIL",
            "against the build before the settle phase existed")

    # ---------------- G2: the settle ends on the settled flux -----------
    st = parse_settle_trailer(os.path.join(HERE, "settle",
                                           "substrateSettle.dat"))
    if st is None:
        report("G2", False, "settle/substrateSettle.dat carries no trailer")
        add("G2", "the settle ends on the settled flux", "n/a",
            "ended on the settled flux", "FAIL")
        settled_flux = None
    else:
        settled_flux = st["exit"]
        ok_end = (st["ended"] == "the settled flux")
        report("G2", ok_end,
               "the settle ended on %s after %.1f s of flow clock "
               "(%d steps), drift %.3e"
               % (st["ended"], st["duration"], st["steps"], st["drift"]))
        add("G2", "how the settle ended", st["ended"], "the settled flux",
            "PASS" if ok_end else "FAIL",
            "%.1f s of flow clock, %d steps, exit drift %.3e"
            % (st["duration"], st["steps"], st["drift"]))

        rel = abs(st["exit"] - Q_APPLIED)/Q_APPLIED
        ok_q = rel < TOL_FLUX
        report("G2", ok_q,
               "settled interface flux %.2f W/m2 against the applied %.1f, "
               "%.4f %%" % (st["exit"], Q_APPLIED, rel*100))
        add("G2", "settled interface flux against the applied power",
            "%.2f W/m2" % st["exit"], "%.1f W/m2 within 0.1 %%" % Q_APPLIED,
            "PASS" if ok_q else "FAIL",
            "entry %.2f W/m2; at steady state every watt entering the outer "
            "face leaves through the interface" % st["entry"])

    # ---------------- G3: the refusal -----------------------------------
    log = os.path.join(HERE, "noguard", "log.scaleFoam")
    rcf = os.path.join(HERE, "noguard", "exitcode.txt")
    txt = open(log).read() if os.path.exists(log) else ""
    rc = 0
    if os.path.exists(rcf):
        m = re.search(r"EXIT_RC=(\d+)", open(rcf).read())
        rc = int(m.group(1)) if m else 0
    wanted = ["FOAM FATAL ERROR",
              "the substrate is still warming and acceleration is on",
              "settleSubstrate"]
    missing = [w for w in wanted if w not in txt]
    m = re.search(r"drifted by ([\d.eE+-]+) %", txt)
    drift_pc = m.group(1) if m else "not reported"
    ok = (rc != 0) and not missing
    report("G3", ok,
           "the run exited %d and the message names the drift (%s %%)%s"
           % (rc, drift_pc,
              "" if not missing else "; missing: %s" % missing))
    add("G3", "acceleration on a warming block", "refused, exit %d" % rc,
        "refused with the drift and the option named",
        "PASS" if ok else "FAIL",
        "the message reports a drift of %s %% over the last check interval "
        "and names foulingAcceleration.settleSubstrate" % drift_pc)

    # ---------------- G4: the first landing ------------------------------
    idx = solid_top_row(os.path.join(HERE, "warmup"))
    first_landing = os.path.join(HERE, "settle",
                                 ("%g" % (ACCEL_START + LAND)))
    if idx is None:
        report("G4", False, "no solid cell centres in warmup")
        add("G4", "the first landing's interface flux", "no geometry",
            "the settled flux within 0.1 %", "FAIL")
    elif not os.path.isdir(first_landing) or settled_flux is None:
        report("G4", False, "settle/%g or the settled flux is missing"
               % (ACCEL_START + LAND))
        add("G4", "the first landing's interface flux", "n/a",
            "the settled flux within 0.1 %", "FAIL")
    else:
        q1 = interface_flux(first_landing, idx)
        if q1 is None:
            report("G4", False, "no solid temperature at the first landing")
            add("G4", "the first landing's interface flux", "n/a",
                "the settled flux within 0.1 %", "FAIL")
        else:
            rel = abs(q1 - settled_flux)/settled_flux
            ok = rel < TOL_FLUX
            report("G4", ok,
                   "landing flux %.2f W/m2 against the settled %.2f, %.4f %%"
                   % (q1, settled_flux, rel*100))
            add("G4", "the first landing's interface flux",
                "%.2f W/m2" % q1,
                "the settled %.2f W/m2 within 0.1 %%" % settled_flux,
                "PASS" if ok else "FAIL",
                "at fouling time %g s; the same measure on both sides, "
                "kappa_s times the solid-side surface-normal gradient"
                % (ACCEL_START + LAND))

    # ---------------- G5: the two clocks stand still ---------------------
    before = os.path.join(HERE, "clocks", "5", "fluid")
    after = os.path.join(HERE, "clocks", "65", "fluid")
    need = ["scaleThickness", "inductionProgress"]
    missing = [f for f in need
               if not (os.path.exists(os.path.join(before, f))
                       and os.path.exists(os.path.join(after, f)))]
    if missing:
        report("G5", False, "clocks/5 or clocks/65 is missing %s" % missing)
        add("G5", "the deposit and induction clocks across a settle", "n/a",
            "both fields unchanged", "FAIL")
    else:
        worst = {}
        for f in need:
            a = read_field(os.path.join(before, f))
            b = read_field(os.path.join(after, f))
            if not a or not b or len(a) != len(b):
                worst[f] = None
            else:
                worst[f] = max(abs(x - y) for x, y in zip(a, b))
        ok = all(v == 0.0 for v in worst.values())
        seed = read_field(os.path.join(before, "scaleThickness"))
        seedmax = max(seed) if seed else None
        psi0 = read_field(os.path.join(before, "inductionProgress"))
        psimax = max(psi0) if psi0 else None
        report("G5", ok,
               "across the settle the deposit thickness moves by at most "
               "%s m and the nucleation progress by at most %s"
               % (worst["scaleThickness"], worst["inductionProgress"]))
        add("G5", "the deposit and induction clocks across a settle",
            "max change: thickness %s m, Psi %s"
            % (worst["scaleThickness"], worst["inductionProgress"]),
            "0 m and 0", "PASS" if ok else "FAIL",
            "a settle of 60 s that ran the whole stage on its cap, so the "
            "chemistry never ran and neither clock could advance.  The case "
            "enters the settle carrying the nucleation seed thickness "
            "%s m and a nucleation progress of %s, and leaves carrying the "
            "same" % (seedmax, psimax))

    # ------------- reported: the settle at the default tolerance ---------
    sd = parse_settle_trailer(os.path.join(HERE, "settle_default",
                                           "substrateSettle.dat"))
    if sd is None:
        print("  NOTE      settle_default carries no trailer")
    else:
        rel = abs(sd["exit"] - Q_APPLIED)/Q_APPLIED
        print("  NOTE      the settle at the shipped tolerance 1e-04: "
              "%.1f s of flow clock, %d steps, exit %.2f W/m2, %.4f %% "
              "from the applied power"
              % (sd["duration"], sd["steps"], sd["exit"], rel*100))
        add("NOTE", "the settle at the shipped default tolerance 1e-04",
            "%.1f s of flow clock, %d steps, exit %.2f W/m2"
            % (sd["duration"], sd["steps"], sd["exit"]),
            "reported, not graded", "NOTE",
            "%.4f %% short of the applied %.1f W/m2.  The interface flux "
            "approaches its steady value geometrically, so the tolerance "
            "asked for sets how much of the approach is left on the table; "
            "the graded leg asks for 1e-05." % (rel*100, Q_APPLIED))

    # ---------------- G6: the ledger -------------------------------------
    led = os.path.join(HERE, "settle", "foulingLedger.dat")
    if not os.path.exists(led):
        report("G6", False, "settle/foulingLedger.dat is missing")
        add("G6", "the deposit ledger after a settle", "n/a", "< 1e-09",
            "FAIL")
    else:
        wg = wf = 0.0
        for line in open(led):
            if line.startswith("#") or not line.strip():
                continue
            p = line.split()
            wg = max(wg, abs(float(p[5])))
            wf = max(wf, abs(float(p[6])))
        ok = wg < TOL_LEDGER and wf < TOL_LEDGER
        report("G6", ok, "global residual %.3e, worst face %.3e" % (wg, wf))
        add("G6", "the deposit ledger after a settle",
            "global %.2e, worst face %.2e" % (wg, wf), "< 1e-09",
            "PASS" if ok else "FAIL",
            "the moles on the wall against the moles booked on the flow "
            "clock plus those booked by the macro-steps")

    with open(os.path.join(HERE, "results.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["check", "quantity", "value",
                                           "expected", "verdict", "note"])
        w.writeheader()
        for r in ROWS:
            w.writerow(r)

    graded = [r for r in ROWS if r["verdict"] in ("PASS", "FAIL")]
    npass = sum(1 for r in graded if r["verdict"] == "PASS")
    print("\n%d of %d graded checks pass\n" % (npass, len(graded)))
    return 0 if FAILS == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
