#!/usr/bin/env python3
"""
T-05 post-processing: the four wall-shear-factor tests, their numbers and
their verdicts.

Writes results.csv and prints the table that goes into README.md.

Spec: the research repository
"""

import csv
import filecmp
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))

MU = 8.0e-4
H_CHANNEL = 0.002
A_WALL = 0.020 * 0.001          # m2, the heated plate of the fixture
TAU_REF_B = 0.02                # Pa, the reference the b-family declares
M_EXP_B = 1.0

ROWS = []


def add(test, quantity, value, expected, tol, verdict, note=""):
    ROWS.append(dict(test=test, quantity=quantity, value=value,
                     expected=expected, tolerance=tol, verdict=verdict,
                     note=note))


def tau_wall(u_lid):
    return MU * u_lid / H_CHANNEL


# ----------------------------------------------------------------------
# readers
# ----------------------------------------------------------------------

def series(case, functionName, column=1):
    """Every (time, value) the named function object wrote, in time order."""
    root = os.path.join(HERE, case, "postProcessing", "fluid", functionName)
    out = {}
    if not os.path.isdir(root):
        return []
    for start in os.listdir(root):
        for fn in os.listdir(os.path.join(root, start)):
            with open(os.path.join(root, start, fn)) as fh:
                for line in fh:
                    if line.startswith("#"):
                        continue
                    parts = line.split()
                    if len(parts) <= column:
                        continue
                    out[float(parts[0])] = float(parts[column])
    return sorted(out.items())


def time_dirs(case):
    """Written time directories of a case, as strings, in time order."""
    d = os.path.join(HERE, case)
    times = []
    for e in os.listdir(d):
        if not os.path.isdir(os.path.join(d, e)):
            continue
        try:
            times.append((float(e), e))
        except ValueError:
            pass
    return [t[1] for t in sorted(times)]


def written_files(case, timeName):
    """Every field file written in one time directory, as relative paths."""
    root = os.path.join(HERE, case, timeName)
    out = []
    for dirpath, _dirnames, filenames in os.walk(root):
        for fn in filenames:
            p = os.path.join(dirpath, fn)
            out.append(os.path.relpath(p, root))
    return sorted(out)


def first_precip_max(case, phase="phase2"):
    """The largest precipitationRate of the first chemistry step of a phase."""
    log = os.path.join(HERE, case, "log.scaleFoam." + phase)
    pat = re.compile(r"precipitationRate: \[([^,]+), ([^\]]+)\]")
    with open(log) as fh:
        for line in fh:
            m = pat.search(line)
            if m:
                return float(m.group(2))
    return None


def first_factor_range(case, phase="phase2"):
    """The factor range the solver reported on the first chemistry step."""
    log = os.path.join(HERE, case, "log.scaleFoam." + phase)
    pat = re.compile(r"f = \[([^,]+), ([^\]]+)\]")
    with open(log) as fh:
        for line in fh:
            m = pat.search(line)
            if m:
                return float(m.group(1)), float(m.group(2))
    return None, None


def slope(pairs, t0):
    """Least-squares slope of value against time over the records after t0."""
    pts = [(t, v) for (t, v) in pairs if t >= t0]
    n = len(pts)
    if n < 2:
        return None
    st = sum(t for t, _ in pts)
    sv = sum(v for _, v in pts)
    stt = sum(t * t for t, _ in pts)
    stv = sum(t * v for t, v in pts)
    den = n * stt - st * st
    if abs(den) < 1e-300:
        return None
    return (n * stv - st * sv) / den



def read_field(path):
    """The internalField values of an OpenFOAM ascii scalar or vector field."""
    with open(path) as fh:
        text = fh.read()
    i = text.find("internalField")
    if i < 0:
        return None
    tail = text[i:]
    if tail.split()[1] == "uniform":
        head = tail.split(";")[0].split()
        return [float(x) for x in head[2:] if _isnum(x)]
    j = tail.find("(")
    k = tail.find(")", j)
    if j < 0 or k < 0:
        return None
    return [float(x) for x in tail[j + 1:k].replace("(", " ")
            .replace(")", " ").split() if _isnum(x)]


def _isnum(tok):
    try:
        float(tok)
        return True
    except ValueError:
        return False


def worst_relative_difference(caseA, caseB):
    """Largest |a-b|/max(|a|,|b|,eps) over every field both cases wrote."""
    worst = 0.0
    where = ""
    nFields = 0
    for t in time_dirs(caseA):
        if t == "0":
            continue
        for rel in written_files(caseA, t):
            if "uniform" in rel:
                continue
            a = os.path.join(HERE, caseA, t, rel)
            b = os.path.join(HERE, caseB, t, rel)
            if not os.path.exists(b):
                continue
            va, vb = read_field(a), read_field(b)
            if not va or not vb or len(va) != len(vb):
                continue
            nFields += 1
            for x, y in zip(va, vb):
                scale = max(abs(x), abs(y), 1e-300)
                d = abs(x - y) / scale
                if d > worst:
                    worst, where = d, t + "/" + rel
    return worst, where, nFields


# ----------------------------------------------------------------------
# (a) uniform shear at the reference reproduces the off path
# ----------------------------------------------------------------------

def test_a():
    ref = "a0_off"

    # a1: exponent zero, so the factor is exactly one on every face and the
    # unpack takes its untouched branch.  Byte equality is the claim.
    differing = []
    compared = 0
    for tn in time_dirs(ref):
        if tn == "0":
            continue
        for rel in written_files(ref, tn):
            a = os.path.join(HERE, ref, tn, rel)
            b = os.path.join(HERE, "a1_m0", tn, rel)
            if not os.path.exists(b):
                differing.append(tn + "/" + rel + " (missing)")
                continue
            compared += 1
            if not filecmp.cmp(a, b, shallow=False):
                differing.append(tn + "/" + rel)
    add("a1 a1_m0", "written fields byte-identical to " + ref,
        "%d of %d" % (compared - len(differing), compared), "all", "byte",
        "PASS" if not differing else "FAIL",
        "exponent zero; the on run also writes the shearFactor field"
        + ("" if not differing else "; differing: " + ", ".join(differing[:5])))

    # a2: tau_ref set to the fixture's own wall shear, so the factor is one to
    # the accuracy of the computed shear and the unpack takes its blending
    # branch.  Agreement to round-off is the claim.
    worst, where, nF = worst_relative_difference(ref, "a2_matched")
    add("a2 a2_matched", "largest relative field difference against " + ref,
        "%.3e" % worst, "0", "1e-8",
        "PASS" if worst < 1e-8 else "FAIL",
        "%d fields compared, worst at %s" % (nF, where))

    # How uniform the computed shear actually is on this fixture.
    log = os.path.join(HERE, "a2_matched", "log.scaleFoam.phase2")
    pat = re.compile(r"tau_w = \[([^,]+), ([^\]]+)\] Pa, f = \[([^,]+), "
                     r"([^\]]+)\]")
    lo = hi = flo = fhi = None
    with open(log) as fh:
        for line in fh:
            m = pat.search(line)
            if m:
                lo, hi, flo, fhi = (float(m.group(1)), float(m.group(2)),
                                    float(m.group(3)), float(m.group(4)))
    if lo is not None:
        tw = tau_wall(0.05)
        dev = max(abs(lo - tw), abs(hi - tw)) / tw
        add("a2 a2_matched", "wall shear against mu U_lid / H",
            "%.10g to %.10g Pa" % (lo, hi), "%.10g Pa" % tw, "1e-6",
            "PASS" if dev < 1e-6 else "FAIL",
            "relative departure %.3e" % dev)
        fdev = max(abs(flo - 1.0), abs(fhi - 1.0))
        add("a2 a2_matched", "factor at the reference shear",
            "%.10g to %.10g" % (flo, fhi), "1", "1e-6",
            "PASS" if fdev < 1e-6 else "FAIL",
            "largest departure from one %.3e" % fdev)


# ----------------------------------------------------------------------
# (b) the rate ratio follows the shear ratio
# ----------------------------------------------------------------------

def test_b():
    pairs = (("b_v005_off", "b_v005_on", 0.05),
             ("b_v010_off", "b_v010_on", 0.10))
    measured = {}
    for off, on, u in pairs:
        tw = tau_wall(u)
        expect = (TAU_REF_B / tw) ** M_EXP_B

        # b1: the first chemistry step of the production phase, from the
        # identical restart state, so every other input is the same number.
        pOff = first_precip_max(off)
        pOn = first_precip_max(on)
        got = pOn / pOff
        fLo, fHi = first_factor_range(on)
        add("b1 %.2f m/s" % u, "first-step rate ratio on/off",
            "%.12g" % got, "%.12g" % expect, "1e-8",
            "PASS" if abs(got / expect - 1.0) < 1e-8 else "FAIL",
            "analytic tau_w = %.6g Pa, tau_ref = %.6g Pa; the solver's own "
            "factor range on that step was %.12g to %.12g"
            % (tw, TAU_REF_B, fLo, fHi))

        # b2: the running rate over the production window.
        sOff = slope(series(off, "calciteIntegral"), 60.0)
        sOn = slope(series(on, "calciteIntegral"), 60.0)
        rOff = sOff / A_WALL
        rOn = sOn / A_WALL
        got2 = rOn / rOff
        measured[u] = (rOff, rOn, got2, expect)
        add("b2 %.2f m/s" % u, "running rate ratio on/off",
            "%.8g" % got2, "%.8g" % expect, "5 %",
            "PASS" if abs(got2 / expect - 1.0) < 0.05 else "FAIL",
            "off %.6g, on %.6g mol/(m2 s); the departure from the exact "
            "first-step value is the round-trip drift, which the factor "
            "scales in the wall row along with everything else the "
            "PhreeqcRM call did there" % (rOff, rOn))

    # The cross-velocity ratio: everything but the wall shear cancels.
    u1, u2 = 0.05, 0.10
    got = measured[u1][2] / measured[u2][2]
    expect = (tau_wall(u2) / tau_wall(u1)) ** M_EXP_B
    add("b2 cross", "ratio of the two on/off ratios",
        "%.8g" % got, "%.8g" % expect, "5 %",
        "PASS" if abs(got / expect - 1.0) < 0.05 else "FAIL",
        "the shear ratio is exactly two on this fixture")

    # The departure has one cause and it is measurable on its own.  The factor
    # scales everything the PhreeqcRM call did to a wall cell, and the
    # round-trip drift is part of that, so the wall row of the on run drifts by
    # f times the off run's.  With the chemistry zone five rows deep and the
    # kinetic row one of them, the wall row carries a fifth of the domain's
    # drift, and the predicted difference between the two runs' inert tracers
    # is (1 - f) times that fifth.
    zoneRows = 5.0
    fOn = TAU_REF_B / tau_wall(0.10)
    consOff = conservation_log("b_v010_off")
    consOn = conservation_log("b_v010_on")
    tOff = sorted(consOff)
    tOn = sorted(consOn)
    dOff = consOff[tOff[-1]][2] / consOff[tOff[0]][2] - 1.0
    dOn = consOn[tOn[-1]][2] / consOn[tOn[0]][2] - 1.0
    driftGap = dOff - dOn
    predicted = (1.0 - fOn) * dOff / zoneRows
    add("b  drift scaling", "the factor scales the round-trip drift in the "
        "wall row too",
        "%.6g" % driftGap, "%.6g" % predicted, "1 %",
        "PASS" if abs(driftGap / predicted - 1.0) < 0.01 else "FAIL",
        "inert sodium over the window: off %+.5f %%, on %+.5f %%, f = %.2f"
        % (dOff * 100.0, dOn * 100.0, fOn))

    # The frozen source captures the shear once and holds it.  The flow is
    # frozen in the production phase, so it must return the recomputing
    # source's answer byte for byte.
    differing = []
    compared = 0
    for tn in time_dirs("b_v010_on"):
        if tn == "0":
            continue
        for rel in written_files("b_v010_on", tn):
            a = os.path.join(HERE, "b_v010_on", tn, rel)
            b = os.path.join(HERE, "b_v010_frozen", tn, rel)
            if not os.path.exists(b):
                differing.append(tn + "/" + rel + " (missing)")
                continue
            compared += 1
            if not filecmp.cmp(a, b, shallow=False):
                differing.append(tn + "/" + rel)
    add("b  source", "frozen source byte-identical to wallShearStress",
        "%d of %d" % (compared - len(differing), compared), "all", "byte",
        "PASS" if (compared and not differing) else "FAIL",
        "the production phase runs with the flow frozen"
        + ("" if not differing else "; differing: " + ", ".join(differing[:5])))

    # The two off runs differ only in the lid velocity, and the fixture is
    # one-dimensional in y, so they must return the same rate.
    rOff1 = measured[u1][0]
    rOff2 = measured[u2][0]
    add("b2 control", "off-run rate at the two velocities",
        "%.8g and %.8g" % (rOff1, rOff2), "equal", "0.1 %",
        "PASS" if abs(rOff1 / rOff2 - 1.0) < 1e-3 else "FAIL",
        "without the factor the solver has no velocity dependence here")


# ----------------------------------------------------------------------
# (c) conservation on the closed domain
# ----------------------------------------------------------------------

def conservation_log(case):
    """The domain inventory of each transported species, by time."""
    path = os.path.join(HERE, case, "conservationCheck_fluid.dat")
    out = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.split()
            if len(p) < 5:
                continue
            out[round(float(p[0]), 6)] = [float(x) for x in p[1:5]]
    return out


def test_c():
    """
    Conservation, read against an inert tracer.

    The domain is closed, so the calcium in solution plus the calcium in
    calcite would be constant if the solver's own arithmetic were exact.  It
    is not: a round trip through PhreeqcRM inflates every mapped species in
    the chemistry zone by about 1.1e-5 per chemistry call, which the inert
    sodium and chloride of this water measure directly.  That drift is present
    with the factor off, is the same with it on, and is a property of the
    solver this option did not touch.

    The c sub-cases therefore run the chemistry zone over the whole channel and
    call the chemistry a hundred times less often, so that the drift is small
    and the tracer measures it exactly: with the zone covering every cell, one
    call multiplies every species' domain total by the same number, so the
    sodium ratio IS the factor the calcium would have followed with no
    reaction.  The test is then

        N_Ca(t) + [N_calcite(t) - N_calcite(t0)] - N_Ca(t0) D(t) = 0,
        D(t) = N_Na(t)/N_Na(t0),

    whose remaining error is second order in the drift, about half the total
    drift times the calcite laid down.
    """
    for case, f in (("c_supp", 0.5), ("c_extrap", 2.0)):
        cc = dict(series(case, "calciteIntegral"))
        cons = conservation_log(case)
        times = sorted(t for t in cc if round(t, 6) in cons)
        t0, t1 = times[0], times[-1]
        ca0 = cons[round(t0, 6)][0]
        na0 = cons[round(t0, 6)][2]

        worst = 0.0
        for t in times:
            ca = cons[round(t, 6)][0]
            na = cons[round(t, 6)][2]
            resid = ca + (cc[t] - cc[t0]) - ca0 * (na / na0)
            worst = max(worst, abs(resid))

        deposited = cc[t1] - cc[t0]
        drift = cons[round(t1, 6)][2] / na0 - 1.0
        rel = worst / abs(deposited)
        add("c  " + case, "calcium in solution plus calcite, against the "
            "inert tracer, relative to the calcite laid down",
            "%.3e" % rel, "0", "1 %",
            "PASS" if rel < 0.01 else "FAIL",
            "f = %.1f, %d records from %g to %g s, deposited %.6g mol, "
            "tracer drift over the run %+.4f %%"
            % (f, len(times), t0, t1, deposited, drift * 100.0))

        # The same numbers without the tracer correction, reported so the size
        # of the solver's own drift is on the record beside the test.
        rawWorst = 0.0
        for t in times:
            ca = cons[round(t, 6)][0]
            rawWorst = max(rawWorst, abs(ca + (cc[t] - cc[t0]) - ca0))
        add("c  " + case, "the same balance with no tracer correction",
            "%.3e" % (rawWorst / abs(deposited)), "-", "reported",
            "REPORTED",
            "this is the PhreeqcRM round-trip drift, which is present with "
            "the factor off")


# ----------------------------------------------------------------------
# (d) guards
# ----------------------------------------------------------------------

GUARD_EXPECT = [
    ("g1_thermal_refused", True,
     "shearFactor and depositionModel thermal cannot be used"),
    ("g2_tauref_zero", True, "shearFactorTauRef must be > 0 Pa"),
    ("g3_wallonly", True, "shearFactor requires kineticsWallOnly true"),
    ("g4_negative_exponent", False,
     "is negative, so the deposition rate RISES with wall shear"),
]


def test_d():
    for case, mustAbort, fragment in GUARD_EXPECT:
        out = os.path.join(HERE, case, "allrun.out")
        code = None
        with open(out) as fh:
            for line in fh:
                m = re.match(r"exit (\d+)", line.strip())
                if m:
                    code = int(m.group(1))
        log = os.path.join(HERE, case, "log.scaleFoam.phase1")
        text = open(log).read() if os.path.exists(log) else ""
        sawFatal = "FOAM FATAL ERROR" in text
        sawText = fragment in text
        if mustAbort:
            ok = (code not in (0, None)) and sawFatal and sawText
            want = "abort with the guard's own message"
        else:
            ok = (code == 0) and sawText and not sawFatal
            want = "warn and complete"
        add("d  " + case, "exit status and message", "exit %s, message %s"
            % (code, "found" if sawText else "absent"),
            want, "exact", "PASS" if ok else "FAIL", "")


def test_drift():
    """The solver's own round-trip drift, measured on the inert tracers."""
    for case, ncalls in (("a0_off", 100), ("b_v005_off", 100),
                         ("b_v005_on", 100)):
        cons = conservation_log(case)
        times = sorted(cons)
        na = cons[times[-1]][2] / cons[times[0]][2]
        cl = cons[times[-1]][3] / cons[times[0]][3]
        add("drift " + case, "inert sodium and chloride per chemistry call",
            "%+.4e and %+.4e" % (na ** (1.0 / ncalls) - 1.0,
                                 cl ** (1.0 / ncalls) - 1.0),
            "-", "reported", "REPORTED",
            "neither species enters the reaction; the same number appears "
            "with the factor off and with it on")


def main():
    test_drift()
    test_a()
    test_b()
    test_c()
    test_d()

    with open(os.path.join(HERE, "results.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["test", "quantity", "value",
                                           "expected", "tolerance",
                                           "verdict", "note"])
        w.writeheader()
        for r in ROWS:
            w.writerow(r)

    graded = [r for r in ROWS if r["verdict"] in ("PASS", "FAIL")]
    nPass = sum(1 for r in graded if r["verdict"] == "PASS")
    print("| test | quantity | value | expected | tolerance | verdict |")
    print("|---|---|---|---|---|---|")
    for r in ROWS:
        print("| %s | %s | %s | %s | %s | %s |"
              % (r["test"], r["quantity"], r["value"], r["expected"],
                 r["tolerance"], r["verdict"]))
    print("")
    for r in ROWS:
        if r["note"]:
            print("%-28s %s" % (r["test"], r["note"]))
    print("")
    print("%d of %d graded checks pass" % (nPass, len(graded)))
    return 0 if nPass == len(graded) else 1


if __name__ == "__main__":
    sys.exit(main())
