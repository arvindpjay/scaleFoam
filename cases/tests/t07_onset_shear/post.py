#!/usr/bin/env python3
"""
T-07 post-processing: the wall-shear term on the induction time, its four
graded checks and their verdicts.

Writes results.csv and prints the table that goes into README.md.  Returns
non-zero if any check fails.

The helper readers below are the T-05 family's, used unchanged so that the two
test families report on the same basis.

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
TAU_REF = 0.02                  # Pa, the declared reference of this family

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


def worst_relative_difference(caseA, caseB, skip=(), only=()):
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
            base = os.path.basename(rel)
            if base in skip:
                continue
            if only and base not in only:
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



def byte_compare(caseA, caseB):
    """(compared, differing) over every field caseA wrote after time zero."""
    differing = []
    compared = 0
    for tn in time_dirs(caseA):
        if tn == "0":
            continue
        for rel in written_files(caseA, tn):
            a = os.path.join(HERE, caseA, tn, rel)
            b = os.path.join(HERE, caseB, tn, rel)
            if not os.path.exists(b):
                differing.append(tn + "/" + rel + " (missing)")
                continue
            compared += 1
            if not filecmp.cmp(a, b, shallow=False):
                differing.append(tn + "/" + rel)
    return compared, differing


def induction_shear_log(case, phase="phase2"):
    """The last (tau_min, tau_max, f_min, f_max) the gate reported."""
    log = os.path.join(HERE, case, "log.scaleFoam." + phase)
    pat = re.compile(r"Induction shear term: tau_w = \[([^,]+), ([^\]]+)\] Pa,"
                     r" t_ind factor = \[([^,]+), ([^\]]+)\]")
    last = None
    with open(log) as fh:
        for line in fh:
            m = pat.search(line)
            if m:
                last = tuple(float(m.group(k)) for k in (1, 2, 3, 4))
    return last


def induction_times(case):
    """Every non-zero inductionTime in the last written time directory."""
    tn = time_dirs(case)[-1]
    p = os.path.join(HERE, case, tn, "fluid", "inductionTime")
    if not os.path.exists(p):
        return tn, []
    return tn, [v for v in read_field(p) if v > 0]


def fouling_log(case):
    """Rows of the fouling macro-step log: (step, tFoul, tFlow, dtFoul)."""
    for root, _d, files in os.walk(os.path.join(HERE, case)):
        for fn in files:
            if "fouling" in fn and fn.endswith(".dat"):
                out = []
                with open(os.path.join(root, fn)) as fh:
                    for line in fh:
                        if line.startswith("#"):
                            continue
                        p = line.split()
                        if len(p) >= 4:
                            out.append(tuple(float(x) for x in p[:4]))
                return out
    return []


def first_macro_dt(case, phase="phase2"):
    """dtFoul of the first macro-step, from the solver's own report line."""
    log = os.path.join(HERE, case, "log.scaleFoam." + phase)
    pat = re.compile(r"Fouling macro-step\s+(\d+).*?dtFoul = ([0-9.eE+-]+) s")
    with open(log) as fh:
        for line in fh:
            m = pat.search(line)
            if m:
                return float(m.group(2))
    return None


# ----------------------------------------------------------------------
# G1: the option off is the solver without it
# ----------------------------------------------------------------------

def test_g1():
    compared, differing = byte_compare("a0_ref", "a1_p0")
    add("G1 a1_p0", "fields byte-identical to a0_ref",
        "%d of %d" % (compared - len(differing), compared), "all", "byte",
        "PASS" if not differing else "FAIL",
        "the shear keys are present with the exponent zero, which is the "
        "option off; the gate takes the branches it took before the term "
        "existed"
        + ("" if not differing else "; differing: " + ", ".join(differing[:5])))

    # The term at a lid whose own shear IS the reference: one to the accuracy
    # of the computed shear rather than by construction.
    worst, where, nF = worst_relative_difference("a0_ref", "a2_matched")
    add("G1 a2_matched", "largest relative field difference against a0_ref",
        "%.3e" % worst, "0", "1e-8",
        "PASS" if worst < 1e-8 else "FAIL",
        "%d fields compared, worst at %s" % (nF, where))


# ----------------------------------------------------------------------
# G2: the induction time carries the factor to nine figures
# ----------------------------------------------------------------------

def test_g2():
    """The induction time carries the factor.

    Graded against the wall shear the SOLVER READ, because that is what the
    term acts on.  The fixture's own wall shear departs from the closed form
    mu U_lid / H by about 1.2e-9 (the T-05 family measures the same
    departure), so a check written against the closed form cannot be tighter
    than that however exact the arithmetic is.  Both comparisons are made and
    both are reported: the exact one against the solver's own shear, and the
    fixture one against mu U_lid / H at the tolerance the fixture allows.
    """
    for case, u_lid, p_exp in (("b_v005", 0.05, 1.0),
                               ("b_v010_p1", 0.10, 1.0),
                               ("b_v010_p2", 0.10, 2.0)):
        rep = induction_shear_log(case)
        tn, tind = induction_times(case)
        if rep is None or not tind:
            add("G2 %s" % case, "induction time on a bare face",
                "no data", "-", "-", "FAIL",
                "the gate's shear line or the inductionTime field is missing")
            continue

        tauLo, tauHi, fLo, fHi = rep
        tw = tau_wall(u_lid)

        # (a) the solver's own wall shear against the fixture's closed form.
        dev = max(abs(tauLo - tw), abs(tauHi - tw))/tw
        add("G2 %s" % case, "wall shear against mu U_lid / H",
            "%.12g to %.12g Pa" % (tauLo, tauHi), "%.10g Pa" % tw, "1e-6",
            "PASS" if dev < 1e-6 else "FAIL",
            "relative departure %.3e; this is the accuracy the fixture "
            "itself has and it bounds every check written against the closed "
            "form" % dev)

        # (b) the factor the gate applied, against the shear the solver read.
        eLo = (tauLo/TAU_REF)**p_exp
        eHi = (tauHi/TAU_REF)**p_exp
        d1 = max(abs(fLo - eLo)/eLo, abs(fHi - eHi)/eHi)
        add("G2 %s" % case, "factor applied, against the shear the solver read",
            "%.12g to %.12g" % (fLo, fHi), "%.12g to %.12g" % (eLo, eHi),
            "1e-9", "PASS" if d1 < 1e-9 else "FAIL",
            "exponent p = %r on the solver's own shear; this is the exact "
            "check of the term's arithmetic" % p_exp)

        # (c) the stored induction time, against the factor the gate applied.
        # inductionTime is what the Scheil clock, the stochastic threshold and
        # the macro-step criterion all read, so this is the load-bearing one.
        lo, hi = min(tind), max(tind)
        eTLo, eTHi = 1.0e6*fLo, 1.0e6*fHi
        d2 = max(abs(lo - eTLo)/eTLo, abs(hi - eTHi)/eTHi)
        add("G2 %s" % case, "stored inductionTime, against the factor applied",
            "%.12g to %.12g s" % (lo, hi), "%.12g to %.12g s" % (eTLo, eTHi),
            "1e-9", "PASS" if d2 < 1e-9 else "FAIL",
            "%d wall cells in time directory %s; the prescribed 1e6 s times "
            "the factor the gate reported" % (len(tind), tn))

        # (d) the same against the closed form, at the tolerance the fixture
        # allows rather than the one the arithmetic would allow.
        fExp = (tw/TAU_REF)**p_exp
        d3 = max(abs(lo - 1.0e6*fExp), abs(hi - 1.0e6*fExp))/(1.0e6*fExp)
        add("G2 %s" % case, "stored inductionTime, against mu U_lid / H",
            "%.12g to %.12g s" % (lo, hi), "%.12g s" % (1.0e6*fExp), "5e-9",
            "PASS" if d3 < 5e-9 else "FAIL",
            "agreement %.3e, against the fixture's own wall-shear accuracy "
            "of %.3e" % (d3, dev))


# ----------------------------------------------------------------------
# G3: the frozen source reproduces the recomputing one
# ----------------------------------------------------------------------

def test_g3():
    compared, differing = byte_compare("b_v010_p1", "c_frozen")
    add("G3 c_frozen", "fields byte-identical to b_v010_p1",
        "%d of %d" % (compared - len(differing), compared), "all", "byte",
        "PASS" if not differing else "FAIL",
        "the flow is frozen through the whole production phase, so capturing "
        "the wall shear once must give what re-forming it every chemistry "
        "step gives"
        + ("" if not differing else "; differing: " + ", ".join(differing[:5])))


# ----------------------------------------------------------------------
# G4: the macro-step's induction criterion honours the modified t_ind
# ----------------------------------------------------------------------

def macro_steps(case, phase="phase2"):
    """Every macro-step the solver reported: (index, dtFoul, from, to)."""
    log = os.path.join(HERE, case, "log.scaleFoam." + phase)
    pat = re.compile(r"Fouling macro-step\s+(\d+): dtFoul = ([0-9.eE+-]+) s,"
                     r" foulingTime ([0-9.eE+-]+) -> ([0-9.eE+-]+)")
    out = []
    with open(log) as fh:
        for line in fh:
            m = pat.search(line)
            if m:
                out.append((int(m.group(1)), float(m.group(2)),
                            float(m.group(3)), float(m.group(4))))
    return out


def onset_step(case, phase="phase2"):
    """(time, progress) of the last step on which any face was still bare."""
    log = os.path.join(HERE, case, "log.scaleFoam." + phase)
    patT = re.compile(r"^Time = ([0-9.eE+-]+)")
    patG = re.compile(r"Induction gate: (\d+) faces bare")
    t = None
    last = None
    with open(log) as fh:
        for line in fh:
            m = patT.match(line)
            if m:
                t = float(m.group(1))
                continue
            m = patG.search(line)
            if m and int(m.group(1)) > 0:
                last = t
    return last


def test_g4():
    """The macro-step's induction criterion honours the modified t_ind.

    d_macro prescribes 30 s and the term doubles it; d_macro_ref prescribes
    60 s and carries no term.  Everything else is identical, so the two runs
    must choose the same macro-steps and open at the same instant.
    """
    a = macro_steps("d_macro")
    b = macro_steps("d_macro_ref")
    if not a or not b:
        add("G4 d_macro", "macro-step sequence", "no data", "-", "-", "FAIL",
            "one of the two runs reported no macro-step")
    else:
        n = min(len(a), len(b))
        worst = 0.0
        where = ""
        for i in range(n):
            d = abs(a[i][1] - b[i][1])/max(abs(b[i][1]), 1e-300)
            if d > worst:
                worst, where = d, "step %d" % a[i][0]
        ok = (len(a) == len(b)) and worst < 1e-6
        add("G4 d_macro", "the whole macro-step sequence, dtFoul by dtFoul",
            "%d steps, worst %.3e at %s" % (len(a), worst, where or "none"),
            "%d steps, 0" % len(b), "1e-6", "PASS" if ok else "FAIL",
            "criterion 3 limits each step by the remaining progress times the "
            "STORED t_ind, so a criterion reading the unmodified induction "
            "time would choose different steps from the first one on")

    ta, tb = onset_step("d_macro"), onset_step("d_macro_ref")
    if ta is None or tb is None:
        add("G4 d_macro", "the instant the last face opens", "no data", "-",
            "-", "FAIL", "no gate line reported a bare face in one run")
    else:
        # One chemistry step is the resolution of this measurement.
        add("G4 d_macro", "the instant the last face opens",
            "%.6g s" % ta, "%.6g s" % tb, "one chemistry step",
            "PASS" if abs(ta - tb) <= 1.0 + 1e-9 else "FAIL",
            "the flow-clock time of the last step on which any face was "
            "still bare")

    # The fields, with the nucleation clock taken out and reported on its own.
    worst, where, nF = worst_relative_difference("d_macro", "d_macro_ref",
                                                 skip=("inductionProgress",))
    add("G4 d_macro", "largest relative field difference, clock excluded",
        "%.3e" % worst, "0", "1e-6",
        "PASS" if worst < 1e-6 else "FAIL",
        "%d fields compared, worst at %s" % (nF, where))

    wpsi, wherep, _n = worst_relative_difference(
        "d_macro", "d_macro_ref", only=("inductionProgress",))
    step = 1.0/60.0
    add("G4 d_macro", "difference in the frozen nucleation clock",
        "%.6e" % wpsi, "at most one chemistry increment, %.6e" % step,
        "one increment", "PASS" if wpsi <= step*1.001 else "FAIL",
        "the clock stops being advanced the moment a face opens, so its "
        "frozen value records which step the crossing landed on.  Criterion 3 "
        "sizes the last macro-step so that the clock lands ON the threshold, "
        "and whether the sum lands one unit in the last place below it or on "
        "it decides whether the face opens on that step or on the next.  A "
        "one-increment difference is that coin flip and nothing more; the "
        "onset instant above is the quantity that matters and it agrees at "
        "%s" % where)


# ----------------------------------------------------------------------
# guards
# ----------------------------------------------------------------------

def test_guards():
    gp = os.path.join(HERE, "guards.txt")
    if not os.path.exists(gp):
        return
    for line in open(gp):
        name, must_abort, frag = line.rstrip("\n").split("\t")
        must_abort = bool(int(must_abort))
        text = ""
        for phase in ("phase2", "phase1"):
            p = os.path.join(HERE, name, "log.scaleFoam." + phase)
            if os.path.exists(p):
                text += open(p, errors="replace").read()
        found = frag in text
        aborted = ("FOAM FATAL ERROR" in text) or ("--> FOAM FATAL" in text)
        ok = found and (aborted == must_abort)
        add("guard %s" % name,
            "aborts" if must_abort else "warns and continues",
            "message %s, abort %s" % ("found" if found else "absent",
                                      "yes" if aborted else "no"),
            "message found, abort %s" % ("yes" if must_abort else "no"),
            "exact", "PASS" if ok else "FAIL", frag)


def main():
    test_g1()
    test_g2()
    test_g3()
    test_g4()
    test_guards()

    with open(os.path.join(HERE, "results.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["test", "quantity", "value",
                                           "expected", "tolerance",
                                           "verdict", "note"])
        w.writeheader()
        for r in ROWS:
            w.writerow(r)

    nfail = sum(1 for r in ROWS if r["verdict"] == "FAIL")
    print("%-22s %-46s %-26s %-20s %-8s %s"
          % ("test", "quantity", "value", "expected", "tol", "verdict"))
    for r in ROWS:
        print("%-22s %-46s %-26s %-20s %-8s %s"
              % (r["test"], r["quantity"][:46], str(r["value"])[:26],
                 str(r["expected"])[:20], r["tolerance"], r["verdict"]))
    print("\n%d of %d graded checks pass" % (len(ROWS) - nfail, len(ROWS)))
    return 1 if nfail else 0


if __name__ == "__main__":
    sys.exit(main())
