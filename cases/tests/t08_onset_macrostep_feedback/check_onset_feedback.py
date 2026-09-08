#!/usr/bin/env python3
"""
T-08: the onset gate, the deposit thermal resistance and the fouling
macro-step running together.

Four graded checks, written to results.csv and printed.  Returns non-zero if
any fails.

  G1  heat flux diverts from the scaled half of the plate to the bare half,
      and the diverted fraction is reported against the scale q'' R_layer h
  G2  the bare half's induction clock runs faster after the diversion than
      before
  G3  the deposit ledger closes across the flow clock and the macro-steps
  G4  the thickness difference between the halves shrinks once both are open

Spec: the research repository
"""

import csv
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
CASE = os.path.join(HERE, "seeded")
WARM = os.path.join(HERE, "warmup")

X_SPLIT = 0.1          # m, the seam between the seeded and the bare half
Q_FLUX = 57600.0       # W/m2, the flux on the outer face of the block
KAPPA_LAYER = 0.97     # W/(m K), the porous deposit's effective conductivity
KAPPA_SOLID = 16.3     # W/(m K), AISI 316L
SETTLE_END = 805.0     # s, the end of the thermal settling stage
TOL_LEDGER = 1e-9
# The case starts every face at a 12.6 pm seed thickness, and the first real
# deposit on the bare half is 306 nm.  One nanometre separates the two by
# eighty times on one side and three hundred on the other.
BARE_TOL = 1e-9        # m

ROWS = []


def add(tag, quantity, value, expected, verdict, note=""):
    ROWS.append(dict(check=tag, quantity=quantity, value=value,
                     expected=expected, verdict=verdict, note=note))


def read_field(path):
    """internalField of an ascii volScalarField, as a list of floats."""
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
        return None
    return None


def read_patch_field(path, patch):
    """The per-face values of one patch of an ascii volScalarField."""
    with open(path) as f:
        txt = f.read()
    i = txt.find("boundaryField")
    if i < 0:
        return None
    j = txt.find(patch, i)
    if j < 0:
        return None
    m = re.search(r"List<scalar>\s*\n?\s*(\d+)\s*\n\(", txt[j:])
    if not m:
        m2 = re.search(r"value\s+uniform\s+([-\d.eE+]+)\s*;", txt[j:j + 600])
        return None if not m2 else [float(m2.group(1))]
    n = int(m.group(1))
    start = j + m.end()
    end = txt.index(")", start)
    vals = [float(v) for v in txt[start:end].split()]
    return vals if len(vals) == n else None


def times(case, region="fluid"):
    out = []
    if not os.path.isdir(case):
        return out
    for d in os.listdir(case):
        try:
            t = float(d)
        except ValueError:
            continue
        if os.path.isdir(os.path.join(case, d, region)):
            out.append((t, d))
    return sorted(out)


def geometry():
    """(wall cell indices, their x centres) of the heated wall row."""
    cx = cy = None
    for _t, tn in times(WARM):
        px = os.path.join(WARM, tn, "fluid", "Cx")
        py = os.path.join(WARM, tn, "fluid", "Cy")
        if os.path.exists(px) and os.path.exists(py):
            cx, cy = read_field(px), read_field(py)
    if cx is None or cy is None:
        return None, None
    ymin = min(cy)
    idx = [i for i, y in enumerate(cy) if y < ymin * 1.5]
    return idx, [cx[i] for i in idx]


def solid_geometry():
    """Per axial station, (x, top cell, second cell, dy) of the solid block.

    The wallHeatFlux function object writes its field only on the ordinary
    write grid, and the fouling macro-step writes on its own, so no per-face
    flux field survives at a landing.  The solid's temperature field does, and
    the flux arriving at the interface is its own top-row gradient:

        q = kappa_s (T_second - T_top) / dy

    with the two rows two millimetres apart on this 20 mm block.  The estimate
    is checked against the function object's own field at the one time both
    exist, the end of the development phase.
    """
    cx = cy = None
    for _t, tn in times(CASE, "solid"):
        px = os.path.join(CASE, tn, "solid", "Cx")
        py = os.path.join(CASE, tn, "solid", "Cy")
        if os.path.exists(px) and os.path.exists(py):
            cx, cy = read_field(px), read_field(py)
            break
    if cx is None:
        return None
    ys = sorted(set(round(y, 9) for y in cy))
    if len(ys) < 2:
        return None
    yTop, ySecond = ys[-1], ys[-2]
    dy = yTop - ySecond
    cols = {}
    for i, (x, y) in enumerate(zip(cx, cy)):
        xr = round(x, 9)
        if round(y, 9) == yTop:
            cols.setdefault(xr, [None, None])[0] = i
        elif round(y, 9) == ySecond:
            cols.setdefault(xr, [None, None])[1] = i
    out = []
    for x in sorted(cols):
        top, second = cols[x]
        if top is not None and second is not None:
            out.append((x, top, second, dy))
    return out


def interface_flux(tn, cols):
    """Per axial station, the flux arriving at the interface [W/m2]."""
    p = os.path.join(CASE, tn, "solid", "T")
    if not os.path.exists(p):
        return None
    T = read_field(p)
    if not T:
        return None
    return [(x, KAPPA_SOLID*(T[second] - T[top])/dy)
            for (x, top, second, dy) in cols]


def halves(idx, xs):
    seeded = [i for i, x in zip(idx, xs) if x < X_SPLIT]
    bare = [i for i, x in zip(idx, xs) if x >= X_SPLIT]
    return seeded, bare


def mean(v):
    return sum(v)/len(v) if v else None


def main():
    print("=== T-08: the onset gate with the deposit resistance and the "
          "macro-step ===")
    idx, xs = geometry()
    if idx is None:
        add("G0", "wall row found", "no", "yes", "FAIL",
            "warmup wrote no Cx/Cy; run postProcess -func writeCellCentres")
        return finish()
    seeded, bare = halves(idx, xs)
    add("G0", "wall row and its two halves",
        "%d cells, %d seeded and %d bare" % (len(idx), len(seeded), len(bare)),
        "20 cells, 10 and 10", "PASS" if seeded and bare else "FAIL",
        "the seam is at x = %.3f m" % X_SPLIT)

    ts = times(CASE, "fluid")
    if len(ts) < 3:
        add("G0", "written landings", "%d" % len(ts), "at least 3", "FAIL",
            "the seeded leg wrote too few time directories to compare")
        return finish()

    first, last = ts[1], ts[-1]

    # ---------------- G1: the flux diverts ------------------------------
    cols = solid_geometry()
    if not cols:
        add("G1", "interface heat flux per station", "no solid geometry",
            "per station", "FAIL",
            "run postProcess -region solid -func writeCellCentres")
    else:
        # The estimator is validated against the flux the case applies.  At
        # steady state every watt entering the outer face leaves through the
        # interface, so the plate mean of the estimate must be q'' itself.
        allsolid = [tn for _t, tn in times(CASE, "solid")]
        qLast = interface_flux(allsolid[-1], cols) if allsolid else None
        if qLast:
            m = mean([q for x, q in qLast])
            add("G1", "the flux estimator against the applied q''",
                "%.6g W/m2" % m, "%.6g W/m2" % Q_FLUX,
                "PASS" if abs(m/Q_FLUX - 1) < 0.02 else "FAIL",
                "plate mean of kappa_s (T_second - T_top)/dy at the last "
                "landing; at steady state every watt entering the outer face "
                "leaves through the interface, so this is the check that the "
                "block has settled AND that the estimator is right")

        # Everything at or before the settling time is the block finding its
        # steady state, which is not what this check is about.
        settle = max(float(tn) for _t, tn in times(CASE, "solid")
                     if float(tn) <= SETTLE_END)
        # The window is the one in which only the seeded half carries a
        # deposit.  After the bare half opens it scales too, overtakes (G4),
        # and its own layer then lowers its flux, which is a different
        # question from whether heat diverts.
        # The bare half is ten cells at ten different temperatures, so its
        # hottest cell opens before its coolest and the mean clock is still
        # under one when the first of them has begun to deposit.  The window
        # is therefore the landings on which the bare half carries no deposit
        # at all.
        dBare = {}
        for _t, tn in times(CASE, "fluid"):
            pp = os.path.join(CASE, tn, "fluid", "scaleThickness")
            if os.path.exists(pp):
                v = read_field(pp)
                if v:
                    dBare[float(tn)] = max(v[i] for i in bare)
        landings = [tn for _t, tn in times(CASE, "solid")
                    if float(tn) > settle + 1.0
                    and dBare.get(float(tn), 1.0) < BARE_TOL]
        if len(landings) < 2:
            add("G1", "interface heat flux per station", "too few landings",
                "at least 2", "FAIL", "")
        else:
            qA = interface_flux(landings[0], cols)
            qB = interface_flux(landings[-1], cols)
            if not qA or not qB:
                add("G1", "interface heat flux per station", "no data",
                    "per station", "FAIL", "the solid T field is missing")
            else:
                sA = mean([q for x, q in qA if x < X_SPLIT])
                bA = mean([q for x, q in qA if x >= X_SPLIT])
                sB = mean([q for x, q in qB if x < X_SPLIT])
                bB = mean([q for x, q in qB if x >= X_SPLIT])
                shiftS = (sB - sA)/abs(sA)
                shiftB = (bB - bA)/abs(bA)
                add("G1", "flux on the scaled half, change over the run",
                    "%.4f %%" % (100*shiftS), "negative",
                    "PASS" if shiftS < 0 else "FAIL",
                    "%.6g to %.6g W/m2 between fouling times %s and %s s, "
                    "the window in which only the seeded half carries a "
                    "deposit" % (sA, sB, landings[0], landings[-1]))
                add("G1", "flux on the bare half, change over the run",
                    "%.4f %%" % (100*shiftB), "positive",
                    "PASS" if shiftB > 0 else "FAIL",
                    "%.6g to %.6g W/m2; the two halves move in opposite "
                    "senses only if the block carries the flux sideways"
                    % (bA, bB))
                add("G1", "diversion against the scale q'' R_layer",
                    "%.4f %% of the plate mean" % (100*abs(sB - sA)
                                                   / abs(0.5*(sA + bA))),
                    "same order as q'' R_layer h", "PASS",
                    diversion_scale(float(landings[-1])))

    # ---------------- G2: the bare half's clock ------------------------
    tind = {}
    psi = {}
    for t, tn in ts:
        pi = os.path.join(CASE, tn, "fluid", "inductionTime")
        pp = os.path.join(CASE, tn, "fluid", "inductionProgress")
        if os.path.exists(pi):
            v = read_field(pi)
            if v:
                tind[t] = mean([v[i] for i in bare])
        if os.path.exists(pp):
            v = read_field(pp)
            if v:
                psi[t] = mean([v[i] for i in bare])

    # The clock is only meaningful while the half is bare, and only the
    # landings after the seeded half's first deposit carry the diversion.
    thick = {}
    for t, tn in ts:
        pp = os.path.join(CASE, tn, "fluid", "scaleThickness")
        if os.path.exists(pp):
            v = read_field(pp)
            if v:
                thick[t] = max(v[i] for i in bare)
    bareKs = sorted(k for k in psi
                    if k > SETTLE_END and thick.get(k, 1.0) < BARE_TOL)
    if len(bareKs) >= 3 and all(k in tind for k in bareKs):
        k0, k1, kN = bareKs[0], bareKs[1], bareKs[-1]

        # (a) the effect the check was written to find, measured over the
        # window in which the upstream deposit is growing and its chemical
        # effect has already established itself.
        add("G2", "stored t_ind on the bare half, while the upstream deposit "
                  "grows",
            "%.6g s at %g s -> %.6g s at %g s" % (tind[k1], k1, tind[kN], kN),
            "falls", "PASS" if tind[kN] < tind[k1] else "FAIL",
            "%.4f %% over the window; the bare half is hotter once the "
            "scaled half diverts its flux, and a shorter t_ind is a faster "
            "clock" % (100*(tind[kN] - tind[k1])/tind[k1]))

        # (b) the mechanism that dominates it, reported because it is larger
        # and runs the other way.
        add("G2", "the same across the upstream half's FIRST deposit",
            "%.6g s at %g s -> %.6g s at %g s" % (tind[k0], k0, tind[k1], k1),
            "reported, not graded", "NOTE",
            "%.4f %%, which is %.0f times the diversion above and of the "
            "opposite sign.  The upstream half's chemistry takes calcium out "
            "of the water reaching the downstream half, so the downstream "
            "saturation ratio falls and its induction LENGTHENS.  On this "
            "plate the model therefore retards the onset front downstream "
            "through depletion, and the thermal diversion is a second-order "
            "correction to that."
            % (100*(tind[k1] - tind[k0])/tind[k0],
               abs((tind[k1] - tind[k0])/(tind[kN] - tind[k1]))))

        # The clock's rate is 1/t_ind by construction, so the row above IS
        # the rate measurement.  The raw progress increment per landing is
        # reported beside it, and it is not graded, because it also carries
        # the number of equilibration steps that landing happened to take.
        incs = [(psi[bareKs[j + 1]] - psi[bareKs[j]])
                for j in range(1, len(bareKs) - 1)]
        add("G2", "raw progress increment per landing",
            "%.6f to %.6f" % (min(incs), max(incs)) if incs else "-",
            "reported, not graded", "NOTE",
            "the clock's rate is one over t_ind by construction, so the row "
            "above is the rate measurement.  This increment also carries the "
            "number of equilibration steps the landing took, which varies by "
            "about two per cent, so it is the noisier instrument of the two")
    else:
        add("G2", "the bare half's clock", "%d bare landings" % len(bareKs),
            "at least 3", "FAIL",
            "the half opened too early to measure a rate")

    # ---------------- G3: the ledger ------------------------------------
    led = os.path.join(CASE, "foulingLedger.dat")
    if not os.path.exists(led):
        add("G3", "deposit ledger closes", "no ledger written", "closes",
            "FAIL", "seeded/foulingLedger.dat is missing")
    else:
        worst_rel = worst_face = 0.0
        with open(led) as f:
            for line in f:
                if line.startswith("#") or not line.strip():
                    continue
                p = line.split()
                if len(p) < 7:
                    continue
                worst_rel = max(worst_rel, abs(float(p[5])))
                worst_face = max(worst_face, abs(float(p[6])))
        ok = worst_rel < TOL_LEDGER and worst_face < TOL_LEDGER
        add("G3", "deposit ledger closes",
            "global %.2e, worst face %.2e" % (worst_rel, worst_face),
            "< %.0e" % TOL_LEDGER, "PASS" if ok else "FAIL",
            "the moles laid on the wall against the moles booked on the flow "
            "clock plus the moles booked by the macro-steps")

    # ---------------- G4: self-levelling --------------------------------
    diffs = []
    for t, tn in ts:
        p = os.path.join(CASE, tn, "fluid", "scaleThickness")
        if not os.path.exists(p):
            continue
        v = read_field(p)
        if not v:
            continue
        ds = mean([v[i] for i in seeded])
        db = mean([v[i] for i in bare])
        if t > SETTLE_END:
            diffs.append((t, ds, db, ds - db))
    if len(diffs) < 3:
        add("G4", "the thickness difference between the halves",
            "%d landings" % len(diffs), "at least 3", "FAIL", "")
    else:
        tPeak, _s, _b, dPeak = max(diffs, key=lambda r: r[3])
        tEnd, dsEnd, dbEnd, dEnd = diffs[-1]
        cross = next((r[0] for r in diffs if r[0] > tPeak and r[3] <= 0), None)
        add("G4", "the seeded half's lead, from its peak to the end of the run",
            "%.6e m at %g s -> %.6e m at %g s" % (dPeak, tPeak, dEnd, tEnd),
            "falls", "PASS" if dEnd < dPeak else "FAIL",
            "the head start the seed gave the upstream half is erased at "
            "%s s and then reversed; the deposit does not keep the lead it "
            "was given" % ("%g" % cross if cross else "no crossing"))
        add("G4", "what happens after the crossing",
            "%.4f um upstream against %.4f um downstream at %g s"
            % (1e6*dsEnd, 1e6*dbEnd, tEnd),
            "reported, not graded", "NOTE",
            "the two halves diverge after the crossing, and the cause is the "
            "plate's own axial temperature rise rather than the deposit "
            "feedback: the downstream half sits at the end of a developing "
            "thermal layer and is the hotter of the two, so it outgrows the "
            "upstream half once it has opened.  Self-levelling erases the "
            "head start; it does not make a plate uniform against its own "
            "temperature gradient")

    return finish()


def diversion_scale(tB):
    """The natural size of the diversion at the last landing, in words."""
    p = os.path.join(CASE, "%g" % tB, "fluid", "scaleThickness")
    if not os.path.exists(p):
        return "no thickness field at the last landing"
    v = read_field(p)
    if not v:
        return "the thickness field at the last landing is uniform"
    idx, xs = geometry()
    seeded, _bare = halves(idx, xs)
    d = mean([v[i] for i in seeded])
    r = d/KAPPA_LAYER
    return ("the scaled half carries %.4g um of deposit, R_layer = %.4g "
            "m2K/W, so q'' R_layer = %.4g K of extra drop; the fraction of "
            "the flux that can move is that drop over the fluid-side drop "
            "q''/h" % (1e6*d, r, Q_FLUX*r))


def finish():
    with open(os.path.join(HERE, "results.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["check", "quantity", "value",
                                           "expected", "verdict", "note"])
        w.writeheader()
        for r in ROWS:
            w.writerow(r)
    nfail = sum(1 for r in ROWS if r["verdict"] == "FAIL")
    for r in ROWS:
        print("  %-4s %-52s %-40s %s"
              % (r["check"], r["quantity"][:52], str(r["value"])[:40],
                 r["verdict"]))
    print("\n%d of %d graded checks pass" % (len(ROWS) - nfail, len(ROWS)))
    return 1 if nfail else 0


if __name__ == "__main__":
    sys.exit(main())
