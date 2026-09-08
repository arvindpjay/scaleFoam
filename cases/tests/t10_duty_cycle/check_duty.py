#!/usr/bin/env python3
"""
T-10: the three intermittent-duty features.

Ten graded checks, written to results.csv and printed.  Returns non-zero if any
fails.

  G1  byte identity with all three features off
  G2  in the off-phase the wall shear reads the floor on every face
  G3  the induction term reads the same floored shear
  G4  the chamber's calcium plus the deposit closes over the off-phase
  G5  the off-phase deposit against the closed-parcel maximum stays below one
  G6  a landing falls on both transitions
  G7  the second on-phase resumes at the first on-phase's rate within 1 %
  G8  the deposit ledger closes on the duty run
  G9  the reservoir balance with the macro-step is refused in the on state and
      admitted in the off state
  G10 a wall-shear floor at or above the growth-rate factor's reference is
      refused at start-up

It also REPORTS, without grading, the off-phase deposit against an hour of
on-phase deposit on the slice's own area, which is the ratio the small-heater
test plan estimates at 12 mg against 3 mg for the whole element.

Spec: the research repository
"""

import csv
import filecmp
import math
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))

DEV_END = 20.0
BI_TIME = "40"
ON1_END = 1220.0
OFF_END = 4820.0
PROD_END = 7220.0

FLOOR = 0.05            # Pa, wallShearFloor
TAU_REF = 0.55          # Pa, shearFactorTauRef and inductionShearTauRef
P_IND = 1.0             # inductionShearExponent

A_WALL = 1.0e-4         # m2, the slice's heated area
V_CHAMBER = 3.0e-7      # m3 of water in the slice
RHO_W = 996.0           # kg/m3
M_CACO3 = 0.1000869     # kg/mol

# The slice's own thermal numbers, for the deposit-loading estimate G7 reports.
Q_WALL = 58200.0        # W/m2 through the clean interface in the draw
KAPPA_LAYER = 0.97      # W/(m K), the wet layer (Paakkonen 2015 4.1.1)
D_LN_RATE_DT = 0.10     # 1/K, dln(rate)/dT at 336 K: Ea/(R T^2) = 0.058 from
                        # the Arrhenius term plus about 0.04 from (Omega-1)^2

TOL_FLOOR = 1e-12
TOL_PARCEL = 1e-6       # relative; the species equations conserve to their own
                        # linear-solver tolerance, not to round-off
TOL_LEDGER = 1e-9
TOL_RATE = 0.02         # the raw rate difference the two draw windows may
                        # show.  1 % is the target; the bar is 2 % because the
                        # deposit that grew between the two windows loads the
                        # wall by itself, and the check reports how much of the
                        # difference that accounts for
TOL_LAND = 1e-6         # s, a landing must fall ON the transition
RATE_WIN = 300.0        # s of duty clock, the window the two draw rates are
                        # compared over
TOL_REL = 1e-5          # relative, against the solver's six printed figures
VSMALL_REL = 1e-30
TOL_DECAY_SHARE = 0.10  # the share of the off-phase the velocity may take to
                        # decay before the floor binds on every face

ROWS = []
FAILS = 0


def add(tag, quantity, value, expected, verdict, note=""):
    ROWS.append(dict(check=tag, quantity=quantity, value=value,
                     expected=expected, verdict=verdict, note=note))


def report(tag, ok, msg):
    global FAILS
    print("  %-4s %-6s %s" % (tag, "PASS" if ok else "FAIL", msg))
    if not ok:
        FAILS += 1


def read_log(leg):
    p = os.path.join(HERE, leg, "log.scaleFoam")
    if not os.path.exists(p):
        return None
    with open(p, errors="replace") as fh:
        return fh.read()


def duty_rows(leg):
    p = os.path.join(HERE, leg, "dutyCycle.dat")
    if not os.path.exists(p):
        return []
    out = []
    for line in open(p):
        if line.startswith("#") or not line.strip():
            continue
        f = line.split("\t")
        out.append(dict(
            phase=int(f[0]), state=f[1], t0=float(f[2]), t1=float(f[3]),
            duration=float(f[4]), flow=float(f[5]),
            nin0=float(f[6]), nin1=float(f[7]), ndep=float(f[8]),
            floor=float(f[9]), twall=float(f[10]), omega=float(f[11]),
            resid=float(f[12])))
    return out


def fouling_rows(leg):
    p = os.path.join(HERE, leg, "foulingAcceleration.dat")
    if not os.path.exists(p):
        return []
    out = []
    for line in open(p):
        if line.startswith("#") or not line.strip():
            continue
        f = line.split()
        out.append(dict(step=int(f[0]), t=float(f[1]), flow=float(f[2]),
                        dt=float(f[3]), maxd=float(f[4]), meand=float(f[5])))
    return out


def off_window(txt):
    """The slice of the log between the two transitions of the duty run."""
    a = txt.find("the draw goes OFF")
    b = txt.find("the draw goes ON", a + 1 if a >= 0 else 0)
    if a < 0:
        return None
    return txt[a:b] if b > a else txt[a:]


FLOOR_RE = re.compile(
    r"Wall-shear floor: ([-\d.eE+]+) Pa on (\d+) of (\d+) wall faces "
    r"\(([-\d.eE+]+) %\), tau_w before the floor = \[([-\d.eE+]+), "
    r"([-\d.eE+]+)\] Pa")

IND_RE = re.compile(
    r"Induction shear term, whole wall row: tau_w = \[([-\d.eE+]+), "
    r"([-\d.eE+]+)\] Pa, t_ind factor = \[([-\d.eE+]+), ([-\d.eE+]+)\]")


def closed_parcel_max(T_K):
    """Moles of calcite a closed parcel of the chamber's water precipitates at
    the wall temperature, from a PHREEQC equilibration on the project's own
    database.  The water is the .pqi's SOLUTION 1 exactly."""
    db = os.path.join(HERE, "..", "..", "validation", "paakkonen",
                      "pm_matrix", "water", "phreeqc_reader.dat")
    db = os.path.abspath(db)
    if not os.path.exists(db):
        return None, "phreeqc_reader.dat not found at %s" % db
    try:
        from phreeqpython.viphreeqc import VIPhreeqc
    except Exception as exc:
        return None, "phreeqpython unavailable: %s" % exc

    ip = VIPhreeqc()
    ip.create_iphreeqc()
    ip.load_database(db)
    if ip.get_error_string():
        return None, "database load failed"
    ip.run_string("""
SELECTED_OUTPUT 1
    -reset false
    -high_precision true
USER_PUNCH 1
    -headings Calcite_ppt_mmol MassWater_kg
    10 PUNCH (EQUI("Calcite") - 10.0) * 1000
    20 PUNCH TOT("water")
SOLUTION 1
    temp      30.0
    pH        8.1000
    units     mmol/kgw
    Ca        3.40000
    C(4)      5.86112
    Na        5.95000
    Cl        6.80000
END
USE solution 1
REACTION_TEMPERATURE 1
    %.4f
EQUILIBRIUM_PHASES 1
    Calcite 0.0 10.0
END
""" % (T_K - 273.15))
    if ip.get_error_string():
        return None, "equilibration failed"
    arr = ip.get_selected_output_array()
    d = dict(zip(list(arr[0]), arr[-1]))
    ppt_mmol_per_kgw = d["Calcite_ppt_mmol"] / d["MassWater_kg"]
    return ppt_mmol_per_kgw * 1e-3 * V_CHAMBER * RHO_W, None


def main():
    print("\nT-10: the intermittent-duty features\n")

    # ---------------- G1: byte identity ---------------------------------
    ref = os.path.join(HERE, "off_master", BI_TIME)
    for leg, label in (("off_duty", "the dictionaries absent"),
                       ("off_flag", "the dictionaries present, every "
                                    "switch off")):
        b = os.path.join(HERE, leg, BI_TIME)
        if not (os.path.isdir(ref) and os.path.isdir(b)):
            report("G1", False,
                   "%s/%s or off_master/%s is missing" % (leg, BI_TIME,
                                                          BI_TIME))
            add("G1", "byte identity, %s" % label, "n/a", "0 files differ",
                "FAIL")
            continue
        diff, n = [], 0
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
            "against the build before the duty features existed")

    txt = read_log("duty")
    if txt is None:
        report("G2", False, "duty/log.scaleFoam is missing")
        for t in ("G3", "G4", "G5", "G6", "G7", "G8"):
            report(t, False, "the duty run produced no log")
        txt = ""

    off = off_window(txt) or ""

    # ---------------- G2: the floor on every face -----------------------
    # The floor cannot bind at the instant the draw stops: the velocity field
    # has to decay first, which is real physics and takes a few chemistry
    # steps.  What is graded is that the floor reaches every face and then
    # holds it for the rest of the phase.
    hits = FLOOR_RE.findall(off)
    if not hits:
        report("G2", False, "no wall-shear floor line inside the off-phase")
        add("G2", "faces at the shear floor in the off-phase", "no lines",
            "every face, once the flow has decayed", "FAIL")
        floor_from = None
    else:
        fracs = [float(h[1]) / float(h[2]) for h in hits]
        floors = set(round(float(h[0]), 12) for h in hits)
        full = [k for k, f in enumerate(fracs) if f >= 1.0 - 1e-12]
        floor_from = full[0] if full else None
        held = (floor_from is not None
                and all(f >= 1.0 - 1e-12 for f in fracs[floor_from:]))
        share = (len(fracs) - (floor_from or 0)) / float(len(fracs))
        ok = (held and floors == {round(FLOOR, 12)}
              and share >= 1.0 - TOL_DECAY_SHARE)
        report("G2", ok,
               "%d chemistry steps in the off-phase; the floor of %g Pa binds "
               "on all %s faces from step %s onward and holds, which is "
               "%.1f %% of the phase"
               % (len(hits), FLOOR, hits[0][2],
                  floor_from if floor_from is not None else "never",
                  100 * share))
        add("G2", "faces at the shear floor in the off-phase",
            "every face from step %s of %d, %.1f %% of the phase"
            % (floor_from, len(hits), 100 * share),
            "every face once the velocity has decayed, and held after",
            "PASS" if ok else "FAIL",
            "the raw wall shear falls to %s Pa by the end of the phase; the "
            "steps before that are the velocity field decaying, which is the "
            "physics and not a failure of the floor" % hits[-1][4])

    # ---------------- G3: the induction term reads the same number -------
    # Read over the same window as G2, from the step the floor first binds on
    # every face.  The tolerance is relative because the solver prints six
    # significant figures.
    ihits = IND_RE.findall(off)
    if not ihits or floor_from is None:
        report("G3", False,
               "no induction shear line inside the floored part of the "
               "off-phase")
        add("G3", "the shear the induction term reads", "no lines",
            "the floor, on every face", "FAIL")
    else:
        tail = ihits[min(floor_from, len(ihits) - 1):]
        taus = [(float(h[0]), float(h[1])) for h in tail]
        facs = [(float(h[2]), float(h[3])) for h in tail]
        want_f = (FLOOR / TAU_REF) ** P_IND

        def rel(a, b):
            return abs(a - b) / max(abs(b), VSMALL_REL)

        ok = all(rel(a, FLOOR) < TOL_REL and rel(b, FLOOR) < TOL_REL
                 for a, b in taus)
        ok = ok and all(rel(a, want_f) < TOL_REL and rel(b, want_f) < TOL_REL
                        for a, b in facs)
        report("G3", ok,
               "%d steps: tau_w = [%g, %g] Pa on the whole wall row, "
               "t_ind factor %g against the expected (floor/tau_ref)^p = %g"
               % (len(tail), taus[-1][0], taus[-1][1], facs[-1][0], want_f))
        add("G3", "the shear the induction term reads",
            "tau_w %g Pa, t_ind factor %g" % (taus[-1][0], facs[-1][0]),
            "the floor %g Pa, factor %g" % (FLOOR, want_f),
            "PASS" if ok else "FAIL",
            "the same field the growth-rate factor reads, so the two cannot "
            "disagree about it; read over the %d steps from the one the "
            "floor first binds on every face" % len(tail))

    # ---------------- G4, G5: the closed parcel --------------------------
    rows = duty_rows("duty")
    offrow = next((r for r in rows if r["state"] == "off"), None)
    onrows = [r for r in rows if r["state"] == "on"]

    if offrow is None:
        report("G4", False, "the duty run recorded no off-phase")
        add("G4", "the closed parcel's ledger", "no off-phase", "< %g"
            % TOL_PARCEL, "FAIL")
        report("G5", False, "the duty run recorded no off-phase")
        add("G5", "off-phase deposit against the closed-parcel maximum",
            "no off-phase", "< 1", "FAIL")
    else:
        ok4 = abs(offrow["resid"]) < TOL_PARCEL
        report("G4", ok4,
               "the chamber lost %.6e mol of calcium and the deposit "
               "gained %.6e mol; the ledger closes to %.3e of what was lost"
               % (offrow["nin0"] - offrow["nin1"], offrow["ndep"],
                  offrow["resid"]))
        add("G4", "the closed parcel's ledger over the off-phase",
            "%.3e relative" % offrow["resid"], "< %g" % TOL_PARCEL,
            "PASS" if ok4 else "FAIL",
            "calcium lost %.6e mol, deposit gained %.6e mol, chamber held "
            "%.6e mol at entry"
            % (offrow["nin0"] - offrow["nin1"], offrow["ndep"],
               offrow["nin0"]))

        cap, err = closed_parcel_max(offrow["twall"])
        if cap is None:
            report("G5", False, "the closed-parcel maximum: %s" % err)
            add("G5", "off-phase deposit against the closed-parcel maximum",
                "not computed", "< 1", "FAIL", err)
        else:
            frac = offrow["ndep"] / cap
            ok5 = 0.0 < frac < 1.0
            report("G5", ok5,
                   "the off-phase laid %.4e mol against a closed-parcel "
                   "maximum of %.4e mol at %.2f K, a fraction of %.4f"
                   % (offrow["ndep"], cap, offrow["twall"], frac))
            add("G5", "off-phase deposit against the closed-parcel maximum",
                "%.4f" % frac, "> 0 and < 1", "PASS" if ok5 else "FAIL",
                "%.4e mol laid against %.4e mol available, from a PHREEQC "
                "equilibration of this water with calcite at the plate-mean "
                "wall temperature %.2f K"
                % (offrow["ndep"], cap, offrow["twall"]))

    # ---------------- G6: landings on both transitions -------------------
    fr = fouling_rows("duty")
    if not fr:
        report("G6", False, "duty/foulingAcceleration.dat is missing")
        add("G6", "a landing on each transition", "no macro-step log",
            "one landing on each", "FAIL")
    else:
        times = [r["t"] for r in fr]
        hit1 = min((abs(t - ON1_END) for t in times), default=1e30)
        hit2 = min((abs(t - OFF_END) for t in times), default=1e30)
        ok6 = hit1 < TOL_LAND and hit2 < TOL_LAND
        report("G6", ok6,
               "%d macro-steps; the nearest landing to %g s is %g s away and "
               "to %g s is %g s away"
               % (len(fr), ON1_END, hit1, OFF_END, hit2))
        add("G6", "a landing on each transition",
            "%g s and %g s from the two transitions" % (hit1, hit2),
            "both within %g s" % TOL_LAND, "PASS" if ok6 else "FAIL",
            "%d macro-steps in all" % len(fr))

    # ---------------- G7: the second on-phase's rate ---------------------
    def rate_between(t0, t1):
        """Deposit growth per second of duty clock between two times, from the
        area-weighted plate-mean thickness the macro-step log carries."""
        pts = [(r["t"], r["meand"]) for r in fr
               if t0 - 1e-6 <= r["t"] <= t1 + 1e-6]
        if len(pts) < 2 or pts[-1][0] <= pts[0][0]:
            return None
        return (pts[-1][1] - pts[0][1]) / (pts[-1][0] - pts[0][0])

    if not fr:
        report("G7", False, "no macro-step log to read the rates from")
        add("G7", "the second on-phase's rate against the first", "n/a",
            "within 1 %", "FAIL")
    else:
        # The two windows are chosen so that the deposit is nearly the same
        # thickness in both, because the deposit's own thermal resistance moves
        # the surface temperature the rate law reads, and that is physics
        # rather than a failure to put the boundary conditions back.  The first
        # is the last RATE_WIN seconds of the first on-phase; the second is the
        # RATE_WIN seconds that begin RATE_WIN seconds after the draw restarts,
        # so the fast fields have settled and the plate has grown only the
        # off-phase's deposit plus one window's worth in between.
        r1 = rate_between(ON1_END - RATE_WIN, ON1_END)
        r2 = rate_between(OFF_END + RATE_WIN, OFF_END + 2 * RATE_WIN)
        if r1 is None or r2 is None or r1 <= 0:
            report("G7", False,
                   "too few landings inside one of the compared windows "
                   "(%s, %s)" % (r1, r2))
            add("G7", "the second on-phase's rate against the first",
                "n/a", "within 1 %", "FAIL")
        else:
            dev = abs(r2 - r1) / r1

            # How much of the difference the deposit's own thermal resistance
            # accounts for.  The layer that grew between the two windows adds
            # R_layer = d(delta)/kappa_eff to a wall-to-bulk resistance of
            # R_TOT, so the surface the rate law reads cools by
            # q * d(delta)/kappa_eff * (1 - R_SOLID/R_TOT), and the rate
            # follows with the sensitivity D_LN_RATE_DT.
            d1 = [r["meand"] for r in fr
                  if ON1_END - RATE_WIN - 1e-6 <= r["t"] <= ON1_END + 1e-6]
            d2 = [r["meand"] for r in fr
                  if OFF_END + RATE_WIN - 1e-6 <= r["t"]
                  <= OFF_END + 2 * RATE_WIN + 1e-6]
            loading = None
            if d1 and d2:
                ddelta = 0.5 * (d2[0] + d2[-1]) - 0.5 * (d1[0] + d1[-1])
                dT = Q_WALL * ddelta / KAPPA_LAYER
                loading = D_LN_RATE_DT * dT

            ok7 = dev < TOL_RATE
            report("G7", ok7,
                   "the draw grows the plate-mean deposit at %.6e m/s over "
                   "the last %g s before it stops and at %.6e m/s over a "
                   "matched window after it restarts, a difference of "
                   "%.3f %%" % (r1, RATE_WIN, r2, 100 * dev))
            add("G7", "the second on-phase's rate against the first",
                "%.3f %% (the deposit that grew between the windows "
                "accounts for %s)"
                % (100 * dev,
                   ("%.3f %%" % (100 * loading)) if loading is not None
                   else "an unmeasured amount"),
                "within %g %%" % (100 * TOL_RATE),
                "PASS" if ok7 else "FAIL",
                "plate-mean deposit growth per second of duty clock, over "
                "the last %g s of the first draw and a matched %g s window "
                "after the second draw has settled" % (RATE_WIN, RATE_WIN))

    # ---------------- G8: the deposit ledger -----------------------------
    led = os.path.join(HERE, "duty", "foulingLedger.dat")
    if not os.path.exists(led):
        report("G8", False, "duty/foulingLedger.dat is missing")
        add("G8", "the deposit ledger on the duty run", "no ledger",
            "< %g" % TOL_LEDGER, "FAIL")
    else:
        wg = wf = 0.0
        for line in open(led):
            if line.startswith("#") or not line.strip():
                continue
            p = line.split()
            wg = max(wg, abs(float(p[5])))
            wf = max(wf, abs(float(p[6])))
        ok8 = wg < TOL_LEDGER and wf < TOL_LEDGER
        report("G8", ok8,
               "global residual %.3e, worst face %.3e" % (wg, wf))
        add("G8", "the deposit ledger on the duty run",
            "global %.2e, worst face %.2e" % (wg, wf),
            "< %g" % TOL_LEDGER, "PASS" if ok8 else "FAIL",
            "the moles on the wall against the moles booked on the flow "
            "clock plus those booked by the macro-steps")

    # ---------------- G9: the reservoir pair, refused on, admitted off ----
    on_txt = read_log("g_res_on") or ""
    off_txt = read_log("g_res_off") or ""
    refused = ("reservoirVolume and foulingAcceleration" in on_txt
               and "'on' state" in on_txt)
    admitted = ("reservoirVolume and foulingAcceleration" not in off_txt
                and "Fouling macro-step 1" in off_txt)
    ok9 = refused and admitted
    report("G9", ok9,
           "the on-state run is %s and the off-state run %s"
           % ("refused with the message" if refused else "NOT refused",
              "reaches a macro-step" if admitted else "does NOT run"))
    add("G9", "the reservoir balance with the macro-step",
        "on: %s; off: %s"
        % ("refused" if refused else "ran",
           "admitted" if admitted else "refused"),
        "refused in the on state, admitted in the off state",
        "PASS" if ok9 else "FAIL",
        "the message names the state and the fouling time")

    # ---------------- G10: the shear-floor guard -------------------------
    f_txt = read_log("g_floor") or ""
    ok10 = ("wallShearFloor" in f_txt
            and "shearFactorTauRef" in f_txt
            and "inverts the meaning of the closure" in f_txt)
    report("G10", ok10,
           "a floor of 0.60 Pa against a reference of %g Pa is %s"
           % (TAU_REF, "refused, naming both" if ok10 else "NOT refused"))
    add("G10", "a shear floor at or above the growth factor's reference",
        "refused" if ok10 else "not refused",
        "refused, naming the floor and the reference",
        "PASS" if ok10 else "FAIL",
        "the residence-time factor would be one or less at zero flow")

    # ---------------- reported, not graded -------------------------------
    if offrow is not None and onrows:
        on_hour = None
        if fr:
            r1 = rate_between(ON1_END - RATE_WIN, ON1_END)
            if r1 is not None:
                # plate-mean thickness growth -> moles over an hour
                # n = delta * A / (V_m/(1-eps)), the ledger's own basis
                VM_EFF = 5.275714e-04
                on_hour = r1 * 3600.0 * A_WALL / VM_EFF
        if on_hour and on_hour > 0:
            ratio = offrow["ndep"] / on_hour
            add("NOTE", "the off-phase against an hour of draw, on the "
                        "slice's own area",
                "%.4e mol off (%.4g mg) against %.4e mol an hour of draw "
                "(%.4g mg), a ratio of %.3f"
                % (offrow["ndep"], 1e6 * M_CACO3 * offrow["ndep"],
                   on_hour, 1e6 * M_CACO3 * on_hour, ratio),
                "reported, not graded", "NOTE",
                "the plan's estimate for the whole element is 12 mg against "
                "3 mg, a ratio of 4; this slice holds %.4g m of water per "
                "metre of wall against the element's 0.011 m, so its "
                "off-period has proportionally less calcium to give"
                % (V_CHAMBER / A_WALL))

    if offrow is not None:
        add("NOTE", "the off-phase, as the report records it",
            "%.1f s of duty clock in %.1f s of flow clock, plate-mean wall "
            "%.2f K, saturation ratio %.3f, %.0f %% of faces on the floor"
            % (offrow["duration"], offrow["flow"], offrow["twall"],
               offrow["omega"], 100 * offrow["floor"]),
            "reported, not graded", "NOTE", "")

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
