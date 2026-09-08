#!/usr/bin/env python3
"""
pm_rf: the fouling resistance against time, by three independent routes.

Track M1 of the Paakkonen match programme (ADR-094).  Plan: IMPLEMENTATION-PLAN.md
beside this file.

Paakkonen 2012 Eq. 5 defines the fouling resistance as the rise of the wall
temperature at a fixed heat flux,

    R_f(t) = (T_w(t) - T_w(t0)) / q'',

with t0 the clean surface.  Here t0 is the end of the 5 s flow-development
phase, which is where the production run and the deposit both begin.  The run
supplies the wall temperature on both sides of the deposit and the deposit's own
thickness, so R_f is formed three ways:

  route 1   the FLUID side of the interface, the deposit-water surface
  route 2   the SOLID side of the interface, the metal face under the deposit
  route 3   the deposit itself, R_f = delta_wet / kappa_eff, with delta_wet the
            plate-averaged scaleThickness, which is the layer the interface
            condition actually applies
  route 4   the same, with delta_wet formed instead from ALL the calcite in the
            reactive zone

Routes 3 and 4 read the same deposit through two different function objects, one
a patch average of the field the interface condition uses and the other the
volume integral of calcite that every rate in the anchor family is read from.
They agree to nine figures on this family, and the reason is worth stating:
scaleThickness is formed from the interface faces and each face's own cell
(fluid/scaleAccumulation.H), and kineticsWallOnly is true, so the kinetic
calcite lives in the same 100 wall cells and nowhere else.  The reactive zone is
chemistryDepth deep, five cells here, but only its first row precipitates.  The
agreement is therefore a check that the measurand and the rate are the same
quantity, and it is reported as one.

Under a fixed heat flux with fixed hydrodynamics the water-side surface
temperature is set by the fluid resistance and the flux, neither of which the
deposit changes, so route 1 stays near zero and the deposit's resistance appears
on the metal side instead (verification case v14_thermal_feedback, ADR-071).
Route 2 minus route 1 is therefore the deposit's own temperature drop, and it has
to equal route 3.  That difference is the interface check.  The test section's own wall
temperature is a thermocouple 2 mm inside the steel block, so route 2 is the
route the measurement is compared on.

Usage:
    python3 rf_history.py                    # every run in this folder
    python3 rf_history.py rf54_v027_q576     # one run, with its full table
"""

import glob
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))

# --- the deposit basis, as constant/fluid/speciesProperties carries it -------
EPS = 0.93                     # Paakkonen 2015 section 4.1.1
KAPPA_W = 0.66                 # pore water, ADR-081
KAPPA_S = 5.0885714            # solid phase, chosen so the parallel law returns
KAPPA_EFF = EPS * KAPPA_W + (1.0 - EPS) * KAPPA_S     # 0.97 W/(m K)
V_M = 36.93e-6                 # m3/mol, calcite, phreeqc.dat
M_CACO3 = 0.1000869            # kg/mol
WET_FACTOR = 5.48              # ADR-067: wet layer over CaCO3 mass

# --- the test section, 2015 worked example = 2012 Fig. 6 -----------------------------
Q_FLUX = 57600.0               # W/m2
DRF_DT_MEAS = 5.24e-9          # m2K/(W s)
DRF_DT_BOUND = 7.06e-10        # 95 %, +/- 13.5 %
T_WORKED = 17880.0             # s of growth
RF_WORKED = 9.38e-5            # m2K/W at T_WORKED
MDOT_WET_MEAS = 5.6e-6         # kg/(m2 s), wet layer
MDOT_WET_BOUND = 1.0e-6
FIT_LO, FIT_HI = 2100.0, 18120.0    # 35 min to 302 min of growth

DEV_END = 5.0                  # s, the end of the flow-development phase
WIN_498 = (605.0, 17928.0)     # the 4.98 h window, absolute run time
WIN_ANCHOR = (605.0, 1205.0)   # the anchor family's own window

RUNS = ["rf54_v027_q576", "rf147_v027_q576"]


# ------------------------------------------------------------------ readers
def _series(case, region, fo, col=-1):
    """(time, value) samples of a function object, across restarts."""
    pat = os.path.join(case, "postProcessing", region, fo, "*", "*.dat")
    rows = []
    for f in sorted(glob.glob(pat)):
        for line in open(f):
            if line.startswith("#") or not line.strip():
                continue
            p = line.split()
            try:
                rows.append((float(p[0]), float(p[col])))
            except (ValueError, IndexError):
                pass
    return sorted(set(rows))


def _patch_series(case, region, fo, patch):
    """(time, integral) of a wallHeatFlux object, one patch out of several."""
    pat = os.path.join(case, "postProcessing", region, fo, "*", "*.dat")
    rows = []
    for f in sorted(glob.glob(pat)):
        for line in open(f):
            if line.startswith("#") or not line.strip():
                continue
            p = line.split()
            if len(p) < 5 or p[1] != patch:
                continue
            try:
                rows.append((float(p[0]), float(p[4])))
            except ValueError:
                pass
    return sorted(set(rows))


def _area(case, region, fo):
    pat = os.path.join(case, "postProcessing", region, fo, "*", "*.dat")
    for f in sorted(glob.glob(pat)):
        for line in open(f):
            if line.startswith("#") and "area" in line.lower():
                try:
                    return float(line.split()[-1])
                except ValueError:
                    pass
    return None


def interp(series, t):
    """Linear interpolation in a (time, value) series.  The function objects
    sample on a 50 s grid offset by the development phase, which is a multiple
    of neither window endpoint, so every window figure below is interpolated and
    says so."""
    if not series:
        return None
    if t <= series[0][0]:
        return series[0][1]
    if t >= series[-1][0]:
        return series[-1][1]
    for i in range(1, len(series)):
        t0, v0 = series[i - 1]
        t1, v1 = series[i]
        if t1 >= t:
            if t1 == t0:
                return v1
            return v0 + (v1 - v0) * (t - t0) / (t1 - t0)
    return series[-1][1]


def lsq(pairs):
    """Least-squares slope and intercept of (x, y)."""
    n = len(pairs)
    if n < 2:
        return None, None
    sx = sum(x for x, _ in pairs)
    sy = sum(y for _, y in pairs)
    sxx = sum(x * x for x, _ in pairs)
    sxy = sum(x * y for x, y in pairs)
    den = n * sxx - sx * sx
    if den == 0:
        return None, None
    a = (n * sxy - sx * sy) / den
    return a, (sy - a * sx) / n


def conservation(case):
    p = os.path.join(case, "conservationCheck_fluid.dat")
    if not os.path.exists(p):
        return {}
    head, rows = None, []
    for line in open(p):
        if line.startswith("#"):
            head = line.lstrip("#").split()
            continue
        if line.strip():
            rows.append([float(v) for v in line.split()])
    if head is None or len(rows) < 2:
        return {}
    out = {}
    for j, name in enumerate(head):
        if not name.startswith("C_"):
            continue
        a, b = rows[0][j], rows[-1][j]
        if a != 0:
            out[name.split("_total")[0]] = (b - a) / a * 100.0
    return out


# --------------------------------------------------------------- the measure
def collect(name):
    case = os.path.join(HERE, name)
    d = {"case": name}
    if not os.path.isdir(case):
        d["status"] = "missing"
        return d

    tf = _series(case, "fluid", "wallArea")
    ts = _series(case, "solid", "interfaceTsolid")
    dth = _series(case, "fluid", "depositThickness")
    dmx = _series(case, "fluid", "depositThicknessMax")
    cal = _series(case, "fluid", "calciteIntegral")
    qf = _patch_series(case, "fluid", "interfaceQfluid", "fluid_to_solid")
    qh = _patch_series(case, "solid", "solidQ", "heatedWall")
    qs = _patch_series(case, "solid", "solidQ", "solid_to_fluid")
    area = _area(case, "fluid", "wallArea")

    if not tf or area is None:
        d["status"] = "no function-object output yet"
        return d
    d["status"] = "ok"
    d["area"] = area

    # t0: the first sample at or after the end of the development phase.
    t0 = min(t for t, _ in tf if t >= DEV_END)
    d["t0"] = t0
    tf0, ts0 = interp(tf, t0), interp(ts, t0)
    d0 = interp(dth, t0) or 0.0
    c0 = interp(cal, t0) or 0.0
    d["Tf0"], d["Ts0"], d["delta0"] = tf0, ts0, d0

    hist = []
    for t, v in tf:
        if t < t0:
            continue
        # Growth is measured from the end of the development phase, which is
        # where the production run and the deposit both begin.  The first
        # function-object sample lands 50 s later, so R_f referenced to it
        # misses the first 50 s of growth: 0.28 % of the worked example's own
        # 17,880 s, and nothing at all in the slope.  The fitted line below
        # carries its own intercept and removes the question.
        g = t - DEV_END                             # seconds of growth
        r1 = (v - tf0) / Q_FLUX
        r2 = ((interp(ts, t) - ts0) / Q_FLUX) if ts else float("nan")
        dw = (interp(dth, t) - d0) if dth else float("nan")
        r3 = dw / KAPPA_EFF
        # the same thickness from the calcite integral, as an independent read
        dc = ((interp(cal, t) - c0) / area) * V_M / (1.0 - EPS) if cal else 0.0
        hist.append(dict(t=t, growth=g, Tf=v, Ts=interp(ts, t) if ts else None,
                         Rf1=r1, Rf2=r2, Rf3=r3, Rf4=dc / KAPPA_EFF,
                         delta=dw, delta_cal=dc,
                         dmax=(interp(dmx, t) - (interp(dmx, t0) or 0.0))
                              if dmx else None,
                         Qf=interp(qf, t) if qf else None,
                         Qs=interp(qs, t) if qs else None,
                         Qh=interp(qh, t) if qh else None))
    d["hist"] = hist
    if not hist:
        d["status"] = "no samples after the development phase"
        return d

    last = hist[-1]
    d["t_end"], d["growth_end"] = last["t"], last["growth"]

    # --- the slope, over the paper's own fitting window ---------------------
    hi = min(FIT_HI, last["growth"])
    win = [(h["growth"], h["Rf2"]) for h in hist if FIT_LO <= h["growth"] <= hi]
    d["fit_hi"] = hi
    d["slope2"], d["icept2"] = lsq(win)
    d["slope1"], _ = lsq([(h["growth"], h["Rf1"]) for h in hist
                          if FIT_LO <= h["growth"] <= hi])
    d["slope3"], _ = lsq([(h["growth"], h["Rf3"]) for h in hist
                          if FIT_LO <= h["growth"] <= hi])
    d["slope4"], _ = lsq([(h["growth"], h["Rf4"]) for h in hist
                          if FIT_LO <= h["growth"] <= hi])
    d["slope_all"], _ = lsq([(h["growth"], h["Rf2"]) for h in hist])

    # --- R_f at the worked example's own end point --------------------------
    if last["growth"] >= T_WORKED:
        g = [(h["growth"], h) for h in hist]
        d["Rf_worked_2"] = _interp_key(g, T_WORKED, "Rf2")
        d["Rf_worked_1"] = _interp_key(g, T_WORKED, "Rf1")
        d["Rf_worked_3"] = _interp_key(g, T_WORKED, "Rf3")
        d["Rf_worked_4"] = _interp_key(g, T_WORKED, "Rf4")
    if d.get("slope2") is not None:
        d["Rf_worked_fit"] = d["slope2"] * T_WORKED + d["icept2"]

    # --- the interface check: route 2 minus route 1 against route 3 ---------
    worst, worst_t = 0.0, None
    for h in hist:
        if h["Rf3"] is None or h["Rf3"] <= 0 or h["growth"] < 600:
            continue
        rel = abs((h["Rf2"] - h["Rf1"]) - h["Rf3"]) / h["Rf3"]
        if rel > worst:
            worst, worst_t = rel, h["growth"]
    d["route_check"], d["route_check_t"] = worst * 100.0, worst_t

    # --- the two reads of the same deposit, against each other --------------
    frac = [abs(h["delta"] / h["delta_cal"] - 1.0) for h in hist
            if h["delta_cal"] and h["growth"] >= 600]
    if frac:
        d["delta_agree"] = max(frac) * 100.0

    # --- the energy balance -------------------------------------------------
    qimp = Q_FLUX * area
    worst_if, worst_if_t = 0.0, None
    worst_h, worst_h_t = 0.0, None
    for h in hist:
        if h["Qf"] is None or h["Qs"] is None or h["Qh"] is None:
            continue
        if h["growth"] < 600:          # the plate is still warming
            continue
        rel = abs(abs(h["Qf"]) - abs(h["Qs"])) / abs(h["Qf"])
        if rel > worst_if:
            worst_if, worst_if_t = rel, h["growth"]
        rel = abs(abs(h["Qf"]) - qimp) / qimp
        if rel > worst_h:
            worst_h, worst_h_t = rel, h["growth"]
    d["Q_imposed"] = qimp
    d["Q_sides"], d["Q_sides_t"] = worst_if * 100.0, worst_if_t
    d["Q_heater"], d["Q_heater_t"] = worst_h * 100.0, worst_h_t

    # --- mass rates on the two windows --------------------------------------
    for tag, (a, b) in (("498", WIN_498), ("anchor", WIN_ANCHOR)):
        if last["t"] < b:
            continue
        na, nb = interp(cal, a), interp(cal, b)
        rate = (nb - na) * M_CACO3 / area / (b - a)
        d["rate_" + tag] = rate
        d["rate_" + tag + "_wet"] = rate * WET_FACTOR
        d["rate_" + tag + "_umday"] = rate / 2710.18 * 86400.0 * 1e6

    d["conservation"] = conservation(case)
    return d


def _interp_key(gh, g, key):
    for i in range(1, len(gh)):
        g0, h0 = gh[i - 1]
        g1, h1 = gh[i]
        if g1 >= g:
            if g1 == g0:
                return h1[key]
            f = (g - g0) / (g1 - g0)
            return h0[key] + f * (h1[key] - h0[key])
    return gh[-1][1][key]


# ------------------------------------------------------------------- report
def write_csv(d):
    p = os.path.join(HERE, d["case"], "rf_history.csv")
    with open(p, "w") as f:
        f.write("time_s,growth_s,T_fluid_K,T_solid_K,Rf_fluid_side,"
                "Rf_solid_side,Rf_thickness,Rf_whole_zone,delta_wet_m,"
                "delta_from_calcite_m,"
                "delta_max_m,Q_fluid_W,Q_solid_W,Q_heater_W\n")
        for h in d["hist"]:
            f.write("%.6g,%.6g,%.9g,%s,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%s,%s,"
                    "%s,%s\n"
                    % (h["t"], h["growth"], h["Tf"],
                       ("%.9g" % h["Ts"]) if h["Ts"] is not None else "",
                       h["Rf1"], h["Rf2"], h["Rf3"], h["Rf4"], h["delta"],
                       h["delta_cal"],
                       ("%.9g" % h["dmax"]) if h["dmax"] is not None else "",
                       ("%.9g" % h["Qf"]) if h["Qf"] is not None else "",
                       ("%.9g" % h["Qs"]) if h["Qs"] is not None else "",
                       ("%.9g" % h["Qh"]) if h["Qh"] is not None else ""))
    return p


def report(d):
    print("=" * 78)
    print(d["case"], "-", d["status"])
    if d["status"] != "ok":
        return
    print("  plate area              %.6e m2" % d["area"])
    print("  t0 (end of development) %.1f s;  growth to %.1f s"
          % (d["t0"], d["growth_end"]))
    print("  T fluid side at t0      %.4f K" % d["Tf0"])
    print("  T solid side at t0      %.4f K" % d["Ts0"])
    print("  deposit at t0           %.4e m of wet layer" % d["delta0"])
    h = d["hist"][-1]
    print("  at the end of the run:")
    print("    wet layer, plate mean %.4e m   (max %.4e m)"
          % (h["delta"], h["dmax"] if h["dmax"] is not None else float('nan')))
    print("    T fluid side          %.4f K  (rise %.4f K)"
          % (h["Tf"], h["Tf"] - d["Tf0"]))
    print("    T solid side          %.4f K  (rise %.4f K)"
          % (h["Ts"], h["Ts"] - d["Ts0"]))
    print("    R_f, fluid side       %.4e m2K/W" % h["Rf1"])
    print("    R_f, solid side       %.4e m2K/W" % h["Rf2"])
    print("    R_f, thickness route  %.4e m2K/W" % h["Rf3"])
    print("    R_f, whole zone       %.4e m2K/W" % h["Rf4"])
    print("  slope over %.0f to %.0f s of growth:" % (FIT_LO, d["fit_hi"]))
    for tag, key in (("solid side ", "slope2"), ("fluid side ", "slope1"),
                     ("thickness  ", "slope3"), ("whole zone ", "slope4")):
        if d.get(key) is not None:
            print("    %s          %.4e m2K/(W s)   %.4f of the measured "
                  "%.3e" % (tag, d[key], d[key] / DRF_DT_MEAS, DRF_DT_MEAS))
    if d.get("Rf_worked_2") is not None:
        print("  R_f at %.0f s of growth:" % T_WORKED)
        print("    solid side            %.4e m2K/W   %.4f of the measured "
              "%.3e" % (d["Rf_worked_2"], d["Rf_worked_2"] / RF_WORKED,
                        RF_WORKED))
        print("    thickness route       %.4e m2K/W   %.4f of the measured"
              % (d["Rf_worked_3"], d["Rf_worked_3"] / RF_WORKED))
        print("    whole reactive zone   %.4e m2K/W   %.4f of the measured"
              % (d["Rf_worked_4"], d["Rf_worked_4"] / RF_WORKED))
        print("    fluid side            %.4e m2K/W" % d["Rf_worked_1"])
    if d.get("Rf_worked_fit") is not None:
        print("  R_f at %.0f s from the fitted line (solid side): %.4e m2K/W"
              "   %.4f of the measured %.3e"
              % (T_WORKED, d["Rf_worked_fit"], d["Rf_worked_fit"] / RF_WORKED,
                 RF_WORKED))
    print("  checks:")
    print("    (route 2 - route 1) against route 3   worst %.4f %% at %s s"
          % (d["route_check"], d["route_check_t"]))
    if "delta_agree" in d:
        print("    patch-average deposit against the calcite integral  "
              "worst %.6f %%" % d["delta_agree"])
    print("    interface sides, |Qf| against |Qs|    worst %.4f %% at %s s"
          % (d["Q_sides"], d["Q_sides_t"]))
    print("    |Qf| against the imposed %.4f W       worst %.4f %% at %s s"
          % (d["Q_imposed"], d["Q_heater"], d["Q_heater_t"]))
    for tag, label in (("anchor", "605 to 1205 s"), ("498", "605 to 17928 s")):
        if "rate_" + tag in d:
            print("  mass rate, %s:" % label)
            print("    CaCO3 basis           %.6e kg/(m2 s)  (%.4f um/day "
                  "dense)" % (d["rate_" + tag], d["rate_" + tag + "_umday"]))
            print("    wet-layer basis       %.6e kg/(m2 s)  %.4f of the "
                  "measured %.2e" % (d["rate_" + tag + "_wet"],
                                     d["rate_" + tag + "_wet"] / MDOT_WET_MEAS,
                                     MDOT_WET_MEAS))
    if d.get("conservation"):
        print("  conservation over the whole run:")
        for k, v in sorted(d["conservation"].items()):
            print("    %-8s %+.5f %%" % (k, v))


def main():
    names = sys.argv[1:] or RUNS
    for n in names:
        d = collect(n)
        report(d)
        if d["status"] == "ok":
            print("  wrote", write_csv(d))


if __name__ == "__main__":
    main()
