#!/usr/bin/env python3
"""
pm_rfwang: the fouling resistance against time, over Wang's two panels.

Track M1b of the Paakkonen match programme (ADR-094).  Plan:
IMPLEMENTATION-PLAN.md beside this file.  Carried from ../pm_rf/rf_history.py
and extended to walk a family in which the heat flux differs from leg to leg
and each leg has its own measured curve.

Paakkonen 2012 Eq. 5 defines the fouling resistance as the rise of the wall
temperature at a fixed heat flux,

    R_f(t) = (T_w(t) - T_w(t0)) / q'',

with t0 the clean surface.  Here t0 is the end of the 5 s flow-development
phase, which is where the production run and the deposit both begin.  The run
supplies the wall temperature on both sides of the deposit and the deposit's own
thickness, so R_f is formed four ways:

  route 1   the FLUID side of the interface, the deposit-water surface
  route 2   the SOLID side of the interface, the metal face under the deposit
  route 3   the deposit itself, R_f = delta_wet / kappa_eff, with delta_wet the
            plate-averaged scaleThickness, which is the layer the interface
            condition actually applies
  route 4   the same, with delta_wet formed instead from ALL the calcite in the
            reactive zone

Under a fixed heat flux with fixed hydrodynamics the water-side surface
temperature is set by the fluid resistance and the flux, neither of which the
deposit changes, so route 1 stays near zero and the deposit's resistance appears
on the metal side instead (verification case v14_thermal_feedback, ADR-071).
Route 2 minus route 1 is therefore the deposit's own temperature drop, and it has
to equal route 3.  That difference is the interface check.  The test section's own wall
temperature is a thermocouple 2 mm inside the steel block, so route 2 is the
route the measurement is compared on.

The heat flux is read from each run's own system/solid/changeDictionaryDict, so
a leg is never divided by a flux it was not run at.

Each leg is compared against its own digitised curve from Paakkonen 2012 Fig. 8
(writing/figures/data/paakkonen2012_fig8_rf.csv in the PhdResearch repository).
The measured curves carry the test section's induction period at their start and the
solver models none, so the two are put on a common footing this way:

  * the measured curve is fitted by least squares over the upper half of its own
    time span, which is past induction on every curve that grows;
  * the induction end is the x-intercept of that fit, clipped at zero;
  * our growth time g maps onto measured clock time t_ind + g, which is what
    "our curves start at the measured induction end" means;
  * the slope comparison is made on those two fits and is unaffected by the
    shift, and it is the primary comparison;
  * the end-of-run comparison is made at MATCHED GROWTH, our R_f at
    (t_end_measured - t_ind) of growth against the measured curve's own end
    value, so both carry the same number of minutes of growth.

Usage:
    python3 rf_history.py                    # every run in this folder
    python3 rf_history.py rf54_v020_q592     # one run, with its full table
"""

import csv
import glob
import math
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
FIG8 = os.path.join(os.environ.get("PHD_REPO", HERE),
                    "writing", "figures", "data",
                    "paakkonen2012_fig8_rf.csv")

# --- the deposit basis, as constant/fluid/speciesProperties carries it -------
EPS = 0.93                     # Paakkonen 2015 section 4.1.1
KAPPA_W = 0.66                 # pore water, ADR-081
KAPPA_S = 5.0885714            # solid phase, chosen so the parallel law returns
KAPPA_EFF = EPS * KAPPA_W + (1.0 - EPS) * KAPPA_S     # 0.97 W/(m K)
V_M = 36.93e-6                 # m3/mol, calcite, phreeqc.dat
M_CACO3 = 0.1000869            # kg/mol
WET_FACTOR = 5.48              # ADR-067: wet layer over CaCO3 mass

DEV_END = 5.0                  # s, the end of the flow-development phase
WIN_ANCHOR = (605.0, 1205.0)   # the anchor family's own window
FIT_LO = 600.0                 # s of growth; our own fit starts past the
                               # thermal transient of the plate

# The family, and the digitised curve each leg is compared against.
RUNS = [
    # leg, panel, the curve in the digitised file, U, the machine the settle
    # and the accelerated history were run on, and whether an unaccelerated
    # history of the same leg exists as a cross-check.  The two unaccelerated
    # cross-check runs, 0.20 and 0.27 m/s at 59.2 kW/m2, were both run on the
    # work machine whatever machine carried their accelerated twin.
    ("rf54_v020_q592", "a", "v=0.20 m/s",   0.20, "laptop", True),
    ("rf54_v027_q592", "a", "v=0.27 m/s",   0.27, "johwsl", True),
    ("rf54_v033_q592", "a", "v=0.33 m/s",   0.33, "johwsl", False),
    ("rf54_v040_q592", "a", "v=0.40 m/s",   0.40, "laptop", False),
    ("rf54_v027_q530", "b", "q=53 kW/m2",   0.27, "johwsl", False),
    ("rf54_v027_q592", "b", "q=59 kW/m2",   0.27, "johwsl", True),
    ("rf54_v027_q620", "b", "q=62 kW/m2",   0.27, "johwsl", False),
]
# The 59.2 kW/m2 leg at 0.27 m/s belongs to both panels, so it appears twice
# above: once against panel a's 0.27 m/s curve and once against panel b's
# middle curve, which the digitised file labels 59 and the paper's panel a
# caption labels 59.2.  It is one run, compared against two digitisations of
# the same measured condition, and the spread between them is a measure of
# what the digitising itself costs.

# A measured curve counts as growing, and so as having a readable induction
# end, only if its fitted line rises by more than the digitising uncertainty
# over its own fitted span.
DIGITISE_SIGMA = 0.8e-6        # m2K/W, stated in the CSV header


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


# ------------------------------------------------------- the measured curves
def read_fig8():
    """The digitised Paakkonen 2012 Fig. 8 curves, keyed (panel, curve)."""
    if not os.path.exists(FIG8):
        return {}
    out = {}
    with open(FIG8) as f:
        rdr = csv.DictReader(l for l in f if not l.startswith("#"))
        for r in rdr:
            key = (r["panel"], r["curve"])
            out.setdefault(key, {"pts": [], "q": float(r["condition_q_kW_m2"]),
                                 "v": float(r["condition_v_m_s"])})
            out[key]["pts"].append((float(r["x"]), float(r["y"])))
    for k, v in out.items():
        p = sorted(v["pts"])
        v["pts"] = p
        v["t_lo"], v["t_hi"] = p[0][0], p[-1][0]
        # the fit, over the upper half of the curve's own time span
        half = [q for q in p if q[0] >= 0.5 * v["t_hi"]]
        a, b = lsq(half)
        v["slope_min"] = a                    # m2K/W per minute
        v["slope_s"] = a / 60.0               # m2K/(W s)
        v["icept"] = b
        v["fit_lo"], v["fit_hi"] = half[0][0], half[-1][0]
        rise = a * (v["fit_hi"] - v["fit_lo"])
        # A curve counts as growing only if its fitted line rises by more than
        # three times the digitising uncertainty over the span it was fitted
        # on, and only if the induction end that line implies falls inside the
        # curve's own time axis.  The 0.40 m/s curve of panel a fails both: it
        # rises 9e-7 m2K/W over 180 min, which is inside the noise, and its
        # x-intercept lands at 405 min, past the end of the figure.
        v["grows"] = rise > 3.0 * DIGITISE_SIGMA
        t_ind = (-b / a) if (v["grows"] and a) else None
        if t_ind is not None and t_ind >= v["t_hi"]:
            v["grows"], t_ind = False, None
        v["t_ind"] = max(0.0, t_ind) if t_ind is not None else None
        # the end value, the mean of the last ten points, to beat the noise
        tailpts = p[-10:]
        v["R_end"] = sum(y for _, y in tailpts) / len(tailpts)
        v["t_end"] = sum(x for x, _ in tailpts) / len(tailpts)
    return out


def case_flux(case):
    """The heat flux the run was actually given, from its own dictionary."""
    p = os.path.join(case, "system", "solid", "changeDictionaryDict")
    if not os.path.exists(p):
        return None
    m = re.search(r"q\s+uniform\s+([0-9.eE+-]+)\s*;", open(p).read())
    return float(m.group(1)) if m else None


# --------------------------------------------------------------- the measure
def read_fouling_dat(case):
    """foulingAcceleration.dat: one row per macro-step landing, written at the
    END of the equilibration window that follows the step, so the deposit and
    the fields it drives belong to one fouling time.  Columns, as
    scaleFoam.C writes them: step, fouling time, flow time, dtFoul, maximum
    and plate-mean deposit, maximum precipitation rate, plate-mean interface
    temperature on the fluid and on the solid side, plate-mean wall-row
    calcium, equilibration steps and drift."""
    p = os.path.join(case, "foulingAcceleration.dat")
    if not os.path.exists(p):
        return []
    rows = []
    for line in open(p):
        if line.startswith("#") or not line.strip():
            continue
        try:
            rows.append([float(v) for v in line.split()])
        except ValueError:
            pass
    return rows


def _fo_hist(case, q, t0=None, ref=None):
    """The history a normal run's function objects give, with the state at t0
    as the clean reference.  Returns (hist, ref), where ref carries the
    reference temperatures, the deposit and the calcite at t0, so a restarted
    run can be measured against the same clean state."""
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
        return None, None, None
    if ref is None:
        t0 = min(t for t, _ in tf if t >= DEV_END)
        ref = dict(t0=t0, Tf0=interp(tf, t0), Ts0=interp(ts, t0),
                   delta0=interp(dth, t0) or 0.0,
                   cal0=interp(cal, t0) or 0.0, area=area)
    hist = []
    for t, v in tf:
        if t < ref["t0"]:
            continue
        dw = (interp(dth, t) - ref["delta0"]) if dth else float("nan")
        dc = (((interp(cal, t) - ref["cal0"]) / area) * V_M / (1.0 - EPS)
              if cal else 0.0)
        hist.append(dict(t=t, growth=t - DEV_END, Tf=v,
                         Ts=interp(ts, t) if ts else None,
                         Rf1=(v - ref["Tf0"]) / q,
                         Rf2=(((interp(ts, t) - ref["Ts0"]) / q) if ts
                              else float("nan")),
                         Rf3=dw / KAPPA_EFF, Rf4=dc / KAPPA_EFF,
                         delta=dw, delta_cal=dc,
                         dmax=((interp(dmx, t) - (interp(dmx, ref["t0"]) or 0.0))
                               if dmx else None),
                         Qf=interp(qf, t) if qf else None,
                         Qs=interp(qs, t) if qs else None,
                         Qh=interp(qh, t) if qh else None,
                         src="fo"))
    return hist, ref, cal


def _accel_hist(case, q, ref):
    """The history a macro-stepped run gives, from its own landings.  The
    reference state is the settle run's clean wall, so an accelerated and an
    unaccelerated curve of the same leg are measured against the same zero."""
    hist = []
    for r in read_fouling_dat(case):
        t = r[1]
        hist.append(dict(t=t, growth=t - DEV_END, Tf=r[7], Ts=r[8],
                         Rf1=(r[7] - ref["Tf0"]) / q,
                         Rf2=(r[8] - ref["Ts0"]) / q,
                         Rf3=(r[5] - ref["delta0"]) / KAPPA_EFF,
                         Rf4=float("nan"),
                         delta=r[5] - ref["delta0"], delta_cal=float("nan"),
                         dmax=r[4], Qf=None, Qs=None, Qh=None,
                         wallCa=r[9], dtFoul=r[3], flowTime=r[2],
                         equilSteps=r[10], equilDrift=r[11], src="accel"))
    return hist


def collect(leg, panel, curve, velocity, machine, has_unaccel, meas):
    """One curve.  The accelerated pair is preferred; the unaccelerated run of
    the same leg is read as well wherever it exists, both as a cross-check and
    as the fallback when the accelerated pair has not landed."""
    d = {"case": leg, "panel": panel, "curve": curve, "velocity": velocity,
         "machine": machine}
    settle = os.path.join(HERE, "s_" + leg)
    accel = os.path.join(HERE, "a_" + leg)
    plain = os.path.join(HERE, leg)

    q = case_flux(settle) or case_flux(plain)
    if q is None:
        d["status"] = "no heat flux in system/solid/changeDictionaryDict"
        return d
    d["q"] = q

    hist_u, ref_u, cal_u, area_u = None, None, None, None
    if os.path.isdir(plain):
        hist_u, ref_u, cal_u = _fo_hist(plain, q)
        if ref_u:
            area_u = ref_u["area"]

    hist_a, ref_s = None, None
    if os.path.isdir(settle):
        hist_s, ref_s, cal_s = _fo_hist(settle, q)
        if hist_s and os.path.isdir(accel):
            landings = _accel_hist(accel, q, ref_s)
            if landings:
                t_last = hist_s[-1]["t"]
                hist_a = hist_s + [h for h in landings if h["t"] > t_last]

    if hist_a:
        d["basis"] = "accelerated"
        hist, ref, cal, area = hist_a, ref_s, cal_s, ref_s["area"]
        d["n_landings"] = sum(1 for h in hist if h["src"] == "accel")
        d["flow_clock"] = max((h["flowTime"] for h in hist
                               if h["src"] == "accel"), default=None)
        d["conservation"] = conservation(accel) or conservation(settle)
    elif hist_u:
        d["basis"] = "unaccelerated"
        hist, ref, cal, area = hist_u, ref_u, cal_u, area_u
        d["conservation"] = conservation(plain)
    else:
        d["status"] = "no history yet"
        return d

    d["status"] = "ok"
    d["area"] = area
    d["t0"], d["Tf0"], d["Ts0"] = ref["t0"], ref["Tf0"], ref["Ts0"]
    d["delta0"] = ref["delta0"]
    d["hist"] = hist

    last = hist[-1]
    d["t_end"], d["growth_end"] = last["t"], last["growth"]
    d["Rf_end_2"], d["Rf_end_1"] = last["Rf2"], last["Rf1"]
    d["Rf_end_3"], d["delta_end"] = last["Rf3"], last["delta"]

    # --- our slope, over the growth window past the plate's thermal transient
    win = [(h["growth"], h["Rf2"]) for h in hist if h["growth"] >= FIT_LO]
    d["slope2"], d["icept2"] = lsq(win)
    d["slope1"], _ = lsq([(h["growth"], h["Rf1"]) for h in hist
                          if h["growth"] >= FIT_LO])
    d["slope3"], _ = lsq([(h["growth"], h["Rf3"]) for h in hist
                          if h["growth"] >= FIT_LO])
    d["fit_lo_s"], d["fit_hi_s"] = FIT_LO, last["growth"]

    # --- the interface check: route 2 minus route 1 against route 3 ---------
    worst, worst_t = 0.0, None
    for h in hist:
        if h["Rf3"] is None or h["Rf3"] <= 0 or h["growth"] < 600:
            continue
        rel = abs((h["Rf2"] - h["Rf1"]) - h["Rf3"]) / h["Rf3"]
        if rel > worst:
            worst, worst_t = rel, h["growth"]
    d["route_check"], d["route_check_t"] = worst * 100.0, worst_t

    # --- the energy balance, on the samples that carry it -------------------
    qimp = q * area
    worst_if, worst_if_t = 0.0, None
    worst_h, worst_h_t = 0.0, None
    for h in hist:
        if h["Qf"] is None or h["Qs"] is None or h["growth"] < 300:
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

    # --- mass rate on the anchor family's own window ------------------------
    # The window is 605 to 1205 s of flow clock.  A settle stops at 605 s and
    # the macro-step takes over at 625 s, so an accelerated leg carries no
    # calcite integral across that window and none is quoted for it.  The
    # unaccelerated run of the same leg, where one exists, carries it and is
    # read for the window whatever basis the leg's own history is on.
    def _anchor_rate(series, a_area):
        if not series or a_area is None:
            return None
        a, b = WIN_ANCHOR
        if series[-1][0] < b:
            return None
        na, nb = interp(series, a), interp(series, b)
        return (nb - na) * M_CACO3 / a_area / (b - a)

    rate = _anchor_rate(cal_u, area_u) if cal_u else None
    if rate is None and d["basis"] == "unaccelerated":
        rate = _anchor_rate(cal, area)
    if rate is not None:
        d["rate_anchor"] = rate
        d["rate_anchor_wet"] = rate * WET_FACTOR
        d["rate_anchor_umday"] = rate / 2710.18 * 86400.0 * 1e6
        d["rate_anchor_src"] = ("the unaccelerated run of this leg"
                                if cal_u else "this run")

    # --- accelerated against unaccelerated, landing by landing --------------
    if hist_a and hist_u and len(hist_u) > 2:
        gh_u = [(h["growth"], h) for h in hist_u]
        t_ref_end = hist_u[-1]["growth"]
        worst, worst_t, n = 0.0, None, 0
        for h in hist:
            if h["src"] != "accel" or h["growth"] > t_ref_end:
                continue
            ru = _interp_key(gh_u, h["growth"], "Rf2")
            if ru and ru > 0:
                rel = abs(h["Rf2"] - ru) / ru
                n += 1
                if rel > worst:
                    worst, worst_t = rel, h["growth"]
        if n:
            d["xcheck_n"] = n
            d["xcheck_worst"] = worst * 100.0
            d["xcheck_worst_t"] = worst_t
            d["xcheck_ref_end"] = t_ref_end
            last_cmp = max(h["growth"] for h in hist
                           if h["src"] == "accel" and h["growth"] <= t_ref_end)
            ra = _interp_key([(h["growth"], h) for h in hist],
                             last_cmp, "Rf2")
            ru = _interp_key(gh_u, last_cmp, "Rf2")
            d["xcheck_last_t"] = last_cmp
            d["xcheck_last_accel"] = ra
            d["xcheck_last_unaccel"] = ru
            d["xcheck_last_pct"] = 100.0 * abs(ra - ru) / ru if ru else None

    # --- against the measured curve -----------------------------------------
    m = meas.get((panel, curve))
    if m:
        d["meas"] = m
        d["slope_meas_s"] = m["slope_s"]
        # A measured curve that never establishes growth carries no slope worth
        # dividing by: its fitted line is inside the digitising noise and its
        # end value is negative.  No ratio is quoted for it, and both values are
        # reported beside each other instead.
        d["meas_grows"] = m["grows"]
        d["slope_ratio"] = (d["slope2"] / m["slope_s"]) \
            if (m["grows"] and m["slope_s"] and d["slope2"] is not None) \
            else None
        # A curve that stays at the digitising floor still carries a number,
        # and the ratio against it is a bound rather than a measurement: the
        # true measured slope is somewhere between zero and the fitted one, so
        # the ratio quoted here is the smallest the ratio can be.
        if d["slope_ratio"] is None and m["slope_s"] and d["slope2"] is not None:
            d["slope_ratio_floor"] = d["slope2"] / m["slope_s"]
            span_s = (m["fit_hi"] - m["fit_lo"]) * 60.0
            d["meas_slope_floor"] = DIGITISE_SIGMA / span_s
            d["meas_rise_fitted"] = m["slope_s"] * span_s
        d["R_end_meas"] = m["R_end"]
        d["t_end_meas_min"] = m["t_end"]
        d["t_ind_min"] = m["t_ind"]
        if m["t_ind"] is not None:
            gmatch = (m["t_end"] - m["t_ind"]) * 60.0
        else:
            # No readable induction end, so the comparison is made at the same
            # number of minutes on the clock and the row says so.
            gmatch = m["t_end"] * 60.0
            d["match_unshifted"] = True
        d["growth_match_s"] = gmatch
        gh = [(h["growth"], h) for h in hist]
        if gmatch <= last["growth"]:
            d["Rf_match_2"] = _interp_key(gh, gmatch, "Rf2")
        else:
            d["Rf_match_2"] = (d["slope2"] * gmatch + d["icept2"]
                               if d["slope2"] is not None else None)
            d["Rf_match_extrapolated"] = True
        if d.get("Rf_match_2") is not None and m["R_end"] and m["grows"]:
            d["R_end_ratio"] = d["Rf_match_2"] / m["R_end"]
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
    out = os.path.join(HERE, "histories")
    os.makedirs(out, exist_ok=True)
    p = os.path.join(out, d["case"] + "_rf_history.csv")
    with open(p, "w") as f:
        f.write("# %s: U = %.2f m/s, q = %.0f W/m2, %s history, run on the "
                "%s\n" % (d["case"], d["velocity"], d["q"], d["basis"],
                          d["machine"]))
        f.write("# growth_s is measured from the end of the 5 s development "
                "phase; R_f = (T_w(t) - T_w(t0)) / q with t0 the clean wall\n")
        f.write("# source is fo for a function-object sample of the settle "
                "and accel for a macro-step landing\n")
        f.write("time_s,growth_s,growth_min,source,T_fluid_K,T_solid_K,"
                "Rf_fluid_side,Rf_solid_side,Rf_thickness,delta_wet_m,"
                "delta_max_m,dtFoul_s,flow_time_s\n")
        for h in d["hist"]:
            def g(k, fmt="%.9g"):
                v = h.get(k)
                return (fmt % v) if v is not None else ""
            f.write("%.6g,%.6g,%.6g,%s,%.9g,%s,%.9g,%.9g,%.9g,%.9g,%s,%s,%s\n"
                    % (h["t"], h["growth"], h["growth"] / 60.0, h["src"],
                       h["Tf"], g("Ts"), h["Rf1"], h["Rf2"], h["Rf3"],
                       h["delta"], g("dmax"), g("dtFoul"), g("flowTime")))
    return p


def report(d):
    print("=" * 78)
    print("%s  -  panel %s, %s, U = %.2f m/s, run on the %s  -  %s"
          % (d["case"], d["panel"], d["curve"], d["velocity"], d["machine"],
             d["status"]))
    if d["status"] != "ok":
        return
    print("  basis                   %s%s" % (d["basis"],
          ("  (%d macro-step landings, %.0f s of flow clock)"
           % (d["n_landings"], d["flow_clock"]))
          if d.get("n_landings") else ""))
    print("  heat flux, from the case's own dictionary  %.1f W/m2" % d["q"])
    print("  plate area              %.6e m2" % d["area"])
    print("  t0 (end of development) %.1f s;  growth to %.1f s (%.1f min)"
          % (d["t0"], d["growth_end"], d["growth_end"] / 60.0))
    h = d["hist"][-1]
    print("  at the end of the history:")
    print("    wet layer, plate mean %.4e m" % h["delta"])
    print("    T solid side          %.4f K  (rise %.4f K)"
          % (h["Ts"], h["Ts"] - d["Ts0"]))
    print("    T fluid side          %.4f K  (rise %.4f K)"
          % (h["Tf"], h["Tf"] - d["Tf0"]))
    print("    R_f, solid side       %.4e m2K/W" % h["Rf2"])
    print("    R_f, fluid side       %.4e m2K/W" % h["Rf1"])
    print("    R_f, thickness route  %.4e m2K/W" % h["Rf3"])
    print("  our slope over %.0f to %.0f s of growth:"
          % (d["fit_lo_s"], d["fit_hi_s"]))
    for tag, key in (("solid side ", "slope2"), ("fluid side ", "slope1"),
                     ("thickness  ", "slope3")):
        if d.get(key) is not None:
            print("    %s          %.4e m2K/(W s)" % (tag, d[key]))
    if "meas" in d:
        m = d["meas"]
        print("  the measured curve, Paakkonen 2012 Fig. 8%s, %s:"
              % (d["panel"], d["curve"]))
        print("    fitted over %.1f to %.1f min of its own axis"
              % (m["fit_lo"], m["fit_hi"]))
        print("    slope                 %.4e m2K/(W s)" % m["slope_s"])
        print("    induction end         %s"
              % ("%.1f min" % m["t_ind"] if m["t_ind"] is not None
                 else "not readable, the curve does not establish growth"))
        print("    R_f at %.1f min       %.4e m2K/W (mean of the last ten "
              "points)" % (m["t_end"], m["R_end"]))
        if d.get("slope_ratio") is not None:
            print("    SLOPE RATIO ours/measured        %.4f" % d["slope_ratio"])
        elif not m["grows"]:
            print("    the measured curve stays at the digitising floor: its "
                  "fitted line rises %.3e m2K/W over the %.0f min it is fitted "
                  "on, against a digitising uncertainty of %.1e m2K/W"
                  % (d["meas_rise_fitted"], m["fit_hi"] - m["fit_lo"],
                     DIGITISE_SIGMA))
            print("    the smallest slope this figure can carry over that span "
                  "is %.3e m2K/(W s)" % d["meas_slope_floor"])
            print("    SLOPE RATIO ours/measured, a LOWER BOUND    %.4f"
                  % d["slope_ratio_floor"])
        if d.get("R_end_ratio") is not None:
            print("    our R_f at matched growth %.1f min  %.4e m2K/W%s"
                  % (d["growth_match_s"] / 60.0, d["Rf_match_2"],
                     "  (extrapolated on our own fitted line)"
                     if d.get("Rf_match_extrapolated") else ""))
            print("    END-VALUE RATIO ours/measured    %.4f" % d["R_end_ratio"])
    if d.get("xcheck_n"):
        print("  accelerated against unaccelerated, landing by landing:")
        print("    %d landings inside the unaccelerated history, which reaches "
              "%.0f s of growth" % (d["xcheck_n"], d["xcheck_ref_end"]))
        print("    worst %.3f %% at %.0f s of growth"
              % (d["xcheck_worst"], d["xcheck_worst_t"]))
        print("    at the last compared landing, %.0f s: %.6e against %.6e "
              "m2K/W, %.3f %%" % (d["xcheck_last_t"], d["xcheck_last_accel"],
                                  d["xcheck_last_unaccel"],
                                  d["xcheck_last_pct"]))
    print("  checks:")
    print("    (route 2 - route 1) against route 3   worst %.4f %% at %s s"
          % (d["route_check"], d["route_check_t"]))
    if d["Q_sides_t"] is not None:
        print("    interface sides, |Qf| against |Qs|    worst %.4f %% at %s s"
              % (d["Q_sides"], d["Q_sides_t"]))
        print("    |Qf| against the imposed %.4f W       worst %.4f %% at %s s"
              % (d["Q_imposed"], d["Q_heater"], d["Q_heater_t"]))
    if "rate_anchor" in d:
        print("  mass rate, 605 to 1205 s, from %s:" % d["rate_anchor_src"])
        print("    CaCO3 basis           %.6e kg/(m2 s)  (%.4f um/day dense)"
              % (d["rate_anchor"], d["rate_anchor_umday"]))
    if d.get("conservation"):
        print("  conservation over the run:")
        for k, v in sorted(d["conservation"].items()):
            print("    %-8s %+.5f %%" % (k, v))


def write_results(rows):
    p = os.path.join(HERE, "results.csv")
    with open(p, "w") as f:
        f.write("# pm_rfwang: one row per curve.  Slopes on the solid side of "
                "the interface, the route the test section's thermocouple sits on.\n")
        f.write("# Our slope is fitted over 600 s of growth to the end of the "
                "history; the measured slope over the upper half of its own "
                "digitised time span.\n")
        f.write("# Matched growth is the measured curve's own minutes of "
                "growth, its end time less its induction end.\n")
        f.write("case,panel,curve,machine,basis,U_m_s,q_W_m2,growth_end_s,"
                "landings,flow_clock_s,delta_wet_end_m,Rf_end_ours,"
                "slope_ours_m2K_W_s,slope_meas_m2K_W_s,slope_ratio,"
                "t_induction_min,t_end_meas_min,growth_match_min,"
                "Rf_match_ours,Rf_end_meas,end_ratio,route_check_pct,"
                "xcheck_landings,xcheck_worst_pct,cons_worst_pct\n")
        for d in rows:
            if d["status"] != "ok":
                f.write("%s,%s,%s,%s,,%.2f%s\n"
                        % (d["case"], d.get("panel", ""), d.get("curve", ""),
                           d.get("machine", ""), d.get("velocity", 0.0),
                           "," * 19))
                continue
            cw = max((abs(v) for v in d.get("conservation", {}).values()),
                     default=float("nan"))

            def g(k, fmt="%.6e"):
                v = d.get(k)
                return (fmt % v) if v is not None else ""
            f.write("%s,%s,%s,%s,%s,%.2f,%.0f,%.1f,%s,%s,%s,%s,%s,%s,%s,%s,"
                    "%s,%s,%s,%s,%s,%.4f,%s,%s,%.5f\n"
                    % (d["case"], d["panel"], d["curve"], d["machine"],
                       d["basis"], d["velocity"], d["q"], d["growth_end"],
                       g("n_landings", "%d"), g("flow_clock", "%.0f"),
                       g("delta_end"), g("Rf_end_2"), g("slope2"),
                       g("slope_meas_s"),
                       ("%.4f" % d["slope_ratio"])
                       if d.get("slope_ratio") is not None
                       else (">%.4f" % d["slope_ratio_floor"]
                             if d.get("slope_ratio_floor") is not None
                             else ""),
                       g("t_ind_min", "%.1f"), g("t_end_meas_min", "%.1f"),
                       ("%.1f" % (d["growth_match_s"] / 60.0)
                        if d.get("growth_match_s") is not None else ""),
                       g("Rf_match_2"), g("R_end_meas"),
                       g("R_end_ratio", "%.4f"), d["route_check"],
                       g("xcheck_n", "%d"), g("xcheck_worst", "%.3f"), cw))
    return p


def main():
    meas = read_fig8()
    if not meas:
        print("WARNING: the digitised Fig. 8 file was not found at", FIG8)
    want = set(sys.argv[1:])
    rows = []
    for (leg, panel, curve, vel, machine, has_un) in RUNS:
        if want and leg not in want:
            continue
        d = collect(leg, panel, curve, vel, machine, has_un, meas)
        report(d)
        if d["status"] == "ok":
            print("  wrote", write_csv(d))
        rows.append(d)
    if rows:
        print("=" * 78)
        print("wrote", write_results(rows))
        print()
        print("%-16s %-5s %-13s %-14s %11s %11s %7s %7s"
              % ("case", "panel", "curve", "basis", "slope ours",
                 "slope meas", "ratio", "end r."))
        for d in rows:
            if d["status"] != "ok" or d.get("slope2") is None:
                print("%-16s %-5s %-13s   %s"
                      % (d["case"], d.get("panel", ""), d.get("curve", ""),
                         d.get("status", "-")))
                continue
            print("%-16s %-5s %-13s %-14s %11.4e %11.4e %7s %7s"
                  % (d["case"], d["panel"], d["curve"], d["basis"],
                     d["slope2"], d.get("slope_meas_s", float("nan")),
                     ("%.4f" % d["slope_ratio"]) if d.get("slope_ratio")
                     is not None else "-",
                     ("%.4f" % d["R_end_ratio"]) if d.get("R_end_ratio")
                     is not None else "-"))


if __name__ == "__main__":
    main()
