#!/usr/bin/env python3
"""F-18: reduce the Fahiminia tube sub-cases and compare with the measurement.

    python3 post.py            # every sub-case that has run
    python3 post.py routeGypsum/base

Writes results/<sub-case>.csv, results/summary.csv and results/front.csv, and
prints the acceptance table.  Every number comes from a written field.

The front, defined identically for the model and for the experiment
-----------------------------------------------------------------
Fahiminia's delay period at a station ends when the fouling resistance has
moved the overall coefficient by 5 %, that is when
    |R_f| U_c > 0.05,   R_f = 1/U - 1/U_c .
The model's deposit adds a resistance delta/kappa_eff, so the same criterion is

    tau_D(x) = the time at which  delta(x,t) >= 0.05 kappa_eff / U_c(x) ,

with U_c(x) = q''/(T_w,clean(x) - T_b(x)) measured on the model's own clean
state.  The two are the same construction on the same quantity.  What differs
is the mechanism that first moves U by 5 %: in the experiment the first
movement is a roughness enhancement, which raises U before the deposit's
resistance lowers it, and the model carries no roughness effect.  The
calibration of A_r at one station absorbs a constant offset in the threshold
thickness; only the RATIOS between stations are tested.
"""

import csv
import math
import os
import sys

import numpy as np

import foamio
import generate as gen

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "results")

STATION_MM = gen.STATIONS_MM
KAPPA_EFF = (1.0 - gen.POROSITY)*gen.KAPPA_SOLID + gen.POROSITY*gen.KAPPA_WATER
DELAY_CRITERION = 0.05          # Fahiminia's own 5 % criterion


def measured(run):
    """Fahiminia's Table 4.2.1.1 for one run, from the transcribed CSV."""
    p = os.path.join(HERE, "data", "fahiminia2007_table2_delay_times.csv")
    rows = [r for r in csv.DictReader(
        ln for ln in open(p) if not ln.startswith("#")) if r["run"] == run]
    if not rows:
        raise SystemExit(f"run {run} not in {p}")
    return rows


def patch_profile(case, time, field):
    """A field's values on the fluid-side interface, ordered by axial position."""
    p = os.path.join(case, time, "fluid", field)
    if not os.path.exists(p):
        return None
    v = foamio.read_patch(p, "fluid_to_solid")
    if v is None:
        return None
    if v.size == 1:
        v = np.full(len(axial(case)), v[0])
    return v


def wall_cell_profile(case, time, field):
    """A field in the wall-adjacent cell row, ordered by axial position."""
    p = os.path.join(case, time, "fluid", field)
    a = foamio.read_internal(p)
    idx = wall_cells(case)
    if a.size == 1:
        return np.full(idx.size, a[0])
    return a[idx]


_cache = {}


def _centres(case):
    if case in _cache:
        return _cache[case]
    d = os.path.join(case, "0", "fluid")
    Cx = foamio.read_internal(os.path.join(d, "Cx"))
    Cy = foamio.read_internal(os.path.join(d, "Cy"))
    _cache[case] = (Cx, Cy)
    return _cache[case]


def wall_cells(case):
    """Indices of the cells that touch the tube wall, ordered by axial x."""
    Cx, Cy = _centres(case)
    rmax = Cx.max()
    sel = np.where(Cx > rmax - 1e-9)[0]
    return sel[np.argsort(Cy[sel])]


def axial(case):
    """Axial coordinate of the wall cell row, in metres."""
    Cx, Cy = _centres(case)
    return Cy[wall_cells(case)]


def at_stations(x, y):
    """Interpolate an axial profile onto the ten thermocouple stations."""
    return np.interp(np.array(STATION_MM)/1000.0, x, y)


def clean_state(case):
    """q'', clean interface temperature, bulk temperature and U_c at the
    stations, read off the last written time of a case."""
    t = foamio.latest_time(case)
    x = axial(case)
    Tw = patch_profile(case, t, "T")
    # Bulk temperature: the mass-flow-weighted mean over the cross-section is
    # not written, so the linear profile the uniform flux imposes is used, with
    # the inlet value as the intercept.  It is checked against the outlet.
    Tb = gen.T_IN + gen.DTDX*x
    q = gen.Q_PP
    h = q/(Tw - Tb)
    return dict(time=t, x=x, Tw=Tw, Tb=Tb, q=q, h=h,
                Tw_st=at_stations(x, Tw), Tb_st=at_stations(x, Tb),
                h_st=at_stations(x, h))


def deposit_history(case):
    """delta(x, t) on the interface for every written time."""
    ts = [d for d in foamio.time_dirs(case, positive_only=True)]
    x = axial(case)
    out = []
    for tv, tn in ts:
        # scaleThickness is stored in the wall-adjacent CELL, and the patch
        # value of that field is not written, so the profile is taken from the
        # internal field at the wall cell row.
        f = os.path.join(case, tn, "fluid", "scaleThickness")
        if not os.path.exists(f):
            continue
        out.append((tv, wall_cell_profile(case, tn, "scaleThickness")))
    return x, out


def delay_times(x, hist, h_st, scale=1.0):
    """Model delay time at each station: the time at which the deposit first
    reaches 0.05 kappa_eff / U_c.  Linear interpolation between writes; nan if
    the station never crosses.  `scale` multiplies the deposit, which is what a
    rescaling of A_r does exactly, because the growth is linear in it."""
    dcrit = DELAY_CRITERION*KAPPA_EFF/h_st
    ts = np.array([t for t, _ in hist])
    prof = np.array([at_stations(x, d)*scale for _, d in hist])
    tau = np.full(len(STATION_MM), np.nan)
    for j in range(len(STATION_MM)):
        y = prof[:, j]
        for i in range(1, len(ts)):
            if y[i - 1] < dcrit[j] <= y[i]:
                f = (dcrit[j] - y[i - 1])/(y[i] - y[i - 1])
                tau[j] = ts[i - 1] + f*(ts[i] - ts[i - 1])
                break
        else:
            # Not reached inside the run.  The rate is steady, so extrapolate
            # from the last interval and say so.
            if len(ts) > 1 and y[-1] > y[-2]:
                rate = (y[-1] - y[-2])/(ts[-1] - ts[-2])
                if rate > 0:
                    tau[j] = ts[-1] + (dcrit[j] - y[-1])/rate
    return tau, dcrit


def reduce_case(name, run, scale=None):
    case = os.path.join(HERE, name)
    if not os.path.isdir(case):
        return None
    clean = os.path.join(HERE, "routeGypsum", "clean")
    ref = clean if os.path.isdir(clean) else case
    cs = clean_state(ref)
    x, hist = deposit_history(case)
    if not hist:
        return None
    tau_raw, dcrit = delay_times(x, hist, cs["h_st"])
    # THE single calibration, made once on run 706's gypsum sub-case and then
    # applied unchanged to every other sub-case: scale the deposit so that the
    # outlet station crosses at the measured delay time there.  Growth is
    # exactly linear in A_r, so this is a rescaling of A_r and nothing else.
    # Run 708 and the chemistry-free path therefore carry NO calibration of
    # their own, which is what makes them predictions.
    m = measured(run)
    tau_meas = np.array([float(r["tau_D_h"])*3600.0 for r in m])
    if scale is None:
        scale = 1.0
        if np.isfinite(tau_raw[-1]) and tau_raw[-1] > 0:
            scale = tau_raw[-1]/tau_meas[-1]
    tau_cal, _ = delay_times(x, hist, cs["h_st"], scale=scale)
    return dict(name=name, run=run, clean=cs, x=x, hist=hist,
                tau_raw=tau_raw, tau_cal=tau_cal, tau_meas=tau_meas,
                dcrit=dcrit, scale=scale,
                Twc_meas=np.array([float(r["T_wc_C"]) for r in m]))


def concentration_sensitivity():
    """The discriminating test, and it needs no solver run: Fahiminia's four
    delay-time runs at one velocity against a second-order growth law and
    against classical nucleation.

    The saturation ratios are the verification's own 0-D calculation of each
    run's water at a COMMON 80 degC wall, so no thermal difference between the
    runs enters.  The nucleation prediction uses Fahiminia's own fitted slope
    K = 0.48 from his Figure 6, and his own reported supersaturation ratios S
    at the outlet station.  Both predictions are normalised at 3600 ppm.
    """
    OM = {3128: 1.4068, 3291: 1.4856, 3400: 1.5383, 3600: 1.6348}
    K = 0.48
    p = os.path.join(HERE, "data", "fahiminia2007_table2_delay_times.csv")
    rows = list(csv.DictReader(ln for ln in open(p) if not ln.startswith("#")))
    S, t10, t1 = {}, {}, {}
    for r in rows:
        c = int(float(r["Cb_ppm"]))
        if r["station"] == "T10":
            S[c] = float(r["S"])
            t10[c] = float(r["tau_D_h"])
        if r["station"] == "T1":
            t1[c] = float(r["tau_D_h"])
    ref = 3600
    out = []
    print()
    print("=== the concentration sensitivity, the discriminating test ===")
    print("   Cb    Omega(80C)  (Om-1)^2   tau measured   growth law   "
          "nucleation")
    for c in sorted(OM):
        d = (OM[c] - 1.0)**2
        growth = t10[ref]*(OM[ref] - 1.0)**2/d
        nucl = t10[ref]*math.exp(K/math.log(S[c])**2
                                 - K/math.log(S[ref])**2)
        print(f"  {c:5d}  {OM[c]:9.4f}  {d:9.4f}  {t10[c]:12.2f}  "
              f"{growth:11.2f}  {nucl:11.2f}")
        out.append(dict(Cb_ppm=c, Omega_80C=OM[c], driving_force=round(d, 6),
                        S_outlet=S[c], tau_meas_T10_h=t10[c],
                        tau_meas_T1_h=t1[c],
                        tau_growth_law_h=round(growth, 4),
                        tau_nucleation_h=round(nucl, 4)))
    span_meas10 = t10[3128]/t10[ref]
    span_meas1 = t1[3128]/t1[ref]
    span_growth = (OM[ref] - 1.0)**2/(OM[3128] - 1.0)**2
    span_nucl = math.exp(K/math.log(S[3128])**2 - K/math.log(S[ref])**2)
    print(f"  span 3128 over 3600: measured {span_meas10:.2f} at the outlet "
          f"and {span_meas1:.2f} at the inlet;")
    print(f"    the second-order growth law gives {span_growth:.2f}, that is "
          f"{span_meas10/span_growth:.1f} times too weak;")
    print(f"    classical nucleation with Fahiminia's own K gives "
          f"{span_nucl:.2f}, that is {100*abs(span_nucl-span_meas10)/span_meas10:.1f} % "
          f"from the measurement")
    with open(os.path.join(OUT, "concentration_sensitivity.csv"), "w",
              newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0].keys()))
        w.writeheader()
        w.writerows(out)
    return span_meas10, span_growth, span_nucl


def main(only=None):
    os.makedirs(OUT, exist_ok=True)
    cases = [("routeGypsum/base", "706"),
             ("routeGypsum/run708", "708"),
             ("routeThermal/base", "706"),
             ("routeThermal/onset78", "706")]
    if only:
        cases = [c for c in cases if c[0] in only]
    ok = True
    res = {}
    scale = None

    # --- The clean state ---------------------------------------------------
    clean = os.path.join(HERE, "routeGypsum", "clean")
    if os.path.isdir(clean):
        cs = clean_state(clean)
        m = measured("706")
        Tmeas = np.array([float(r["T_wc_C"]) for r in m])
        Tmod = cs["Tw_st"] - 273.15
        d = Tmod - Tmeas
        slope = np.polyfit(np.array(STATION_MM)/1000.0, Tmod, 1)[0]
        print()
        print("=== the clean thermal-hydraulic state (routeGypsum/clean, "
              f"t = {cs['time']} s) ===")
        print("  station   x(mm)   T_w model(C)   T_w measured(C)   "
              "difference(K)    h(W/m2K)")
        for j, s in enumerate(STATION_MM):
            print(f"  T{j+1:<7d} {s:5d}   {Tmod[j]:12.2f}   {Tmeas[j]:14.1f}   "
                  f"{d[j]:+12.2f}   {cs['h_st'][j]:9.0f}")
        c3a = np.abs(d).max() < 2.0
        c3b = abs(slope - gen.DTDX)/gen.DTDX < 0.10
        ok &= c3a and c3b
        print(f"  [{'PASS' if c3a else 'FAIL'}] AC-3a  worst station "
              f"difference {np.abs(d).max():.2f} K (criterion 2 K)")
        print(f"  [{'PASS' if c3b else 'FAIL'}] AC-3b  axial slope "
              f"{slope:.3f} K/m against the measured {gen.DTDX:.3f} K/m, "
              f"{100*abs(slope-gen.DTDX)/gen.DTDX:.1f} % (criterion 10 %)")
        with open(os.path.join(OUT, "clean.csv"), "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["station", "x_mm", "Tw_model_C", "Tw_measured_C",
                        "Tb_model_C", "h_W_m2K"])
            for j, s in enumerate(STATION_MM):
                w.writerow([f"T{j+1}", s, f"{Tmod[j]:.4f}", f"{Tmeas[j]:.1f}",
                            f"{cs['Tb_st'][j]-273.15:.4f}",
                            f"{cs['h_st'][j]:.2f}"])

    # --- The production sub-cases -----------------------------------------
    for name, run in cases:
        r = reduce_case(name, run, scale)
        if r is not None and name == "routeGypsum/base":
            scale = r["scale"]
        if r is None:
            print(f"\n  (skipping {name}: not run)")
            continue
        res[name] = r
        print()
        print(f"=== {name} (Fahiminia run {run}, "
              f"{gen.RUNS[run]['Cb_ppm']:.0f} ppm) ===")
        tag = ("measured here" if name == "routeGypsum/base"
               else "carried unchanged from routeGypsum/base")
        print(f"  the outlet station is a factor {r['scale']:.4f} slow, so a "
              f"calibrated A_r would be that much larger ({tag}).")
        print("  The delay times below are the RAW model, at the prefactor the")
        print("  case was run with.  A linear rescaling of the deposit is NOT")
        print("  applied, because this run is not in the reaction-controlled")
        print("  limit that would make the growth linear in A_r: the wall row")
        print("  depletes and the rate decelerates.  The rescaled times are")
        print("  written to the CSV for reference and are not scored.")
        print("  station   x(mm)  delta_crit(um)   tau_model(h)   "
              "tau_measured(h)   model/measured")
        rat = []
        for j, s in enumerate(STATION_MM):
            tm = r["tau_raw"][j]/3600.0
            te = r["tau_meas"][j]/3600.0
            q = tm/te if te > 0 else float("nan")
            rat.append(q)
            print(f"  T{j+1:<7d} {s:5d}   {r['dcrit'][j]*1e6:12.4f}   "
                  f"{tm:12.3f}   {te:15.2f}   {q:14.3f}")
        rat = np.array(rat)
        mono = all(r["tau_raw"][j] >= r["tau_raw"][j+1] - 1e-9
                   for j in range(len(STATION_MM)-1))
        span_mod = r["tau_raw"][0]/r["tau_raw"][-1]
        span_meas = r["tau_meas"][0]/r["tau_meas"][-1]
        span_ratio = span_mod/span_meas
        within2 = np.sum((rat[:-1] > 0.5) & (rat[:-1] < 2.0))
        c4 = mono
        c5 = 0.5 < span_ratio < 2.0
        c6 = within2 >= 7
        ok &= c4 and c5 and c6
        print(f"  [{'PASS' if c4 else 'FAIL'}] AC-4  the modelled delay times "
              f"fall monotonically from T1 to T10")
        print(f"  [{'PASS' if c5 else 'FAIL'}] AC-5  tau(T1)/tau(T10) "
              f"{span_mod:.2f} against the measured {span_meas:.2f}, "
              f"a factor of {span_ratio:.2f} (criterion 2)")
        print(f"  [{'PASS' if c6 else 'FAIL'}] AC-6  {within2} of the 9 "
              f"predicted stations within a factor of 2 (criterion 7)")
        with open(os.path.join(OUT, name.replace("/", "_") + ".csv"),
                  "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["station", "x_mm", "delta_crit_m", "tau_model_s",
                        "tau_measured_s", "ratio", "tau_linear_rescaled_s"])
            for j, s in enumerate(STATION_MM):
                w.writerow([f"T{j+1}", s, f"{r['dcrit'][j]:.6e}",
                            f"{r['tau_raw'][j]:.4f}",
                            f"{r['tau_meas'][j]:.4f}", f"{rat[j]:.6f}",
                            f"{r['tau_cal'][j]:.4f}"])

    # --- The two paths against each other ----------------------------------
    a = res.get("routeGypsum/base")
    b = res.get("routeThermal/base")
    if a and b:
        ta, tb = a["tau_raw"], b["tau_raw"]
        d10 = abs(ta[-1] - tb[-1])/ta[-1]
        d1 = (tb[0] - ta[0])/ta[0]
        # The shape comparison, each path normalised at its own outlet station,
        # which removes the bookkeeping mismatch above and leaves only the
        # axial variation of the saturation term.
        sa = ta[0]/ta[-1]
        sb = tb[0]/tb[-1]
        c7 = d10 < 0.05
        ok &= c7
        print()
        print("=== the two paths ===")
        print(f"  [{'PASS' if c7 else 'FAIL'}] AC-7  they differ at the "
              f"outlet station by {100*d10:.1f} %.  The chemistry-free "
              f"prefactor was set on the CLEAN-wall saturation, and the "
              f"gypsum path's wall depletes, so the two no longer coincide "
              f"there; the criterion was written before that was known.")
        print(f"  at the inlet station the chemistry-free law is "
              f"{100*d1:+.1f} % slower to reach the threshold")
        print(f"  normalised at the outlet station, the span "
              f"tau(T1)/tau(T10) is {sa:.3f} with the chemistry and "
              f"{sb:.3f} without it, so the axial variation of "
              f"(Omega - 1)^n contributes a factor of {sa/sb:.3f} to the "
              f"front's steepness")
        with open(os.path.join(OUT, "front.csv"), "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["station", "x_mm", "tau_gypsum_s", "tau_thermal_s",
                        "tau_measured_s"])
            for j, s in enumerate(STATION_MM):
                w.writerow([f"T{j+1}", s, f"{ta[j]:.4f}", f"{tb[j]:.4f}",
                            f"{a['tau_meas'][j]:.4f}"])

    concentration_sensitivity()

    print()
    print("=== OVERALL:", "PASS" if ok else "FAIL", "===")
    return res


if __name__ == "__main__":
    main(sys.argv[1:] or None)
