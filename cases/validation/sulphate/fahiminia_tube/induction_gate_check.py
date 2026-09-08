#!/usr/bin/env python3
"""F-18: does the solver's induction-gate law carry Fahiminia's front?

    python3 induction_gate_check.py

The gate the solver already implements is

    log10 t_ind = A + B / ( T^3 (ln Omega)^2 )

which is classical nucleation's form.  This asks whether that form, with its
two constants fitted to TWO of Fahiminia's forty measured delay times, predicts
the other thirty-eight.  No solver run is involved: the gate is a per-face
clock in the local temperature and saturation, and both are known at every
station of every run from the measured clean wall temperature and the 0-D
saturation of that run's water.

The two constants are fitted to the OUTLET station of the fastest and the
slowest run, that is to the concentration span and the absolute level, and
nothing else.  The axial shape at every station and the three intermediate
concentrations are then predictions.

Writes results/induction_gate.csv and prints the table.
"""
import csv
import math
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "results")
SI = os.path.join(HERE, "verification", "si_gypsum")

CONC = {3128: "3.128", 3291: "3.291", 3400: "3.400", 3600: "3.600"}


def omega_curve(tag):
    """Omega(T) for one concentration, from the verification's own 0-D
    calculation on pitzer.dat at the loop pressure."""
    p = os.path.join(SI, f"si_gypsum_pitzer_{tag}.csv")
    rows = list(csv.DictReader(ln for ln in open(p) if not ln.startswith("#")))
    T = np.array([float(r["T_C"]) for r in rows])
    O = np.array([float(r["Omega_gyp"]) for r in rows])
    return T, O


def measured():
    p = os.path.join(HERE, "data", "fahiminia2007_table2_delay_times.csv")
    rows = list(csv.DictReader(ln for ln in open(p) if not ln.startswith("#")))
    out = {}
    for r in rows:
        c = int(float(r["Cb_ppm"]))
        out.setdefault(c, []).append(
            (r["station"], float(r["x_mm"]), float(r["T_wc_C"]),
             float(r["tau_D_h"])))
    for c in out:
        out[c].sort(key=lambda t: t[1])
    return out


def main():
    os.makedirs(OUT, exist_ok=True)
    meas = measured()
    curves = {c: omega_curve(t) for c, t in CONC.items()}

    def omega(c, T_C):
        T, O = curves[c]
        return float(np.interp(T_C, T, O))

    # --- the two-point fit, on the outlet station only -------------------
    lo, hi = 3128, 3600
    pts = []
    for c in (lo, hi):
        st, x, Twc, tau = meas[c][-1]           # T10
        T = Twc + 273.15
        pts.append((1.0/(T**3*math.log(omega(c, Twc))**2), math.log10(tau*3600)))
    (u1, y1), (u2, y2) = pts
    B = (y1 - y2)/(u1 - u2)
    A = y1 - B*u1

    print()
    print("=== the induction-gate law against Fahiminia's forty delay times ===")
    print(f"  fitted on two points only, the outlet station of the {lo} ppm "
          f"and {hi} ppm runs:")
    print(f"    A = {A:.6f}      B = {B:.6874e} K^3" if False else
          f"    A = {A:.6f}      B = {B:.6e} K^3")
    print(f"  for comparison the solver's provisional calcite constants are "
          f"A = 1.053188, B = 5.729808e8 K^3")
    print()
    print("   run  station  x(mm)  T_wc(C)  Omega   t_ind(h)  measured(h)  "
          "ratio")
    rows = []
    ratios = []
    for c in sorted(meas):
        for st, x, Twc, tau in meas[c]:
            om = omega(c, Twc)
            T = Twc + 273.15
            t = 10.0**(A + B/(T**3*math.log(om)**2))/3600.0
            fitted = (st == "T10" and c in (lo, hi))
            if not fitted:
                ratios.append(t/tau)
            print(f"  {c:5d}  {st:>5s}  {x:5.0f}  {Twc:6.1f}  {om:6.4f}  "
                  f"{t:8.3f}  {tau:10.2f}  {t/tau:6.3f}"
                  + ("   <- fitted" if fitted else ""))
            rows.append(dict(Cb_ppm=c, station=st, x_mm=x, Twc_C=Twc,
                             Omega=round(om, 6), t_ind_h=round(t, 6),
                             tau_measured_h=tau, ratio=round(t/tau, 6),
                             fitted=int(fitted)))
    ratios = np.array(ratios)
    within2 = int(np.sum((ratios > 0.5) & (ratios < 2.0)))
    print()
    print(f"  of the {ratios.size} predicted points, {within2} are within a "
          f"factor of 2 and {int(np.sum((ratios > 0.667) & (ratios < 1.5)))} "
          f"within a factor of 1.5")
    print(f"  geometric mean ratio {math.exp(np.mean(np.log(ratios))):.3f}, "
          f"spread {math.exp(np.std(np.log(ratios))):.3f}")
    for c in sorted(meas):
        tm = [r for r in rows if r["Cb_ppm"] == c]
        print(f"  run {c}: span t(T1)/t(T10) modelled "
              f"{tm[0]['t_ind_h']/tm[-1]['t_ind_h']:.2f}, measured "
              f"{tm[0]['tau_measured_h']/tm[-1]['tau_measured_h']:.2f}")
    with open(os.path.join(OUT, "induction_gate.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print()
    print("wrote results/induction_gate.csv")


if __name__ == "__main__":
    main()
