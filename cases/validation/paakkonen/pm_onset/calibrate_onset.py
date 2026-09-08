#!/usr/bin/env python3
"""
Calibrate the onset gate's constants and the wall-shear term's exponent on
Paakkonen's measured induction times.

Track M3 of the Paakkonen match programme (ADR-094).  Specification:
the onset-shear specification, section 8.

THE MODEL, which is linear in all three unknowns:

    y = A + B x + p s,
      y = log10(t_ind / s)
      x = 1 / (T_s^3 (ln Omega)^2)          [1/(K^3)]
      s = log10(tau_w / tau_ref)

so no starting guess and no iteration enter anywhere.

THE INDUCTION TIMES come from
writing/figures/data/paakkonen_induction_times.csv, the corrected extraction of
5 September 2026, which reports two readings of every curve: method (i), the
first time after which the resistance stays above 5e-6 m2K/W for the rest of
the record, and method (ii), the t-intercept of a line fitted through the
growth window.  Method (i) is what the model's own clock means, so it is the
one fitted; method (ii) is reported beside it as a sensitivity.

THE CONDITIONS come from the solver, on the declared calibration, clean plate,
605 to 1205 s window, plate-mean wall temperature and plate-mean wall-cell
saturation ratio, with the leg named against every row.  Where no leg exists at
a condition the wall temperature is scaled on the wall-to-bulk difference,
which the solver's own legs confirm is linear in flux to four digits, and the
saturation ratio is interpolated linearly in flux; those rows say so.

WHAT IS FITTED AND WHAT IS HELD OUT.  The fit set is one figure's velocity
series plus the worked example, all from Paakkonen 2012.  Everything else is
predicted and never fitted: the flux pair at 0.27 m/s from 2012 Fig. 8(b), the
0.40 m/s bound from Fig. 8(a), the whole 2016 Fig. 7 velocity series and the
whole 2016 Fig. 8 calcium series.

    python3 calibrate_onset.py
"""

import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
# The digitised induction table lives in the writing repository; PHD_REPO
# names it, and without that variable the script looks beside itself.
REPO = os.environ.get("PHD_REPO", HERE)
TABLE = os.path.join(REPO, "writing", "figures", "data",
                     "paakkonen_induction_times.csv")

TAU_REF = 0.17416      # Pa, the declared reference, shared with the M4 factor
T_BULK = 303.0         # K, the test section's inlet temperature

# (velocity, flux, calcium) -> (T_s [K], Omega_w, tau_w [Pa], source)
# Calcium is the test section's standard 3.40 mmol/L unless a row says otherwise.
CONDITIONS = {
    (0.20, 59.2, 3.40): (344.541313, 16.59602059, 0.17415938,
                         "pm_matrix/q592_d54"),
    (0.20, 59.0, 3.40): (344.400, 16.603, 0.17415938,
                         "interpolated in flux, pm_ceiling/base_v020 and "
                         "pm_matrix/q592_d54"),
    (0.20, 55.0, 2.00): (341.59412560, 13.36031010, 0.17415938,
                         "pm_matrix/ca20_d54"),
    (0.20, 55.0, 3.40): (341.59412560, 16.74756121, 0.17415938,
                         "pm_matrix/ca34_d54"),
    (0.20, 55.0, 4.80): (341.59412560, 18.99451309, 0.17415938,
                         "pm_matrix/ca48_d54"),
    (0.27, 59.2, 3.40): (335.5012055, 17.69655382, 0.29050659,
                         "pm_matrix/q592_d54_v027"),
    (0.27, 59.0, 3.40): (335.392, 17.702, 0.29050659,
                         "interpolated in flux, pm_matrix/d54_v027_q576 and "
                         "q592_d54_v027"),
    (0.27, 57.6, 3.40): (334.6227948, 17.73266278, 0.29050659,
                         "pm_matrix/d54_v027_q576"),
    (0.27, 53.0, 3.40): (332.098, 17.835, 0.29050659,
                         "interpolated in flux, pm_matrix/q525_d54_v027 and "
                         "d54_v027_q576"),
    (0.27, 62.0, 3.40): (337.038, 17.632, 0.29050659,
                         "extrapolated in flux, pm_matrix/d54_v027_q576 and "
                         "q592_d54_v027"),
    (0.33, 59.2, 3.40): (330.828, 18.246, 0.40719869,
                         "T scaled on the wall-to-bulk difference from "
                         "pm_anchor/d54_v033; Omega interpolated in flux"),
    (0.33, 59.0, 3.40): (330.734, 18.250, 0.40719869,
                         "T scaled on the wall-to-bulk difference from "
                         "pm_anchor/d54_v033; Omega interpolated in flux"),
    (0.40, 59.2, 3.40): (326.928, 18.682, 0.56440076,
                         "T scaled on the wall-to-bulk difference from "
                         "pm_anchor/d54_v040; Omega interpolated in flux"),
    (0.40, 59.0, 3.40): (326.847, 18.686, 0.56440076,
                         "T scaled on the wall-to-bulk difference from "
                         "pm_anchor/d54_v040; Omega interpolated in flux"),
}

# The fit set: one figure's velocity series plus the worked example, all from
# Paakkonen 2012.  Everything else in the table is predicted and never fitted.
FIT_CURVES = {
    ("2012 Fig. 6", "Measured Rf (worked example)"),
    ("2012 Fig. 8a", "v=0.20 m/s"),
    ("2012 Fig. 8a", "v=0.27 m/s"),
    ("2012 Fig. 8a", "v=0.33 m/s"),
}


def load(method):
    """Rows (figure, curve, key, minutes, role) for one reading method."""
    col = ("t_ind_threshold_min" if method == "threshold"
           else "t_ind_intercept_min")
    rows = []
    with open(TABLE) as fh:
        rdr = csv.DictReader(l for l in fh if not l.startswith("#"))
        for r in rdr:
            fig = r["source_figure_panel"].strip()
            curve = r["curve"].strip()
            u = round(float(r["velocity_m_s"]), 2)
            q = round(float(r["flux_kW_m2"]), 1)
            ca = float(r["calcium_mmol_L"]) if r["calcium_mmol_L"] else 3.40
            key = (u, q, round(ca, 2))
            raw = r[col].strip()
            minutes = float(raw) if raw else None
            if minutes is not None and minutes <= 0:
                # A negative intercept is the line fit reaching zero before the
                # record starts, which is not an induction time.
                minutes = None
            role = "fit" if (fig, curve) in FIT_CURVES else "held out"
            rows.append((fig, curve, key, minutes, role, r["note"].strip()))
    return rows


def basis(key):
    ts, om, tw, src = CONDITIONS[key]
    return (1.0/(ts**3 * math.log(om)**2), math.log10(tw/TAU_REF),
            ts, om, tw, src)


def _solve(a, b):
    n = len(b)
    m = [a[i][:] + [b[i]] for i in range(n)]
    for c in range(n):
        piv = max(range(c, n), key=lambda r: abs(m[r][c]))
        if abs(m[piv][c]) < 1e-300:
            return None
        m[c], m[piv] = m[piv], m[c]
        for r in range(n):
            if r == c:
                continue
            f = m[r][c]/m[c][c]
            for k in range(c, n + 1):
                m[r][k] -= f*m[c][k]
    return tuple(m[i][n]/m[i][i] for i in range(n))


def fit3(rows):
    ata = [[0.0]*3 for _ in range(3)]
    atb = [0.0]*3
    for x, s, y in rows:
        v = [1.0, x, s]
        for i in range(3):
            atb[i] += v[i]*y
            for j in range(3):
                ata[i][j] += v[i]*v[j]
    sol = _solve(ata, atb)
    return None if sol is None else sol


def fit2(rows, p_fixed):
    n = len(rows)
    sx = sum(r[0] for r in rows)
    sxx = sum(r[0]*r[0] for r in rows)
    sy = sum(r[2] - p_fixed*r[1] for r in rows)
    sxy = sum(r[0]*(r[2] - p_fixed*r[1]) for r in rows)
    den = n*sxx - sx*sx
    if abs(den) < 1e-300:
        return None
    B = (n*sxy - sx*sy)/den
    return (sy - B*sx)/n, B, p_fixed


def rms(table, A, B, p):
    """Root mean square residual in log10, over the points with a value."""
    acc = n = 0
    for t in table:
        x, s, y = t[6], t[7], t[8]
        if y is None:
            continue
        acc += (A + B*x + p*s - y)**2
        n += 1
    return math.sqrt(acc/n) if n else None


def run(method, writer):
    rows = load(method)
    table = []
    for fig, curve, key, minutes, role, note in rows:
        if key not in CONDITIONS:
            print("  no solver condition for %s (%s %s), skipped"
                  % (key, fig, curve))
            continue
        x, s, ts, om, tw, src = basis(key)
        y = None if minutes is None else math.log10(minutes*60.0)
        table.append((fig, curve, key, minutes, role, note, x, s, y, ts, om,
                      tw, src))

    fit_rows = [(t[6], t[7], t[8]) for t in table
                if t[4] == "fit" and t[8] is not None]

    print("=== reading method: %s ===" % method)
    print("%-24s %-26s %8s %-9s %9s %8s %8s"
          % ("figure", "condition", "t_ind", "role", "T_s", "Omega", "tau_w"))
    for t in table:
        fig, curve, key, minutes, role = t[0], t[1], t[2], t[3], t[4]
        print("%-24s %-26s %8s %-9s %9.3f %8.3f %8.5f"
              % (fig, "%.2f m/s %.1f kW/m2 Ca %.1f" % key,
                 "-" if minutes is None else "%.1f" % minutes, role,
                 t[9], t[10], t[11]))
    print()

    fits = []
    if len(fit_rows) >= 3:
        s3 = fit3(fit_rows)
        if s3:
            fits.append(("least squares on the fit set, 3 parameters",) + s3)
        s2 = fit2(fit_rows, 1.0)
        if s2:
            fits.append(("least squares on the fit set with p held at 1, "
                         "2 parameters",) + s2)
    # Every point of Paakkonen 2012, which is one test section, one measurement
    # campaign and one digitisation.
    rows2012 = [(t[6], t[7], t[8]) for t in table
                if t[8] is not None and t[0].startswith("2012")]
    if len(rows2012) >= 3:
        sB = fit3(rows2012)
        if sB:
            fits.append(("least squares on every 2012 point, 3 parameters",)
                        + sB)
        sC = fit2(rows2012, 1.0)
        if sC:
            fits.append(("least squares on every 2012 point with p held at 1,"
                         " 2 parameters",) + sC)
    allrows = [(t[6], t[7], t[8]) for t in table if t[8] is not None]
    if len(allrows) >= 3:
        sA = fit3(allrows)
        if sA:
            fits.append(("least squares on every point, 3 parameters",) + sA)

    for name, A, B, p in fits:
        print("%s" % name)
        print("  A = %.6f log10 s,  B = %.6e K^3, %s  p = %.6f,  "
              "RMS residual %.4f in log10 (a factor of %.4g)"
              % (A, B, "  INADMISSIBLE, B < 0" if B < 0 else "", p,
                 rms(table, A, B, p), 10**min(rms(table, A, B, p), 30.0)))
    print()

    for name, A, B, p in fits:
        print("Residuals on %s" % name)
        print("  %-24s %-26s %-9s %9s %9s %8s"
              % ("figure", "condition", "role", "measured", "predicted",
                 "factor"))
        for t in table:
            fig, curve, key, minutes, role = t[0], t[1], t[2], t[3], t[4]
            arg = A + B*t[6] + p*t[7]
            pred = 10.0**min(arg, 30.0)/60.0
            fac = None if not minutes else pred/minutes
            print("  %-24s %-26s %-9s %9s %9.4g %8s"
                  % (fig, "%.2f m/s %.1f kW/m2 Ca %.1f" % key, role,
                     "-" if minutes is None else "%.1f" % minutes, pred,
                     "-" if fac is None else "%.3f" % fac))
            writer.writerow([method, name, fig, curve,
                             "%.2f" % key[0], "%.1f" % key[1], "%.2f" % key[2],
                             role, "" if minutes is None else "%.1f" % minutes,
                             "%.6g" % pred,
                             "" if fac is None else "%.4f" % fac,
                             "%.4f" % t[9], "%.4f" % t[10], "%.6f" % t[11],
                             "%.6f" % A, "%.6e" % B, "%.6f" % p, t[12]])
        print()
    return fits


def main():
    if not os.path.exists(TABLE):
        print("missing %s" % TABLE)
        return 1
    print("Induction times from: %s\n" % os.path.relpath(TABLE, REPO))
    with open(os.path.join(HERE, "calibration.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["method", "fit", "figure", "curve", "velocity_m_s",
                    "flux_kW_m2", "calcium_mmol_L", "role", "measured_min",
                    "predicted_min", "residual_factor", "T_s_K", "Omega_w",
                    "tau_w_Pa", "A", "B", "p", "condition_source"])
        run("threshold", w)
        run("intercept", w)
    return 0


if __name__ == "__main__":
    sys.exit(main())
