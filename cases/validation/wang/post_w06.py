#!/usr/bin/env python3
"""W-06 (Wang et al. 2016) post-processing.

Extracts the plate-averaged CaCO3 deposition mass flux on the acceptance
window declared in ACCEPTANCE.md, compares it with Wang's Figure 9, and
writes the two-series figure.

Run from cases/validation/wang/ after the five Allrun scripts finish:

    python3 post_w06.py                 # table only
    python3 post_w06.py --plot          # table and w06_growth_rate.{png,pdf}

Method.  Both sides of the comparison are a deposited-mass increment divided
by an elapsed time and a wetted wall area:

    areal deposit [kg/m2] = volIntegrate(calciteMoles) * M_CaCO3 / A_wall
    phi_d [kg/(m2 s)]     = d(areal)/dt, least squares over the window

volIntegrate(calciteMoles) is a domain-wide total, so this is a SPATIAL
average over the whole 1 m tube, which is the basis Wang's Eq. 7 uses.  The
solver log's per-face `scaleThickness` range is a local peak and is not
comparable.

The window is production-phase 1200 to 3600 s, i.e. t = 1210 to 3610 s, fixed
in ACCEPTANCE.md Sec 2 before the runs and not moved afterwards.
"""

import glob
import os
import sys

M_CACO3 = 0.1000869          # kg/mol
G_PER_M2_H = 1e-3 / 3600.0   # g/(m2 h) -> kg/(m2 s)

WINDOW = (1210.0, 3610.0)    # s, absolute; ACCEPTANCE.md Sec 2

# Wang et al. (2016) Fig. 9, p. 37, digitised in
# output/digitized/F5N9JBCJ_fouling_growth_series.csv, curve fig9_w_vs_Re.
# w as printed in g/(m2 h); read uncertainty +/- 0.005 g/(m2 h), Re +/- 10 %.
WANG = [
    # case      Re    u [m/s]   w [g/(m2 h)]
    ("re0618",  618,  0.06,  0.119),
    ("re1084", 1084,  0.10,  0.207),
    ("re1390", 1390,  0.13,  0.225),
    ("re1729", 1729,  0.16,  0.272),
    ("re2104", 2104,  0.20,  0.302),
]
W_READ_UNC = 0.005           # g/(m2 h)

# ACCEPTANCE.md Sec 3 and Sec 4
P_EXP, P_BAND = 0.754, 0.17
MAG_BAND = 3.0


def read_series(path):
    out = []
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.split()
            try:
                out.append((float(parts[0]), float(parts[-1])))
            except (ValueError, IndexError):
                pass
    return out


def find_dat(case, fo):
    pat = os.path.join(case, "postProcessing", "**", fo, "*", "*.dat")
    files = sorted(glob.glob(pat, recursive=True))
    if not files:
        raise SystemExit("no output for '%s' in %s" % (fo, case))
    return files


def wall_area(case):
    for f in find_dat(case, "wallArea"):
        with open(f) as fh:
            for line in fh:
                if "rea" in line and line.startswith("#"):
                    try:
                        return float(line.split()[-1])
                    except ValueError:
                        pass
    raise SystemExit("wall area not found in %s" % case)


def lsq_slope(xs, ys):
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    sxx = sum((x - mx) ** 2 for x in xs)
    return sxy / sxx


def flux(case):
    """Plate-averaged deposition mass flux on the window, kg/(m2 s)."""
    area = wall_area(case)
    series = []
    for f in find_dat(case, "calciteIntegral"):
        series.extend(read_series(f))
    series = sorted(set(series))
    win = [(t, v) for t, v in series if WINDOW[0] - 1e-6 <= t <= WINDOW[1] + 1e-6]
    if len(win) < 3:
        raise SystemExit("%s: only %d snapshots in the window %s; has the run "
                         "reached %g s?" % (case, len(win), WINDOW, WINDOW[1]))
    ts = [t for t, _ in win]
    areal = [v * M_CACO3 / area for _, v in win]
    return lsq_slope(ts, areal), area, len(win)


def main():
    import math
    rows = []
    for case, re, u, w_g in WANG:
        phi, area, n = flux(case)
        w_si = w_g * G_PER_M2_H
        rows.append((case, re, u, w_g, w_si, phi, phi / w_si, area, n))

    print("W-06: plate-averaged deposition flux against Wang (2016) Fig. 9")
    print("window t = %g to %g s (production-phase 1200 to 3600 s)\n" % WINDOW)
    print("%-8s %6s %6s %10s %12s %12s %8s" %
          ("case", "Re", "u", "w [g/m2h]", "w [kg/m2s]", "sim [kg/m2s]", "sim/w"))
    for c, re, u, wg, wsi, phi, r, area, n in rows:
        print("%-8s %6d %6.2f %10.3f %12.4e %12.4e %8.3f" %
              (c, re, u, wg, wsi, phi, r))

    lre = [math.log(r[1]) for r in rows]
    lsim = [math.log(r[5]) for r in rows]
    lexp = [math.log(r[4]) for r in rows]
    p_sim = lsq_slope(lre, lsim)
    p_chk = lsq_slope(lre, lexp)

    print("\nfitted exponent  w ~ Re^p")
    print("  Wang  (recomputed here)  p = %.3f   (ACCEPTANCE declares %.3f)"
          % (p_chk, P_EXP))
    print("  model                    p = %.3f" % p_sim)
    ok_p = abs(p_sim - P_EXP) <= P_BAND
    print("  band %.2f to %.2f -> %s"
          % (P_EXP - P_BAND, P_EXP + P_BAND, "WITHIN" if ok_p else "OUTSIDE"))

    ratios = [r[6] for r in rows]
    ok_m = all(1.0 / MAG_BAND <= x <= MAG_BAND for x in ratios)
    print("\nmagnitude ratio sim/w: %.3f to %.3f; band 1/%g to %g -> %s"
          % (min(ratios), max(ratios), MAG_BAND, MAG_BAND,
             "WITHIN" if ok_m else "OUTSIDE"))

    if "--plot" in sys.argv:
        plot(rows, p_sim)


def plot(rows, p_sim):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    re = [r[1] for r in rows]
    wexp = [r[3] for r in rows]                       # g/(m2 h)
    wsim = [r[5] / G_PER_M2_H for r in rows]          # g/(m2 h)

    fig, ax = plt.subplots(figsize=(5.2, 3.9))

    # The declared magnitude band, shaded about the measurement.
    ax.fill_between(re, [w / MAG_BAND for w in wexp], [w * MAG_BAND for w in wexp],
                    color="0.85", zorder=1,
                    label="declared band, factor %g" % MAG_BAND)
    # Wang's own read uncertainty as error bars on the measurement.
    ax.errorbar(re, wexp, yerr=W_READ_UNC, xerr=[0.10 * r for r in re],
                fmt="o", color="k", ms=5, lw=1, capsize=2, zorder=3,
                label="Wang (2016) Fig. 9")
    ax.plot(re, wsim, "s--", color="C3", ms=5, lw=1.2, zorder=4,
            label="scaleFoam, W-06")

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(r"$Re$")
    ax.set_ylabel(r"mean growth rate $w$  [g m$^{-2}$ h$^{-1}$]")
    ax.legend(frameon=False, fontsize=8, loc="best")
    ax.grid(True, which="both", lw=0.3, color="0.9")
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig("w06_growth_rate." + ext, dpi=200)
    print("\nwrote w06_growth_rate.png and .pdf")


if __name__ == "__main__":
    main()
