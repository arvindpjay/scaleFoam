#!/usr/bin/env python3
"""
pm_rf: the stage-of-growth check.

Track M1 of the Paakkonen match programme (ADR-094).  Every anchor and pm_matrix
rate is read over one 600 s window, 605 to 1205 s, on what is effectively a
clean plate.  This script asks whether that early-window rate still describes
the deposit once it has grown for hours: it reads the same calciteIntegral
function object rf_history.py reads, and forms the CaCO3-basis mass rate by
least-squares regression inside each clock hour of growth, rather than in one
early window.

Growth is measured from the end of the 5 s flow-development phase (DEV_END in
rf_history.py), which is where both the production run and the deposit begin,
so hour 0 is growth 0 to 3600 s, hour 1 is 3600 to 7200 s, and so on.  The
reference is pm_matrix/d54_v027_q576's own 605-1205 s rate, 1.473032779e-7
kg/(m2 s) CaCO3 (results.csv), which is the same condition and the same window
every M0 and M2 leg is read on.

Usage:
    python3 stage_of_growth.py                # every run in this folder
"""

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rf_history as R

REF_RATE = 1.473032779073925e-07   # kg/(m2 s) CaCO3, pm_matrix/d54_v027_q576,
                                    # 605-1205 s, results.csv, commit 8e294ab

RUNS = ["rf54_v027_q576", "rf147_v027_q576"]


def hourly(name):
    case = os.path.join(R.HERE, name)
    cal = R._series(case, "fluid", "calciteIntegral")
    area = R._area(case, "fluid", "wallArea")
    if not cal or area is None:
        print(name, "- no calciteIntegral output yet")
        return
    t_end = cal[-1][0]
    g_end = t_end - R.DEV_END
    print("=" * 78)
    print(name, "- growth ends at %.1f s (%.4f h)" % (g_end, g_end / 3600.0))
    print("  %-14s %-16s %-10s %-10s" % ("hour window", "slope, kg/(m2 s)",
                                          "of ref", "n pts"))
    hour = 0
    while hour * 3600.0 < g_end - 1e-6:
        ga, gb = hour * 3600.0, min((hour + 1) * 3600.0, g_end)
        ta, tb = ga + R.DEV_END, gb + R.DEV_END
        pts = [((t - R.DEV_END), (v * R.M_CACO3 / area))
               for t, v in cal if ta - 1e-6 <= t <= tb + 1e-6]
        if len(pts) < 2:
            hour += 1
            continue
        slope, _ = R.lsq(pts)
        # also the endpoint-to-endpoint rate, matching how the anchor family
        # and pm_matrix read their own 600 s window (two points, not a fit)
        na, nb = R.interp(cal, ta), R.interp(cal, tb)
        endrate = (nb - na) * R.M_CACO3 / area / (tb - ta)
        label = "%.2f-%.2f h" % (ga / 3600.0, gb / 3600.0)
        print("  %-14s %.6e   %.4f    %d   (endpoint rate %.6e, %.4f)"
              % (label, slope, slope / REF_RATE, len(pts),
                 endrate, endrate / REF_RATE))
        hour += 1


def main():
    for n in RUNS:
        hourly(n)


if __name__ == "__main__":
    main()
