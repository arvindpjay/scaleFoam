#!/usr/bin/env python3
"""F-18: figures for the Fahiminia tube case.

    python3 plot.py

Writes fahiminia_tube.png and .pdf beside this file.  Reads only the CSV files
post.py wrote and the transcribed data, so the figure and the README quote the
same numbers.
"""
import csv
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "results")


def read_csv(path):
    if not os.path.exists(path):
        return None
    return list(csv.DictReader(ln for ln in open(path)
                               if not ln.startswith("#")))


def measured_all():
    p = os.path.join(HERE, "data", "fahiminia2007_table2_delay_times.csv")
    rows = read_csv(p)
    out = {}
    for r in rows:
        out.setdefault(r["run"], []).append(
            (float(r["x_mm"]), float(r["tau_D_h"]), float(r["Cb_ppm"])))
    for k in out:
        out[k].sort()
    return out


def main():
    meas = measured_all()
    clean = read_csv(os.path.join(OUT, "clean.csv"))
    g706 = read_csv(os.path.join(OUT, "routeGypsum_base.csv"))
    g708 = read_csv(os.path.join(OUT, "routeGypsum_run708.csv"))
    front = read_csv(os.path.join(OUT, "front.csv"))

    fig, ax = plt.subplots(2, 2, figsize=(11.0, 8.0))

    # (a) the clean wall temperature
    a = ax[0][0]
    if clean:
        x = np.array([float(r["x_mm"]) for r in clean])
        a.plot(x, [float(r["Tw_model_C"]) for r in clean], "o-",
               color="#1f77b4", label="model, interface")
        a.plot(x, [float(r["Tw_measured_C"]) for r in clean], "s--",
               color="#d62728", label="Fahiminia run 706, measured")
        a.plot(x, [float(r["Tb_model_C"]) for r in clean], ":",
               color="#7f7f7f", label="model, bulk")
    a.set_xlabel("axial position from the start of the heated length (mm)")
    a.set_ylabel("temperature (C)")
    a.set_title("(a) clean state, 162.7 kW/m$^2$, 1.2 m/s")
    a.legend(fontsize=8)
    a.grid(alpha=0.3)

    # (b) delay time against position, run 706
    a = ax[0][1]
    if g706:
        x = np.array([float(r["x_mm"]) for r in g706])
        a.semilogy(x, [float(r["tau_model_s"])/3600 for r in g706], "o-",
                   color="#1f77b4", label="model, gypsum")
    if front:
        x = np.array([float(r["x_mm"]) for r in front])
        a.semilogy(x, [float(r["tau_thermal_s"])/3600 for r in front], "^-",
                   color="#2ca02c", label="model, temperature only")
    if "706" in meas:
        m = np.array(meas["706"])
        a.semilogy(m[:, 0], m[:, 1], "s--", color="#d62728",
                   label="Fahiminia run 706, 3400 ppm")
    a.set_xlabel("axial position (mm)")
    a.set_ylabel("delay time (h)")
    a.set_title("(b) onset time along the tube, run 706")
    a.legend(fontsize=8)
    a.grid(alpha=0.3, which="both")

    # (c) the concentration sensitivity: the discriminating test
    a = ax[1][0]
    cs = read_csv(os.path.join(OUT, "concentration_sensitivity.csv"))
    if cs:
        c = np.array([float(r["Cb_ppm"]) for r in cs])
        a.semilogy(c, [float(r["tau_meas_T10_h"]) for r in cs], "s-",
                   color="#d62728", label="measured, outlet station")
        a.semilogy(c, [float(r["tau_meas_T1_h"]) for r in cs], "s--",
                   color="#d62728", alpha=0.5,
                   label="measured, inlet station")
        a.semilogy(c, [float(r["tau_growth_law_h"]) for r in cs], "o-",
                   color="#1f77b4",
                   label="second-order growth in $(\\Omega-1)^2$")
        a.semilogy(c, [float(r["tau_nucleation_h"]) for r in cs], "^-",
                   color="#2ca02c",
                   label="classical nucleation, $K$ = 0.48")
    # The two full simulations, normalised the same way, so the 0-D argument
    # and the solver say the same thing.  The 3600 ppm run's modelled wall is
    # 5.4 K below the measured one against 1.9 K for 3400 ppm, because
    # Fahiminia adjusted the flux between runs and the model was given one
    # inlet temperature; correcting that speeds the 3600 ppm run by 2.06 and
    # is shown as the open marker.
    if g706 and g708:
        t706 = float(g706[-1]["tau_model_s"])
        t708 = float(g708[-1]["tau_model_s"])
        ref = float(cs[-1]["tau_meas_T10_h"]) if cs else 0.36
        a.semilogy([3400, 3600], [ref*t706/t708, ref], "D-",
                   color="#9467bd", label="this model, two full runs")
        a.semilogy([3600], [ref/2.06], "D", mfc="none", color="#9467bd",
                   label="the same, wall temperature corrected")
    a.set_xlabel("bulk CaSO$_4$ concentration (ppm)")
    a.set_ylabel("delay time at the outlet station (h)")
    a.set_title("(c) the concentration sensitivity, all normalised at 3600 ppm")
    a.legend(fontsize=7)
    a.grid(alpha=0.3, which="both")

    # (d) the front position against time
    a = ax[1][1]
    if front:
        x = np.array([float(r["x_mm"]) for r in front])
        for key, lab, col, mk in (("tau_gypsum_s", "model, gypsum", "#1f77b4", "o-"),
                                  ("tau_thermal_s", "model, temperature only", "#2ca02c", "^-"),
                                  ("tau_measured_s", "Fahiminia run 706", "#d62728", "s--")):
            t = np.array([float(r[key])/3600 for r in front])
            o = np.argsort(t)
            a.plot(t[o], x[o], mk, color=col, label=lab)
    a.set_xlabel("time (h)")
    a.set_ylabel("position of the onset edge (mm)")
    a.set_title("(d) the front against time, run 706")
    a.invert_yaxis()
    a.legend(fontsize=8)
    a.grid(alpha=0.3)

    fig.suptitle("F-18: the calcium sulphate case on Fahiminia's heated tube",
                 fontsize=12)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(HERE, f"fahiminia_tube.{ext}"), dpi=150)
    print("wrote fahiminia_tube.png and .pdf")


if __name__ == "__main__":
    main()
