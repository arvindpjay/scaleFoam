#!/usr/bin/env python3
"""Front migration, part C: figures for the porous-basis annular variants.

Saves annular_run4_frontC.png and .pdf beside this file, and writes the full
reduction to results_frontC.txt.
"""

import contextlib
import io
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import generate as G
import post_c as PC

HERE = os.path.dirname(os.path.abspath(__file__))
COL = {"al_porous": "#d62728", "steel_porous": "#1f77b4",
       "al_freeflow": "#7f7f7f"}
LBL = {"al_porous": "aluminium 6061, frozen flow",
       "steel_porous": "stainless 316L, frozen flow",
       "al_freeflow": "aluminium, flow solved"}

# The test section's own deposit resistance, from its energy balance and its logged
# surface-temperature rise (FRONT-MIGRATION-DEMO-SPEC-C.md Sec 5.2).
RIG_RDH = (0.64, 0.89)
# The test section's normalised heat-transfer trace across its one-hour step (A-15).
RIG_STEP = (7.23, 8.18, 0.903, 0.690)


def frames(r, n=5):
    s = r["series"]
    if len(s) <= n:
        return s
    return [s[i] for i in np.unique(np.linspace(0, len(s) - 1, n).astype(int))]


def main():
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        res = PC.main()
    with open(os.path.join(HERE, "results_frontC.txt"), "w") as f:
        f.write(buf.getvalue())
    print(buf.getvalue())
    if not res:
        print("no part-C sub-case has written fields yet")
        return

    prod = [n for n in ("al_porous", "steel_porous") if n in res]
    fig, ax = plt.subplots(3, 2, figsize=(11.5, 12.5))

    # (a) deposit thickness against position, faint to dark in time
    a = ax[0, 0]
    for n in prod:
        r = res[n]
        fr = frames(r)
        for k, q in enumerate(fr):
            a.plot(r["s"] / G.L, q["th"] * 1e6, color=COL[n],
                   alpha=0.22 + 0.78 * k / max(1, len(fr) - 1), lw=1.4,
                   label=f"{LBL[n]}, {(q['t']-300)/3600:.0f} h"
                         if k == len(fr) - 1 else None)
    a.set_xlabel("distance from the inlet, $s/L$")
    a.set_ylabel(r"deposit thickness [$\mu$m]")
    a.set_title("(a) deposit on the declared porous basis, faint to dark in time")
    a.legend(fontsize=8)
    a.grid(alpha=0.3)

    # (b) the flux into the water, bare against final.  The raw profile is
    # jagged because the frozen recirculation is: what the mechanism moves is
    # the trend, so a 15-station running mean is drawn over the raw traces.
    a = ax[0, 1]

    def smooth(y, w=15):
        k = np.ones(w) / w
        return np.convolve(np.pad(y, w // 2, mode="edge"), k, mode="valid")[:y.size]

    for n in prod:
        r = res[n]
        x = r["s"] / G.L
        a.plot(x, r["bare"]["qpp"] * 1e-3, color=COL[n], lw=0.5, alpha=0.35)
        a.plot(x, r["last"]["qpp"] * 1e-3, color=COL[n], lw=0.5, alpha=0.35)
        a.plot(x, smooth(r["bare"]["qpp"]) * 1e-3, color=COL[n], lw=1.4,
               ls=":", label=f"{LBL[n]}, bare")
        a.plot(x, smooth(r["last"]["qpp"]) * 1e-3, color=COL[n], lw=1.9,
               label=f"{LBL[n]}, 18 h")
    a.axhline(G.Q_PP * 1e-3, color="k", ls="--", lw=1.0,
              label=r"area mean $q''=P/(2\pi r_i \ell)$")
    a.set_xlabel("distance from the inlet, $s/L$")
    a.set_ylabel(r"heat flux into the water [kW/m$^2$]")
    a.set_ylim(0, 70)
    a.set_title("(b) flux into the water: bare (dotted) against 18 h (solid),\n"
                "raw faint, 15-station running mean bold")
    a.legend(fontsize=7)
    a.grid(alpha=0.3)

    # (c) deposit-surface and metal temperature at the end
    a = ax[1, 0]
    for n in prod:
        r = res[n]
        l = r["last"]
        a.plot(r["s"] / G.L, l["Ts"] - 273.15, color=COL[n], lw=1.7,
               label=f"{LBL[n]}: deposit surface")
        if l["Tm"] is not None:
            a.plot(r["s"] / G.L, l["Tm"] - 273.15, color=COL[n], lw=1.2,
                   ls="--", label=f"{LBL[n]}: metal")
        a.plot(r["s"] / G.L, l["Tb"] - 273.15, color=COL[n], lw=0.8, alpha=0.45)
    a.set_xlabel("distance from the inlet, $s/L$")
    a.set_ylabel(r"temperature [$^\circ$C]")
    a.set_title("(c) deposit surface (solid), metal (dashed), bulk (faint), 18 h")
    a.legend(fontsize=7)
    a.grid(alpha=0.3)

    # (d) where the deposit is, and where it is growing, against time
    a = ax[1, 1]
    for n in prod:
        r = res[n]
        tt = [(q["t"] - 300) / 3600 for q in r["series"]]
        a.plot(tt, [q["s_peak_th"] for q in r["series"]], "-o", ms=3,
               color=COL[n], lw=1.5, label=f"{LBL[n]}: deposit peak")
        a.plot(tt, [q["s_peak_rate"] for q in r["series"]], "--^", ms=3,
               color=COL[n], lw=1.2, label=f"{LBL[n]}: growth-rate peak")
        cen = [float(np.sum(r["s"] / G.L * q["th"]) / np.sum(q["th"]))
               if q["th"].sum() > 0 else np.nan for q in r["series"]]
        a.plot(tt, cen, ":s", ms=3, color=COL[n], lw=1.2,
               label=f"{LBL[n]}: deposit centroid")
    for i, f in enumerate(PC.A15_FRONTS):
        a.axhline(f, color="#ff7f0e", ls="--", lw=1.2,
                  label="annular Run 4, recorded front (no times)"
                        if i == 0 else None)
    a.set_xlabel("fouling clock [h]")
    a.set_ylabel("$s/L$ from the inlet")
    a.set_title("(d) the active zone against the clock, with the test section's fronts")
    a.set_ylim(-0.02, 1.02)
    a.legend(fontsize=6)
    a.grid(alpha=0.3)

    # (e) R_d h against time, with the test section's own band
    a = ax[2, 0]
    for n in prod + (["al_freeflow"] if "al_freeflow" in res else []):
        r = res[n]
        tt = [(q["t"] - 300) / 3600 for q in r["series"]]
        a.plot(tt, [q["Rdh_peak"] for q in r["series"]], "-o", ms=3,
               color=COL[n], lw=1.5, label=LBL[n])
    a.axhspan(RIG_RDH[0], RIG_RDH[1], color="#ff7f0e", alpha=0.25,
              label="the test section's own energy balance, $R_dh=0.7\\pm0.2$")
    a.axhline(0.1, color="k", ls=":", lw=1.0,
              label="$R_dh=0.1$, where redistribution becomes measurable")
    a.axhline(0.0038, color="#2ca02c", ls="-.", lw=1.0,
              label="the earlier annular runs, dense basis, 6 h")
    a.set_xlabel("fouling clock [h]")
    a.set_ylabel("$R_d h$ at the deposit peak")
    a.set_title("(e) deposit resistance against the water-side film")
    a.legend(fontsize=7)
    a.grid(alpha=0.3)

    # (f) the overall coefficient and the water-side film
    a = ax[2, 1]
    for n in prod:
        r = res[n]
        tt = [(q["t"] - 300) / 3600 for q in r["series"]]
        a.plot(tt, [q["U_mean"] / r["bare"]["U_mean"] for q in r["series"]],
               "-o", ms=3, color=COL[n], lw=1.6,
               label=f"{LBL[n]}: overall $U/U_0$")
        a.plot(tt, [q["h_mean"] / r["bare"]["h_mean"] for q in r["series"]],
               ":", color=COL[n], lw=1.3,
               label=f"{LBL[n]}: water-side $h/h_0$")
    if "al_freeflow" in res:
        r = res["al_freeflow"]
        tt = [(q["t"] - 300) / 3600 for q in r["series"]]
        a.plot(tt, [q["U_mean"] / r["bare"]["U_mean"] for q in r["series"]],
               "-", color=COL["al_freeflow"], lw=1.0, alpha=0.8,
               label="aluminium, flow solved: $U/U_0$")
    a.axvspan(RIG_STEP[0], RIG_STEP[1], color="#ff7f0e", alpha=0.25,
              label="the test section's heat-transfer step (7.23 to 8.18 h)")
    a.plot([RIG_STEP[0], RIG_STEP[1]], [RIG_STEP[2], RIG_STEP[3]],
           "-D", color="#ff7f0e", ms=5, lw=2.0,
           label="the test section's trace, 0.903 to 0.690")
    a.set_xlabel("fouling clock [h]")
    a.set_ylabel("normalised, length averaged at fixed power")
    a.set_title("(f) heat transfer against the clock")
    a.legend(fontsize=6)
    a.grid(alpha=0.3)

    fig.suptitle("Front migration, part C: the annular test section on the declared "
                 "porous deposit basis ($\\varepsilon = 0.93$), 2750 W at "
                 "fixed total power, 18 h", fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(HERE, f"annular_run4_frontC.{ext}"), dpi=160)
    print("\nwrote annular_run4_frontC.png and annular_run4_frontC.pdf")


if __name__ == "__main__":
    main()
