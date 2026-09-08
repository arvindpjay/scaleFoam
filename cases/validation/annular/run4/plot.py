#!/usr/bin/env python3
"""A-16 figures: the clean-wall verification and the three material variants."""

import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import generate as G
import post

HERE = os.path.dirname(os.path.abspath(__file__))
COL = {"steel": "#1f77b4", "al": "#d62728", "incoloy": "#2ca02c",
       "steel_nogate": "#7f7f7f"}
LBL = {"steel": "stainless 316L", "al": "aluminium 6061",
       "incoloy": "Incoloy 800", "steel_nogate": "316L, gate off"}
MATS = ("steel", "al", "incoloy", "steel_nogate")


def main():
    # post.main() prints the full reduction; plot.py is normally run straight
    # after post.py, so its copy of that output is suppressed here.
    import contextlib, io
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        res = post.main()
    fig, ax = plt.subplots(3, 2, figsize=(11.5, 12.5))

    # (a) clean-wall verification: Nu(x)
    a = ax[0, 0]
    c = res.get("clean")
    if c:
        a.plot(c["s"] / G.L, c["Nu_x"], "k-", lw=1.6, label="scaleFoam")
        a.axhline(post.NU_FD, color="#d62728", ls="--", lw=1.4,
                  label=r"$Nu_{fd}=5.385$")
        lev = 1.4905 * c["xstar"] ** (-1.0 / 3.0)
        a.plot(c["s"] / G.L, lev, ls=":", color="#7f7f7f", lw=1.4,
               label=r"Leveque $1.4905\,(x^*)^{-1/3}$")
        dev = c["xstar"] > 0.1
        a.axvspan(c["s"][dev].min() / G.L, 1.0, color="#cccccc", alpha=0.35,
                  label="thermally developed")
        a.set_ylim(3, 12)
    a.set_xlabel("distance from the inlet, $s/L$")
    a.set_ylabel("local Nusselt number")
    a.set_title("(a) clean-wall verification, gravity off")
    a.legend(fontsize=8)
    a.grid(alpha=0.3)

    # (b) axial deposit profile
    a = ax[0, 1]
    for n in MATS:
        r = res.get(n)
        if not r:
            continue
        a.plot(r["s"] / G.L, r["last"]["th"] * 1e6, color=COL[n], lw=1.6,
               ls="--" if n == "steel_nogate" else "-", label=LBL[n])
    a.set_xlabel("distance from the inlet, $s/L$")
    a.set_ylabel(r"deposit thickness [$\mu$m]")
    a.set_title("(b) axial deposit profile at the end of the run")
    a.legend(fontsize=8)
    a.grid(alpha=0.3)

    # (c) wall and bulk temperature
    a = ax[1, 0]
    for n in MATS:
        r = res.get(n)
        if not r:
            continue
        a.plot(r["s"] / G.L, r["last"]["Tw"] - 273.15, color=COL[n], lw=1.6,
               ls="--" if n == "steel_nogate" else "-", label=LBL[n])
        a.plot(r["s"] / G.L, r["last"]["Tb"] - 273.15, color=COL[n], lw=0.8,
               alpha=0.5)
    if c:
        a.plot(c["s"] / G.L, c["Tw"] - 273.15, "k:", lw=1.2,
               label="clean wall, gravity off")
    a.set_xlabel("distance from the inlet, $s/L$")
    a.set_ylabel(r"temperature [$^\circ$C]")
    a.set_title("(c) wall (thick) and bulk (thin) temperature")
    a.legend(fontsize=8)
    a.grid(alpha=0.3)

    # (d) front position against time
    a = ax[1, 1]
    for n in ("steel", "al", "incoloy"):
        r = res.get(n)
        if not r:
            continue
        rows = [q for q in r["series"] if "edge" in q]
        tt = [(q["t"] - 300) / 3600 for q in rows]
        ff = [q["edge"] for q in rows]
        if tt:
            a.plot(tt, ff, "-o", ms=4, color=COL[n], lw=1.5, label=LBL[n])
    for i, f in enumerate(post.A15_FRONTS):
        a.axhline(f, color="#ff7f0e", ls="--", lw=1.2,
                  label="annular Run 4, recorded (no times)" if i == 0 else None)
    a.set_xlabel("fouling clock [h]")
    a.set_ylabel("leading edge of the opened region, $s/L$")
    a.set_title("(d) leading edge of the opened region against time")
    a.set_ylim(-0.02, 1.02)
    a.legend(fontsize=8)
    a.grid(alpha=0.3)

    # (e) induction progress before any face opens
    a = ax[2, 0]
    for n in ("steel", "al", "incoloy"):
        r = res.get(n)
        if not r:
            continue
        last_bare = None
        for q in r["series"]:
            if "psi" in q and q["psi"].max() < 1.0:
                last_bare = q
        if last_bare is None:
            continue
        a.plot(r["s"] / G.L, last_bare["psi"], color=COL[n], lw=1.6,
               label=f"{LBL[n]}, t = {(last_bare['t']-300)/3600:.2f} h")
    for i, f in enumerate(post.A15_FRONTS):
        a.axvline(f, color="#ff7f0e", ls="--", lw=1.2,
                  label="recorded front positions" if i == 0 else None)
    a.set_xlabel("distance from the inlet, $s/L$")
    a.set_ylabel(r"induction progress $\Psi$")
    a.set_title("(e) Scheil sum before any face opens")
    a.legend(fontsize=8)
    a.grid(alpha=0.3)

    # (f) normalised heat transfer against the fouling clock
    a = ax[2, 1]
    for n in ("steel", "al", "incoloy"):
        r = res.get(n)
        if not r:
            continue
        h0 = r["series"][0]["h_mean"]
        tt = [(q["t"] - 300) / 3600 for q in r["series"]]
        hh = [q["h_mean"] / h0 for q in r["series"]]
        a.plot(tt, hh, "-o", ms=4, color=COL[n], lw=1.5, label=LBL[n])
    a.axvspan(7.23, 8.18, color="#ff7f0e", alpha=0.25,
              label="test section's heat-transfer step (7.23 to 8.18 h)")
    a.set_xlabel("fouling clock [h]")
    a.set_ylabel(r"$h/h_0$, length averaged at fixed power")
    a.set_title("(f) heat transfer against the clock")
    a.legend(fontsize=8)
    a.grid(alpha=0.3)

    fig.suptitle("A-16: the annular test section (Run 4) as a case, 2750 W at fixed "
                 "total power, $Re$ 120 to 125 on inlet properties", fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(HERE, f"annular_run4.{ext}"), dpi=160)
    print("\nwrote annular_run4.png and annular_run4.pdf")


if __name__ == "__main__":
    main()
