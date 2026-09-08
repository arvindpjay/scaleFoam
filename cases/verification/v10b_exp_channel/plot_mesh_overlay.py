#!/usr/bin/env python3
"""Overlay fine_full (baseline) vs M1-0_crit (ADR-047 criterion) — same physics
(Re=367, Ca=3.5, q''=52), different meshes. Both at 6 h."""
import sys, re
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).parent))
import plot_laminar_v10b_finefull as base

ROOT = Path("/home/andam/scaleFoam/cases/verification/v10b_exp_channel/matrix")
OUT  = base.OUT

CASES = [
    # (tag, case_path, t_target, style, label)
    ("fine_full",  ROOT/"Re367_q52_T70_adr046_fine_full",
     21600, dict(color="C0", ls="-",  lw=1.6, marker="", ms=2.5),
     "fine_full  (uniform Δx=0.2 mm, Ny=40, grading 30, N_chem=5)"),
    ("M1-0_crit", ROOT/"M1_sweep/M1-0_crit",
     21610, dict(color="C3", ls="--", lw=1.4, marker="", ms=2.5),
     "M1-0_crit  (ADR-047: Δx=0.095 mm, Ny=60, grading 36, N_chem=5)"),
    ("N10_6h",    ROOT/"Re367_q52_T70_adr046_fine_full_N10_6h",
     21600, dict(color="C2", ls=":",  lw=1.7, marker="", ms=2.5),
     "fine_full  N_chem=10 (same mesh as fine_full, deeper chem zone)"),
]


def mkrow(case, t):
    r = base.wall_row(case, t)
    return r


def main():
    rows = [(tag, mkrow(cp, t), sty, lbl) for tag, cp, t, sty, lbl in CASES]

    # Full channel
    fig, axes = plt.subplots(2, 2, figsize=(11, 7.5))
    ax = axes[0,0]
    for tag, r, sty, lbl in rows:
        ax.plot(r["x"]*1000, r["scale"]*1e6, label=lbl, **sty)
    ax.set_xlabel("x along channel (mm)"); ax.set_ylabel(r"$\delta$ (µm)")
    ax.set_title("(a) Deposit thickness"); ax.set_xlim(0, 216); ax.grid(alpha=0.4)
    base.shade_regions(ax)
    ax.legend(fontsize=7, loc="upper right")

    ax = axes[0,1]
    for tag, r, sty, lbl in rows:
        ax.plot(r["x"]*1000, r["T"]-273.15, **sty)
    ax.set_xlabel("x along channel (mm)"); ax.set_ylabel(r"$T_\mathrm{wall}$ (°C)")
    ax.set_title("(b) Wall temperature"); ax.set_xlim(0, 216); ax.grid(alpha=0.4)
    base.shade_regions(ax, label=False)

    ax = axes[1,0]
    for tag, r, sty, lbl in rows:
        ax.plot(r["x"]*1000, r["Ca"], **sty)
    ax.set_xlabel("x along channel (mm)"); ax.set_ylabel(r"$c_\mathrm{Ca,w}$ (mol/m³)")
    ax.set_title(r"(c) Wall Ca$^{2+}$ concentration"); ax.set_xlim(0, 216); ax.grid(alpha=0.4)
    base.shade_regions(ax, label=False)

    ax = axes[1,1]
    for tag, r, sty, lbl in rows:
        Om = np.maximum(r["Omega"], 1e-3)
        ax.plot(r["x"]*1000, Om, **sty)
    ax.axhline(1.0, color="0.4", ls="--", lw=0.7, alpha=0.6)
    ax.set_xlabel("x along channel (mm)"); ax.set_ylabel(r"$\Omega_\mathrm{w}$")
    ax.set_title("(d) Wall supersaturation"); ax.set_xlim(0, 216); ax.set_yscale("log")
    ax.grid(alpha=0.4, which="both"); base.shade_regions(ax, label=False)

    fig.suptitle("Mesh overlay at Re=367, Ca=3.5, q''=52 kW/m², t=6 h — "
                 "same physics, different mesh / chem-layer depth",
                 fontsize=10)
    fig.tight_layout()
    out = OUT / "mesh_overlay_Re367_Ca3p5_t06h.png"
    fig.savefig(out, dpi=140); print(f"wrote {out}")

    # Boundary zoom (entry → coupon transition, 70–100 mm)
    fig, axes = plt.subplots(2, 2, figsize=(11, 7.5))
    for (ax, ylab, key, scale, title, logy) in [
        (axes[0,0], r"$\delta$ (µm)",            "scale", 1e6, "(a) Deposit thickness",     False),
        (axes[0,1], r"$T_\mathrm{wall}$ (°C)",   "T",     1,   "(b) Wall temperature",      False),
        (axes[1,0], r"$c_\mathrm{Ca,w}$ (mol/m³)","Ca",   1,   "(c) Wall Ca concentration", False),
        (axes[1,1], r"$\Omega_\mathrm{w}$",      "Omega", 1,   "(d) Wall supersaturation",  True),
    ]:
        for tag, r, sty, lbl in rows:
            xm = r["x"]*1000
            m = (xm >= 70) & (xm <= 100)
            y = r[key][m]*scale
            if key == "T": y = y - 273.15
            if key == "Omega": y = np.maximum(y, 1e-3)
            ax.plot(xm[m], y, label=(lbl if ax is axes[0,0] else None), **sty)
        ax.set_xlabel("x (mm)"); ax.set_ylabel(ylab)
        ax.set_title(title); ax.set_xlim(70, 100); ax.grid(alpha=0.4, which="both")
        if logy: ax.set_yscale("log")
        base.shade_zoom(ax)
    axes[0,0].legend(fontsize=7, loc="upper right")
    fig.suptitle("Mesh overlay — entry→coupon boundary zoom (70–100 mm)", fontsize=10)
    fig.tight_layout()
    out2 = OUT / "mesh_overlay_boundary_zoom_t06h.png"
    fig.savefig(out2, dpi=140); print(f"wrote {out2}")

    # Numeric summary
    print("\nSummary (Re=367, Ca=3.5, q''=52 kW/m², t=6 h):")
    print(f"{'tag':<14s} {'peak δ':>10s} {'peak x (mm)':>13s} {'mean δ':>10s} {'max Tw':>9s}")
    for tag, r, sty, lbl in rows:
        peak = r["scale"].max()*1e6
        xp   = r["x"][r["scale"].argmax()]*1000
        mean = r["scale"][(r["x"]>=0.0762)&(r["x"]<=0.1524)].mean()*1e6
        tmax = r["T"].max()-273.15
        print(f"{tag:<14s} {peak:>8.2f} µm {xp:>11.2f}   {mean:>8.2f} µm {tmax:>6.1f} °C")


if __name__ == "__main__":
    main()
