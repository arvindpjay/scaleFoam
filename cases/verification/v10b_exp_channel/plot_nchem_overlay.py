#!/usr/bin/env python3
"""fine_full N_chem=5 vs N_chem=10 — SAME mesh, only chemistryLayers changes."""
import sys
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
    (ROOT/"Re367_q52_T70_adr046_fine_full",            21600,
     dict(color="C0", ls="-",  lw=1.6),
     r"N$_\mathrm{chem}$=5   (y$_\mathrm{top}$ = 87 µm, $<$ δ$_c$(L) = 287 µm)"),
    (ROOT/"Re367_q52_T70_adr046_fine_full_N10_6h",    21600,
     dict(color="C3", ls="--", lw=1.4),
     r"N$_\mathrm{chem}$=10 (y$_\mathrm{top}$ = 305 µm, ≈ δ$_c$(L))"),
]


def main():
    rows = [(base.wall_row(cp, t), sty, lbl) for cp, t, sty, lbl in CASES]

    fig, axes = plt.subplots(2, 2, figsize=(11, 7.5))
    ax = axes[0,0]
    for r, sty, lbl in rows:
        ax.plot(r["x"]*1000, r["scale"]*1e6, label=lbl, **sty)
    ax.set_xlabel("x along channel (mm)"); ax.set_ylabel(r"$\delta$ (µm)")
    ax.set_title("(a) Deposit thickness"); ax.set_xlim(0, 216); ax.grid(alpha=0.4)
    base.shade_regions(ax); ax.legend(fontsize=8, loc="upper right")

    ax = axes[0,1]
    for r, sty, lbl in rows:
        ax.plot(r["x"]*1000, r["T"]-273.15, **sty)
    ax.set_xlabel("x (mm)"); ax.set_ylabel(r"$T_\mathrm{wall}$ (°C)")
    ax.set_title("(b) Wall temperature"); ax.set_xlim(0, 216); ax.grid(alpha=0.4)
    base.shade_regions(ax, label=False)

    ax = axes[1,0]
    for r, sty, lbl in rows:
        ax.plot(r["x"]*1000, r["Ca"], **sty)
    ax.set_xlabel("x (mm)"); ax.set_ylabel(r"$c_\mathrm{Ca,w}$ (mol/m³)")
    ax.set_title("(c) Wall Ca²⁺ concentration"); ax.set_xlim(0, 216); ax.grid(alpha=0.4)
    base.shade_regions(ax, label=False)

    ax = axes[1,1]
    for r, sty, lbl in rows:
        ax.plot(r["x"]*1000, np.maximum(r["Omega"], 1e-3), **sty)
    ax.axhline(1.0, color="0.4", ls="--", lw=0.7, alpha=0.6)
    ax.set_xlabel("x (mm)"); ax.set_ylabel(r"$\Omega_\mathrm{w}$")
    ax.set_title("(d) Wall supersaturation"); ax.set_xlim(0, 216); ax.set_yscale("log")
    ax.grid(alpha=0.4, which="both"); base.shade_regions(ax, label=False)

    fig.suptitle("fine_full  N$_\\mathrm{chem}$ = 5 vs 10  at 6 h  "
                 "(same mesh, Re=367, Ca=3.5, q''=52 kW/m²)",
                 fontsize=10)
    fig.tight_layout()
    out = OUT / "nchem_overlay_fineFull_t06h.png"
    fig.savefig(out, dpi=140); print(f"wrote {out}")

    # Boundary zoom 70-100 mm
    fig, axes = plt.subplots(2, 2, figsize=(11, 7.5))
    for (ax, ylab, key, scale, title, logy) in [
        (axes[0,0], r"$\delta$ (µm)",            "scale", 1e6, "(a) Deposit thickness",     False),
        (axes[0,1], r"$T_\mathrm{wall}$ (°C)",   "T",     1,   "(b) Wall temperature",      False),
        (axes[1,0], r"$c_\mathrm{Ca,w}$ (mol/m³)","Ca",   1,   "(c) Wall Ca concentration", False),
        (axes[1,1], r"$\Omega_\mathrm{w}$",      "Omega", 1,   "(d) Wall supersaturation",  True),
    ]:
        for r, sty, lbl in rows:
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
    axes[0,0].legend(fontsize=8, loc="upper right")
    fig.suptitle("fine_full  N$_\\mathrm{chem}$ = 5 vs 10  —  entry→coupon zoom (70–100 mm)",
                 fontsize=10)
    fig.tight_layout()
    out2 = OUT / "nchem_overlay_boundary_zoom_t06h.png"
    fig.savefig(out2, dpi=140); print(f"wrote {out2}")

    print("\nSummary:")
    for r, sty, lbl in rows:
        peak = r["scale"].max()*1e6
        xp   = r["x"][r["scale"].argmax()]*1000
        mean = r["scale"][(r["x"]>=0.0762)&(r["x"]<=0.1524)].mean()*1e6
        tmax = r["T"].max()-273.15
        print(f"{lbl}")
        print(f"   peak={peak:.2f} µm @ x={xp:.2f} mm   mean={mean:.2f} µm   Tmax={tmax:.1f} °C")


if __name__ == "__main__":
    main()
