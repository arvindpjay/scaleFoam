#!/usr/bin/env python3
"""Wall-normal c_Ca profile: baseline (chemistryLayers=5) vs Case A
(chemistryDepth=0.5 mm) on the same N_y=40 mesh.

Purpose — test whether ADR-048 chemistryDepth eliminates the slope kink at
y ~ 0.1 mm seen in the baseline plot runtime_C_concentration.png.
"""
from pathlib import Path
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).parent))
from plot_runtime_profiles import (  # noqa: E402
    read_scalar, slice_at_x, COUPON_X0, H_CHANNEL,
)

OUT = Path("/home/andam/Agents/Claude/PhdResearch/knowledge/presentations/2026-04-18")
OUT.mkdir(parents=True, exist_ok=True)

CASES = [
    dict(
        name="baseline  chemistryLayers=5, N_y=40",
        path=Path("/home/andam/scaleFoam/cases/verification/v10b_exp_channel/"
                  "matrix/Re367_q52_T70_adr049_smoke"),
        color="#1f77b4",
        ls="-",
    ),
    dict(
        name="Case A    chemistryDepth=0.5 mm, N_y=40",
        path=Path("/home/andam/scaleFoam/cases/verification/v10b_exp_channel/"
                  "matrix/m1_chemDepth_Ny40"),
        color="#d62728",
        ls="--",
    ),
    dict(
        name="Case B    chemistryDepth=0.5 mm, N_y=80",
        path=Path("/home/andam/scaleFoam/cases/verification/v10b_exp_channel/"
                  "matrix/m1_chemDepth_Ny80"),
        color="#2ca02c",
        ls=":",
    ),
]

STATIONS_MM = [0.5, 5, 20, 40, 60, 75]
T_TARGET = 86400


def load_case(path, t):
    Cx = read_scalar(path / "0" / "fluid" / "Cx")
    Cy = read_scalar(path / "0" / "fluid" / "Cy")
    Ca = read_scalar(path / str(t) / "fluid" / "C_Ca")
    return Cx, Cy, Ca


def main():
    fig, axes = plt.subplots(1, len(STATIONS_MM), figsize=(18, 4.8),
                             sharey=True, dpi=130)
    for c in CASES:
        Cx, Cy, Ca = load_case(c["path"], T_TARGET)
        if Ca is None:
            print(f"WARN: no C_Ca for {c['name']}")
            continue
        for ax, xi_mm in zip(axes, STATIONS_MM):
            xa = COUPON_X0 + xi_mm * 1e-3
            y, ca = slice_at_x(Cx, Cy, Ca, xa)
            if len(y) < 3:
                continue
            ax.plot(ca, y * 1000, c["ls"], color=c["color"], lw=1.6,
                    label=c["name"])
    for ax, xi in zip(axes, STATIONS_MM):
        ax.axhspan(0, 0.10, color="tab:red", alpha=0.10,
                   label="baseline chem zone (N=5)")
        ax.axhspan(0, 0.50, color="tab:orange", alpha=0.10,
                   label="Case A chem depth (0.5 mm)")
        ax.set_xlabel(r"$c_\mathrm{Ca}$ (mol/m³)")
        ax.set_title(f"ξ = {xi:.1f} mm")
        ax.set_ylim(0, 1.5)
        ax.grid(alpha=0.3)
        ax.axvline(3.5, color="0.5", lw=0.4, ls=":")
    axes[0].set_ylabel(r"$y$ (mm from coupon surface)")
    axes[-1].legend(loc="upper right", fontsize=7)
    fig.suptitle("Wall-normal $c_\\mathrm{Ca}$ at t = 24 h — does chemistryDepth "
                 "eliminate the slope kink?", fontsize=11)
    fig.tight_layout()
    out = OUT / "m1_caseA_cCa_profiles.png"
    fig.savefig(out, bbox_inches="tight")
    print(f"Wrote {out}")


if __name__ == "__main__":
    main()
