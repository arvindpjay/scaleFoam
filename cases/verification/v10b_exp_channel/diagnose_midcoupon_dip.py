#!/usr/bin/env python3
"""Diagnostic for the mid-coupon dip at x~110 mm in the ADR-050 demo plot.

Plots wall-row delta, T_wall, c_Ca,w, Omega_w side-by-side so we can see
which field carries the feature.  Data source: Re367_q52_T70_adr049_smoke
at t=86400 s, same extraction as compare_adr049_smoke.wall_row_fluid.
"""
from __future__ import annotations
import sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).parent))
from compare_adr049_smoke import (                           # noqa: E402
    wall_row_fluid, _smooth, COUPON_X0, COUPON_X1, SMOKE,
)

OUT = Path(__file__).parent / "presentations" / "2026-04-17"
OUT_PNG = OUT / "adr050_midcoupon_dip_diagnostic.png"

W = 5


def main() -> None:
    t = 86400
    row = wall_row_fluid(SMOKE, t)
    m = (row["x"] >= COUPON_X0) & (row["x"] <= COUPON_X1)
    order = np.argsort(row["x"][m])
    x_mm = (row["x"][m][order]) * 1e3
    d_um = (row["scaleThickness"][m][order]) * 1e6
    Tw_C = (row["T"][m][order]) - 273.15
    cCa  = (row["C_Ca"][m][order])           # mol/m^3
    Om   = (row["Omega"][m][order])

    fig, axes = plt.subplots(4, 1, figsize=(10, 9), sharex=True, dpi=120)

    axes[0].plot(x_mm, d_um, "0.7", lw=0.7)
    axes[0].plot(x_mm, _smooth(d_um, W), "tab:blue", lw=1.8)
    axes[0].set_ylabel(r"$\delta$ (µm)")
    axes[0].axvspan(105, 115, color="tab:red", alpha=0.10)
    axes[0].set_title("ADR-050 mid-coupon dip diagnostic — Re367_q52_T70_adr049_smoke, t=86400 s")

    axes[1].plot(x_mm, Tw_C, "0.7", lw=0.7)
    axes[1].plot(x_mm, _smooth(Tw_C, W), "tab:red", lw=1.8)
    axes[1].set_ylabel(r"$T_\mathrm{wall}$ (°C)")
    axes[1].axvspan(105, 115, color="tab:red", alpha=0.10)

    axes[2].plot(x_mm, cCa, "0.7", lw=0.7)
    axes[2].plot(x_mm, _smooth(cCa, W), "tab:green", lw=1.8)
    axes[2].set_ylabel(r"$c_{\mathrm{Ca},w}$ (mol m$^{-3}$)")
    axes[2].axvspan(105, 115, color="tab:red", alpha=0.10)

    axes[3].plot(x_mm, Om, "0.7", lw=0.7)
    axes[3].plot(x_mm, _smooth(Om, W), "tab:purple", lw=1.8)
    axes[3].set_ylabel(r"$\Omega_w$ (–)")
    axes[3].axvspan(105, 115, color="tab:red", alpha=0.10)
    axes[3].set_xlabel("$x$ (mm)")

    # Block joins (should be smooth by ADR-049, but mark for context)
    for ax in axes:
        ax.axvline(76.2,  color="k", lw=0.4, ls=":", alpha=0.5)
        ax.axvline(152.4, color="k", lw=0.4, ls=":", alpha=0.5)
        ax.grid(True, alpha=0.3)

    # Correlations in the dip window
    dip = (x_mm >= 105) & (x_mm <= 115)
    base = (x_mm >= 95) & (x_mm <= 105)
    out = []
    for label, y in [("delta (µm)", d_um), ("T_w (°C)", Tw_C),
                     ("c_Ca (mol/m3)", cCa), ("Omega", Om)]:
        out.append((label,
                    float(np.mean(y[base])),
                    float(np.mean(y[dip])),
                    float(np.mean(y[dip]) - np.mean(y[base]))))
    print(f"{'field':<20s}{'baseline (95–105 mm)':>22s}{'dip (105–115 mm)':>20s}{'Δ':>12s}")
    for label, b, d, diff in out:
        print(f"{label:<20s}{b:>22.4f}{d:>20.4f}{diff:>+12.4f}")

    fig.tight_layout()
    fig.savefig(OUT_PNG, dpi=120)
    print(f"\nWrote {OUT_PNG}")


if __name__ == "__main__":
    main()
