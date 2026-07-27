#!/usr/bin/env python3
"""Three-way cavity-mode ripple-band analysis at mature t = 86400 s.

Complement to diagnose_cavity_three_way.py. The 2L case has a long
envelope wave at lambda ~ L/1.6 that dominates an unrestricted FFT
peak-pick and masks the ripple. This script picks the dominant
wavelength separately in two bands:

    envelope band : 50 - 1.5*L mm  (case-length-scaled)
    ripple band   :  5 -       50 mm (geometry-independent ripple window)

Three-way verdict is reported on the ripple-band peaks.
"""
from __future__ import annotations
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).parent))
from compare_adr049_smoke import wall_row_fluid, _smooth  # noqa: E402
from diagnose_cavity_three_way import (  # noqa: E402
    load_coupon, detrend, power_spectrum, CASES,
)

OUT = Path(
    "/home/andam/Agents/Claude/PhdResearch/knowledge/presentations/2026-04-17"
)
OUT.mkdir(parents=True, exist_ok=True)

T_COMMON = 86400
SMOOTH_W = 1
RIPPLE_BAND = (5.0, 50.0)   # mm
ENV_BAND_LOWER = 50.0        # mm, upper = 1.5 * L_mm


def peak_in_band(lam, P, lo, hi):
    m = (lam >= lo) & (lam <= hi)
    if not m.any():
        return float("nan"), 0.0
    k = int(np.argmax(P[m]))
    lam_peak = float(lam[m][k])
    P_peak = float(P[m][k])
    return lam_peak, P_peak


def main() -> int:
    data = []
    for c in CASES:
        x, d = load_coupon(c["path"], T_COMMON, c["x0_mm"], c["x1_mm"])
        d_sm = _smooth(d, SMOOTH_W)
        d_dt = detrend(x, d_sm, 3)
        lam, P = power_spectrum(x, d_dt)

        env_hi = max(c["L_mm"] * 1.5, 60.0)
        lam_env, P_env = peak_in_band(lam, P, ENV_BAND_LOWER, env_hi)
        lam_rip, P_rip = peak_in_band(lam, P, *RIPPLE_BAND)

        data.append({
            **c,
            "x_mm": x, "d_sm": d_sm, "d_dt": d_dt,
            "lam": lam, "P": P,
            "lam_env_mm": lam_env, "P_env": P_env,
            "lam_rip_mm": lam_rip, "P_rip": P_rip,
            "rms_dt": float(d_dt.std()),
            "mean_env": float(d_sm.mean()),
        })

    # Figure: two panels
    fig, axes = plt.subplots(2, 1, figsize=(11, 8), dpi=120)

    # Panel 1: detrended signals
    ax = axes[0]
    for c in data:
        ax.plot(
            c["x_mm"], c["d_dt"], color=c["color"], lw=1.3,
            label=(f"{c['name']}  (L={c['L_mm']:.1f} mm)  "
                   f"RMS={c['rms_dt']:.2f} µm "
                   f"({100*c['rms_dt']/c['mean_env']:.1f}% of env.)"),
        )
    ax.axhline(0, color="0.5", lw=0.5)
    ax.set_xlabel("$x$ (mm)")
    ax.set_ylabel(r"$\delta - \delta_{\rm trend}$ (µm)")
    ax.set_title(f"Detrended wall-row delta, t = {T_COMMON} s (mature)")
    ax.legend(loc="best", fontsize=9)
    ax.grid(True, alpha=0.3)

    # Panel 2: power spectra with ripple + envelope peaks marked
    ax = axes[1]
    for c in data:
        band_lo = 0.5
        band_hi = max(c["L_mm"] * 1.5, 60.0)
        m = (c["lam"] >= band_lo) & (c["lam"] <= band_hi)
        Pn = c["P"] / c["P"][m].max()
        ax.semilogx(
            c["lam"][m], Pn[m], color=c["color"], lw=1.5,
            label=(f"{c['name']}: envelope={c['lam_env_mm']:.1f} mm, "
                   f"ripple={c['lam_rip_mm']:.2f} mm"),
        )
        # mark ripple peak
        ax.plot(c["lam_rip_mm"], c["P_rip"] / c["P"][m].max(), "o",
                color=c["color"], mec="black", ms=8, zorder=5)
        # mark envelope peak
        ax.plot(c["lam_env_mm"], c["P_env"] / c["P"][m].max(), "s",
                color=c["color"], mec="black", ms=8, zorder=5)

    # Ripple band shading
    ax.axvspan(RIPPLE_BAND[0], RIPPLE_BAND[1], color="grey", alpha=0.08)
    ax.text(np.sqrt(RIPPLE_BAND[0] * RIPPLE_BAND[1]), 1.18,
            "ripple band (5–50 mm)", ha="center", va="top",
            fontsize=8, color="0.3")

    # Reference scales
    H_mm = 5.08  # V-10b channel height H = 0.200"
    for lam_c, label, ls in [
        (4 * H_mm, f"4H = {4*H_mm:.1f} mm", "--"),
        (7 * H_mm, f"7H = {7*H_mm:.1f} mm", ":"),
    ]:
        ax.axvline(lam_c, color="black", lw=0.8, ls=ls, alpha=0.6)
        ax.text(lam_c, 1.05, label, rotation=90, va="bottom", ha="right",
                fontsize=7, color="black")

    ax.set_xlim(2, 250)
    ax.set_ylim(0, 1.25)
    ax.set_xlabel("wavelength λ (mm)")
    ax.set_ylabel("power (normalised to own peak)")
    ax.set_title(
        "Power spectra — envelope peak (■) vs ripple-band peak (●) "
        "per case; 4H = 20.3 mm reference"
    )
    ax.legend(loc="upper left", fontsize=9)
    ax.grid(True, alpha=0.3, which="both")

    fig.suptitle(
        f"Three-way cavity-mode test (ripple vs envelope), "
        f"t = {T_COMMON} s mature",
        fontsize=12, y=0.995,
    )
    fig.tight_layout()
    out_png = OUT / f"cavity_three_way_t{T_COMMON}_ripple_band.png"
    fig.savefig(out_png, dpi=140, bbox_inches="tight")
    print(f"Wrote {out_png}")

    # Verdicts
    print()
    print(f"{'case':<15} {'L':>6} {'env λ':>8} {'env/L':>7} "
          f"{'rip λ':>8} {'rip/H':>7}")
    print("-" * 60)
    for c in data:
        H_mm = 5.08
        print(
            f"{c['name']:<15} {c['L_mm']:>6.1f} "
            f"{c['lam_env_mm']:>8.2f} {c['lam_env_mm']/c['L_mm']:>7.3f} "
            f"{c['lam_rip_mm']:>8.2f} {c['lam_rip_mm']/H_mm:>7.2f}"
        )
    print()
    rip_peaks = np.array([c["lam_rip_mm"] for c in data])
    rel_spread = (rip_peaks.max() - rip_peaks.min()) / rip_peaks.mean()
    print(f"Ripple-band peak spread across three cases: "
          f"{100*rel_spread:.1f}%  "
          f"(mean {rip_peaks.mean():.2f} mm, 4H = {4*H_mm:.2f} mm)")
    if rel_spread < 0.20:
        print("VERDICT (ripple band): λ approximately geometry-INDEPENDENT → "
              "preferred-band / noise-seeded instability supported, "
              "pure cavity-mode FALSIFIED.")
    else:
        print("VERDICT (ripple band): λ varies across cases → mixed / "
              "coupon-quantized preferred band.")

    return 0


if __name__ == "__main__":
    sys.exit(main())
