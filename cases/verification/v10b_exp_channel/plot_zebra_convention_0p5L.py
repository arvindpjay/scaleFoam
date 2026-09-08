#!/usr/bin/env python3
"""ADR-050 demo plot — 0.5L cavity case at t=86400 s.

Mirrors plot_zebra_convention_demo.py but adapted for the 0.5L cavity
geometry (L_coupon = 38.1 mm, x in [76.2, 114.3] mm).  Uses the mature
(t=86400 s) dataset.  Primary cavity mode n=2 is selected: peak
wavelength 20.4 mm ≈ L/1.87 fits n=2 most cleanly.

Output: the research repository
"""
from __future__ import annotations
import sys
from pathlib import Path

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

sys.path.insert(0, str(Path(__file__).parent))
from compare_adr049_smoke import (  # noqa: E402
    wall_row_fluid,
    _smooth,
    _running_sigma_zebra,
)

ROOT = Path("/home/andam/scaleFoam/cases/verification/v10b_exp_channel/matrix")
OUT = Path(__file__).parent / "presentations" / "2026-04-17"

CASE = ROOT / "adr049_cavity_0p5L"
COUPON_X0 = 0.0762   # leading edge [m]
COUPON_X1 = 0.1143   # trailing edge [m] — 0.5L: 38.1 mm long
PRIMARY_N = 2        # measured peak λ = 20.4 mm → L/1.87 ≈ L/2
LINE_COLOR = "#2ca02c"
TARGET_T = 86400
WINDOW = 5

# Channel-height candidate scales (from blockMeshDict: yTop=0.00508 m)
H_MM = 5.08          # channel height (fluid gap)
FOUR_H_MM = 4 * H_MM # 4H — candidate for the observed ~20 mm mesoscale

OUT_PNG = OUT / "adr050_zebra_convention_demo_0p5L.png"


def _pick_t(case: Path, target: int = TARGET_T) -> int:
    ts = sorted(
        int(p.name)
        for p in case.iterdir()
        if p.name.isdigit() and (case / p.name / "fluid").exists()
    )
    return min(ts, key=lambda t: abs(t - target))


def main() -> None:
    if not CASE.exists():
        sys.exit(f"ERROR: {CASE} not found")
    t = _pick_t(CASE)
    print(f"0.5L cavity case t = {t} s")

    row = wall_row_fluid(CASE, t)
    x_mm_all = row["x"] * 1e3
    d_um_all = row["scaleThickness"] * 1e6

    m = (row["x"] >= COUPON_X0 - 1e-9) & (row["x"] <= COUPON_X1 + 1e-9)
    x_mm = x_mm_all[m]
    d_um = d_um_all[m]
    order = np.argsort(x_mm)
    x_mm = x_mm[order]
    d_um = d_um[order]

    env = _smooth(d_um, WINDOW)
    sig = _running_sigma_zebra(d_um, WINDOW)

    fig, ax = plt.subplots(figsize=(9, 4.5), dpi=120)

    ax.plot(x_mm, d_um, color="0.65", lw=0.8, label=r"raw $\delta$ (per cell)")
    ax.fill_between(
        x_mm,
        env - sig,
        env + sig,
        color=LINE_COLOR,
        alpha=0.18,
        label=r"envelope $\pm\,\sigma_{\mathrm{zebra}}(\xi)$",
    )
    ax.plot(
        x_mm,
        env,
        color=LINE_COLOR,
        lw=2.0,
        label=f"Paz 2013 5-cell envelope (N={WINDOW // 2})",
    )

    d_bar = float(np.mean(env))
    sig_mean = float(np.mean(sig))
    rel = sig_mean / d_bar * 100.0 if d_bar > 0 else 0.0
    ax.text(
        0.02,
        0.96,
        (
            f"Re$=367$, $q''=52$ kW/m$^2$, $T_b=70$°C, $t=86400$ s\n"
            f"0.5L cavity: $L_{{\\rm coupon}}=38.1$ mm "
            f"(x $\\in$ [76.2, 114.3] mm)\n"
            f"mean envelope $\\bar\\delta = {d_bar:.2f}$ µm\n"
            f"mean $\\sigma_{{\\mathrm{{zebra}}}} = {sig_mean:.3f}$ µm  "
            f"({rel:.1f}% of $\\bar\\delta$)"
        ),
        transform=ax.transAxes,
        va="top",
        ha="left",
        fontsize=9,
        family="sans-serif",
        bbox=dict(facecolor="white", edgecolor="0.7", alpha=0.9),
    )

    ax.set_xlabel("$x$ (mm)  —  coupon leading to trailing edge")
    ax.set_ylabel(r"deposit $\delta$ at wall cell (µm)")
    ax.set_title(
        r"ADR-050 reporting convention (B+C): envelope $\pm\,\sigma_{\mathrm{zebra}}$ band"
        "\n"
        "on 0.5L cavity case (ADR-049 matched grading, Paz 2013 5-cell smoother)",
        fontsize=10,
    )
    ax.grid(True, alpha=0.3)
    ax.set_xlim(COUPON_X0 * 1e3, COUPON_X1 * 1e3)

    L_mm = (COUPON_X1 - COUPON_X0) * 1e3
    x_LE_mm = COUPON_X0 * 1e3
    lam_half = (L_mm / PRIMARY_N) / 2
    for k in range(2 * PRIMARY_N + 1):
        ax.axvline(
            x_LE_mm + k * lam_half, color="tab:orange", lw=0.9, ls="--", alpha=0.55
        )

    # Channel-height overlay: 4H-spaced grid starting from the LE.  If the
    # mesoscale pattern is transverse-mode-set (set by H, not coupon L),
    # the ~20 mm pattern should repeat at 4H intervals regardless of L.
    k = 0
    while x_LE_mm + k * FOUR_H_MM <= COUPON_X1 * 1e3 + 1e-6:
        ax.axvline(
            x_LE_mm + k * FOUR_H_MM, color="tab:purple", lw=1.1, ls="-.",
            alpha=0.75,
        )
        k += 1
    # Half-channel-height marker near the LE for sanity (4H's half)
    ax.axvline(
        x_LE_mm + 2 * H_MM, color="tab:cyan", lw=0.8, ls=":", alpha=0.7
    )

    handles, labels = ax.get_legend_handles_labels()
    handles.append(Line2D([0], [0], color="tab:orange", lw=0.9, ls="--"))
    labels.append(
        fr"$n={PRIMARY_N}$ cavity-mode nodes ($\lambda/2={lam_half:.2f}$ mm, "
        fr"measured peak $\lambda=20.4$ mm)"
    )
    handles.append(Line2D([0], [0], color="tab:purple", lw=1.1, ls="-."))
    labels.append(
        fr"$4H={FOUR_H_MM:.2f}$ mm grid ($H={H_MM}$ mm channel height)"
    )
    handles.append(Line2D([0], [0], color="tab:cyan", lw=0.8, ls=":"))
    labels.append(fr"$2H={2*H_MM:.2f}$ mm (half of $4H$ candidate)")
    ax.legend(handles, labels, loc="lower right", fontsize=8, framealpha=0.9)

    fig.tight_layout()
    OUT.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT_PNG, dpi=120)
    print(f"Wrote {OUT_PNG}")


if __name__ == "__main__":
    main()
