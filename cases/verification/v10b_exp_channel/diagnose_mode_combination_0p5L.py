#!/usr/bin/env python3
"""Mode-combination analysis for the 0.5L cavity envelope at t=86400 s.

Mirrors the n=3 + n=8/10 interference framing from the smoke case.
Decomposes the detrended delta(x) into integer-n standing-wave modes
over the coupon and identifies which two or three modes together
account for most of the ripple power.

Procedure
    1. detrend envelope with cubic baseline
    2. for each integer n in [1, 25], project the signal onto the pair
       of basis functions
            c_n(x) = cos(n π (x-x0)/L)
            s_n(x) = sin(n π (x-x0)/L)
       and compute amplitude A_n = sqrt(a_n^2 + b_n^2).
    3. rank modes by amplitude; take top 3.
    4. reconstruct using only the top-3 modes and compare against
       observed signal + its troughs.
    5. overlay predicted trough positions for each selected n.

Standing-wave convention over [x0, x0+L]: mode n has n half-wavelengths
(zeros at x0 + k L/n for k=0..n, antinodes at midpoints).  A general
admissible mode is amp * sin(n π xi + phi) with phi free.

Output: adr050_mode_combination_0p5L.png
"""
from __future__ import annotations
import sys
from pathlib import Path

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.signal import find_peaks

sys.path.insert(0, str(Path(__file__).parent))
from compare_adr049_smoke import wall_row_fluid, _smooth  # noqa: E402

ROOT = Path("/home/andam/scaleFoam/cases/verification/v10b_exp_channel/matrix")
OUT = Path(__file__).parent / "presentations" / "2026-04-17"
CASE = ROOT / "adr049_cavity_0p5L"
COUPON_X0 = 0.0762
COUPON_X1 = 0.1143
T = 86400
WINDOW = 5
NS_MAX = 25  # number of modes to scan
TOP_K = 3    # plot the top-K modes

OUT_PNG = OUT / "adr050_mode_combination_0p5L.png"


def load() -> tuple[np.ndarray, np.ndarray]:
    row = wall_row_fluid(CASE, T)
    m = (row["x"] >= COUPON_X0 - 1e-9) & (row["x"] <= COUPON_X1 + 1e-9)
    order = np.argsort(row["x"][m])
    return row["x"][m][order] * 1e3, row["scaleThickness"][m][order] * 1e6


def project_modes(
    xi: np.ndarray, y: np.ndarray, ns_max: int
) -> list[dict]:
    """Least-squares projection of y(xi) onto sin(n π xi) for n = 1..ns_max.
    xi in [0,1].  Returns list of dicts with amplitude, phase, and
    reconstruction per mode.
    """
    out = []
    for n in range(1, ns_max + 1):
        c = np.cos(n * np.pi * xi)
        s = np.sin(n * np.pi * xi)
        # Basis is not orthogonal under discrete inner product with
        # finite interval, so use np.linalg.lstsq to get the two
        # coefficients (a, b) for amp * sin(n π xi + phi) decomposition.
        M = np.column_stack([c, s])
        coeffs, *_ = np.linalg.lstsq(M, y, rcond=None)
        a, b = coeffs
        amp = float(np.hypot(a, b))
        # phi: y_n = amp * sin(n π xi + phi) with phi = atan2(a, b)
        phi = float(np.arctan2(a, b))
        recon = amp * np.sin(n * np.pi * xi + phi)
        out.append(dict(n=n, amp=amp, phi=phi, recon=recon))
    return out


def mode_trough_positions(
    x0_mm: float, L_mm: float, n: int, phi: float
) -> list[float]:
    """Return positions (in mm) where amp * sin(n π xi + phi) reaches its
    minimum over xi in [0,1].  Minima at n π xi + phi = -π/2 + 2kπ,
    i.e. xi = (-π/2 - phi + 2kπ) / (n π)."""
    troughs = []
    for k in range(-n, n + 2):
        xi = (-np.pi / 2 - phi + 2 * k * np.pi) / (n * np.pi)
        if 0.0 <= xi <= 1.0:
            troughs.append(x0_mm + xi * L_mm)
    return sorted(troughs)


def main() -> None:
    x_mm, d_um = load()
    L_mm = (COUPON_X1 - COUPON_X0) * 1e3
    x0_mm = COUPON_X0 * 1e3

    env_light = _smooth(d_um, WINDOW)
    coeffs_cubic = np.polyfit(x_mm, env_light, 3)
    baseline = np.polyval(coeffs_cubic, x_mm)
    y = env_light - baseline  # detrended
    xi = (x_mm - x0_mm) / L_mm

    modes = project_modes(xi, y, NS_MAX)
    ranked = sorted(modes, key=lambda m: m["amp"], reverse=True)
    top = ranked[:TOP_K]

    print(f"0.5L cavity at t = {T} s  (L_coupon = {L_mm:.2f} mm)")
    print(f"Total detrended RMS: {y.std():.2f} µm\n")
    print(f"Top 10 modes by amplitude:")
    print(f"{'n':>3}  {'λ=2L/n [mm]':>12}  {'amp [µm]':>10}  "
          f"{'phase [rad]':>12}  {'% variance':>11}")
    total_var = float(np.var(y))
    for m in ranked[:10]:
        var_n = 0.5 * m["amp"] ** 2  # sinusoid variance = amp^2 / 2
        print(f"{m['n']:>3}  {2*L_mm/m['n']:>12.2f}  {m['amp']:>10.2f}"
              f"  {m['phi']:>12.3f}  {100*var_n/total_var:>10.1f}")

    # Reconstruction
    recon_top = sum(m["recon"] for m in top)

    # Observed troughs on detrended signal
    dx = float(np.median(np.diff(x_mm)))
    tr_idx, _ = find_peaks(-y, prominence=0.8, distance=max(1, int(3.0 / dx)))
    trough_x = x_mm[tr_idx]
    trough_y = y[tr_idx]

    fig, axes = plt.subplots(2, 1, figsize=(11, 8.5), dpi=130)

    ax = axes[0]
    ax.axhline(0, color="0.7", lw=0.6)
    ax.plot(x_mm, y, color="0.3", lw=1.5, label=r"detrended $\delta$")
    ax.plot(
        x_mm,
        recon_top,
        color="#d62728",
        lw=1.8,
        ls="-",
        label=f"reconstruction: modes n ∈ {{{', '.join(str(m['n']) for m in top)}}}",
    )
    # Also plot each component
    comp_colors = ["#1f77b4", "#ff7f0e", "#9467bd"]
    for m, c in zip(top, comp_colors):
        ax.plot(
            x_mm,
            m["recon"],
            color=c,
            lw=1.0,
            ls="--",
            alpha=0.8,
            label=f"n={m['n']}, λ={2*L_mm/m['n']:.1f} mm, amp={m['amp']:.1f} µm",
        )
    ax.scatter(
        trough_x, trough_y, marker="v", s=80, color="#2ca02c",
        zorder=5, label=f"observed troughs ({len(trough_x)})",
    )
    res_rms = float((y - recon_top).std())
    ax.set_title(
        f"0.5L cavity at t={T} s — mode decomposition on detrended envelope\n"
        f"top-{TOP_K} explained variance = "
        f"{100*(1 - (y - recon_top).var()/y.var()):.1f}%   "
        f"residual RMS = {res_rms:.2f} µm   total RMS = {y.std():.2f} µm"
    )
    ax.set_xlabel("$x$ (mm)")
    ax.set_ylabel(r"$\delta - \delta_{\rm trend}$ (µm)")
    ax.legend(fontsize=8, loc="best", framealpha=0.9)
    ax.grid(alpha=0.3)

    # Bottom: overlay the predicted troughs from each selected mode
    ax = axes[1]
    ax.axhline(0, color="0.7", lw=0.6)
    ax.plot(x_mm, y, color="0.3", lw=1.5)
    ax.scatter(trough_x, trough_y, marker="v", s=100, color="#2ca02c", zorder=5,
               label=f"observed troughs ({len(trough_x)})")
    for m, c in zip(top, comp_colors):
        tr_pred = mode_trough_positions(x0_mm, L_mm, m["n"], m["phi"])
        for i, xv in enumerate(tr_pred):
            ax.axvline(
                xv, color=c, lw=1.2, ls="--", alpha=0.7,
                label=(f"n={m['n']} predicted troughs" if i == 0 else None),
            )
    ax.set_xlabel("$x$ (mm)")
    ax.set_ylabel(r"$\delta - \delta_{\rm trend}$ (µm)")
    ax.set_title("Predicted trough positions from each top mode (dashed) vs observed (▼)")
    ax.legend(fontsize=8, loc="best", framealpha=0.9)
    ax.grid(alpha=0.3)

    fig.tight_layout()
    OUT.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT_PNG, dpi=130, bbox_inches="tight")
    print(f"\nWrote {OUT_PNG}")


if __name__ == "__main__":
    main()
