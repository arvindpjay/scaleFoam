#!/usr/bin/env python3
"""Trough-position sweep for the 0.5L cavity envelope at t=86400 s.

Finds actual troughs in the smoothed 0.5L envelope and overlays predicted
trough positions for a range of standing-wave mode numbers n.  If any n
produces orange lines that sit on the observed troughs, that n is the
physical mode.  If no n lines up, the pattern is not a standing wave.

For a standing wave of mode n over a coupon of length L (LE at x0),
extrema occur at

    x_ext(k) = x0 + (k + 1/2) * L / n,   k = 0, 1, ..., n-1

with troughs at even k (standard convention) and peaks at odd k (or vice
versa — phase is a free parameter, so we plot BOTH conventions).

Output: the research repository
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

OUT_PNG = OUT / "adr050_troughs_0p5L.png"


def load() -> tuple[np.ndarray, np.ndarray]:
    row = wall_row_fluid(CASE, T)
    m = (row["x"] >= COUPON_X0 - 1e-9) & (row["x"] <= COUPON_X1 + 1e-9)
    order = np.argsort(row["x"][m])
    return row["x"][m][order] * 1e3, row["scaleThickness"][m][order] * 1e6


def predicted_extrema(
    L_mm: float, x0_mm: float, n: int
) -> tuple[list[float], list[float]]:
    """Return (phase_A_troughs, phase_B_troughs).
    Phase A: troughs at even k in (k+0.5)/n grid.
    Phase B: troughs at odd k (shift by L/(2n)).
    """
    step = L_mm / n
    all_ext = [x0_mm + (k + 0.5) * step for k in range(n)]
    A = [x for i, x in enumerate(all_ext) if i % 2 == 0]
    B = [x for i, x in enumerate(all_ext) if i % 2 == 1]
    return A, B


def main() -> None:
    x_mm, d_um = load()
    # 5-cell envelope (cell-scale smoothed — still contains mesoscale ripple)
    env_light = _smooth(d_um, WINDOW)
    # Mesoscale isolation: subtract cubic polynomial baseline from the
    # 5-cell envelope.  The baseline absorbs the monotone Leveque-like
    # deposition curve; the residual is the standing-wave ripple we want.
    coeffs = np.polyfit(x_mm, env_light, 3)
    baseline = np.polyval(coeffs, x_mm)
    env = env_light - baseline  # detrended signal — oscillates about 0

    dx = float(np.median(np.diff(x_mm)))
    # Trough finder on the DETRENDED signal.  Min separation 4 mm
    # (coarser than cell-scale, finer than coupon length).
    dist = max(1, int(4.0 / dx))
    tr_idx, _ = find_peaks(-env, prominence=0.8, distance=dist)
    pk_idx, _ = find_peaks(env, prominence=0.8, distance=dist)
    trough_x = x_mm[tr_idx]
    trough_y = env[tr_idx]
    peak_x = x_mm[pk_idx]
    peak_y = env[pk_idx]

    print(f"0.5L cavity at t = {T} s  (L_coupon = {COUPON_X1-COUPON_X0:.4f} m)")
    print(f"Observed troughs: {[f'{x:.2f}' for x in trough_x]} mm")
    print(f"Observed peaks:   {[f'{x:.2f}' for x in peak_x]} mm")
    print(f"Observed trough-to-trough spacing: "
          f"{[f'{d:.2f}' for d in np.diff(sorted(trough_x))]} mm")

    L_mm = (COUPON_X1 - COUPON_X0) * 1e3
    x0_mm = COUPON_X0 * 1e3

    ns_to_try = [2, 3, 4, 5, 6, 8]

    fig, axes = plt.subplots(3, 2, figsize=(12, 11), dpi=120, sharex=True, sharey=True)
    axes = axes.flatten()

    for ax, n in zip(axes, ns_to_try):
        ax.axhline(0, color="0.7", lw=0.6)
        ax.plot(x_mm, env, color="#2ca02c", lw=1.7,
                label=r"detrended $\delta - \delta_{\rm trend}$ (cubic baseline)")
        ax.scatter(trough_x, trough_y, marker="v", s=90, color="#1f77b4",
                   zorder=5, label=f"observed troughs ({len(trough_x)})")
        ax.scatter(peak_x, peak_y, marker="^", s=60, color="#d62728",
                   zorder=5, alpha=0.55, label=f"observed peaks ({len(peak_x)})")

        A, B = predicted_extrema(L_mm, x0_mm, n)
        lam = 2 * L_mm / n
        for i, x in enumerate(A):
            ax.axvline(x, color="tab:orange", lw=1.4, ls="--", alpha=0.8,
                       label=("predicted troughs (phase A)" if i == 0 else None))
        for i, x in enumerate(B):
            ax.axvline(x, color="tab:purple", lw=1.4, ls=":", alpha=0.8,
                       label=("predicted troughs (phase B, shifted λ/4)" if i == 0 else None))

        ax.set_title(
            f"$n={n}$  |  $\\lambda = 2L/n = {lam:.2f}$ mm  |  "
            f"step $L/n = {L_mm/n:.2f}$ mm",
            fontsize=10,
        )
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=7, loc="lower right", framealpha=0.9)

    for ax in axes[-2:]:
        ax.set_xlabel("$x$ (mm)")
    for ax in (axes[0], axes[2], axes[4]):
        ax.set_ylabel(r"$\delta - \delta_{\rm trend}$ (µm)")

    fig.suptitle(
        "0.5L cavity envelope at $t=86400$ s — trough alignment test\n"
        "orange dashes (phase A) vs purple dots (phase B) for mode $n$; "
        "look for the $n$ whose lines land on observed troughs (blue ▼)",
        fontsize=11, y=0.995,
    )
    fig.tight_layout()
    OUT.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT_PNG, dpi=130, bbox_inches="tight")
    print(f"\nWrote {OUT_PNG}")

    # Numerical score: for each n, compute mean distance from each observed
    # trough to its nearest predicted trough (over both phase choices).
    print("\nGoodness-of-fit (mean nearest-neighbour distance, observed trough -> predicted):")
    print(f"{'n':>3}  {'λ[mm]':>7}  {'phase A mean':>14}  {'phase B mean':>14}  "
          f"{'best':>6}")
    for n in ns_to_try:
        A, B = predicted_extrema(L_mm, x0_mm, n)
        dA = np.mean([min(abs(tx - a) for a in A) for tx in trough_x]) if A else np.inf
        dB = np.mean([min(abs(tx - b) for b in B) for tx in trough_x]) if B else np.inf
        best = min(dA, dB)
        lam = 2 * L_mm / n
        print(f"{n:>3}  {lam:>7.2f}  {dA:>13.2f} mm  {dB:>13.2f} mm  {best:>5.2f}")


if __name__ == "__main__":
    main()
