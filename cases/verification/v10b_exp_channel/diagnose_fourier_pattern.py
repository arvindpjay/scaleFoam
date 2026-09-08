#!/usr/bin/env python3
"""Fourier analysis of the delta(x) pattern in smoke and archive at t=86400 s.

Procedure:
    1. load smoothed envelope delta_env(x) (5-cell moving average)
    2. detrend: subtract a polynomial fit (order 3) so we study the
       deviation from the smooth Leveque-like base profile
    3. Hann-window and FFT (zero-padded for finer frequency resolution)
    4. plot power spectrum vs wavelength (mm)
    5. overlay candidate physical length scales as vertical lines

Candidate physical length scales:
    - cell size Delta_x = 0.2 mm (Nyquist = 2 Delta_x = 0.4 mm)
    - wall BL thickness delta_c(x=mid-coupon) ~ 0.33 mm (wall-normal;
      included as reference even though it is not an axial scale)
    - advective residence length at bulk velocity u ~ 29 mm/s over one
      chemistry time step (depends on foulingPseudoCFL macro step)
    - coupon length L_coupon = 76.2 mm (fundamental mode)
    - entry-coarse block length L_entry = 71.2 mm (in smoke, any
      residual phase perturbation from LE)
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
    wall_row_fluid, _smooth, COUPON_X0, COUPON_X1, SMOKE, ARCHIVE,
)

OUT = Path(__file__).parent / "presentations" / "2026-04-17"
OUT_PNG = OUT / "adr050_fourier_spectrum.png"
T = 86400
W = 5

# Physical length candidates for overlay (mm)
DX         = 0.200
NYQUIST    = 2 * DX
DELTA_C    = 0.33        # wall-normal BL thickness at mid-coupon
L_COUPON   = 76.2
ENTRY_OFFSET = 71.2 + 76.2 - COUPON_X0*1e3   # entry-fine block span


def load(case: Path, t: int) -> tuple[np.ndarray, np.ndarray]:
    row = wall_row_fluid(case, t)
    m = (row["x"] >= COUPON_X0) & (row["x"] <= COUPON_X1)
    order = np.argsort(row["x"][m])
    return row["x"][m][order] * 1e3, row["scaleThickness"][m][order] * 1e6


def detrend_poly(x: np.ndarray, y: np.ndarray, order: int = 3) -> np.ndarray:
    """Subtract a polynomial fit — keeps the mesoscale ripple,
    removes the smooth Leveque-like envelope."""
    coeffs = np.polyfit(x, y, order)
    return y - np.polyval(coeffs, x)


def power_spectrum(x: np.ndarray, y: np.ndarray, pad: int = 8) -> tuple[np.ndarray, np.ndarray]:
    """Hann-windowed zero-padded FFT.  Returns wavelength (mm) and power."""
    n = len(y)
    dx = float(np.median(np.diff(x)))
    window = np.hanning(n)
    yw = (y - y.mean()) * window
    nfft = int(2 ** np.ceil(np.log2(n * pad)))
    Y = np.fft.rfft(yw, n=nfft)
    power = np.abs(Y) ** 2
    freqs = np.fft.rfftfreq(nfft, d=dx)  # cycles per mm
    with np.errstate(divide="ignore"):
        wavelengths = np.where(freqs > 0, 1.0 / freqs, np.inf)
    return wavelengths, power


def main() -> None:
    xs, ds = load(SMOKE,   T); ds_sm = _smooth(ds, W); ds_dt = detrend_poly(xs, ds_sm, 3)
    xa, da = load(ARCHIVE, T); da_sm = _smooth(da, W); da_dt = detrend_poly(xa, da_sm, 3)

    ws, Ps = power_spectrum(xs, ds_dt)
    wa, Pa = power_spectrum(xa, da_dt)

    # Normalize spectra to their peak for easy comparison
    Ps_n = Ps / Ps.max()
    Pa_n = Pa / Pa.max()

    fig, axes = plt.subplots(2, 1, figsize=(11, 8), dpi=120)

    # ---- (top) the detrended signals in x-space -------------
    axes[0].plot(xs, ds_dt, color="tab:blue", lw=1.6,
                 label=f"smoke (ADR-049 matched), RMS={ds_dt.std():.2f} µm")
    axes[0].plot(xa, da_dt, color="tab:red",  lw=1.6,
                 label=f"archive (stepped),       RMS={da_dt.std():.2f} µm")
    axes[0].axhline(0, color="0.5", lw=0.5)
    axes[0].set_xlabel("$x$ (mm)")
    axes[0].set_ylabel(r"$\delta - \delta_\mathrm{trend}$ (µm)")
    axes[0].set_title("Detrended delta(x) (cubic-polynomial baseline removed)")
    axes[0].legend(loc="upper right", fontsize=9)
    axes[0].grid(True, alpha=0.3)

    # ---- (bottom) power spectrum vs wavelength --------------
    # Restrict to plottable window: wavelength 0.5 to 100 mm
    band = (ws >= 0.5) & (ws <= 100)
    bana = (wa >= 0.5) & (wa <= 100)
    axes[1].semilogx(ws[band], Ps_n[band], color="tab:blue", lw=1.6,
                     label="smoke (matched)")
    axes[1].semilogx(wa[bana], Pa_n[bana], color="tab:red",  lw=1.6,
                     label="archive (stepped)")

    # Candidate physical scales — emphasise coupon-cavity modes L_coupon/n
    candidates = [
        (NYQUIST,  "Nyquist 2Δx",         "0.5"),
    ]
    # Standing-wave harmonics of the coupon cavity
    for n in (2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 15):
        candidates.append((L_COUPON / n, f"$L/{n}$", "0.3"))
    # Dominant archive peak highlight
    peak_ar_idx = int(np.argmax(Pa_n[bana]))
    peak_ar_w   = float(wa[bana][peak_ar_idx])
    peak_sm_idx = int(np.argmax(Ps_n[band]))
    peak_sm_w   = float(ws[band][peak_sm_idx])
    candidates.extend([
        (peak_ar_w, f"archive peak = {peak_ar_w:.1f} mm", "tab:red"),
        (peak_sm_w, f"smoke peak   = {peak_sm_w:.1f} mm", "tab:blue"),
    ])
    for wval, label, col in candidates:
        axes[1].axvline(wval, color=col, lw=0.8, ls="--", alpha=0.9)
        axes[1].text(wval, 1.05, label, rotation=90,
                     va="bottom", ha="right", fontsize=8, color=col)
    axes[1].set_xlim(0.5, 100)
    axes[1].set_ylim(0, 1.25)
    axes[1].set_xlabel("wavelength (mm)")
    axes[1].set_ylabel("power (normalised to own peak)")
    axes[1].set_title("Power spectrum of detrended delta(x) — identify dominant wavelength")
    axes[1].legend(loc="upper right", fontsize=9)
    axes[1].grid(True, alpha=0.3, which="both")

    fig.tight_layout()
    fig.savefig(OUT_PNG, dpi=120)
    print(f"Wrote {OUT_PNG}")

    # Numerical summary
    print()
    print(f"Smoke   dominant wavelength: {peak_sm_w:.2f} mm  "
          f"(RMS detrended = {ds_dt.std():.2f} µm, {ds_dt.std()/ds_sm.mean()*100:.1f}% of env.)")
    print(f"Archive dominant wavelength: {peak_ar_w:.2f} mm  "
          f"(RMS detrended = {da_dt.std():.2f} µm, {da_dt.std()/da_sm.mean()*100:.1f}% of env.)")

    # Secondary peaks (top 5 local maxima in each)
    from scipy.signal import find_peaks
    for label, w, P in [("SMOKE", ws, Ps_n), ("ARCHIVE", wa, Pa_n)]:
        mask = (w >= 1.0) & (w <= 60)
        idx_peaks, _ = find_peaks(P[mask], prominence=0.05)
        top5 = sorted([(P[mask][i], w[mask][i]) for i in idx_peaks],
                      reverse=True)[:5]
        print(f"{label} top spectral peaks (wavelength mm, normalised power):")
        for p, wv in top5:
            print(f"  {wv:6.2f} mm   p={p:.3f}")


if __name__ == "__main__":
    main()
