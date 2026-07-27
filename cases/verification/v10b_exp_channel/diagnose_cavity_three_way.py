#!/usr/bin/env python3
"""Three-way cavity-mode falsification at the latest common sim time.

Compares the axial delta(x) pattern across three cases with different
coupon lengths L_coupon:

    case                                   L_coupon (mm)   x_range (mm)
    Re367_q52_T70_adr049_smoke              76.2           76.2 - 152.4
    adr049_cavity_0p5L                      38.1           76.2 - 114.3
    adr049_cavity_2L                       152.4           76.2 - 228.6

Hypothesis (cavity-mode): dominant spectral peak scales with L_coupon,
so peak at lambda ~ L_coupon/n with n an integer mode number.

Null hypothesis: dominant peak lies at a geometry-independent scale
(cell size, BL thickness, advective scale) and is identical in mm
across all three cases, regardless of L_coupon.

Procedure:
    1. load smoothed wall-row delta_env(x) at t = T_COMMON in each case
    2. detrend with cubic polynomial baseline
    3. Hann window + zero-padded FFT; power vs wavelength (mm)
    4. plot all three spectra on one axis, normalised to own peak
    5. overlay L_coupon/n candidate lines for each case (coloured by case)
    6. print dominant peaks and test: do they match L_coupon/n?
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

ROOT = Path(__file__).resolve().parent / "matrix"
OUT = Path(
    "/home/andam/Agents/Claude/PhdResearch/knowledge/presentations/2026-04-17"
)
OUT.mkdir(parents=True, exist_ok=True)

# Common sim time: mature 24 h snapshot, available in all three cases.
T_COMMON = 86400
SMOOTH_W = 1  # raw: no smoothing

CASES = [
    {
        "name": "0.5L cavity",
        "path": ROOT / "adr049_cavity_0p5L",
        "L_mm": 38.1,
        "x0_mm": 76.2,
        "x1_mm": 114.3,
        "color": "#2ca02c",
    },
    {
        "name": "1L baseline",
        "path": ROOT / "Re367_q52_T70_adr049_smoke",
        "L_mm": 76.2,
        "x0_mm": 76.2,
        "x1_mm": 152.4,
        "color": "#1f77b4",
    },
    {
        "name": "2L cavity",
        "path": ROOT / "adr049_cavity_2L",
        "L_mm": 152.4,
        "x0_mm": 76.2,
        "x1_mm": 228.6,
        "color": "#d62728",
    },
]


def load_coupon(path: Path, t: int, x0_mm: float, x1_mm: float):
    row = wall_row_fluid(path, t)
    m = (row["x"] >= x0_mm * 1e-3 - 1e-9) & (row["x"] <= x1_mm * 1e-3 + 1e-9)
    order = np.argsort(row["x"][m])
    x_mm = row["x"][m][order] * 1e3
    d_um = row["scaleThickness"][m][order] * 1e6
    return x_mm, d_um


def detrend(x, y, order=3):
    c = np.polyfit(x, y, order)
    return y - np.polyval(c, x)


def power_spectrum(x, y, pad=8):
    n = len(y)
    dx = float(np.median(np.diff(x)))
    win = np.hanning(n)
    yw = (y - y.mean()) * win
    nfft = int(2 ** np.ceil(np.log2(n * pad)))
    Y = np.fft.rfft(yw, n=nfft)
    P = np.abs(Y) ** 2
    f = np.fft.rfftfreq(nfft, d=dx)
    with np.errstate(divide="ignore"):
        lam = np.where(f > 0, 1.0 / f, np.inf)
    return lam, P


def main() -> int:
    data = []
    for c in CASES:
        x, d = load_coupon(c["path"], T_COMMON, c["x0_mm"], c["x1_mm"])
        d_sm = _smooth(d, SMOOTH_W)
        d_dt = detrend(x, d_sm, 3)
        lam, P = power_spectrum(x, d_dt)

        band = (lam >= 0.5) & (lam <= max(c["L_mm"] * 1.5, 60))
        # dominant wavelength in that band
        if band.any():
            k_peak = int(np.argmax(P[band]))
            lam_peak = float(lam[band][k_peak])
        else:
            lam_peak = float("nan")

        entry = {
            **c,
            "x_mm": x,
            "d_um": d,
            "d_sm": d_sm,
            "d_dt": d_dt,
            "lam": lam,
            "P": P,
            "lam_peak_mm": lam_peak,
            "rms_dt": float(d_dt.std()),
            "mean_env": float(d_sm.mean()),
        }
        data.append(entry)

    fig, axes = plt.subplots(3, 1, figsize=(11, 10), dpi=120)

    # Panel 1: raw envelope over x
    ax = axes[0]
    for c in data:
        ax.plot(
            c["x_mm"],
            c["d_sm"],
            color=c["color"],
            lw=1.5,
            label=f"{c['name']}  (L={c['L_mm']:.1f} mm, "
                  f"mean={c['mean_env']:.1f} µm)",
        )
    ax.set_xlabel("$x$ (mm)")
    ax.set_ylabel(r"smoothed $\delta$ (µm)")
    ax.set_title(
        f"Wall-row scaleThickness at t = {T_COMMON} s "
        f"(coupon region only; RAW, no smoothing)"
    )
    ax.legend(loc="best", fontsize=9)
    ax.grid(True, alpha=0.3)

    # Panel 2: detrended signals (cavity-mode ripple isolated)
    ax = axes[1]
    for c in data:
        ax.plot(
            c["x_mm"],
            c["d_dt"],
            color=c["color"],
            lw=1.3,
            label=f"{c['name']}   RMS={c['rms_dt']:.2f} µm "
                  f"({100*c['rms_dt']/c['mean_env']:.1f}% of env.)",
        )
    ax.axhline(0, color="0.5", lw=0.5)
    ax.set_xlabel("$x$ (mm)")
    ax.set_ylabel(r"$\delta - \delta_{\rm trend}$ (µm)")
    ax.set_title("Detrended signals (cubic baseline removed)")
    ax.legend(loc="best", fontsize=9)
    ax.grid(True, alpha=0.3)

    # Panel 3: power spectra
    ax = axes[2]
    for c in data:
        band = (c["lam"] >= 0.5) & (c["lam"] <= max(c["L_mm"] * 1.5, 60))
        Pn = c["P"] / c["P"][band].max()
        ax.semilogx(
            c["lam"][band],
            Pn[band],
            color=c["color"],
            lw=1.5,
            label=f"{c['name']}  peak λ = {c['lam_peak_mm']:.2f} mm",
        )
        # overlay L_coupon/n harmonics for this case
        for n_mode in (2, 3, 4, 5, 6, 8, 10):
            lam_n = c["L_mm"] / n_mode
            if 0.5 <= lam_n <= 100:
                ax.axvline(lam_n, color=c["color"], lw=0.5, ls=":", alpha=0.4)
                ax.text(
                    lam_n,
                    1.18,
                    f"{c['name'][0]}/{n_mode}",
                    rotation=90,
                    va="top",
                    ha="right",
                    fontsize=6,
                    color=c["color"],
                    alpha=0.6,
                )

    # geometry-independent candidates
    DX = 0.2  # cell size
    NYQUIST = 2 * DX
    DELTA_C = 0.33  # BL thickness
    for lam_c, label in [
        (NYQUIST, f"Nyquist 2Δx={NYQUIST} mm"),
        (DELTA_C, f"δ_BL={DELTA_C} mm"),
    ]:
        ax.axvline(lam_c, color="black", lw=0.8, ls="--", alpha=0.6)
        ax.text(
            lam_c,
            1.05,
            label,
            rotation=90,
            va="bottom",
            ha="right",
            fontsize=7,
            color="black",
        )

    ax.set_xlim(0.3, 250)
    ax.set_ylim(0, 1.25)
    ax.set_xlabel("wavelength λ (mm)")
    ax.set_ylabel("power (normalised to own peak)")
    ax.set_title(
        "Power spectra — cavity-mode hypothesis predicts peak ∝ L_coupon, "
        "null predicts geometry-independent peak"
    )
    ax.legend(loc="upper left", fontsize=9)
    ax.grid(True, alpha=0.3, which="both")

    fig.suptitle(
        f"Three-way cavity-mode test — t = {T_COMMON} s (mature)",
        fontsize=12,
        y=0.995,
    )
    fig.tight_layout()
    out_png = OUT / f"cavity_three_way_t{T_COMMON}_raw.png"
    fig.savefig(out_png, dpi=140, bbox_inches="tight")
    print(f"Wrote {out_png}")

    # Verdict printout
    print()
    print(f"{'case':<15} {'L [mm]':>8} {'peak λ':>8} {'λ/L':>8} {'RMS_dt':>8} {'RMS/env':>8}")
    print("-" * 62)
    for c in data:
        ratio = c["lam_peak_mm"] / c["L_mm"]
        print(
            f"{c['name']:<15} {c['L_mm']:>8.1f} {c['lam_peak_mm']:>8.2f} "
            f"{ratio:>8.3f} {c['rms_dt']:>7.2f}µ "
            f"{100*c['rms_dt']/c['mean_env']:>7.2f}%"
        )

    print()
    # Falsification test
    peaks = [c["lam_peak_mm"] for c in data]
    Ls = [c["L_mm"] for c in data]
    rel_peak_spread = (max(peaks) - min(peaks)) / np.mean(peaks)
    rel_L_spread = (max(Ls) - min(Ls)) / np.mean(Ls)
    print(f"Relative spread of peak λ across cases: {100*rel_peak_spread:.1f}%")
    print(f"Relative spread of L_coupon across cases: {100*rel_L_spread:.1f}%")
    if rel_peak_spread < 0.15:
        print("VERDICT: peak λ is GEOMETRY-INDEPENDENT → cavity-mode hypothesis FALSIFIED")
    elif abs(rel_peak_spread - rel_L_spread) / rel_L_spread < 0.2:
        print("VERDICT: peak λ scales with L_coupon → cavity-mode hypothesis CONFIRMED")
    else:
        print("VERDICT: peak λ varies with geometry but not proportional to L "
              "→ mixed; needs higher-resolution / later-time test")

    return 0


if __name__ == "__main__":
    sys.exit(main())
