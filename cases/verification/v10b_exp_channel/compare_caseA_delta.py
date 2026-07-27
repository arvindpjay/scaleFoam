#!/usr/bin/env python3
"""Baseline vs Case A: wall-row deposit envelope and zebra RMS at t=24h."""
import sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).parent))
from compare_adr049_smoke import wall_row_fluid, _smooth  # noqa: E402

OUT = Path("/home/andam/Agents/Claude/PhdResearch/knowledge/presentations/2026-04-18")
OUT.mkdir(parents=True, exist_ok=True)

T = 86400
X0_MM, X1_MM = 76.2, 152.4   # coupon region (1L)
SMOOTH_W = 5

CASES = [
    ("baseline   N=5, N_y=40",
     Path("/home/andam/scaleFoam/cases/verification/v10b_exp_channel/"
          "matrix/Re367_q52_T70_adr049_smoke"), "#1f77b4", "-"),
    ("Case A     depth=0.5mm, N_y=40",
     Path("/home/andam/scaleFoam/cases/verification/v10b_exp_channel/"
          "matrix/m1_chemDepth_Ny40"), "#d62728", "--"),
    ("Case B     depth=0.5mm, N_y=80",
     Path("/home/andam/scaleFoam/cases/verification/v10b_exp_channel/"
          "matrix/m1_chemDepth_Ny80"), "#2ca02c", ":"),
]


def load(path):
    row = wall_row_fluid(path, T)
    m = (row["x"] >= X0_MM * 1e-3 - 1e-9) & (row["x"] <= X1_MM * 1e-3 + 1e-9)
    o = np.argsort(row["x"][m])
    x = row["x"][m][o] * 1000
    d = row["scaleThickness"][m][o] * 1e6
    return x, d


def detrend(x, y, order=3):
    return y - np.polyval(np.polyfit(x, y, order), x)


def fft_peak(x, y, pad=8, lam_band=(4.0, 60.0)):
    n = len(y)
    dx = float(np.median(np.diff(x)))
    win = np.hanning(n)
    yw = (y - y.mean()) * win
    nfft = int(2 ** np.ceil(np.log2(n * pad)))
    Y = np.fft.rfft(yw, n=nfft)
    P = np.abs(Y) ** 2
    f = np.fft.rfftfreq(nfft, d=dx)
    lam = np.where(f > 0, 1.0 / np.maximum(f, 1e-12), np.inf)
    band = (lam >= lam_band[0]) & (lam <= lam_band[1])
    if not band.any():
        return float("nan"), lam, P
    k = int(np.argmax(P[band]))
    return float(lam[band][k]), lam, P


def main():
    fig, axes = plt.subplots(3, 1, figsize=(11, 10), dpi=130)
    ax_env, ax_dt, ax_fft = axes
    rows = []
    for name, path, color, ls in CASES:
        x, d = load(path)
        d_sm = _smooth(d, SMOOTH_W)
        d_raw = d
        y = detrend(x, d_sm)
        lam_pk, lam, P = fft_peak(x, y)
        rms_dt = float(y.std())
        rms_raw = float(detrend(x, d_raw).std())
        rows.append((name, d_sm.mean(), rms_dt, rms_raw, lam_pk, d_sm.max()))

        ax_env.plot(x, d_sm, ls, color=color, lw=1.6,
                    label=f"{name} — mean {d_sm.mean():.1f} µm")
        ax_dt.plot(x, y, ls, color=color, lw=1.3,
                   label=f"{name} — RMS_dt {rms_dt:.2f} µm")
        band = (lam >= 4) & (lam <= 60)
        ax_fft.semilogx(lam[band], P[band] / P[band].max(), ls,
                        color=color, lw=1.6,
                        label=f"{name} — peak λ {lam_pk:.2f} mm")

    for ax in axes[:2]:
        ax.set_xlabel("x (mm)")
        ax.grid(alpha=0.3)
        ax.legend(fontsize=9)
    ax_env.set_ylabel(r"smoothed $\delta$ (µm)")
    ax_env.set_title("Envelope $\\delta_{sm}(x)$ at t = 24 h")
    ax_dt.axhline(0, color="0.6", lw=0.5)
    ax_dt.set_ylabel(r"$\delta - \delta_{\rm trend}$ (µm)")
    ax_dt.set_title("Detrended ripple (cubic baseline removed)")

    # 4H reference
    H_MM = 5.08
    ax_fft.axvline(4 * H_MM, color="tab:purple", ls="-.", lw=1.0,
                   label="4H = 20.3 mm")
    ax_fft.set_xlim(3, 60)
    ax_fft.set_xlabel("wavelength λ (mm)")
    ax_fft.set_ylabel("PSD (normalised)")
    ax_fft.set_title("Detrended FFT — peak wavelength of the ripple")
    ax_fft.grid(True, which="both", alpha=0.3)
    ax_fft.legend(fontsize=9, loc="upper right")

    fig.suptitle(
        "Baseline vs Case A (chemistryDepth=0.5 mm, same N_y=40 mesh) — t=24 h",
        fontsize=12, y=0.995)
    fig.tight_layout()
    out = OUT / "m1_caseA_delta_compare.png"
    fig.savefig(out, bbox_inches="tight")
    print(f"Wrote {out}\n")
    print(f"{'case':<40} {'env_mean':>9} {'RMS_dt':>8} {'RMS_raw':>9} "
          f"{'peak λ':>8} {'δ_max':>8}")
    print("-" * 90)
    for r in rows:
        print(f"{r[0]:<40} {r[1]:>8.2f}µ {r[2]:>7.2f}µ {r[3]:>8.2f}µ "
              f"{r[4]:>7.2f}mm {r[5]:>7.2f}µ")


if __name__ == "__main__":
    main()
