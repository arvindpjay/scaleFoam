#!/usr/bin/env python3
"""Compare ripple in downstream tail region (x=110-150 mm) where all three
cases have comparable envelope magnitudes."""
import sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).parent))
from compare_adr049_smoke import wall_row_fluid, _smooth  # noqa: E402

OUT = Path("/home/andam/Agents/Claude/PhdResearch/knowledge/presentations/2026-04-18")
T = 86400
CASES = [
    ("baseline   N=5, N_y=40", Path("/home/andam/scaleFoam/cases/verification/"
     "v10b_exp_channel/matrix/Re367_q52_T70_adr049_smoke"), "#1f77b4", "-"),
    ("Case A     depth=0.5, N_y=40", Path("/home/andam/scaleFoam/cases/"
     "verification/v10b_exp_channel/matrix/m1_chemDepth_Ny40"), "#d62728", "--"),
    ("Case B     depth=0.5, N_y=80", Path("/home/andam/scaleFoam/cases/"
     "verification/v10b_exp_channel/matrix/m1_chemDepth_Ny80"), "#2ca02c", ":"),
]

BANDS = [("full coupon", 76.2, 152.4),
         ("downstream tail", 110.0, 150.0)]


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
        return float("nan")
    return float(lam[band][np.argmax(P[band])])


def load_band(path, x0, x1):
    row = wall_row_fluid(path, T)
    m = (row["x"] >= x0 * 1e-3 - 1e-9) & (row["x"] <= x1 * 1e-3 + 1e-9)
    o = np.argsort(row["x"][m])
    x = row["x"][m][o] * 1000
    d = row["scaleThickness"][m][o] * 1e6
    return x, d


def main():
    print(f"{'case':<28} {'band':<18} {'env':>8} {'RMS_dt':>8} "
          f"{'RMS_raw':>8} {'rip/env':>8} {'peak λ':>8}")
    print("-" * 90)
    for name, path, _, _ in CASES:
        for band_name, x0, x1 in BANDS:
            x, d = load_band(path, x0, x1)
            if len(x) < 10:
                continue
            d_sm = _smooth(d, 5)
            y_dt = detrend(x, d_sm)
            y_raw = detrend(x, d)
            env = d_sm.mean()
            rms_dt = float(y_dt.std())
            rms_raw = float(y_raw.std())
            lam = fft_peak(x, y_dt)
            frac = rms_dt / max(env, 1e-9) * 100
            print(f"{name:<28} {band_name:<18} {env:>7.2f}µ "
                  f"{rms_dt:>7.2f}µ {rms_raw:>7.2f}µ {frac:>7.1f}% "
                  f"{lam:>7.2f}mm")
    # downstream tail zoom figure
    fig, (ax_env, ax_dt) = plt.subplots(2, 1, figsize=(11, 6.5), dpi=130)
    for name, path, color, ls in CASES:
        x, d = load_band(path, 110.0, 150.0)
        d_sm = _smooth(d, 5)
        y_dt = detrend(x, d_sm)
        ax_env.plot(x, d_sm, ls, color=color, lw=1.6, label=f"{name} (mean {d_sm.mean():.1f}µ)")
        ax_dt.plot(x, y_dt, ls, color=color, lw=1.3,
                   label=f"{name}  RMS={y_dt.std():.2f}µ ({y_dt.std()/max(d_sm.mean(),1e-9)*100:.1f}%)")
    ax_env.set_ylabel(r"smoothed $\delta$ (µm)")
    ax_env.set_title("Downstream tail zoom (x = 110–150 mm) — envelope")
    ax_env.grid(alpha=0.3)
    ax_env.legend(fontsize=9)
    ax_dt.axhline(0, color="0.6", lw=0.5)
    ax_dt.set_xlabel("x (mm)")
    ax_dt.set_ylabel(r"$\delta - \delta_{\rm trend}$ (µm)")
    ax_dt.set_title("Detrended ripple (cubic baseline removed)")
    ax_dt.grid(alpha=0.3)
    ax_dt.legend(fontsize=9)
    fig.tight_layout()
    out = OUT / "m1_tailband_compare.png"
    fig.savefig(out, bbox_inches="tight")
    print(f"\nWrote {out}")


if __name__ == "__main__":
    main()
