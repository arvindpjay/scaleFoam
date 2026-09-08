#!/usr/bin/env python3
"""Growth-rate diagnostic for the coupon-cavity pattern.

Extracts the amplitude of the dominant cavity mode at each hourly snapshot
for both smoke (n=3, lambda = L/3) and archive (n=4, lambda = L/4) cases.
Fits candidate growth laws: exponential, sqrt(t), linear, saturating
logistic.  Reports fit quality (R^2) to identify which growth law the
pattern follows.

Amplitude metric: band-integrated spectral power in [0.85*lam, 1.15*lam]
around the dominant target wavelength, converted to RMS amplitude in um.
This is robust against small wavelength drift and against leakage between
adjacent modes.

Outputs:
    adr050_growth_rate.png
"""
from __future__ import annotations
import sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit

sys.path.insert(0, str(Path(__file__).parent))
from compare_adr049_smoke import (                           # noqa: E402
    wall_row_fluid, _smooth, COUPON_X0, COUPON_X1, SMOKE, ARCHIVE,
)

OUT = Path(__file__).parent / "presentations" / "2026-04-17"
OUT_PNG = OUT / "adr050_growth_rate.png"
W = 5

L_COUPON_MM = (COUPON_X1 - COUPON_X0) * 1e3
# Target wavelength (mm) per case
TARGET = {"smoke": L_COUPON_MM / 3, "archive": L_COUPON_MM / 4}
CASES = {"smoke": SMOKE, "archive": ARCHIVE}


def load(case: Path, t: int) -> tuple[np.ndarray, np.ndarray] | None:
    if not (case / str(t) / "fluid" / "scaleThickness").exists():
        return None
    row = wall_row_fluid(case, t)
    m = (row["x"] >= COUPON_X0) & (row["x"] <= COUPON_X1)
    order = np.argsort(row["x"][m])
    return row["x"][m][order] * 1e3, row["scaleThickness"][m][order] * 1e6


def detrend_poly(x: np.ndarray, y: np.ndarray, order: int = 3) -> np.ndarray:
    return y - np.polyval(np.polyfit(x, y, order), x)


def band_rms_amplitude(x: np.ndarray, y: np.ndarray,
                       lam_target_mm: float, frac: float = 0.15) -> float:
    """RMS amplitude at the target wavelength via band-integrated power."""
    n = len(y)
    dx = float(np.median(np.diff(x)))
    window = np.hanning(n)
    yw = (y - y.mean()) * window
    nfft = int(2 ** np.ceil(np.log2(n * 8)))
    Y = np.fft.rfft(yw, n=nfft)
    freqs = np.fft.rfftfreq(nfft, d=dx)
    power = np.abs(Y) ** 2
    lam_lo, lam_hi = lam_target_mm * (1 - frac), lam_target_mm * (1 + frac)
    f_lo, f_hi = 1.0 / lam_hi, 1.0 / lam_lo
    band = (freqs >= f_lo) & (freqs <= f_hi)
    # Parseval: RMS of band = sqrt(2 * sum(power) / (n * sum(window^2)/n))
    # The Hann window's enbw correction is ~1.5
    enbw = (window ** 2).sum() / window.sum() ** 2 * n
    P_band = power[band].sum()
    rms = np.sqrt(2 * P_band / (nfft / 2) ** 2 * enbw * n)
    return float(rms)


def fit_models(t: np.ndarray, a: np.ndarray) -> dict:
    """Return best-fit parameters and R^2 for four candidate growth laws."""
    mask = (t > 0) & (a > 1e-4)
    t = t[mask]; a = a[mask]
    results = {}

    def r2(y_obs, y_pred):
        ss_res = np.sum((y_obs - y_pred) ** 2)
        ss_tot = np.sum((y_obs - y_obs.mean()) ** 2)
        return 1 - ss_res / ss_tot if ss_tot > 0 else float("nan")

    # Linear: a = c * t
    c_lin, *_ = np.linalg.lstsq(t[:, None], a, rcond=None)
    results["linear"] = dict(c=float(c_lin[0]),
                             fit=float(c_lin[0]) * t,
                             r2=r2(a, float(c_lin[0]) * t))

    # Sqrt: a = c * sqrt(t)
    c_sqrt, *_ = np.linalg.lstsq(np.sqrt(t)[:, None], a, rcond=None)
    results["sqrt"] = dict(c=float(c_sqrt[0]),
                           fit=float(c_sqrt[0]) * np.sqrt(t),
                           r2=r2(a, float(c_sqrt[0]) * np.sqrt(t)))

    # Exponential: a = a0 * exp(sigma * t)
    try:
        p, _ = curve_fit(lambda tt, a0, s: a0 * np.exp(s * tt),
                         t, a, p0=(a[0], 1.0 / (12 * 3600)), maxfev=5000)
        fit_exp = p[0] * np.exp(p[1] * t)
        results["exp"] = dict(a0=float(p[0]), sigma=float(p[1]),
                              fit=fit_exp, r2=r2(a, fit_exp))
    except Exception as e:
        results["exp"] = dict(err=str(e), r2=float("nan"))

    # Logistic (saturating): a = A / (1 + exp(-k (t - t0)))
    try:
        A0 = float(a.max() * 1.1)
        p, _ = curve_fit(lambda tt, A, k, t0: A / (1 + np.exp(-k * (tt - t0))),
                         t, a, p0=(A0, 1.0 / (6 * 3600), 12 * 3600),
                         maxfev=10000)
        fit_log = p[0] / (1 + np.exp(-p[1] * (t - p[2])))
        results["logistic"] = dict(A=float(p[0]), k=float(p[1]),
                                   t0=float(p[2]),
                                   fit=fit_log, r2=r2(a, fit_log))
    except Exception as e:
        results["logistic"] = dict(err=str(e), r2=float("nan"))

    return {"t": t, "a": a, **results}


def main() -> None:
    TIMES = list(range(3600, 86400 + 1, 3600))  # 1..24 h

    all_amps = {}
    for label, case in CASES.items():
        lam = TARGET[label]
        ts, amps = [], []
        for t in TIMES:
            r = load(case, t)
            if r is None:
                continue
            x, d = r
            d_env = _smooth(d, W)
            d_dt  = detrend_poly(x, d_env, 3)
            A = band_rms_amplitude(x, d_dt, lam)
            ts.append(t); amps.append(A)
        all_amps[label] = (np.array(ts, float), np.array(amps, float))

    fig, axes = plt.subplots(1, 2, figsize=(12, 5), dpi=120)

    colors = {"smoke": "tab:blue", "archive": "tab:red"}
    fit_summary = {}
    for label in ("smoke", "archive"):
        t, a = all_amps[label]
        t_h = t / 3600
        fits = fit_models(t, a)
        fit_summary[label] = fits

        for ax in axes:
            ax.plot(t_h, a, "o-", color=colors[label], lw=1.5, ms=6,
                    label=f"{label} ($\\lambda={TARGET[label]:.1f}$ mm)")
        # Overlay best-fit curves on the linear axis
        t_fine = np.linspace(t.min(), t.max(), 200)
        if "exp" in fits and not np.isnan(fits["exp"].get("r2", float("nan"))):
            exp_params = fits["exp"]
            axes[0].plot(t_fine/3600,
                         exp_params["a0"] * np.exp(exp_params["sigma"] * t_fine),
                         ":", color=colors[label], alpha=0.55,
                         label=rf"{label} exp fit ($\sigma = {exp_params['sigma']*3600:.3f}$ h$^{{-1}}$)")

    axes[0].set_xlabel("$t$ (h)")
    axes[0].set_ylabel(r"mode amplitude RMS (µm)")
    axes[0].set_title("Cavity-mode amplitude vs time (linear)")
    axes[0].legend(fontsize=8, loc="upper left")
    axes[0].grid(True, alpha=0.3)

    axes[1].set_yscale("log")
    axes[1].set_xlabel("$t$ (h)")
    axes[1].set_ylabel("mode amplitude RMS (µm, log)")
    axes[1].set_title("Same on log-y — exponential = straight line")
    axes[1].legend(fontsize=8, loc="lower right")
    axes[1].grid(True, which="both", alpha=0.3)

    fig.suptitle("Growth rate of coupon-cavity mode amplitude",
                 fontsize=12)
    fig.tight_layout()
    fig.savefig(OUT_PNG, dpi=120)
    print(f"Wrote {OUT_PNG}")
    print()

    # Summary table
    print(f"{'case':<10s}{'law':<12s}{'R^2':>8s}{'params':>40s}")
    for label, fits in fit_summary.items():
        for law in ("linear", "sqrt", "exp", "logistic"):
            if law not in fits: continue
            f = fits[law]
            r2 = f.get("r2", float("nan"))
            if law == "exp":
                p = f"a0={f.get('a0',0):.3g}, sigma={f.get('sigma',0)*3600:.3f}/h"
            elif law == "logistic":
                p = f"A={f.get('A',0):.2f}, k={f.get('k',0)*3600:.3f}/h, t0={f.get('t0',0)/3600:.2f} h"
            elif law == "linear":
                p = f"c={f.get('c',0)*3600:.4g} µm/h"
            elif law == "sqrt":
                p = f"c={f.get('c',0)*np.sqrt(3600):.4g} µm/√h"
            else:
                p = ""
            print(f"{label:<10s}{law:<12s}{r2:>8.4f}  {p}")


if __name__ == "__main__":
    main()
