#!/usr/bin/env python3
"""Saturation diagnostic for ADR-050 pattern amplitudes.

Checks whether the cell-scale zebra RMS (sigma_zebra) and the cavity-mode
amplitude (band-integrated RMS at lambda = L/n) have actually reached
asymptotic values at t = 24 h, or whether both are still growing.

For each metric, fits a logistic A/(1+exp(-k(t-t0))) with scipy.curve_fit
covariance, propagates the 1-sigma uncertainty on A_inf, and reports:

    current / A_inf
    remaining = (A_inf - current) / A_inf
    CI: A_inf +/- sigma_A

Also plots delta_bar(t) (envelope mean) as a linear check -- envelope is
expected to grow monotonically without saturation over 24 h.

Outputs:
    adr050_saturation.png
    saturation_report.txt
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
    wall_row_fluid, COUPON_X0, COUPON_X1, SMOKE, ARCHIVE,
)
from diagnose_growth_rate import (                           # noqa: E402
    band_rms_amplitude, detrend_poly, load,
)
from compare_adr049_smoke import _smooth  # noqa: E402

OUT = Path(__file__).parent / "presentations" / "2026-04-17"
OUT_PNG = OUT / "adr050_saturation.png"
OUT_TXT = OUT / "saturation_report.txt"
W = 5

L_COUPON_MM = (COUPON_X1 - COUPON_X0) * 1e3
TARGET = {"smoke": L_COUPON_MM / 3, "archive": L_COUPON_MM / 4}
CASES = {"smoke": SMOKE, "archive": ARCHIVE}


def logistic(t, A, k, t0):
    return A / (1.0 + np.exp(-k * (t - t0)))


def fit_logistic_with_ci(t: np.ndarray, y: np.ndarray):
    """Return (A, sigmaA, k, t0, y_fit, y_lo, y_hi) or None on failure."""
    mask = (t > 0) & (y > 1e-4)
    t = t[mask]; y = y[mask]
    if len(t) < 5:
        return None
    p0 = (float(y.max() * 1.1), 1.0 / (6 * 3600), 12 * 3600)
    try:
        popt, pcov = curve_fit(logistic, t, y, p0=p0, maxfev=20000)
        A, k, t0 = popt
        sigmaA = float(np.sqrt(pcov[0, 0]))
        # 1-sigma envelope from Monte Carlo on parameter covariance
        rng = np.random.default_rng(0)
        draws = rng.multivariate_normal(popt, pcov, size=400)
        tt = np.linspace(t.min(), t.max() * 1.4, 200)
        ys = np.array([logistic(tt, *p) for p in draws])
        y_lo = np.percentile(ys, 16, axis=0)
        y_hi = np.percentile(ys, 84, axis=0)
        return dict(t=t, y=y, A=float(A), sigmaA=sigmaA,
                    k=float(k), t0=float(t0),
                    tt=tt, y_fit=logistic(tt, *popt),
                    y_lo=y_lo, y_hi=y_hi)
    except Exception:
        return None


def series_for_case(case: Path, lam_mm: float, times):
    """Return dict of arrays: t, sigma_zebra, delta_bar, ratio, cavity_amp."""
    ts, sig_z, dbar, cav = [], [], [], []
    for t in times:
        r = load(case, t)
        if r is None:
            continue
        x, d = r
        d_env = _smooth(d, W)
        resid = d - d_env
        sz = float(np.std(resid))
        mean_env = float(np.mean(d_env))
        d_dt = detrend_poly(x, d_env, 3)
        cav_amp = band_rms_amplitude(x, d_dt, lam_mm)
        ts.append(t); sig_z.append(sz); dbar.append(mean_env); cav.append(cav_amp)
    return dict(t=np.array(ts, float), sigma_zebra=np.array(sig_z),
                delta_bar=np.array(dbar), cavity=np.array(cav))


def main() -> None:
    TIMES = list(range(3600, 86400 + 1, 3600))

    data = {}
    for label, case in CASES.items():
        data[label] = series_for_case(case, TARGET[label], TIMES)

    fig, axes = plt.subplots(2, 2, figsize=(13, 9), dpi=120)
    colors = {"smoke": "tab:blue", "archive": "tab:red"}

    report_lines = []

    def report(s): print(s); report_lines.append(s)

    report(f"{'=' * 70}")
    report("ADR-050 saturation check (smoke + archive, t = 1..24 h)")
    report(f"{'=' * 70}")

    # Panel (0,0): sigma_zebra(t) [cell-scale]
    ax = axes[0, 0]
    for label, d in data.items():
        t_h = d["t"] / 3600
        ax.plot(t_h, d["sigma_zebra"], "o", color=colors[label], ms=6,
                label=f"{label}")
        fit = fit_logistic_with_ci(d["t"], d["sigma_zebra"])
        if fit:
            ax.plot(fit["tt"] / 3600, fit["y_fit"], "-",
                    color=colors[label], lw=1.4, alpha=0.85)
            ax.fill_between(fit["tt"] / 3600, fit["y_lo"], fit["y_hi"],
                            color=colors[label], alpha=0.15)
            ax.axhline(fit["A"], color=colors[label], ls=":", lw=0.8, alpha=0.7)
            rem = (fit["A"] - d["sigma_zebra"][-1]) / fit["A"] * 100
            report(f"\n[{label}] sigma_zebra (cell-scale raw-envelope RMS, um)")
            report(f"   current (t=24h) : {d['sigma_zebra'][-1]:7.3f} um")
            report(f"   A_inf           : {fit['A']:7.3f} +/- {fit['sigmaA']:.3f} um")
            report(f"   current / A_inf : {d['sigma_zebra'][-1]/fit['A']*100:5.1f} %")
            report(f"   remaining       : {rem:5.1f} %")
            report(f"   t0 / k          : {fit['t0']/3600:.2f} h, {fit['k']*3600:.3f} /h")
    ax.set_xlabel("$t$ (h)")
    ax.set_ylabel(r"$\sigma_\mathrm{zebra}$ (µm)")
    ax.set_title(r"Cell-scale stripe RMS (raw $-$ 5-cell envelope)")
    ax.grid(True, alpha=0.3); ax.legend(fontsize=9)

    # Panel (0,1): sigma_zebra / delta_bar
    ax = axes[0, 1]
    for label, d in data.items():
        t_h = d["t"] / 3600
        ratio = d["sigma_zebra"] / d["delta_bar"] * 100
        ax.plot(t_h, ratio, "o-", color=colors[label], ms=5, lw=1.2,
                label=f"{label}")
        report(f"\n[{label}] sigma_zebra / delta_bar ratio at t=24h: "
               f"{ratio[-1]:.2f} %")
    ax.set_xlabel("$t$ (h)")
    ax.set_ylabel(r"$\sigma_\mathrm{zebra}/\bar{\delta}$ (%)")
    ax.set_title("Relative stripe amplitude (target ≤ 3 %)")
    ax.axhline(3.0, color="k", ls="--", lw=0.8, alpha=0.5)
    ax.grid(True, alpha=0.3); ax.legend(fontsize=9)

    # Panel (1,0): cavity amp with fit + CI
    ax = axes[1, 0]
    for label, d in data.items():
        t_h = d["t"] / 3600
        ax.plot(t_h, d["cavity"], "o", color=colors[label], ms=6,
                label=f"{label} ($\\lambda={TARGET[label]:.1f}$ mm)")
        fit = fit_logistic_with_ci(d["t"], d["cavity"])
        if fit:
            ax.plot(fit["tt"] / 3600, fit["y_fit"], "-",
                    color=colors[label], lw=1.4, alpha=0.85)
            ax.fill_between(fit["tt"] / 3600, fit["y_lo"], fit["y_hi"],
                            color=colors[label], alpha=0.15)
            ax.axhline(fit["A"], color=colors[label], ls=":", lw=0.8, alpha=0.7)
            rem = (fit["A"] - d["cavity"][-1]) / fit["A"] * 100
            report(f"\n[{label}] cavity-mode amplitude RMS (band-integrated, um)")
            report(f"   current (t=24h) : {d['cavity'][-1]:7.3f} um")
            report(f"   A_inf           : {fit['A']:7.3f} +/- {fit['sigmaA']:.3f} um")
            report(f"   current / A_inf : {d['cavity'][-1]/fit['A']*100:5.1f} %")
            report(f"   remaining       : {rem:5.1f} %")
            report(f"   t0 / k          : {fit['t0']/3600:.2f} h, {fit['k']*3600:.3f} /h")
    ax.set_xlabel("$t$ (h)")
    ax.set_ylabel(r"cavity-mode RMS (µm)")
    ax.set_title("Cavity-mode amplitude with 1-$\\sigma$ CI on $A_\\infty$")
    ax.grid(True, alpha=0.3); ax.legend(fontsize=9)

    # Panel (1,1): envelope mean (linear check)
    ax = axes[1, 1]
    for label, d in data.items():
        t_h = d["t"] / 3600
        ax.plot(t_h, d["delta_bar"], "o-", color=colors[label], ms=5, lw=1.2,
                label=f"{label}")
    ax.set_xlabel("$t$ (h)")
    ax.set_ylabel(r"$\bar{\delta}$ (µm)")
    ax.set_title("Envelope mean (linear growth expected over 24 h)")
    ax.grid(True, alpha=0.3); ax.legend(fontsize=9)

    fig.suptitle("ADR-050 amplitude saturation (smoke vs archive, 1-24 h)",
                 fontsize=13)
    fig.tight_layout()
    fig.savefig(OUT_PNG, dpi=120)
    report(f"\nWrote {OUT_PNG}")

    OUT_TXT.write_text("\n".join(report_lines) + "\n")
    report(f"Wrote {OUT_TXT}")


if __name__ == "__main__":
    main()
