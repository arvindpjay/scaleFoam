#!/usr/bin/env python3
"""Two diagnostics for the coupon-length cavity study.

(A) Time evolution — scan every written snapshot (every 3600 s) in the
    0.5L and 1L cases, run the same detrended-FFT pipeline, record
    dominant peak wavelength and detrended RMS.  Plot peak λ(t) and
    RMS(t) with H / 4H reference lines.

(B) Welch-resolved FFT — at mature time (t=86400 s), apply Welch's
    overlap-averaged periodogram to the detrended envelope of each case.
    Segment length half the coupon, 50 % overlap, Hann window.
    Provides a chi-square CI band on the spectral estimate so peaks
    that look "sharp" in a single-shot FFT can be tested for
    statistical significance.

Outputs:
    adr050_time_evolution_0p5L_1L.png
    adr050_welch_spectra_0p5L_1L.png
"""
from __future__ import annotations
import sys
from pathlib import Path

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.signal import welch

sys.path.insert(0, str(Path(__file__).parent))
from compare_adr049_smoke import wall_row_fluid, _smooth  # noqa: E402

ROOT = Path("/home/andam/scaleFoam/cases/verification/v10b_exp_channel/matrix")
OUT = Path(__file__).parent / "presentations" / "2026-04-17"

CASES = [
    dict(
        name="0.5L cavity",
        path=ROOT / "adr049_cavity_0p5L",
        L_mm=38.1,
        x0_mm=76.2,
        x1_mm=114.3,
        color="#2ca02c",
    ),
    dict(
        name="1L baseline",
        path=ROOT / "Re367_q52_T70_adr049_smoke",
        L_mm=76.2,
        x0_mm=76.2,
        x1_mm=152.4,
        color="#1f77b4",
    ),
    dict(
        name="2L cavity",
        path=ROOT / "adr049_cavity_2L",
        L_mm=152.4,
        x0_mm=76.2,
        x1_mm=228.6,
        color="#d62728",
    ),
]

H_MM = 5.08
FOUR_H_MM = 4 * H_MM

SMOOTH_W = 5
DX_MM = 0.2  # mesh Δx


def list_snapshots(case_path: Path) -> list[int]:
    ts = sorted(
        int(p.name)
        for p in case_path.iterdir()
        if p.name.isdigit() and (case_path / p.name / "fluid").exists()
    )
    # drop the +5s "checkpoint" outputs (those are within-macrostep
    # snapshots that duplicate the previous 3600 s interval)
    return [t for t in ts if t % 3600 == 0 and t > 0]


def load_detrended(path: Path, t: int, x0_mm: float, x1_mm: float):
    row = wall_row_fluid(path, t)
    m = (row["x"] >= x0_mm * 1e-3 - 1e-9) & (row["x"] <= x1_mm * 1e-3 + 1e-9)
    order = np.argsort(row["x"][m])
    x = row["x"][m][order] * 1e3
    d = row["scaleThickness"][m][order] * 1e6
    env = _smooth(d, SMOOTH_W)
    base = np.polyval(np.polyfit(x, env, 3), x)
    y = env - base
    return x, y, env.mean()


def fft_peak(x: np.ndarray, y: np.ndarray, pad: int = 8, lam_band=(4.0, 60.0)):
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
    band = (lam >= lam_band[0]) & (lam <= lam_band[1])
    if not band.any():
        return float("nan"), lam, P
    k = int(np.argmax(P[band]))
    return float(lam[band][k]), lam, P


# =========================================================================
# (A) Time evolution
# =========================================================================
def run_time_evolution():
    fig, axes = plt.subplots(2, 1, figsize=(11, 7.5), dpi=130, sharex=True)
    ax_lam, ax_rms = axes

    records = {}
    for c in CASES:
        ts = list_snapshots(c["path"])
        lams = []
        rmss = []
        means = []
        kept_ts = []
        for t in ts:
            try:
                x, y, env_mean = load_detrended(
                    c["path"], t, c["x0_mm"], c["x1_mm"]
                )
            except Exception as e:
                print(f"skip {c['name']} t={t}: {e}")
                continue
            lam_pk, _, _ = fft_peak(x, y, lam_band=(4.0, c["L_mm"] * 1.5))
            lams.append(lam_pk)
            rmss.append(float(y.std()))
            means.append(env_mean)
            kept_ts.append(t)

        ts_arr = np.array(kept_ts) / 3600.0  # hours
        lams = np.array(lams)
        rmss = np.array(rmss)
        means = np.array(means)
        records[c["name"]] = dict(
            t_h=ts_arr, lam=lams, rms=rmss, env=means
        )
        ax_lam.plot(
            ts_arr, lams, "-o", color=c["color"], mfc="white", ms=4,
            label=f"{c['name']} (L={c['L_mm']:.1f} mm)",
        )
        ax_rms.plot(
            ts_arr, rmss, "-o", color=c["color"], mfc="white", ms=4,
            label=c["name"],
        )

    # H-based reference lines
    ax_lam.axhline(H_MM, color="tab:cyan", lw=1, ls=":", alpha=0.8,
                   label=f"H = {H_MM} mm")
    ax_lam.axhline(FOUR_H_MM, color="tab:purple", lw=1.2, ls="-.", alpha=0.8,
                   label=f"4H = {FOUR_H_MM} mm")
    # L/n grids for each case
    for c in CASES:
        for n in (2, 3, 4):
            v = c["L_mm"] / n
            if 4 <= v <= 60:
                ax_lam.axhline(
                    v, color=c["color"], lw=0.6, ls="--", alpha=0.4
                )
                ax_lam.text(
                    0.02, v, f"L/{n} ({c['name'][:3]})",
                    transform=ax_lam.get_yaxis_transform(),
                    fontsize=7, color=c["color"], alpha=0.7, va="bottom",
                )

    ax_lam.set_ylabel("dominant peak $\\lambda$ (mm)")
    ax_lam.set_title(
        "Peak wavelength vs time — does the dominant mode shift as "
        "the pattern saturates?"
    )
    ax_lam.set_yscale("log")
    ax_lam.grid(True, which="both", alpha=0.3)
    ax_lam.legend(fontsize=8, loc="best")

    ax_rms.set_xlabel("time (h)")
    ax_rms.set_ylabel("detrended RMS (µm)")
    ax_rms.set_title(
        "Mesoscale pattern amplitude over time (cubic-detrend RMS)"
    )
    ax_rms.grid(True, alpha=0.3)
    ax_rms.legend(fontsize=8, loc="best")

    fig.tight_layout()
    OUT.mkdir(parents=True, exist_ok=True)
    png = OUT / "adr050_time_evolution_0p5L_1L_2L.png"
    fig.savefig(png, dpi=140, bbox_inches="tight")
    print(f"Wrote {png}")

    # Tabular summary at a few checkpoints
    print("\nPeak λ (mm) and mesoscale RMS (µm) at selected times:")
    print(f"{'case':<15}{'t [h]':>7}{'peak λ [mm]':>13}{'RMS [µm]':>11}{'env_mean':>11}")
    for c in CASES:
        r = records[c["name"]]
        for t_check in (1.0, 6.0, 12.0, 18.0, 24.0):
            idx = int(np.argmin(np.abs(r["t_h"] - t_check)))
            print(
                f"{c['name']:<15}{r['t_h'][idx]:>7.1f}"
                f"{r['lam'][idx]:>13.2f}"
                f"{r['rms'][idx]:>10.2f} "
                f"{r['env'][idx]:>10.2f}"
            )


# =========================================================================
# (B) Welch-resolved FFT at mature time
# =========================================================================
def run_welch():
    T = 72000  # latest common across 0.5L / 1L / 2L (2L still running)
    fig, ax = plt.subplots(figsize=(10, 5.5), dpi=130)

    for c in CASES:
        try:
            x, y, env_mean = load_detrended(c["path"], T, c["x0_mm"], c["x1_mm"])
        except Exception as e:
            print(f"skip {c['name']}: {e}")
            continue
        dx_mm = float(np.median(np.diff(x)))

        # Welch: segment length ≈ half coupon, 50 % overlap.  Clip to a
        # power of 2 for FFT efficiency but also keep within ~half the
        # data length.
        n_data = len(x)
        nperseg = int(2 ** np.floor(np.log2(n_data / 2)))
        nperseg = max(nperseg, 32)
        noverlap = nperseg // 2

        # scipy welch works in physical units: x is the "time" axis here
        # with sampling interval dx_mm mm, so frequency is in 1/mm and
        # wavelength = 1/frequency in mm.
        freqs, Pxx = welch(
            y,
            fs=1.0 / dx_mm,
            nperseg=nperseg,
            noverlap=noverlap,
            window="hann",
            scaling="density",
            detrend=False,  # we already detrended globally
        )
        # Effective number of averaged DoF for a Hann Welch w/ 50% overlap
        # and N_seg segments: DoF ≈ 2 × 36N_seg/19 (Welch 1967 normalised);
        # we approximate with 2 × N_seg here for simplicity.
        n_seg = int((n_data - noverlap) / (nperseg - noverlap))
        dof = max(2, 2 * n_seg)  # conservative estimate
        # chi-square 95% CI multipliers:
        from scipy.stats import chi2
        lo = dof / chi2.ppf(0.975, dof)
        hi = dof / chi2.ppf(0.025, dof)

        lam = 1.0 / np.maximum(freqs, 1e-12)
        band = (lam >= 3.0) & (lam <= c["L_mm"] * 1.5)
        Pn = Pxx[band] / Pxx[band].max()
        lam_b = lam[band]

        ax.semilogx(
            lam_b, Pn, color=c["color"], lw=1.8,
            label=f"{c['name']}  (N_seg={n_seg}, DoF≈{dof})",
        )
        ax.fill_between(
            lam_b,
            Pn * lo,
            Pn * hi,
            color=c["color"],
            alpha=0.18,
        )
        k_pk = int(np.argmax(Pn))
        ax.scatter(
            [lam_b[k_pk]],
            [Pn[k_pk]],
            s=80,
            color=c["color"],
            marker="o",
            zorder=5,
        )
        ax.annotate(
            f"peak λ = {lam_b[k_pk]:.2f} mm",
            xy=(lam_b[k_pk], Pn[k_pk]),
            xytext=(8, 6),
            textcoords="offset points",
            fontsize=9,
            color=c["color"],
        )

    ax.axvline(H_MM, color="tab:cyan", lw=0.8, ls=":",
               label=f"H = {H_MM} mm")
    ax.axvline(FOUR_H_MM, color="tab:purple", lw=1.2, ls="-.",
               label=f"4H = {FOUR_H_MM} mm")
    ax.axvline(2 * H_MM, color="tab:cyan", lw=0.8, ls=":", alpha=0.6)
    ax.set_xlabel("wavelength $\\lambda$ (mm)")
    ax.set_ylabel("Welch PSD (normalised to own peak)")
    ax.set_title(
        f"Welch-resolved spectra at t={T} s — chi-square 95% CI shaded"
    )
    ax.set_xlim(3, 250)
    ax.set_ylim(0, 1.25)
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=9, loc="upper right")

    fig.tight_layout()
    png = OUT / "adr050_welch_spectra_0p5L_1L_2L.png"
    fig.savefig(png, dpi=140, bbox_inches="tight")
    print(f"Wrote {png}")


if __name__ == "__main__":
    run_time_evolution()
    run_welch()
