#!/usr/bin/env python3
"""Absolute-x overlap comparison across the three cavity cases.

All three share the coupon leading edge at x = 76.2 mm.  The first
38.1 mm downstream (x in [76.2, 114.3] mm) is reactive coupon in ALL
three geometries.  Because inlet U, q'' density, mesh density, Re,
and H are bit-identical across the three cases, LOCAL physics
(cell-scale transport, transverse 4H modes) must produce identical
delta(x) in that overlap window at the same absolute x.  INTEGRATED
history (cumulative depletion, thermal entrance development) would
introduce a divergence that grows with x.

This script plots delta(x) and detrended delta(x) on a common absolute
x axis for:
  - t = 25200 s (three-way, earliest where 2L exists)
  - t = 86400 s (two-way 0.5L vs 1L, mature)

Output: adr050_absolute_x_overlap.png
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

ROOT = Path("/home/andam/scaleFoam/cases/verification/v10b_exp_channel/matrix")
OUT = Path(__file__).parent / "presentations" / "2026-04-17"

CASES = [
    dict(name="0.5L cavity",  path=ROOT / "adr049_cavity_0p5L",
         L_mm=38.1,  x1_mm=114.3, color="#2ca02c"),
    dict(name="1L baseline",  path=ROOT / "Re367_q52_T70_adr049_smoke",
         L_mm=76.2,  x1_mm=152.4, color="#1f77b4"),
    dict(name="2L cavity",    path=ROOT / "adr049_cavity_2L",
         L_mm=152.4, x1_mm=228.6, color="#d62728"),
]
LE_MM = 76.2
OVERLAP_XMAX_MM = 114.3  # common coupon-containing x range
H_MM = 5.08
FOUR_H_MM = 4 * H_MM
WINDOW = 5


def load(case_path: Path, t: int, x0_mm: float, x1_mm: float):
    row = wall_row_fluid(case_path, t)
    m = (row["x"] >= x0_mm * 1e-3 - 1e-9) & (row["x"] <= x1_mm * 1e-3 + 1e-9)
    order = np.argsort(row["x"][m])
    x = row["x"][m][order] * 1e3
    d = row["scaleThickness"][m][order] * 1e6
    return x, d


def detrend_cubic(x, y):
    coeff = np.polyfit(x, y, 3)
    return y - np.polyval(coeff, x)


def plot_panel(ax_env, ax_dt, cases_to_plot, t_s, title_suffix):
    for c in cases_to_plot:
        x, d = load(c["path"], t_s, LE_MM, c["x1_mm"])
        env = _smooth(d, WINDOW)
        dt = detrend_cubic(x, env)
        ax_env.plot(x, env, color=c["color"], lw=1.5,
                    label=f"{c['name']} (L={c['L_mm']:.1f} mm)")
        ax_dt.plot(x, dt, color=c["color"], lw=1.3,
                   label=f"{c['name']}   RMS={dt.std():.2f} µm")

    for ax in (ax_env, ax_dt):
        ax.axvspan(LE_MM, OVERLAP_XMAX_MM, color="yellow", alpha=0.15,
                   label="common reactive zone" if ax is ax_env else None)
        ax.axvline(LE_MM, color="k", lw=0.6, ls=":")
        # 4H grid from LE
        k = 0
        while LE_MM + k * FOUR_H_MM <= max(c["x1_mm"] for c in cases_to_plot) + 1:
            ax.axvline(LE_MM + k * FOUR_H_MM,
                       color="tab:purple", lw=0.7, ls="-.", alpha=0.5)
            k += 1

    ax_env.set_ylabel(r"$\delta$ (µm)  (5-cell env.)")
    ax_env.set_title(f"Envelope — {title_suffix}")
    ax_env.legend(fontsize=8, loc="upper right")
    ax_env.grid(alpha=0.3)

    ax_dt.axhline(0, color="0.7", lw=0.5)
    ax_dt.set_ylabel(r"$\delta - \delta_{\rm trend}$ (µm)")
    ax_dt.set_title(f"Detrended (cubic baseline removed) — {title_suffix}")
    ax_dt.legend(fontsize=8, loc="upper right")
    ax_dt.grid(alpha=0.3)
    ax_dt.set_xlabel("$x$ (mm, absolute)")


def compute_overlap_residual(cases_to_plot, t_s):
    """Interpolate all cases onto the common 0.5L x grid in the overlap
    zone, then report pairwise RMS differences on the detrended signal."""
    ref = cases_to_plot[0]
    x_ref, d_ref = load(ref["path"], t_s, LE_MM, OVERLAP_XMAX_MM)
    env_ref = _smooth(d_ref, WINDOW)
    dt_ref = detrend_cubic(x_ref, env_ref)

    print(f"\nOverlap-zone residual vs {ref['name']} at t={t_s} s "
          f"(x in [{LE_MM}, {OVERLAP_XMAX_MM}] mm):")
    print(f"{'pair':<30}{'RMS Δenv [µm]':>16}{'RMS Δdt [µm]':>16}")
    for c in cases_to_plot[1:]:
        x_c, d_c = load(c["path"], t_s, LE_MM, OVERLAP_XMAX_MM)
        env_c = _smooth(d_c, WINDOW)
        dt_c = detrend_cubic(x_c, env_c)
        env_on_ref = np.interp(x_ref, x_c, env_c)
        dt_on_ref = np.interp(x_ref, x_c, dt_c)
        rms_env = float(np.sqrt(np.mean((env_on_ref - env_ref) ** 2)))
        rms_dt = float(np.sqrt(np.mean((dt_on_ref - dt_ref) ** 2)))
        pct_env = 100 * rms_env / env_ref.mean()
        pct_dt = 100 * rms_dt / abs(dt_ref).mean() if abs(dt_ref).mean() > 0 else float('nan')
        print(f"{c['name']} vs {ref['name'][:10]:<12}"
              f"{rms_env:>13.2f} µ ({pct_env:4.1f}%)"
              f"{rms_dt:>13.2f} µ ({pct_dt:4.1f}%)")


def main() -> None:
    fig, axes = plt.subplots(2, 2, figsize=(14, 9), dpi=130, sharex=False)

    # Left column: t=25200 s, all three
    plot_panel(axes[0, 0], axes[1, 0], CASES, 25200, "t = 25200 s  (all 3 cases)")
    axes[0, 0].set_xlim(LE_MM - 1, max(c["x1_mm"] for c in CASES) + 1)
    axes[1, 0].set_xlim(LE_MM - 1, max(c["x1_mm"] for c in CASES) + 1)

    # Right column: t=86400 s, 0.5L + 1L only (2L not finished)
    two_cases = [c for c in CASES if c["name"] != "2L cavity"]
    plot_panel(axes[0, 1], axes[1, 1], two_cases, 86400, "t = 86400 s  (0.5L + 1L)")
    axes[0, 1].set_xlim(LE_MM - 1, max(c["x1_mm"] for c in two_cases) + 1)
    axes[1, 1].set_xlim(LE_MM - 1, max(c["x1_mm"] for c in two_cases) + 1)

    fig.suptitle(
        "Absolute-x overlay — reactive zone from LE=76.2 mm.  Yellow band = "
        "common reactive zone (all cases have coupon here).  Purple dash-dot = "
        "4H = 20.3 mm grid from LE.",
        fontsize=11, y=0.995,
    )
    fig.tight_layout()
    OUT.mkdir(parents=True, exist_ok=True)
    png = OUT / "adr050_absolute_x_overlap.png"
    fig.savefig(png, dpi=140, bbox_inches="tight")
    print(f"Wrote {png}")

    compute_overlap_residual(CASES, 25200)
    compute_overlap_residual(two_cases, 86400)


if __name__ == "__main__":
    main()
