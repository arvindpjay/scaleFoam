#!/usr/bin/env python3
"""Programmatic location of peaks and troughs in delta(x) for smoke vs archive
at t=86400 s.  Tests whether the pattern is strictly phase-locked or whether
matched grading shifts the positions.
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
from compare_adr049_smoke import (                           # noqa: E402
    wall_row_fluid, _smooth, COUPON_X0, COUPON_X1, SMOKE, ARCHIVE,
)

OUT = Path(__file__).parent / "presentations" / "2026-04-17"
OUT_PNG = OUT / "adr050_peak_positions.png"
T = 86400
W = 5


def load(case: Path, t: int) -> tuple[np.ndarray, np.ndarray]:
    row = wall_row_fluid(case, t)
    m = (row["x"] >= COUPON_X0) & (row["x"] <= COUPON_X1)
    order = np.argsort(row["x"][m])
    return row["x"][m][order] * 1e3, row["scaleThickness"][m][order] * 1e6


def extrema(x: np.ndarray, y: np.ndarray,
            prominence_um: float = 4.0,
            min_sep_mm: float = 5.0) -> tuple[list, list]:
    dx = np.median(np.diff(x))
    dist = max(1, int(min_sep_mm / dx))
    peaks, _  = find_peaks( y, prominence=prominence_um, distance=dist)
    troughs, _ = find_peaks(-y, prominence=prominence_um, distance=dist)
    return [(float(x[i]), float(y[i])) for i in peaks], \
           [(float(x[i]), float(y[i])) for i in troughs]


def main() -> None:
    xs, ds = load(SMOKE,   T); ds_sm = _smooth(ds, W)
    xa, da = load(ARCHIVE, T); da_sm = _smooth(da, W)

    # Interpolate archive onto smoke x for direct comparison
    da_on_xs = np.interp(xs, xa, da_sm)

    ps_sm, ts_sm = extrema(xs, ds_sm)
    ps_ar, ts_ar = extrema(xs, da_on_xs)

    print("SMOKE (ADR-049 matched) — peaks and troughs at t=24 h")
    print("  peaks:   ", ", ".join(f"x={x:.1f} mm, d={y:.1f} um" for x, y in ps_sm))
    print("  troughs: ", ", ".join(f"x={x:.1f} mm, d={y:.1f} um" for x, y in ts_sm))
    print()
    print("ARCHIVE (stepped grading) — peaks and troughs at t=24 h")
    print("  peaks:   ", ", ".join(f"x={x:.1f} mm, d={y:.1f} um" for x, y in ps_ar))
    print("  troughs: ", ", ".join(f"x={x:.1f} mm, d={y:.1f} um" for x, y in ts_ar))

    # Spacing analysis
    def spacing(positions):
        xs_only = [p[0] for p in positions]
        return np.diff(sorted(xs_only))
    print()
    print("Peak-to-peak spacing (mm):")
    print(f"  smoke:   {spacing(ps_sm)}")
    print(f"  archive: {spacing(ps_ar)}")
    print("Trough-to-trough spacing (mm):")
    print(f"  smoke:   {spacing(ts_sm)}")
    print(f"  archive: {spacing(ts_ar)}")

    # --- plot ---
    fig, ax = plt.subplots(figsize=(11, 5), dpi=120)
    ax.plot(xs, ds_sm, color="tab:blue", lw=1.8,
            label=f"smoke (ADR-049 matched) — $\\bar\\delta$={ds_sm.mean():.1f} µm")
    ax.plot(xs, da_on_xs, color="tab:red", lw=1.8,
            label=f"archive (stepped) — $\\bar\\delta$={da_on_xs.mean():.1f} µm")

    for x, y in ps_sm:
        ax.scatter([x], [y], marker="^", s=80, color="tab:blue", zorder=5)
        ax.annotate(f"{x:.0f}", (x, y), textcoords="offset points",
                    xytext=(0, 8), ha="center", fontsize=8, color="tab:blue")
    for x, y in ts_sm:
        ax.scatter([x], [y], marker="v", s=80, color="tab:blue", zorder=5)
        ax.annotate(f"{x:.0f}", (x, y), textcoords="offset points",
                    xytext=(0, -14), ha="center", fontsize=8, color="tab:blue")
    for x, y in ps_ar:
        ax.scatter([x], [y], marker="^", s=80, color="tab:red", zorder=5)
        ax.annotate(f"{x:.0f}", (x, y), textcoords="offset points",
                    xytext=(0, 8), ha="center", fontsize=8, color="tab:red")
    for x, y in ts_ar:
        ax.scatter([x], [y], marker="v", s=80, color="tab:red", zorder=5)
        ax.annotate(f"{x:.0f}", (x, y), textcoords="offset points",
                    xytext=(0, -14), ha="center", fontsize=8, color="tab:red")

    ax.set_xlabel("$x$ (mm)")
    ax.set_ylabel(r"$\delta(x)$ envelope (µm)")
    ax.set_title("Peak/trough positions at $t=86400$ s — smoke vs archive, 5-cell smoothed envelope")
    ax.legend(loc="lower left", fontsize=9, framealpha=0.9)
    ax.grid(True, alpha=0.3)
    fig.tight_layout()
    fig.savefig(OUT_PNG, dpi=120)
    print(f"\nWrote {OUT_PNG}")


if __name__ == "__main__":
    main()
