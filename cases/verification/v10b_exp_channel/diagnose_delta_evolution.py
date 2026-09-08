#!/usr/bin/env python3
"""Time evolution of delta(x) for the ADR-049 smoke run.

Tests hypothesis: the ~5-10 mm wavelength ripples in delta(x) at t=86400 s are
a frozen-in startup transient imprint vs a steady-state pattern.

Reads delta(x,t) at several times and plots
    (a) delta(x) overlaid at t in {5, 3600, 14400, 43200, 86400} s
    (b) delta(x,t)/t (average deposition rate at each time)
    (c) [delta(x,t) - delta(x, t_prev)] / (t - t_prev) -- instantaneous rate
    (d) delta(x,t) - delta(x,t_ref)/t * t  -- anomaly vs linear extrapolation

If the ripple was printed early and then preserved, delta(x)/t at late times
should look structurally like delta(x)/t at early times.  If it is a
slow-growing standing wave, the pattern should sharpen over time.
"""
from __future__ import annotations
import sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.cm import viridis

sys.path.insert(0, str(Path(__file__).parent))
from compare_adr049_smoke import (                           # noqa: E402
    wall_row_fluid, _smooth, COUPON_X0, COUPON_X1, SMOKE, ARCHIVE,
)

OUT = Path(__file__).parent / "presentations" / "2026-04-17"

TIMES = [5, 3600, 7200, 14400, 28800, 43200, 57600, 72000, 86400]
W = 5

# Select case from CLI arg; default smoke
LABEL = sys.argv[1] if len(sys.argv) > 1 else "smoke"
CASE = {"smoke": SMOKE, "archive": ARCHIVE}[LABEL]
OUT_PNG = OUT / f"adr050_delta_evolution_{LABEL}.png"


def load_row(t: int) -> tuple[np.ndarray, np.ndarray]:
    row = wall_row_fluid(CASE, t)
    m = (row["x"] >= COUPON_X0) & (row["x"] <= COUPON_X1)
    order = np.argsort(row["x"][m])
    x_mm = row["x"][m][order] * 1e3
    d_um = row["scaleThickness"][m][order] * 1e6
    return x_mm, d_um


def main() -> None:
    curves = []
    for t in TIMES:
        p = CASE / str(t) / "fluid" / "scaleThickness"
        if not p.exists():
            continue
        try:
            x_mm, d_um = load_row(t)
            curves.append((t, x_mm, d_um))
        except Exception as e:
            print(f"skip t={t}: {e}")
    if not curves:
        sys.exit("no time data found")

    x_ref = curves[-1][1]
    # Interpolate all onto reference x
    for i, (t, x, d) in enumerate(curves):
        di = np.interp(x_ref, x, d)
        curves[i] = (t, x_ref, di, _smooth(di, W))

    fig, axes = plt.subplots(3, 1, figsize=(10, 10), sharex=True, dpi=120)

    # ---- (a) overlay of raw+smoothed envelopes -----
    cmap = viridis(np.linspace(0.05, 0.95, len(curves)))
    for (t, x, d, dsm), col in zip(curves, cmap):
        alpha = 0.9 if t == TIMES[-1] else 0.75
        lw = 2.2 if t == TIMES[-1] else 1.2
        axes[0].plot(x, dsm, color=col, lw=lw, alpha=alpha,
                     label=f"t = {t:>6d} s ({t/3600:>4.1f} h)")
    axes[0].set_ylabel(r"$\delta(x)$ envelope (µm)")
    axes[0].set_title(f"ADR-050 delta(x) evolution — {LABEL} case, hourly snapshots")
    axes[0].legend(loc="upper right", fontsize=8, ncol=2, framealpha=0.85)
    axes[0].grid(True, alpha=0.3)
    axes[0].axvspan(105, 115, color="tab:red", alpha=0.08)

    # ---- (b) time-averaged rate delta(x,t)/t -- tells us if the pattern is stable
    for (t, x, d, dsm), col in zip(curves, cmap):
        if t == 0:
            continue
        rate = dsm / t * 3600  # um/hr
        axes[1].plot(x, rate, color=col, lw=1.4, alpha=0.85,
                     label=f"t = {t/3600:.1f} h")
    axes[1].set_ylabel(r"$\bar{\delta}(x,t)/t$  (µm/hr, time-avg rate)")
    axes[1].grid(True, alpha=0.3)
    axes[1].axvspan(105, 115, color="tab:red", alpha=0.08)

    # ---- (c) incremental rate between consecutive snapshots
    #   d(delta)/dt = [delta(x, t_i) - delta(x, t_{i-1})] / dt
    for i in range(1, len(curves)):
        t_prev, _, _, d_prev = curves[i-1]
        t_cur,  _, _, d_cur  = curves[i]
        dt = t_cur - t_prev
        if dt <= 0:
            continue
        inc = (d_cur - d_prev) / dt * 3600  # µm/hr
        col = cmap[i]
        axes[2].plot(x_ref, inc, color=col, lw=1.2, alpha=0.85,
                     label=f"{t_prev/3600:.1f} -> {t_cur/3600:.1f} h")
    axes[2].set_ylabel(r"$\Delta\delta/\Delta t$  (µm/hr, incremental rate)")
    axes[2].set_xlabel("$x$ (mm)")
    axes[2].legend(loc="upper right", fontsize=7, ncol=2, framealpha=0.85)
    axes[2].grid(True, alpha=0.3)
    axes[2].axvspan(105, 115, color="tab:red", alpha=0.08)

    fig.tight_layout()
    fig.savefig(OUT_PNG, dpi=120)
    print(f"Wrote {OUT_PNG}")

    # ---- Text summary of the dip window over time
    print()
    print("Dip window statistics (105-115 mm vs baseline 95-105 mm):")
    print(f"{'t (h)':>8s}{'delta_baseline (um)':>22s}{'delta_dip (um)':>18s}{'delta/base (%)':>18s}")
    for (t, x, d, dsm) in curves:
        base = dsm[(x >= 95) & (x <= 105)].mean()
        dip  = dsm[(x >= 105) & (x <= 115)].mean()
        depth = (dip - base) / base * 100.0 if base > 0 else 0.0
        print(f"{t/3600:>8.1f}{base:>22.3f}{dip:>18.3f}{depth:>+18.2f}")


if __name__ == "__main__":
    main()
