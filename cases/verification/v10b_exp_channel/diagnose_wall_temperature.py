#!/usr/bin/env python3
"""Wall-temperature axial profile T_w(x) across the three cavity cases.

All three cases use the same solid-side BC (∂T/∂n = 3250 K/m at
coupon bottom, T_solid bulk = 343 K), so LOCAL q'' is identical.
But the fluid wall temperature depends on bulk fluid temperature
(which rises axially with cumulative heat input) and on local h
(which depends on thermal BL development).  This plot shows whether
the absolute wall T is invariant across cases at the same x, or
whether integrated thermal history shifts it.

Outputs: adr050_wall_temperature.png
"""
from __future__ import annotations
import sys
from pathlib import Path

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).parent))
from compare_adr049_smoke import wall_row_fluid  # noqa: E402

ROOT = Path("/home/andam/scaleFoam/cases/verification/v10b_exp_channel/matrix")
OUT = Path(__file__).parent / "presentations" / "2026-04-17"

CASES = [
    dict(name="0.5L cavity",  path=ROOT / "adr049_cavity_0p5L",
         L_mm=38.1,  x0_mm=76.2, x1_mm=114.3, color="#2ca02c"),
    dict(name="1L baseline",  path=ROOT / "Re367_q52_T70_adr049_smoke",
         L_mm=76.2,  x0_mm=76.2, x1_mm=152.4, color="#1f77b4"),
    dict(name="2L cavity",    path=ROOT / "adr049_cavity_2L",
         L_mm=152.4, x0_mm=76.2, x1_mm=228.6, color="#d62728"),
]
T_BULK = 343.0  # inlet / solid bulk (K)


def load_T(case_path: Path, t: int, xmin_m: float = 0.0, xmax_m: float = 1.0):
    row = wall_row_fluid(case_path, t)
    m = (row["x"] >= xmin_m - 1e-9) & (row["x"] <= xmax_m + 1e-9)
    order = np.argsort(row["x"][m])
    return row["x"][m][order] * 1e3, row["T"][m][order]


def main() -> None:
    fig, axes = plt.subplots(2, 1, figsize=(11, 7.5), dpi=130, sharex=True)

    for T_snap, ax in zip((25200, 86400), axes):
        for c in CASES:
            try:
                x, T = load_T(c["path"], T_snap, xmin_m=0.0, xmax_m=0.30)
            except Exception:
                # t=86400 unavailable for 2L; skip quietly
                continue
            ax.plot(
                x, T - 273.15,
                color=c["color"],
                lw=1.5,
                label=f"{c['name']} (L={c['L_mm']:.1f} mm)",
            )
            # Annotate leading and trailing edges of this coupon
            ax.axvline(c["x0_mm"], color=c["color"], lw=0.5, ls=":", alpha=0.5)
            ax.axvline(c["x1_mm"], color=c["color"], lw=0.5, ls=":", alpha=0.5)

        ax.axhline(T_BULK - 273.15, color="k", lw=0.7, ls="--",
                   label=f"T_bulk inlet = {T_BULK-273.15:.1f} °C")
        ax.set_ylabel("wall-cell fluid T (°C)")
        ax.set_title(f"t = {T_snap} s")
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8, loc="best")

    axes[1].set_xlabel("$x$ (mm, absolute)")
    fig.suptitle(
        "Wall-cell fluid temperature vs absolute x\n"
        "vertical dotted lines = coupon edges (LE at 76.2 mm for all three)",
        fontsize=11, y=0.995,
    )
    fig.tight_layout()
    OUT.mkdir(parents=True, exist_ok=True)
    png = OUT / "adr050_wall_temperature.png"
    fig.savefig(png, dpi=140, bbox_inches="tight")
    print(f"Wrote {png}")

    # Numerical summary
    print("\nWall temperature at the LE + a few interior positions, 25200 s:")
    print(f"{'x [mm]':>8}  {'0.5L':>10} {'1L':>10} {'2L':>10}")
    for x_probe in (77, 95, 114, 125, 152, 200):
        row = [f"{x_probe:>6.1f}  "]
        for c in CASES:
            x, T = load_T(c["path"], 25200)
            if x_probe > c["x1_mm"] + 5 or x_probe < c["x0_mm"] - 5:
                row.append(f"  --        ")
                continue
            idx = int(np.argmin(np.abs(x - x_probe)))
            row.append(f"{T[idx]-273.15:>9.2f}  ")
        print("".join(row))


if __name__ == "__main__":
    main()
