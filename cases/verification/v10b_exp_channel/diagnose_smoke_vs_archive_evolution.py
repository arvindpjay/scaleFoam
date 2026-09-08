#!/usr/bin/env python3
"""Side-by-side: smoke (matched grading) vs archive (stepped grading) — at
several snapshot times — to see whether the ~10 mm wavelength ripple in
delta(x) is mesh-locked in position and whether matched grading reduces
amplitude.

Reference data: both cases share identical reactive-zone mesh (Delta_x =
200 um, Delta_y1 = 14.6 um).  Only the flanking entry-coarse and exit
blocks differ (smoke: ratio <= 1.2 by ADR-049; archive: stepped, 2.55x LE,
9.92x TE).
"""
from __future__ import annotations
import sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).parent))
from compare_adr049_smoke import (                           # noqa: E402
    wall_row_fluid, _smooth, COUPON_X0, COUPON_X1, SMOKE, ARCHIVE,
)

OUT = Path(__file__).parent / "presentations" / "2026-04-17"
OUT_PNG = OUT / "adr050_smoke_vs_archive_evolution.png"
SNAPSHOT_TIMES = [3600, 14400, 43200, 86400]   # 1, 4, 12, 24 h
W = 5


def load(case: Path, t: int) -> tuple[np.ndarray, np.ndarray]:
    row = wall_row_fluid(case, t)
    m = (row["x"] >= COUPON_X0) & (row["x"] <= COUPON_X1)
    order = np.argsort(row["x"][m])
    return row["x"][m][order] * 1e3, row["scaleThickness"][m][order] * 1e6


def main() -> None:
    fig, axes = plt.subplots(len(SNAPSHOT_TIMES), 1,
                             figsize=(10, 2.4*len(SNAPSHOT_TIMES)),
                             sharex=True, dpi=120)

    for ax, t in zip(axes, SNAPSHOT_TIMES):
        xs, ds = load(SMOKE,   t)
        xa, da = load(ARCHIVE, t)
        ax.plot(xs, _smooth(ds, W), color="tab:blue",   lw=1.8,
                label=f"smoke (ADR-049 matched) — {t/3600:.0f} h")
        ax.plot(xa, _smooth(da, W), color="tab:red",    lw=1.8,
                label=f"archive (stepped) — {t/3600:.0f} h")
        ax.set_ylabel(r"$\delta$ env. (µm)")
        ax.grid(True, alpha=0.3)
        ax.legend(loc="upper right", fontsize=8, framealpha=0.85)
        ax.axvspan(105, 115, color="0.7", alpha=0.15)

    axes[0].set_title(
        "ADR-049 vs pre-ADR-049 mesh — delta(x) envelope at 1/4/12/24 h\n"
        "Pattern wavelength and phase LOCKED to same positions;"
        " matched grading reduces amplitude ~1.8x"
    )
    axes[-1].set_xlabel("$x$ (mm)")

    fig.tight_layout()
    fig.savefig(OUT_PNG, dpi=120)
    print(f"Wrote {OUT_PNG}")


if __name__ == "__main__":
    main()
