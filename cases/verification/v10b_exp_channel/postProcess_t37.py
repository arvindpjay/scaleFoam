#!/usr/bin/env python3
"""
T3.7 post-processing: compare brute-force vs accelerated V-10b
(Re735_q52_T70) on coupon-mass integral and axial-peak position.

Acceptance (README §4.3):  mass |delta| <= 2 %,  axial peak <= 5 %.
"""

from __future__ import annotations
import math
import re
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

CASE_ROOT   = Path(__file__).resolve().parent / "matrix"
RHO_CaCO3   = 2710.0   # kg/m^3
COUPON_X0   = 0.0762
COUPON_X1   = 0.1524
COUPON_W    = 1.0e-3   # wedge thickness (z-direction)

def latest_time(case: Path) -> int:
    """Latest time folder that has a full fluid/scaleThickness field."""
    ts = []
    for p in case.iterdir():
        if not p.name.isdigit(): continue
        if (p / "fluid" / "scaleThickness").exists():
            ts.append(int(p.name))
    return max(ts) if ts else -1

def read_cellCentres(case: Path, time: int) -> tuple[np.ndarray, np.ndarray]:
    """Read Cx / Cy cell centre coords in fluid region at given time."""
    # If writeCellCentres wasn't run, attempt it now.
    f_cx = case / str(time) / "fluid" / "Cx"
    if not f_cx.exists():
        import subprocess, os
        env = os.environ.copy()
        subprocess.run([
            "bash", "-c",
            f"source /usr/lib/openfoam/openfoam2312/etc/bashrc && "
            f"cd {case} && postProcess -func writeCellCentres -region fluid -time {time} > /dev/null 2>&1"
        ], env=env)
    cx = _read_list(f_cx)
    cy = _read_list(case / str(time) / "fluid" / "Cy")
    return cx, cy

def _read_list(path: Path) -> np.ndarray:
    txt = path.read_text()
    m = re.search(r'internalField\s+nonuniform\s+List<scalar>\s*\n\d+\s*\n\(', txt)
    if m is None:
        # uniform? return scalar broadcast (unlikely for centres)
        return np.array([])
    start = m.end()
    end   = txt.find(')', start)
    return np.fromstring(txt[start:end], sep=' ')

def read_scalePatch(case: Path, time: int) -> tuple[np.ndarray, np.ndarray]:
    """
    Read scaleThickness on cells adjacent to the fluid_to_solid patch in
    the fluid region.
    Returns (x_face_centres, scaleThickness_m).

    NOTE: after foulingAcceleration macro-stepping, the patch field value
    may be 'uniform 0' because the 'calculated' patch is only refreshed
    during fvMatrix solves, not during direct macro-step increments.
    The authoritative scale thickness lives in the INTERNAL field at the
    wall-adjacent cells.  80 such cells sit along the coupon (y-index 0),
    evenly spaced along x ∈ [0.0762, 0.1524].
    """
    f = case / str(time) / "fluid" / "scaleThickness"
    txt = f.read_text()
    m = re.search(r'internalField\s+nonuniform\s+List<scalar>\s*\n\d+\s*\n\(', txt)
    if m is None:
        raise RuntimeError(f"Cannot parse internalField in {f}")
    start = m.end()
    end   = txt.find(')', start)
    internal = np.fromstring(txt[start:end], sep=' ')

    # The coupon wall cells are the 80 non-zero entries (all other cells
    # have 0 scale).  Use internalField[>0] filter for robustness; fall
    # back to known block-mesh geometry if no cells are > 0 (fresh case).
    nonzero = internal > 1e-14
    if nonzero.sum() == 80:
        mask_x = internal.copy()
        # 80 cells in coupon, arranged row-major along x at y_bot.
        # After splitMeshRegions, they are contiguous — but we cannot
        # rely on ordering.  Easier: pull all non-zero cells in order
        # and assume they already ARE ordered by x (true for blockMesh
        # generated meshes where cells are numbered (i + j*Nx + k*Nx*Ny)).
        vals = internal[nonzero]
        if len(vals) != 80:
            raise RuntimeError(f"expected 80 coupon cells, got {len(vals)}")
    else:
        vals = np.zeros(80)

    dx = (COUPON_X1 - COUPON_X0) / 80
    xf = COUPON_X0 + dx * (np.arange(80) + 0.5)
    return xf, vals


def summarise(case: Path):
    t = latest_time(case)
    xf, h = read_scalePatch(case, t)            # h in meters
    # per-face area  A_f = dx * wedge_thickness  (all faces equal for uniform grading)
    dx   = xf[1] - xf[0]
    A_f  = dx * COUPON_W
    # mass per face (kg):   rho * h * A_f
    m_f  = RHO_CaCO3 * h * A_f
    total_mass = m_f.sum()
    # axial peak position
    x_peak = xf[np.argmax(h)]
    return {
        "time":       t,
        "xf":         xf,
        "h":          h,
        "mass":       total_mass,
        "x_peak":     x_peak,
        "h_peak":     h.max(),
    }


def main():
    case_b = CASE_ROOT / "Re735_q52_T70_brute"
    case_a = CASE_ROOT / "Re735_q52_T70_accel"

    if not case_b.exists() or not case_a.exists():
        print("brute or accel case missing. run ./Allrun_t37 first.")
        sys.exit(1)

    B = summarise(case_b)
    A = summarise(case_a)

    dmass = (A["mass"] - B["mass"]) / B["mass"] * 100.0
    dpeak = (A["x_peak"] - B["x_peak"]) / (COUPON_X1 - COUPON_X0) * 100.0
    print(f"t (accel) = {A['time']}  t (brute) = {B['time']}")
    print(f"brute  mass = {B['mass']:.3e} kg   peak x = {(B['x_peak']-COUPON_X0)*1e3:.2f} mm   h_peak = {B['h_peak']*1e9:.2f} nm")
    print(f"accel  mass = {A['mass']:.3e} kg   peak x = {(A['x_peak']-COUPON_X0)*1e3:.2f} mm   h_peak = {A['h_peak']*1e9:.2f} nm")
    print(f"delta mass  = {dmass:+.2f} %       delta peak = {dpeak:+.2f} % of L_coupon")
    print()
    print(f"Accept mass <= 2 %:  {'PASS' if abs(dmass) <= 2.0 else 'FAIL'}")
    print(f"Accept peak <= 5 %:  {'PASS' if abs(dpeak) <= 5.0 else 'FAIL'}")

    # --- plot -----------------------------------------------------------
    fig, ax = plt.subplots(figsize=(9, 4.5))
    xi = (B["xf"] - COUPON_X0) * 1e3
    ax.plot(xi, B["h"] * 1e9, "k-",  label=f"brute  ({B['mass']*1e9:.1f} µg)", lw=2)
    ax.plot(xi, A["h"] * 1e9, "C1--", label=f"accel  ({A['mass']*1e9:.1f} µg)", lw=1.6)
    ax.set_xlabel("ξ = x − 76.2 mm   (mm along coupon)")
    ax.set_ylabel("scaleThickness (nm)")
    ax.set_title(f"T3.7: pseudoCFL verification at t = {A['time']} s  (Re735, q''=52 kW/m², T=70 °C)")
    ax.grid(alpha=0.3)
    ax.legend()
    fig.tight_layout()
    out = Path(__file__).parent / "v10b_t37_pseudoCFL_comparison.png"
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f"\nWrote {out.name}")

    # --- CSV ------------------------------------------------------------
    csv = Path(__file__).parent / "v10b_t37_pseudoCFL_summary.csv"
    csv.write_text(
        "case,time,mass_kg,x_peak_mm,h_peak_nm\n"
        f"brute,{B['time']},{B['mass']:.6e},{(B['x_peak']-COUPON_X0)*1e3:.3f},{B['h_peak']*1e9:.3f}\n"
        f"accel,{A['time']},{A['mass']:.6e},{(A['x_peak']-COUPON_X0)*1e3:.3f},{A['h_peak']*1e9:.3f}\n"
    )
    print(f"Wrote {csv.name}")


if __name__ == "__main__":
    main()
