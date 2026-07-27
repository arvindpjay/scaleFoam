#!/usr/bin/env python3
"""
Axial diagnostic for the turbulent V-10b Re=6000 case.

Three panels from the same time directory:
  (a) T_wall(xi)         — wall-face temperature along the coupon
  (b) c_Ca,w(xi)         — wall-face Ca2+ concentration
  (c) delta(xi)          — deposit thickness

If (a) spikes at xi=0 and decays, the entrance peak in (c) is physically
explained by the coupon-only thermal leading edge (no regression).
If (a) rises monotonically like W-04 but (c) still peaks at xi=0, that
suggests the H-drift or chemistryTemperature code change moved the peak.
"""
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

CASE = Path("/home/andam/scaleFoam/cases/verification/v10b_exp_channel/matrix/Re6000_q52_T70_turb")
COUPON_X0 = 0.0762
COUPON_X1 = 0.1524
L_COUPON  = COUPON_X1 - COUPON_X0
OUT = Path(
    "/home/andam/Agents/Claude/PhdResearch/knowledge/presentations/"
    "2026-04-17/v10b_turb_axial_diagnostic.png"
)


def latest_time_with(case: Path, field: str) -> str:
    times = []
    for p in case.iterdir():
        if not p.is_dir() or not p.name[0].isdigit():
            continue
        try:
            float(p.name)
            if (p / "fluid" / field).exists():
                times.append(p.name)
        except ValueError:
            continue
    times.sort(key=lambda s: float(s))
    return times[-1]


def read_scalar(path: Path) -> np.ndarray:
    txt = path.read_text()
    m = re.search(r'internalField\s+nonuniform\s+List<scalar>\s*\n\d+\s*\n\(', txt)
    if m is None:
        mu = re.search(r'internalField\s+uniform\s+([\deE\.\+\-]+)', txt)
        if mu:
            return np.array([float(mu.group(1))])
        raise RuntimeError(f"cannot parse {path}")
    end = txt.find(')', m.end())
    return np.fromstring(txt[m.end():end], sep=' ')


def wall_row(case: Path, t: str):
    fluid = case / t / "fluid"
    Cx = read_scalar(fluid / "Cx")
    Cy = read_scalar(fluid / "Cy")
    in_coupon = (Cx >= COUPON_X0 - 1e-4) & (Cx <= COUPON_X1 + 1e-4)
    y_wall = Cy[in_coupon].min()
    mask = in_coupon & (Cy < y_wall + 1e-5)
    order = np.argsort(Cx[mask])
    return fluid, mask, order, Cx[mask][order]


def main():
    t = latest_time_with(CASE, "scaleThickness")
    fluid, mask, order, x = wall_row(CASE, t)
    xi_mm = (x - COUPON_X0) * 1e3

    T     = read_scalar(fluid / "T")[mask][order]
    C_Ca  = read_scalar(fluid / "C_Ca")[mask][order]
    delta = read_scalar(fluid / "scaleThickness")[mask][order]

    fig, axes = plt.subplots(3, 1, figsize=(8.5, 9.5), constrained_layout=True, sharex=True)

    axes[0].plot(xi_mm, T - 273.15, color="tab:red", lw=1.8)
    axes[0].set_ylabel(r"$T_\mathrm{wall}$ [°C]")
    axes[0].set_title(
        rf"V-10b turbulent Re=6000, $q''$=52 kW/m², $T_\mathrm{{bulk}}$=70 °C, t={float(t):.0f} s"
    )
    axes[0].grid(alpha=0.3)

    axes[1].plot(xi_mm, C_Ca, color="tab:blue", lw=1.8)
    axes[1].set_ylabel(r"$c_{\mathrm{Ca},w}$ [mol/m³]")
    axes[1].grid(alpha=0.3)
    axes[1].axhline(3.5, color="tab:blue", ls="--", lw=0.6, alpha=0.4,
                    label="inlet $c_\\mathrm{Ca,b}$")
    axes[1].legend(loc="upper right", fontsize=8)

    axes[2].plot(xi_mm, delta * 1e6, color="tab:green", lw=1.8)
    axes[2].set_ylabel(r"$\delta$ [µm]")
    axes[2].set_xlabel(r"$\xi$ along coupon [mm]")
    axes[2].grid(alpha=0.3)

    for ax in axes:
        ax.set_xlim(0, L_COUPON * 1e3)

    OUT.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT, dpi=150)
    print(f"wrote {OUT}")
    print()
    print(f"latest t = {t}")
    print(f"T_wall range:     {(T-273.15).min():.1f} .. {(T-273.15).max():.1f} °C")
    print(f"T_wall at xi=0:   {(T[0]-273.15):.1f} °C")
    print(f"T_wall at xi=L:   {(T[-1]-273.15):.1f} °C")
    print(f"C_Ca,w range:     {C_Ca.min():.3f} .. {C_Ca.max():.3f} mol/m³")
    print(f"delta peak:       {delta.max()*1e6:.1f} µm at xi={xi_mm[int(np.argmax(delta))]:.2f} mm")


if __name__ == "__main__":
    main()
