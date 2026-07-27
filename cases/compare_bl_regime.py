#!/usr/bin/env python3
"""
Wall-normal boundary-layer profile comparison: V-10b (laminar, constant q'')
vs W-04 (turbulent, constant q'') at t ~ 86400 s.

Two-row figure:
  row 1 — Ca2+ concentration profile at 5 axial stations (zoomed to first 2 mm)
  row 2 — Temperature profile at 5 axial stations (full channel)
Columns: V-10b laminar (left) | W-04 turbulent (right).

Two insets in row 1: Ca profile over the full channel height, to show
that the turbulent MTBL is confined to a thin wall layer while the
laminar MTBL fills most of the channel.

Output: PNG into the PhdResearch Obsidian vault so the note can ![[...]] it.
"""
import os
import re
import subprocess
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

OUTPUT_PNG = Path(
    "/home/andam/Agents/Claude/PhdResearch/knowledge/presentations/"
    "2026-04-17/bl_regime_comparison.png"
)

V10B_CASE = Path("/home/andam/scaleFoam/cases/verification/v10b_exp_channel/"
                 "matrix/Re367_q52_T70")
W04_CASE  = Path("/home/andam/scaleFoam/cases/validation/paakkonen/w04_cht")

# coupon leading edge in V-10b is at x = 0.0762 m (3")
V10B_COUPON_X0 = 0.0762
V10B_COUPON_X1 = 0.1524
V10B_H_FLUID   = 0.00508           # 0.200" channel gap (full)

# W-04 heated section starts at x = 0.015 m (15 mm unheated inlet)
W04_HEATED_X0 = 0.015
W04_H_FLUID   = 0.019              # 19 mm full-channel

# Axial stations as offsets from leading edge of HEATED section, in mm
V10B_XI_MM = [0.5, 5.0, 20.0, 50.0, 75.0]
W04_XI_MM  = [2.0, 15.0, 50.0, 100.0, 180.0]


def _openfoam_env():
    return "source /usr/lib/openfoam/openfoam2312/etc/bashrc"


def _latest_time(case: Path) -> str:
    times = []
    for p in case.iterdir():
        if not p.is_dir():
            continue
        try:
            float(p.name)
            if (p / "fluid" / "T").exists():
                times.append(p.name)
        except ValueError:
            continue
    times.sort(key=lambda s: float(s))
    return times[-1]


def _ensure_cell_centres(case: Path, t: str):
    fluid = case / t / "fluid"
    if (fluid / "Cx").exists():
        return
    print(f"  writing cell centres for {case.name} at t={t}...")
    cmd = (f"{_openfoam_env()} && cd {case} && "
           f"postProcess -func writeCellCentres -region fluid "
           f"-time {t} > /tmp/cc_{case.name}.log 2>&1")
    subprocess.run(["bash", "-c", cmd], check=True)


def _read_scalar(path: Path) -> np.ndarray:
    txt = path.read_text()
    m = re.search(r'internalField\s+nonuniform\s+List<scalar>\s*\n\d+\s*\n\(', txt)
    if m is None:
        mu = re.search(r'internalField\s+uniform\s+([\deE\.\+\-]+)', txt)
        if mu:
            return np.array([float(mu.group(1))])
        raise RuntimeError(f"cannot parse {path}")
    end = txt.find(')', m.end())
    return np.fromstring(txt[m.end():end], sep=' ')


def _load_case(case: Path):
    t = _latest_time(case)
    print(f"{case.name}: latest time = {t}")
    _ensure_cell_centres(case, t)
    fluid = case / t / "fluid"
    Cx    = _read_scalar(fluid / "Cx")
    Cy    = _read_scalar(fluid / "Cy")
    T     = _read_scalar(fluid / "T")
    C_Ca  = _read_scalar(fluid / "C_Ca")
    Omega = _read_scalar(fluid / "Omega")
    # broadcast uniform values to match length of Cx
    def _tile(arr):
        if len(arr) == 1 and len(Cx) > 1:
            return np.full_like(Cx, arr[0])
        return arr
    return dict(
        t=t,
        Cx=Cx, Cy=Cy,
        T=_tile(T),
        C_Ca=_tile(C_Ca),
        Omega=_tile(Omega),
    )


def _extract_profile(data: dict, x_target: float, x_tol: float):
    """Return y, Ca, T, Omega sorted by y for cells with |x - x_target| < x_tol."""
    mask = np.abs(data["Cx"] - x_target) < x_tol
    if mask.sum() < 4:
        # fall back to 10 nearest cells
        order = np.argsort(np.abs(data["Cx"] - x_target))
        mask = np.zeros_like(data["Cx"], dtype=bool)
        mask[order[:10]] = True
    y     = data["Cy"][mask]
    Ca    = data["C_Ca"][mask]
    T     = data["T"][mask]
    Omega = data["Omega"][mask]
    sort  = np.argsort(y)
    return y[sort], Ca[sort], T[sort], Omega[sort]


def _plot_column(ax_Ca, ax_T, data, coupon_x0, xi_mm_list,
                 x_tol, title, y_max, y_label, y_zoom):
    cmap = plt.cm.viridis(np.linspace(0.15, 0.9, len(xi_mm_list)))
    for color, xi_mm in zip(cmap, xi_mm_list):
        x_target = coupon_x0 + xi_mm * 1e-3
        y, Ca, T, _ = _extract_profile(data, x_target, x_tol)
        y_mm = y * 1e3
        ax_Ca.plot(Ca, y_mm, color=color, lw=1.5,
                   label=rf"$\xi$ = {xi_mm:.1f} mm")
        ax_T.plot(T,  y_mm, color=color, lw=1.5)

    ax_Ca.set_ylim(0, y_zoom * 1e3)
    ax_T.set_ylim(0,  y_max * 1e3)
    for ax in (ax_Ca, ax_T):
        ax.grid(alpha=0.3)

    ax_Ca.set_ylabel(f"{y_label}\n$y$ [mm]  (wall at $y = 0$)")
    ax_T .set_ylabel(f"{y_label}\n$y$ [mm]  (wall at $y = 0$)")
    ax_Ca.set_xlabel(r"$c_{\mathrm{Ca}}$ [mol/m$^3$]")
    ax_T .set_xlabel(r"$T$ [K]")
    ax_Ca.set_title(title)
    ax_Ca.legend(fontsize=7, loc="lower right")


def main():
    print("Loading V-10b (laminar)...")
    v10b = _load_case(V10B_CASE)
    print(f"  fluid cells: {len(v10b['Cx'])}, "
          f"x range {v10b['Cx'].min()*1e3:.1f}-{v10b['Cx'].max()*1e3:.1f} mm, "
          f"y range {v10b['Cy'].min()*1e3:.2f}-{v10b['Cy'].max()*1e3:.2f} mm")
    print("Loading W-04 (turbulent)...")
    w04 = _load_case(W04_CASE)
    print(f"  fluid cells: {len(w04['Cx'])}, "
          f"x range {w04['Cx'].min()*1e3:.1f}-{w04['Cx'].max()*1e3:.1f} mm, "
          f"y range {w04['Cy'].min()*1e3:.2f}-{w04['Cy'].max()*1e3:.2f} mm")

    fig, axes = plt.subplots(2, 2, figsize=(11, 8.5), constrained_layout=True)
    (ax_Ca_L, ax_Ca_T), (ax_T_L, ax_T_T) = axes

    # Ca profiles zoomed to first 2 mm from wall so the MTBL is visible
    # in BOTH columns; T profiles use the full channel height per case.
    _plot_column(ax_Ca_L, ax_T_L, v10b, V10B_COUPON_X0, V10B_XI_MM,
                 x_tol=0.6e-3, title="V-10b  laminar  Re=367, q''=52 kW/m$^2$",
                 y_max=V10B_H_FLUID, y_label="laminar (V-10b)",
                 y_zoom=2.0e-3)

    _plot_column(ax_Ca_T, ax_T_T, w04,  W04_HEATED_X0, W04_XI_MM,
                 x_tol=2.0e-3,  title="W-04  turbulent  Re=6000, q''=49 kW/m$^2$",
                 y_max=W04_H_FLUID, y_label="turbulent (W-04)",
                 y_zoom=2.0e-3)

    fig.suptitle(
        "Wall-normal profiles at axial stations $\\xi$ from the leading edge of "
        "the heated/coupon section (t ≈ 24 h)",
        fontsize=11)
    OUTPUT_PNG.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUTPUT_PNG, dpi=150)
    print(f"wrote {OUTPUT_PNG}")


if __name__ == "__main__":
    main()
