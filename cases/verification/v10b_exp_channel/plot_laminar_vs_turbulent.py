#!/usr/bin/env python3
"""
V-10b laminar vs turbulent overlay at matched q'' = 52 kW/m^2, T_bulk = 70 C,
t = 24 h. Falsification test #2 from CL-deposit-peak-regime-dependence:
  - Laminar Re=367 : predict entrance peak (xi=0)
  - Turbulent Re=6000 : predict interior peak (xi ~ 30-50% of L_coupon)

Reads scaleThickness from each case's latest time, averages to a 1D axial
profile by columnising on x, overlays the two, annotates peak location and
peak/mean ratio, and writes the PNG into the Obsidian vault.
"""
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

BASE = Path("/home/andam/scaleFoam/cases/verification/v10b_exp_channel/matrix")
CASE_LAM = BASE / "Re367_q52_T70"
CASE_TUR = BASE / "Re6000_q52_T70_turb"

COUPON_X0 = 0.0762     # 3" from inlet
COUPON_X1 = 0.1524     # 6" from inlet
L_COUPON  = COUPON_X1 - COUPON_X0      # 76.2 mm

OUT = Path(
    "/home/andam/Agents/Claude/PhdResearch/knowledge/presentations/"
    "2026-04-17/v10b_laminar_vs_turbulent.png"
)


def latest_time_with(case: Path, field: str) -> str | None:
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
    if not times:
        return None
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


def load_axial_profile(case: Path, field: str = "scaleThickness") -> tuple:
    t = latest_time_with(case, field)
    if t is None:
        raise SystemExit(f"{case.name}: no time directory has {field}")
    fluid = case / t / "fluid"
    vals = read_scalar(fluid / field)
    Cx = read_scalar(fluid / "Cx")
    Cy = read_scalar(fluid / "Cy")

    # scaleThickness is a volume field but only the wall-adjacent cell row
    # carries meaningful values. Extract the wall-adjacent row by picking
    # cells at the min-y slice in the coupon region.
    in_coupon = (Cx >= COUPON_X0 - 1e-4) & (Cx <= COUPON_X1 + 1e-4)
    if not in_coupon.any():
        raise SystemExit(f"{case.name}: no cells in coupon x range")
    y_wall = Cy[in_coupon].min()
    wall_row = in_coupon & (Cy < y_wall + 1e-5)
    x  = Cx[wall_row]
    dl = vals[wall_row]
    order = np.argsort(x)
    return t, x[order], dl[order]


def summarize(x: np.ndarray, dl: np.ndarray) -> dict:
    peak_idx = int(np.argmax(dl))
    peak = float(dl[peak_idx])
    xi_peak_mm = float((x[peak_idx] - COUPON_X0) * 1e3)
    xi_peak_frac = xi_peak_mm / (L_COUPON * 1e3)
    mean = float(np.trapz(dl, x) / (x[-1] - x[0]))
    ratio = peak / mean if mean > 0 else np.nan
    return dict(peak_um=peak * 1e6,
                mean_um=mean * 1e6,
                peak_over_mean=ratio,
                xi_peak_mm=xi_peak_mm,
                xi_peak_frac=xi_peak_frac)


def main():
    t_lam, x_lam, dl_lam = load_axial_profile(CASE_LAM)
    t_tur, x_tur, dl_tur = load_axial_profile(CASE_TUR)

    stats_lam = summarize(x_lam, dl_lam)
    stats_tur = summarize(x_tur, dl_tur)

    xi_lam_mm = (x_lam - COUPON_X0) * 1e3
    xi_tur_mm = (x_tur - COUPON_X0) * 1e3

    fig, ax = plt.subplots(1, 1, figsize=(9.5, 5.2), constrained_layout=True)

    ax.plot(xi_lam_mm, dl_lam * 1e6, lw=2.0,
            color="tab:blue",
            label=(f"V-10b laminar  Re=367  "
                   f"(peak {stats_lam['peak_um']:.0f} µm @ "
                   f"ξ={stats_lam['xi_peak_mm']:.1f} mm, "
                   f"p/m={stats_lam['peak_over_mean']:.2f}×)"))
    ax.plot(xi_tur_mm, dl_tur * 1e6, lw=2.0,
            color="tab:orange",
            label=(f"V-10b turbulent  Re=6000  kOmegaSST  "
                   f"(peak {stats_tur['peak_um']:.0f} µm @ "
                   f"ξ={stats_tur['xi_peak_mm']:.1f} mm, "
                   f"p/m={stats_tur['peak_over_mean']:.2f}×)"))

    # Annotate peak locations
    ax.axvline(stats_lam["xi_peak_mm"], color="tab:blue",  ls="--", lw=0.8, alpha=0.5)
    ax.axvline(stats_tur["xi_peak_mm"], color="tab:orange", ls="--", lw=0.8, alpha=0.5)

    ax.set_xlim(0, L_COUPON * 1e3)
    ax.set_xlabel(r"$\xi$ along coupon [mm]")
    ax.set_ylabel(r"deposit thickness $\delta$ [µm]")
    ax.set_title(
        rf"V-10b  q''=52 kW/m²  T$_\mathrm{{bulk}}$=70 °C  t≈24 h — "
        rf"laminar vs turbulent"
    )
    ax.grid(alpha=0.3)
    ax.legend(loc="upper right", fontsize=9)

    OUT.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT, dpi=150)
    print(f"wrote {OUT}")
    print()
    print("Summary:")
    print(f"  laminar (t={t_lam}):  {stats_lam}")
    print(f"  turbulent (t={t_tur}): {stats_tur}")


if __name__ == "__main__":
    main()
