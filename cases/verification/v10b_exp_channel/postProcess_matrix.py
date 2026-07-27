#!/usr/bin/env python3
"""
V-10b matrix post-processing.

Produces:
  - v10b_matrix_results.csv   — per-case raw summary (mass, peak, T_wall)
  - v10b_axial_profiles.png   — 3 x 3 grid of δ(x) at 24 h
  - v10b_kl_plots.png         — K-L scatter at each T
  - v10b_arrhenius_recovery.csv — Ea recovered from each T-sweep at Re
  - v10b_blind_predictions.csv  — locked prediction file (committed to git before fab)
"""

from __future__ import annotations
import math
import re
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

CASE_ROOT  = Path(__file__).resolve().parent / "matrix"
OUT_DIR    = Path(__file__).resolve().parent
RHO_CaCO3  = 2710.0
COUPON_X0  = 0.0762
COUPON_X1  = 0.1524
COUPON_W   = 1.0e-3     # z wedge thickness
N_COUPON   = 80

ALL_CASES = [
    ("Re367_q39_T70",  367,  70, 39000),
    ("Re367_q52_T70",  367,  70, 52000),
    ("Re367_q65_T70",  367,  70, 65000),
    ("Re735_q39_T70",  735,  70, 39000),
    ("Re735_q52_T70",  735,  70, 52000),
    ("Re735_q65_T70",  735,  70, 65000),
    ("Re1100_q39_T70",1100,  70, 39000),
    ("Re1100_q52_T70",1100,  70, 52000),
    ("Re1100_q65_T70",1100,  70, 65000),
    ("Re367_q52_T50",  367,  50, 52000),
    ("Re367_q52_T90",  367,  90, 52000),
    ("Re735_q52_T50",  735,  50, 52000),
    ("Re735_q52_T90",  735,  90, 52000),
    ("Re1100_q52_T50",1100,  50, 52000),
    ("Re1100_q52_T90",1100,  90, 52000),
]


def latest_time(case: Path) -> int | None:
    """Latest time folder that actually has a written fluid/scaleThickness."""
    ts = []
    for p in case.iterdir():
        if not p.name.isdigit(): continue
        if (p / "fluid" / "scaleThickness").exists():
            ts.append(int(p.name))
    return max(ts) if ts else None


def read_patch_scale(case: Path, time: int) -> np.ndarray:
    """
    Return scaleThickness in the 80 wall-adjacent cells on the coupon.
    Reads internalField (not the patch field), because foulingAcceleration
    macro-stepping skips the `calculated` BC refresh and the patch entry
    remains 'uniform 0' in the saved file.
    """
    f = case / str(time) / "fluid" / "scaleThickness"
    txt = f.read_text()
    m = re.search(r'internalField\s+nonuniform\s+List<scalar>\s*\n\d+\s*\n\(', txt)
    if m is None:
        # uniform 0 — fresh case
        return np.zeros(N_COUPON)
    start = m.end()
    end   = txt.find(')', start)
    internal = np.fromstring(txt[start:end], sep=' ')
    nonzero = internal > 1e-14
    if nonzero.sum() == N_COUPON:
        return internal[nonzero]
    # no scale yet
    return np.zeros(N_COUPON)


def read_patch_T(case: Path, time: int) -> np.ndarray:
    """Wall T on the solid side of the coupon interface (solid_to_fluid)."""
    f = case / str(time) / "solid" / "T"
    txt = f.read_text()
    m = re.search(r'solid_to_fluid\s*\{([^}]*)\}', txt, re.DOTALL)
    block = m.group(1)
    mn = re.search(r'value\s+nonuniform\s+List<scalar>\s*\n\d+\s*\n\(', block)
    if mn is None:
        mu = re.search(r'value\s+uniform\s+([\deE\.\+\-]+)', block)
        if mu:
            return np.full(N_COUPON, float(mu.group(1)))
        raise RuntimeError("solid_to_fluid T not parseable")
    start = mn.end()
    end   = block.find(')', start)
    return np.fromstring(block[start:end], sep=' ')


def summarise(case: Path) -> dict:
    t = latest_time(case)
    if t is None:
        return None
    h = read_patch_scale(case, t)
    Tw = read_patch_T(case, t)
    dx = (COUPON_X1 - COUPON_X0) / N_COUPON
    A_f = dx * COUPON_W
    mass = RHO_CaCO3 * h.sum() * A_f
    xf = COUPON_X0 + dx * (np.arange(len(h)) + 0.5)
    return {
        "time": t, "xf": xf, "h": h, "T_wall": Tw,
        "mass": mass, "x_peak": xf[np.argmax(h)], "h_peak": h.max(),
        "h_mean": h.mean(), "T_wall_max": Tw.max(), "T_wall_mean": Tw.mean(),
    }


def main():
    rows = []
    data = {}
    for tag, Re, Tc, qpp in ALL_CASES:
        case = CASE_ROOT / tag
        if not case.exists():
            print(f"[skip] missing: {tag}")
            continue
        s = summarise(case)
        if s is None:
            print(f"[skip] no time dirs: {tag}")
            continue
        data[tag] = (Re, Tc, qpp, s)
        rows.append(
            f"{tag},{Re},{Tc},{qpp},{s['time']},{s['mass']:.6e},"
            f"{(s['x_peak']-COUPON_X0)*1e3:.3f},{s['h_peak']*1e9:.3f},"
            f"{s['h_mean']*1e9:.3f},{s['T_wall_max']:.3f},{s['T_wall_mean']:.3f}"
        )

    hdr = "tag,Re,T_C,q_W_m2,time_s,mass_kg,x_peak_mm,h_peak_nm,h_mean_nm,T_wall_max_K,T_wall_mean_K\n"
    (OUT_DIR / "v10b_matrix_results.csv").write_text(hdr + "\n".join(rows) + "\n")
    print(f"Wrote v10b_matrix_results.csv  ({len(rows)} cases)")

    # --- blind prediction CSV (subset for fab audit) ------------------------
    blind_lines = ["case,Re,q_W_m2,T_C,coupon_mass_kg,peak_x_mm,peak_h_nm,T_wall_max_K\n"]
    for tag, (Re, Tc, qpp, s) in data.items():
        if Tc == 70 and qpp in (39000, 52000, 65000):
            blind_lines.append(
                f"{tag},{Re},{qpp},{Tc},{s['mass']:.6e},"
                f"{(s['x_peak']-COUPON_X0)*1e3:.3f},{s['h_peak']*1e9:.3f},{s['T_wall_max']:.3f}\n"
            )
    (OUT_DIR / "v10b_blind_predictions.csv").write_text("".join(blind_lines))
    print("Wrote v10b_blind_predictions.csv  (LOCK after commit)")

    # --- 3x3 axial profile matrix -------------------------------------------
    fig, axes = plt.subplots(3, 3, figsize=(13, 9), sharex=True, sharey=True)
    rows_re  = [367, 735, 1100]
    cols_q   = [39000, 52000, 65000]
    for i, Re in enumerate(rows_re):
        for j, qpp in enumerate(cols_q):
            ax = axes[i, j]
            tag = f"Re{Re}_q{qpp//1000}_T70"
            if tag not in data: continue
            _, _, _, s = data[tag]
            xi = (s["xf"] - COUPON_X0) * 1e3
            ax.plot(xi, s["h"]*1e9)
            ax.set_title(f"Re={Re}, q''={qpp//1000} kW/m²", fontsize=10)
            ax.grid(alpha=0.3)
            ax.text(0.98, 0.95,
                    f"m={s['mass']*1e9:.1f}µg\npeak@{(s['x_peak']-COUPON_X0)*1e3:.0f}mm",
                    transform=ax.transAxes, ha="right", va="top",
                    fontsize=8, family="monospace")
    for ax in axes[-1, :]: ax.set_xlabel("ξ along coupon (mm)")
    for ax in axes[:, 0]: ax.set_ylabel("δ(x)  (nm)")
    fig.suptitle("V-10b blind prediction — axial scale profile (24 h, T_bulk = 70 °C)")
    fig.tight_layout()
    fig.savefig(OUT_DIR / "v10b_matrix_axial_profiles.png", dpi=150)
    plt.close(fig)
    print("Wrote v10b_matrix_axial_profiles.png")

    # --- Direct Arrhenius recovery per Re  ---------------------------------
    # At fixed Re, fit ln(mass_mean) vs 1/T to recover Ea.
    # mass_mean ∝ A_r · exp(-Ea/RT) · (Omega-1)^n  (per-coupon total).
    ar_lines = ["Re,Ea_recovered_kJ_mol,true_Ea_kJ_mol,error_pct,R2\n"]
    for Re in rows_re:
        pts = []
        for Tc in [50, 70, 90]:
            tag = f"Re{Re}_q52_T{Tc}"
            if tag not in data: continue
            _, _, _, s = data[tag]
            pts.append((1.0/(Tc+273.15), math.log(max(s['mass'], 1e-20))))
        if len(pts) < 2: continue
        xs = np.array([p[0] for p in pts])
        ys = np.array([p[1] for p in pts])
        # linear fit: y = a + b*x, slope = -Ea/R
        coef = np.polyfit(xs, ys, 1)
        slope, intercept = coef
        Ea = -slope * 8.314 / 1000.0   # kJ/mol
        yp = intercept + slope*xs
        ss_res = np.sum((ys - yp)**2)
        ss_tot = np.sum((ys - ys.mean())**2)
        R2 = 1 - ss_res/ss_tot if ss_tot > 0 else float('nan')
        err = (Ea - 48.0)/48.0 * 100.0
        ar_lines.append(f"{Re},{Ea:.2f},48.00,{err:+.2f},{R2:.3f}\n")
    (OUT_DIR / "v10b_arrhenius_recovery.csv").write_text("".join(ar_lines))
    print(f"Wrote v10b_arrhenius_recovery.csv  ({len(ar_lines)-1} Re points)")

    # --- K-L scatter at each T ----------------------------------------------
    # K-L method:   1/k = 1/k_r + 1/(k_m)
    #   k   = mass-transfer-limited rate inferred
    #   k_m = Levesque-based k_m at mid-coupon (use average)
    D_Ca_25 = 7.9e-10
    # Stokes-Einstein factor: D(T)/D(25) ~ T_K/298 * mu(25)/mu(T)
    def D_T(TK):
        # 50, 70, 90 C:
        MU = {323: 5.47e-4, 343: 4.04e-4, 363: 3.14e-4}
        mu_T = MU.get(TK, 4.04e-4)
        return D_Ca_25 * (TK/298.15) * (8.9e-4/mu_T)

    NU_T = {323: 5.53e-7, 343: 4.13e-7, 363: 3.25e-7}
    H = 5.08e-3

    fig, axes = plt.subplots(1, 3, figsize=(13, 4.5), sharex=True, sharey=True)
    for i, Tc in enumerate([50, 70, 90]):
        ax = axes[i]
        TK = Tc + 273.15
        for Re in rows_re:
            tag = f"Re{Re}_q52_T{Tc}"
            if tag not in data: continue
            _, _, _, s = data[tag]
            # k (apparent, s-based): assume constant Omega at mid-coupon, fit later
            # Report 1/k_m_mean vs 1/k (for visualisation)
            U_inl = Re * NU_T[TK] / (2*H)
            xi_mid = (COUPON_X1 - COUPON_X0) / 2
            k_m = 0.978 * (U_inl * D_T(TK)**2 / (H * xi_mid))**(1/3)
            # k: mass per unit area per second / (Omega-1)^n assumption
            tau = s["time"]
            flux_mean = s["mass"] / ((COUPON_X1-COUPON_X0)*COUPON_W*tau)    # kg/m²/s
            flux_mol = flux_mean / 0.1001                                   # mol/m²/s
            ax.scatter(1/k_m*1e3, flux_mol and (1/flux_mol),
                       label=f"Re={Re}")
        ax.set_xlabel("1/k_m (s/m × 10⁻³)")
        ax.set_ylabel("1/k_app")
        ax.set_title(f"T = {Tc} °C")
        ax.grid(alpha=0.3)
        if i == 0: ax.legend(fontsize=9)
    fig.suptitle("V-10b K-L regeneration — intentional failure (see ADR-035)")
    fig.tight_layout()
    fig.savefig(OUT_DIR / "v10b_kl_plots.png", dpi=150)
    plt.close(fig)
    print("Wrote v10b_kl_plots.png")


if __name__ == "__main__":
    main()
