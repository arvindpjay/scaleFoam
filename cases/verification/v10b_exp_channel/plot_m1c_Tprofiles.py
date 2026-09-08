#!/usr/bin/env python3
"""M1-c (Ca=1.5) substrate vs scale-surface T at t=6 h, same layout + axes
as plot_ca35_Tprofiles.py."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import plot_ca35_Tprofiles as base
import numpy as np
import matplotlib.pyplot as plt

base.CASE = Path("/home/andam/scaleFoam/cases/verification/v10b_exp_channel/matrix/"
                 "M1_sweep/M1-c_Ca1p5")
T_TARGET = 21610  # 6 h snapshot


def main():
    d = base.series_at_time(base.CASE, T_TARGET)

    m_cp_w = (d["xi_wall"] >= 0) & (d["xi_wall"] <= 76.2)
    xi_w    = d["xi_wall"][m_cp_w]
    Tscl    = d["Tf_wall"][m_cp_w] - 273.15
    delta_m = d["delta_wall"][m_cp_w]
    delta   = delta_m * 1e6
    dT      = base.QPP * delta_m / base.KAPPA_SCALE
    Tsub    = Tscl + dT

    print(f"M1-c t={T_TARGET} s:")
    print(f"  T_scale_surface max = {Tscl.max():.1f} °C")
    print(f"  T_substrate max     = {Tsub.max():.1f} °C")
    print(f"  ΔT_scale max        = {dT.max():.3f} K  at δ_peak={delta.max():.2f} µm")

    fig, axes = plt.subplots(2, 2, figsize=(11, 7.5))

    ax = axes[0, 0]
    ax.plot(xi_w, Tsub, "C3-", lw=1.4, label=r"$T_\mathrm{substrate}$ (metal surface)")
    ax.plot(xi_w, Tscl, "C0-", lw=1.4, label=r"$T_\mathrm{scale\,surface}$ (fluid sees)")
    ax.fill_between(xi_w, Tscl, Tsub, color="tab:orange", alpha=0.20,
                    label=r"$\Delta T_\mathrm{scale}=q''\delta/\kappa_\mathrm{scale}$")
    ax.set_xlabel(r"$\xi$ (mm from coupon LE)")
    ax.set_ylabel("T (°C)")
    ax.set_title("(a) Substrate vs scale-surface temperature")
    ax.set_xlim(0, 76.2); ax.grid(alpha=0.3); ax.legend(fontsize=9, loc="best")

    ax = axes[0, 1]
    ax.plot(xi_w, dT, "C3-", lw=1.4)
    ax.set_xlabel(r"$\xi$ (mm)"); ax.set_ylabel(r"$\Delta T_\mathrm{scale}$ (K)")
    ax.set_title(r"(b) $\Delta T_\mathrm{scale}=q''\delta/\kappa_\mathrm{scale}$ "
                 f"— peak {dT.max():.3f} K")
    ax.set_xlim(0, 76.2); ax.grid(alpha=0.3)

    ax = axes[1, 0]
    ax.plot(xi_w, delta, "C2-", lw=1.3)
    ax.set_xlabel(r"$\xi$ (mm)"); ax.set_ylabel(r"$\delta$ (µm)")
    ax.set_title(f"(c) Deposit thickness  —  peak {delta.max():.2f} µm "
                 f"at ξ={xi_w[delta.argmax()]:.2f} mm")
    ax.set_xlim(0, 76.2); ax.grid(alpha=0.3)

    ax = axes[1, 1]
    m_zoom = xi_w <= 5
    ax.plot(xi_w[m_zoom], Tsub[m_zoom], "C3-o", lw=1.4, ms=3, label="substrate")
    ax.plot(xi_w[m_zoom], Tscl[m_zoom], "C0-o", lw=1.4, ms=3, label="scale surface")
    ax.fill_between(xi_w[m_zoom], Tscl[m_zoom], Tsub[m_zoom],
                    color="tab:orange", alpha=0.25)
    ax.set_xlabel(r"$\xi$ (mm)"); ax.set_ylabel("T (°C)")
    ax.set_title("(d) Leading-edge zoom (0–5 mm)")
    ax.set_xlim(0, 5); ax.grid(alpha=0.3); ax.legend(fontsize=9)

    fig.suptitle(f"M1-c (Ca=1.5) substrate vs scale-surface T at "
                 f"t=6 h  (Re=367, $q''$=52 kW/m², "
                 f"$\\kappa_\\mathrm{{scale}}$={base.KAPPA_SCALE} W/mK)",
                 fontsize=10)
    fig.tight_layout()
    out = base.OUT / "m1c_Tprofiles_t06h.png"
    fig.savefig(out, dpi=140)
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
