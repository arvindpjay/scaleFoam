#!/usr/bin/env python3
"""V-17 figure: axial metal-temperature profile against the closed form
(Test 2), and the redistribution-length fit at the insulated patch
(Test 3), kappa_s = 16 and 170 W/(m K)."""

import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from post import (
    HERE, x_centers, latest_time, outer_face_T, closed_form_baseline,
    fit_decay_length, X_PATCH0, X_PATCH1, X_ENTRANCE, X_OUTLET_EXCL, H_FD,
)


def main():
    x = x_centers() * 1e3  # mm

    t_base = latest_time(os.path.join(HERE, "baseline"))
    Tw_base = outer_face_T(os.path.join(HERE, "baseline"), t_base)
    Tc, qpp, beta, m = closed_form_baseline(x_centers(), kappa_s=16.0)

    fig, axes = plt.subplots(2, 1, figsize=(7.5, 8))

    ax = axes[0]
    ax.plot(x, Tw_base - 273.15, label="scaleFoam (baseline)", color="tab:blue")
    ax.plot(x, Tc - 273.15, "--", label="closed form (Sec 2.5)", color="k")
    ax.axvspan(0, X_ENTRANCE * 1e3, color="grey", alpha=0.15, label="excluded (entrance/outlet)")
    ax.axvspan(X_OUTLET_EXCL * 1e3, x.max(), color="grey", alpha=0.15)
    ax.set_xlabel("x (mm)")
    ax.set_ylabel(r"outer-face $T$, $^\circ$C")
    ax.set_title(f"Test 2: axial profile, $\\kappa_s=16$ W/(m K), $t={t_base}$ s")
    ax.legend()
    ax.grid(alpha=0.3)

    ax = axes[1]
    colors = {"gap_k16": "tab:blue", "gap_k170": "tab:orange"}
    kappas = {"gap_k16": 16.0, "gap_k170": 170.0}
    for tag in ("gap_k16", "gap_k170"):
        case_dir = os.path.join(HERE, tag)
        if not os.path.isdir(case_dir):
            continue
        try:
            t = latest_time(case_dir)
        except RuntimeError:
            continue
        Tw = outer_face_T(case_dir, t)
        phi = Tw - Tw_base
        Lr_left, _ = fit_decay_length(x_centers(), phi, X_PATCH0, side="left")
        Lr_right, _ = fit_decay_length(x_centers(), phi, X_PATCH1, side="right")
        Lr_theory = np.sqrt(kappas[tag] * 0.002 / H_FD)
        ax.plot(x, phi, label=(
            rf"$\kappa_s={kappas[tag]:.0f}$ W/(m K): $L_r$ fit "
            rf"{np.nanmean([Lr_left, Lr_right])*1e3:.2f} mm (theory {Lr_theory*1e3:.2f} mm)"
        ), color=colors[tag])
    ax.axvspan(X_PATCH0 * 1e3, X_PATCH1 * 1e3, color="red", alpha=0.2, label="insulated patch")
    ax.set_xlim(X_PATCH0 * 1e3 - 150, X_PATCH1 * 1e3 + 150)
    ax.set_xlabel("x (mm)")
    ax.set_ylabel(r"$\phi(x) = T_{patch} - T_{baseline}$, K")
    ax.set_title("Test 3: redistribution length at the insulated patch")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)

    fig.tight_layout()
    out = os.path.join(HERE, "v17_fixed_power_strip")
    fig.savefig(out + ".png", dpi=150)
    fig.savefig(out + ".pdf")
    print(f"wrote {out}.png and {out}.pdf")


if __name__ == "__main__":
    main()
