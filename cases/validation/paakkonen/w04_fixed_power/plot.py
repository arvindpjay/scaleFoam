#!/usr/bin/env python3
"""Regenerate the case's figure: deposit thickness and outer-face (sheath)
temperature vs axial position, this case against w04_accel (../w04_accel_ref,
a read-only copy of the committed w04_accel result's final time directory)."""

import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from post import (
    HERE, x_centers, latest_time, heatedwall_T, deposit_profile,
)


def main():
    x = x_centers() * 1e3  # mm

    t_new = latest_time(HERE)
    Tw_new = heatedwall_T(HERE, t_new) - 273.15
    delta_new = deposit_profile(HERE, t_new) * 1e6

    ref_dir = os.path.join(HERE, "..", "w04_accel_ref")
    have_ref = os.path.isdir(ref_dir) and any(
        d.replace('.', '', 1).isdigit() for d in os.listdir(ref_dir)
    )

    fig, axes = plt.subplots(2, 1, figsize=(7, 7), sharex=True)

    axes[0].plot(x, delta_new, label=f"w04_fixed_power, t={t_new} s", color="tab:blue")
    axes[1].plot(x, Tw_new, label=f"w04_fixed_power, t={t_new} s", color="tab:blue")

    if have_ref:
        t_ref = latest_time(ref_dir)
        Tw_ref = heatedwall_T(ref_dir, t_ref) - 273.15
        delta_ref = deposit_profile(ref_dir, t_ref) * 1e6
        axes[0].plot(x, delta_ref, "--", label=f"w04_accel (A-12), t={t_ref} s", color="tab:orange")
        axes[1].plot(x, Tw_ref, "--", label=f"w04_accel (A-12), t={t_ref} s", color="tab:orange")

    axes[0].set_ylabel(r"$\delta$ (deposit thickness), $\mu$m")
    axes[0].legend()
    axes[0].grid(alpha=0.3)

    axes[1].set_xlabel("x (mm)")
    axes[1].set_ylabel(r"outer-face (sheath) $T$, $^\circ$C")
    axes[1].legend()
    axes[1].grid(alpha=0.3)

    fig.suptitle("W-04 fixed power: volumetric source vs fixed-flux (w04_accel)")
    fig.tight_layout()

    out = os.path.join(HERE, "w04_fixed_power")
    fig.savefig(out + ".png", dpi=150)
    fig.savefig(out + ".pdf")
    print(f"wrote {out}.png and {out}.pdf")


if __name__ == "__main__":
    main()
