#!/usr/bin/env python3
"""M1-c (Ca=1.5) deep-dive: δ, Ω, Ca_wall, T_wall vs ξ — full coupon + LE zoom."""
import sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).parent))
from m1_analyze import analyze_case

OUT = Path(__file__).parent / "presentations" / "2026-04-17"

r = analyze_case("M1-c_Ca1p5")
xi, delta, Ca, Om, T = r["xi"], r["delta"], r["Ca_wall"], r["Omega"], r["T_wall"]

fig, axes = plt.subplots(2, 2, figsize=(11, 7.5))

# (a) δ(ξ) full coupon
ax = axes[0, 0]
ax.plot(xi, delta, "C2-", lw=1.2)
ax.set_xlabel(r"$\xi$ (mm from coupon LE)")
ax.set_ylabel(r"$\delta$ (µm)")
ax.set_title(f"(a) Deposit thickness — full coupon, t=6 h\n"
             f"peak = {delta.max():.2f} µm at ξ = {xi[np.argmax(delta)]:.2f} mm")
ax.set_xlim(0, 76.2); ax.grid(alpha=0.3)

# (b) LE zoom 0-5 mm
ax = axes[0, 1]
m = xi <= 5
ax.plot(xi[m], delta[m], "C2-o", lw=1.3, ms=3)
ax.set_xlabel(r"$\xi$ (mm)"); ax.set_ylabel(r"$\delta$ (µm)")
ax.set_title("(b) Leading-edge zoom (0–5 mm)")
ax.set_xlim(0, 5); ax.grid(alpha=0.3)

# (c) Ω and Ca wall
ax = axes[1, 0]
ax.plot(xi, Om, "C1-", lw=1.2, label=r"$\Omega_\mathrm{wall}$")
ax.axhline(1.0, color="0.4", ls="--", lw=0.8, label=r"$\Omega=1$ (saturation)")
ax.set_xlabel(r"$\xi$ (mm)")
ax.set_ylabel(r"$\Omega_\mathrm{wall}$", color="C1")
ax.tick_params(axis='y', labelcolor="C1")
ax.set_xlim(0, 76.2); ax.grid(alpha=0.3)
ax2 = ax.twinx()
ax2.plot(xi, Ca, "C0-", lw=1.0, alpha=0.7, label=r"$c_\mathrm{Ca,wall}$")
ax2.set_ylabel(r"$c_\mathrm{Ca,wall}$ (mol/m³)", color="C0")
ax2.tick_params(axis='y', labelcolor="C0")
ax.set_title(r"(c) $\Omega_\mathrm{wall}$ drops below 1 at ξ ≈ 0.7 mm — reaction shuts off")
ax.legend(loc="upper right", fontsize=9)

# (d) T_wall
ax = axes[1, 1]
ax.plot(xi, T, "C3-", lw=1.2)
ax.set_xlabel(r"$\xi$ (mm)"); ax.set_ylabel(r"$T_\mathrm{wall}$ (°C)")
ax.set_title(f"(d) Wall temperature — max {T.max():.1f} °C")
ax.set_xlim(0, 76.2); ax.grid(alpha=0.3)

fig.suptitle(r"M1-c deep-dive: Re=367, Ca=1.5 mol/m³, $q''$=52 kW/m², t=6 h — "
             r"dilute-Ca regime, LE-concentrated deposit",
             fontsize=11)
fig.tight_layout()
out = OUT / "m1c_deepdive.png"
fig.savefig(out, dpi=140)
print(f"wrote {out}")
