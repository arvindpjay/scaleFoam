#!/usr/bin/env python3
"""Ca=3.5 baseline (fine_full) deep-dive at t=6 h — same layout as m1c_deepdive.py
so that Ca=1.5 and Ca=3.5 regimes can be compared side-by-side."""
import re
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

CASE = Path("/home/andam/scaleFoam/cases/verification/v10b_exp_channel/matrix/"
            "Re367_q52_T70_adr046_fine_full")
OUT = Path(__file__).parent / "presentations" / "2026-04-17"

T_TARGET = 21600  # 6 h, matching M1-c snapshot
COUPON_X0 = 0.0762
COUPON_X1 = 0.1524


def read_internal(path: Path):
    if not path.exists(): return None
    txt = path.read_text()
    m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s*\n\d+\s*\n\(", txt)
    if m is None: return None
    s = m.end(); e = txt.find(")", s)
    return np.fromstring(txt[s:e], sep=" ")


def wall_row(case: Path, t: int) -> dict:
    f  = case / str(t) / "fluid"
    f0 = case / "0"    / "fluid"
    Cx = read_internal(f0 / "Cx"); Cy = read_internal(f0 / "Cy")
    fields = {}
    for k in ("C_Ca", "scaleThickness", "Omega", "T"):
        v = read_internal(f / k)
        fields[k] = v if v is not None else np.zeros_like(Cx)
    x_unique = np.unique(np.round(Cx, 7))
    idx = []
    for xi in x_unique:
        col = np.where(np.isclose(Cx, xi, atol=1e-7))[0]
        idx.append(col[np.argmin(Cy[col])])
    idx = np.array(idx); idx = idx[np.argsort(Cx[idx])]
    return {k: v[idx] for k, v in {"x": Cx, **fields}.items()}


r = wall_row(CASE, T_TARGET)
xi_all = (r["x"] - COUPON_X0) * 1000.0  # mm from coupon LE
m_cp = (xi_all >= 0) & (xi_all <= 76.2)
xi    = xi_all[m_cp]
delta = r["scaleThickness"][m_cp] * 1e6  # µm
Ca    = r["C_Ca"][m_cp]
Om    = r["Omega"][m_cp]
T     = r["T"][m_cp] - 273.15

print(f"Ca=3.5 baseline at t={T_TARGET}s: peak δ={delta.max():.2f} µm @ ξ={xi[np.argmax(delta)]:.2f} mm")
print(f"  Ω range: {Om.min():.2f} – {Om.max():.2f}")
print(f"  T_wall range: {T.min():.1f} – {T.max():.1f} °C")

fig, axes = plt.subplots(2, 2, figsize=(11, 7.5))

ax = axes[0, 0]
ax.plot(xi, delta, "C2-", lw=1.2)
ax.set_xlabel(r"$\xi$ (mm from coupon LE)")
ax.set_ylabel(r"$\delta$ (µm)")
ax.set_title(f"(a) Deposit thickness — full coupon, t=6 h\n"
             f"peak = {delta.max():.2f} µm at ξ = {xi[np.argmax(delta)]:.2f} mm")
ax.set_xlim(0, 76.2); ax.grid(alpha=0.3)

ax = axes[0, 1]
m_zoom = xi <= 5
ax.plot(xi[m_zoom], delta[m_zoom], "C2-o", lw=1.3, ms=3)
ax.set_xlabel(r"$\xi$ (mm)"); ax.set_ylabel(r"$\delta$ (µm)")
ax.set_title("(b) Leading-edge zoom (0–5 mm)")
ax.set_xlim(0, 5); ax.grid(alpha=0.3)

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
ax.set_title(r"(c) $\Omega_\mathrm{wall}$ stays $\gg 1$ across coupon — "
             r"reaction active everywhere")
ax.legend(loc="upper right", fontsize=9)

ax = axes[1, 1]
ax.plot(xi, T, "C3-", lw=1.2)
ax.set_xlabel(r"$\xi$ (mm)"); ax.set_ylabel(r"$T_\mathrm{wall}$ (°C)")
ax.set_title(f"(d) Wall temperature — max {T.max():.1f} °C")
ax.set_xlim(0, 76.2); ax.grid(alpha=0.3)

fig.suptitle(r"Ca=3.5 baseline deep-dive: Re=367, $q''$=52 kW/m², t=6 h — "
             r"supersaturated regime, interior-peak deposit",
             fontsize=11)
fig.tight_layout()
out = OUT / "ca35_deepdive.png"
fig.savefig(out, dpi=140)
print(f"wrote {out}")
