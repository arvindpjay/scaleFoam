#!/usr/bin/env python3
"""
Zebra-pattern diagnostic on baseline fine + ext4x.
Test 1: temporal growth of zebra (does it amplify with time?)
Test 2: which wall-row fields zebra at cell scale (δ, R, T, Ω, Ca)?
"""
import re
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path("/home/andam/scaleFoam/cases/verification/v10b_exp_channel/matrix")
OUT = Path(__file__).parent / "presentations" / "2026-04-17"

COUPON_X0 = 0.0762
COUPON_X1 = 0.1524


def read_internal(path: Path):
    if not path.exists(): return None
    txt = path.read_text()
    m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s*\n\d+\s*\n\(", txt)
    if m is None:
        mu = re.search(r"internalField\s+uniform\s+([\deE\.\+\-]+)", txt)
        if mu:
            return float(mu.group(1))
        return None
    start = m.end()
    end = txt.find(")", start)
    return np.fromstring(txt[start:end], sep=" ")


def wall_row(case: Path, t: int):
    f = case / str(t) / "fluid"
    f0 = case / "0" / "fluid"
    Cx = read_internal(f0 / "Cx"); Cy = read_internal(f0 / "Cy")
    fields = {}
    for name in ("C_Ca", "scaleThickness", "Omega", "T",
                 "precipitationRate", "SI_calcite"):
        v = read_internal(f / name)
        if v is None:
            fields[name] = np.zeros_like(Cx)
        elif np.isscalar(v):
            fields[name] = np.full_like(Cx, v)
        else:
            fields[name] = v
    x_unique = np.unique(np.round(Cx, 7)); idx=[]
    for xi in x_unique:
        col = np.where(np.isclose(Cx, xi, atol=1e-7))[0]
        idx.append(col[np.argmin(Cy[col])])
    idx = np.array(idx); idx = idx[np.argsort(Cx[idx])]
    out = {"x": Cx[idx], "y": Cy[idx]}
    for k, v in fields.items(): out[k] = v[idx]
    return out


def available_times(case: Path, max_t=86410):
    return sorted(int(p.name) for p in case.iterdir()
                  if p.name.isdigit() and (case / p.name / "fluid").exists()
                  and int(p.name) <= max_t)


# ============================================================
# TEST 1 — temporal growth of zebra in baseline fine
# ============================================================
print("=" * 70)
print("TEST 1 — temporal zebra growth (baseline fine Ca=3.5)")
print("=" * 70)
case = ROOT / "Re367_q52_T70_adr046_fine"
times = available_times(case)
# Pick hourly-ish snapshots
targets = [3605, 7205, 14405, 28805, 43205, 64805, 86410]
picks = []
for T in targets:
    cands = [t for t in times if abs(t - T) <= 10]
    if cands: picks.append(min(cands, key=lambda t: abs(t - T)))
picks = sorted(set(picks))

rows = {t: wall_row(case, t) for t in picks}
print(f"  snapshots: {picks}")

fig, axes = plt.subplots(1, 2, figsize=(13, 5.2))
colors = plt.cm.viridis(np.linspace(0.05, 0.85, len(picks)))

# Focus on coupon fine zone (xi 0..5 mm)
for t, c in zip(picks, colors):
    r = rows[t]
    xmm = r["x"] * 1000
    m = (xmm >= COUPON_X0*1000) & (xmm <= COUPON_X0*1000 + 5.5)
    xi = xmm[m] - COUPON_X0*1000
    d = r["scaleThickness"][m] * 1e6
    axes[0].plot(xi, d, color=c, lw=1.4, marker="o", ms=3.5,
                 label=f"t={t/3600:.0f} h")
    # Zebra amplitude (std of detrended δ)
    if len(d) > 4:
        d_smooth = np.convolve(d, np.ones(3)/3, mode="same")
        d_detrend = d - d_smooth
        std = d_detrend[1:-1].std()
        axes[1].plot(t/3600, std, "o", color=c, ms=7)
        print(f"  t={t/3600:5.1f} h  δ_max={d.max():6.1f} µm  "
              f"δ_mean={d.mean():5.1f}  zebra_std(detrended)={std:5.2f}")

axes[0].set_xlabel(r"$\xi$ from LE (mm)")
axes[0].set_ylabel(r"$\delta$ (µm)")
axes[0].set_title("(a) Deposit in coupon-fine zone (first 5 mm) vs time")
axes[0].legend(fontsize=8)
axes[0].grid(alpha=0.4)

axes[1].set_xlabel("time (h)")
axes[1].set_ylabel("zebra amplitude (µm, detrended std)")
axes[1].set_title("(b) Zebra amplitude growth")
axes[1].grid(alpha=0.4)
axes[1].set_yscale("log")

fig.suptitle("TEST 1 — does δ zebra grow with time? (baseline fine, Ca=3.5)",
             fontsize=11)
fig.tight_layout()
fig.savefig(OUT / "zebra_test1_temporal.png", dpi=140)
print(f"  wrote {OUT / 'zebra_test1_temporal.png'}")


# ============================================================
# TEST 2 — which fields zebra at cell scale (ext4x, t=24h)
# ============================================================
print()
print("=" * 70)
print("TEST 2 — cell-scale structure of δ, R, T, Ω, Ca (ext4x, 24 h)")
print("=" * 70)
case = ROOT / "Re367_q52_T70_adr046_fine_ext4x"
r = wall_row(case, 86410)
xmm = r["x"] * 1000
# First 20 mm of coupon (full fine zone)
m = (xmm >= COUPON_X0*1000) & (xmm <= COUPON_X0*1000 + 20.5)
xi = xmm[m] - COUPON_X0*1000

fig, axes = plt.subplots(3, 2, figsize=(13, 10))
panels = [
    ("scaleThickness", 1e6, r"$\delta$ (µm)",         axes[0,0]),
    ("precipitationRate", 1.0, r"R (mol m$^{-2}$ s$^{-1}$)", axes[0,1]),
    ("T", 1.0, r"$T_\mathrm{wall}$ (K)",        axes[1,0]),
    ("Omega", 1.0, r"$\Omega$",                 axes[1,1]),
    ("C_Ca", 1.0, r"$c_\mathrm{Ca,w}$ (mol/m³)", axes[2,0]),
    ("SI_calcite", 1.0, r"SI calcite",          axes[2,1]),
]
for field, scale, ylab, ax in panels:
    y = r[field][m] * scale
    ax.plot(xi, y, "C0-o", lw=1.3, ms=3.5)
    ax.set_xlabel(r"$\xi$ from LE (mm)")
    ax.set_ylabel(ylab)
    ax.set_title(field)
    ax.grid(alpha=0.4)
    # Detrended noise amplitude
    if len(y) > 4:
        y_smooth = np.convolve(y, np.ones(3)/3, mode="same")
        y_detrend = y - y_smooth
        rel_noise = 100 * np.abs(y_detrend[1:-1]).mean() / abs(y[1:-1]).mean()
        ax.text(0.95, 0.05, f"rel noise = {rel_noise:.2f} %",
                transform=ax.transAxes, ha="right", va="bottom",
                fontsize=9, bbox=dict(fc="white", ec="0.6", alpha=0.85))
        print(f"  {field:20s} rel cell-scale noise = {rel_noise:6.2f} %")

fig.suptitle("TEST 2 — which wall-row fields show cell-scale noise? "
             "(ext4x, Ca=3.5, t=24 h, first 20 mm)",
             fontsize=11)
fig.tight_layout()
fig.savefig(OUT / "zebra_test2_fields.png", dpi=140)
print(f"  wrote {OUT / 'zebra_test2_fields.png'}")

print()
print("=" * 70)
print("INTERPRETATION HINTS")
print("=" * 70)
print("""
  TEST 1:
    - If zebra_std grows roughly exponentially with t -> positive feedback confirmed
    - If zebra_std saturates/shrinks -> scheme-level noise, no amplification
    - If zebra is present at 1h at full amplitude -> instantaneous (scheme) issue

  TEST 2:
    - If δ, R, T, Ω, Ca all zebra in-phase -> coupled feedback
    - If only R and δ zebra but T, Ω, Ca smooth -> chemistry-call pattern
      (chemistryLayers BFS or PhreeqcRM cell-order dependence)
    - If δ zebra but R smooth -> time-integration bug in scaleThickness update
""")
