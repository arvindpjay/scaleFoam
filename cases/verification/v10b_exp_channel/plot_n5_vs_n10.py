#!/usr/bin/env python3
"""chemistryLayers N=5 vs N=10 sensitivity check at 6 h, same geometry/BCs.

Panel (a): δ(ξ) along coupon — should be indistinguishable if N=5 resolves δ_c.
Panel (b): Ca(y) at ξ=5 mm — the LE region where BL is thin.
Panel (c): Ca(y) at ξ=20 mm — the peak-δ region.
Panel (d): Ca(y) at ξ=60 mm — the thick-BL region.

The Ca(y) panels overlay Lévêque δ_c(x) and the chem-zone top edges.
"""
import re
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path("/home/andam/scaleFoam/cases/verification/v10b_exp_channel/matrix")
OUT = Path(__file__).parent / "presentations" / "2026-04-17"
CASE_N5  = ROOT / "Re367_q52_T70_adr046_fine_full"
CASE_N10 = ROOT / "Re367_q52_T70_adr046_fine_full_N10_6h"

COUPON_X0 = 0.0762
H_CHANNEL = 5.08e-3
RE, SC = 367, 340.0
T_SNAP = 21600  # Use 21600 for both (both cases have it)


def read_scalar(p):
    if not p.exists(): return None
    t = p.read_text()
    m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s*\n\d+\s*\n\(", t)
    if m is None: return None
    return np.fromstring(t[m.end():t.find(")", m.end())], sep=" ")


def slice_at_x(Cx, Cy, field, x_target):
    x_unique = np.unique(np.round(Cx, 7))
    x_nearest = x_unique[np.argmin(np.abs(x_unique - x_target))]
    mask = np.isclose(Cx, x_nearest, atol=1e-7)
    y = Cy[mask]; v = field[mask]
    order = np.argsort(y)
    return y[order], v[order], x_nearest


def wall_row(case, t):
    Cx = read_scalar(case/"0/fluid/Cx"); Cy = read_scalar(case/"0/fluid/Cy")
    sc = read_scalar(case/str(t)/"fluid/scaleThickness")
    if sc is None: sc = np.zeros_like(Cx)
    x_u = np.unique(np.round(Cx, 7))
    idx = []
    for xi in x_u:
        col = np.where(np.isclose(Cx, xi, atol=1e-7))[0]
        idx.append(col[np.argmin(Cy[col])])
    idx = np.array(idx); idx = idx[np.argsort(Cx[idx])]
    return Cx[idx], sc[idx]


def leveque_dc(x):
    if x <= 0: return 0
    return H_CHANNEL * (1.5*(x/H_CHANNEL)/(RE*SC))**(1/3)


def cell_edges(N_y=40, grading=30, H=H_CHANNEL):
    r = grading ** (1/(N_y-1))
    h1 = H * (r - 1) / (r**N_y - 1)
    edges = [0.0]; h = h1
    for _ in range(N_y):
        edges.append(edges[-1] + h); h *= r
    return np.array(edges)


def find_snapshot(case, t_target):
    times = sorted(int(p.name) for p in case.iterdir()
                   if p.name.isdigit() and (case/p.name/"fluid").exists())
    # take the snapshot closest to but not exceeding t_target
    candidates = [t for t in times if t <= t_target + 50]
    return max(candidates) if candidates else max(times)


def main():
    t5  = find_snapshot(CASE_N5, T_SNAP)
    t10 = find_snapshot(CASE_N10, T_SNAP)
    print(f"N=5  snapshot: t = {t5} s")
    print(f"N=10 snapshot: t = {t10} s")

    # δ(ξ) wall row
    Cx5,  d5  = wall_row(CASE_N5,  t5)
    Cx10, d10 = wall_row(CASE_N10, t10)
    xi5_mm  = (Cx5  - COUPON_X0) * 1000
    xi10_mm = (Cx10 - COUPON_X0) * 1000

    # Ca(y) field
    Cx5f  = read_scalar(CASE_N5  / "0/fluid/Cx")
    Cy5f  = read_scalar(CASE_N5  / "0/fluid/Cy")
    Ca5   = read_scalar(CASE_N5  / str(t5)  / "fluid/C_Ca")
    Cx10f = read_scalar(CASE_N10 / "0/fluid/Cx")
    Cy10f = read_scalar(CASE_N10 / "0/fluid/Cy")
    Ca10  = read_scalar(CASE_N10 / str(t10) / "fluid/C_Ca")

    edges = cell_edges()
    y5  = edges[5]   # N=5 chem-zone top
    y10 = edges[10]  # N=10 chem-zone top

    fig, axes = plt.subplots(2, 2, figsize=(11, 7.5))

    # (a) δ(ξ) overlay
    ax = axes[0, 0]
    m5  = (xi5_mm  >= 0) & (xi5_mm  <= 76.2)
    m10 = (xi10_mm >= 0) & (xi10_mm <= 76.2)
    ax.plot(xi5_mm[m5],   d5[m5]*1e6,   "C0-",  lw=1.4, label="N=5  (baseline)")
    ax.plot(xi10_mm[m10], d10[m10]*1e6, "C3--", lw=1.3, label="N=10 (check)")
    ax.set_xlabel(r"$\xi$ (mm from coupon LE)"); ax.set_ylabel(r"$\delta$ (µm)")
    d5_peak  = d5[m5].max()*1e6
    d10_peak = d10[m10].max()*1e6
    pct = (d10_peak - d5_peak) / d5_peak * 100
    ax.set_title(f"(a) δ(ξ) at t=6 h — N=5 peak {d5_peak:.1f} µm, "
                 f"N=10 peak {d10_peak:.1f} µm  (Δ = {pct:+.2f}%)")
    ax.set_xlim(0, 76.2); ax.grid(alpha=0.3); ax.legend(fontsize=9)

    # (b), (c), (d): Ca(y) at three stations
    stations = [0.0762 + 5e-3, 0.0762 + 20e-3, 0.0762 + 60e-3]
    labels = [(0, 1, "ξ = 5 mm"), (1, 0, "ξ = 20 mm"), (1, 1, "ξ = 60 mm")]
    for (i, j, lbl), xa in zip(labels, stations):
        ax = axes[i, j]
        y_n5,  c_n5,  x_n5  = slice_at_x(Cx5f,  Cy5f,  Ca5,  xa)
        y_n10, c_n10, x_n10 = slice_at_x(Cx10f, Cy10f, Ca10, xa)
        ax.plot(y_n5*1e6,  c_n5,  "C0-o", lw=1.3, ms=2.5, label="N=5")
        ax.plot(y_n10*1e6, c_n10, "C3--s", lw=1.2, ms=2.5, alpha=0.9, label="N=10")
        dc = leveque_dc(xa - COUPON_X0)
        ax.axvline(dc*1e6,     color="purple", ls="--", lw=1.0, alpha=0.6,
                   label=f"Lévêque δ_c = {dc*1e6:.0f} µm")
        ax.axvline(y5*1e6,     color="tab:gray",  ls=":",  lw=1.0, alpha=0.7,
                   label=f"N=5 top ({y5*1e6:.0f} µm)")
        ax.axvline(y10*1e6,    color="tab:brown", ls=":",  lw=1.0, alpha=0.7,
                   label=f"N=10 top ({y10*1e6:.0f} µm)")
        ax.set_xscale("log"); ax.set_xlim(5, 2000)
        ax.set_xlabel(r"$y$ (µm from coupon surface)")
        ax.set_ylabel(r"$c_\mathrm{Ca}$ (mol/m³)")
        ax.set_title(f"({['b','c','d'][labels.index((i,j,lbl))]}) Ca(y) at {lbl}")
        ax.grid(alpha=0.3, which="both")
        if (i, j) == (0, 1):
            ax.legend(fontsize=7, loc="lower right")

    fig.suptitle(r"chemistryLayers N=5 vs N=10 — Ca=3.5, Re=367, $q''$=52 kW/m², t=6 h",
                 fontsize=11)
    fig.tight_layout()
    out = OUT / "n5_vs_n10_comparison.png"
    fig.savefig(out, dpi=140)
    print(f"wrote {out}")

    # Numerical verdict
    print(f"\nVerdict: δ_peak shift N=5→N=10 = {pct:+.2f}%")
    if abs(pct) < 1.0:
        print("→ Within ±1% — chemistryLayers N=5 is safe for production.")
    else:
        print("→ >1% shift — N-dependence non-negligible; document in Ch 5.")


if __name__ == "__main__":
    main()
