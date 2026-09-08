#!/usr/bin/env python3
"""Diagnostic: does the chemistryLayers N=5 boundary cause a kink in C_Ca(y)?

For each axial station, we overlay:
  - C_Ca(y) (blue)
  - Omega(y) (orange, right axis)
  - precipitationRate(y) (green, inside chem zone)
  - the actual chemistryLayers cell boundary (red dashed)
  - the Lévêque δ_c(x) (purple dashed)

If the kink in Ca aligns with the chem boundary (not with δ_c/3 or grading jump),
chemistryLayers is influencing the profile and N may need to increase.
"""
import re
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path("/home/andam/scaleFoam/cases/verification/v10b_exp_channel/matrix/"
            "Re367_q52_T70_adr046_fine_full")
OUT = Path(__file__).parent / "presentations" / "2026-04-17"

COUPON_X0 = 0.0762
H_CHANNEL = 5.08e-3
RE, SC = 367, 340.0
N_LAYERS = 5


def read_scalar(p):
    if not p.exists(): return None
    t = p.read_text()
    m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s*\n\d+\s*\n\(", t)
    if m is None: return None
    return np.fromstring(t[m.end():t.find(")", m.end())], sep=" ")


def slice_at_x(Cx, Cy, field, x_target):
    x_unique = np.unique(np.round(Cx, 7))
    x_nearest = x_unique[np.argmin(np.abs(x_unique - x_target))]
    m = np.isclose(Cx, x_nearest, atol=1e-7)
    y = Cy[m]
    v = field[m]
    order = np.argsort(y)
    return y[order], v[order]


def leveque_dc(x_from_coupon):
    """Lévêque concentration BL thickness at distance x from coupon LE."""
    if x_from_coupon <= 0: return 0
    return H_CHANNEL * (1.5*(x_from_coupon/H_CHANNEL)/(RE*SC))**(1.0/3.0)


def cell_heights(N=40, grading=30, H=H_CHANNEL):
    """Return cell-edge heights for simpleGrading(1 G 1) on N cells over H."""
    r = grading ** (1.0/(N-1))
    h1 = H * (r - 1.0) / (r**N - 1.0)
    edges = [0.0]; h = h1
    for i in range(N):
        edges.append(edges[-1] + h)
        h *= r
    return np.array(edges)


def main():
    Cx = read_scalar(ROOT/"0/fluid/Cx")
    Cy = read_scalar(ROOT/"0/fluid/Cy")
    Ca = read_scalar(ROOT/"86400/fluid/C_Ca")
    Om = read_scalar(ROOT/"86400/fluid/Omega")
    R  = read_scalar(ROOT/"86400/fluid/precipitationRate")

    edges = cell_heights()
    y_chem_top = edges[N_LAYERS]
    print(f"chem-zone top edge y = {y_chem_top*1e6:.1f} µm")
    print(f"first 5 cell centres (µm): {[(edges[i]+edges[i+1])/2*1e6 for i in range(5)]}")
    print(f"cell-size jump at edge 5→6: {(edges[6]-edges[5])/(edges[5]-edges[4]):.2f}×")

    stations = [COUPON_X0 + xi*1e-3 for xi in [5, 20, 40, 60, 75]]
    fig, axes = plt.subplots(len(stations), 1, figsize=(11, 3.2*len(stations)),
                             sharex=True)
    for ax, xa in zip(axes, stations):
        xi_mm = (xa - COUPON_X0)*1000
        y, c = slice_at_x(Cx, Cy, Ca, xa)
        _, om = slice_at_x(Cx, Cy, Om, xa)
        _, rr = slice_at_x(Cx, Cy, R,  xa)
        dc = leveque_dc(xa - COUPON_X0)
        ax.plot(y*1e6, c, "C0-o", lw=1.4, ms=3, label=r"$c_\mathrm{Ca}$ (mol/m³)")
        ax.set_xscale("log"); ax.set_xlim(5, 2000)
        ax.set_ylabel(r"$c_\mathrm{Ca}$", color="C0")
        ax.tick_params(axis='y', labelcolor="C0")
        ax2 = ax.twinx()
        ax2.semilogy(y*1e6, np.maximum(om, 1e-3), "C1-s", lw=1.1, ms=3, alpha=0.7,
                     label=r"$\Omega$")
        ax2.set_ylabel(r"$\Omega$", color="C1"); ax2.tick_params(axis='y', labelcolor="C1")
        ax2.set_ylim(1e-3, 100)
        # Chem-zone boundary
        ax.axvline(y_chem_top*1e6, color="red", ls="--", lw=1.2,
                   label=f"chemistryLayers N={N_LAYERS} top ({y_chem_top*1e6:.0f} µm)")
        # Leveque BL thickness
        ax.axvline(dc*1e6, color="purple", ls="--", lw=1.2,
                   label=f"Lévêque $\\delta_c$={dc*1e6:.0f} µm")
        ax.axvline(dc*1e6/3, color="purple", ls=":", lw=0.9,
                   label=f"$\\delta_c/3$={dc*1e6/3:.0f} µm")
        # mark cell-size-jump location (top of 5th cell)
        for i in [5, 10, 20]:
            ax.axvline(edges[i]*1e6, color="0.7", ls=":", lw=0.5)
        ax.set_title(f"ξ = {xi_mm:.0f} mm into coupon", fontsize=10)
        ax.grid(alpha=0.3, which="both")
        # Legend only on first
        if xa == stations[0]:
            lines1, labels1 = ax.get_legend_handles_labels()
            lines2, labels2 = ax2.get_legend_handles_labels()
            ax.legend(lines1+lines2, labels1+labels2, loc="center right", fontsize=8)

    axes[-1].set_xlabel(r"$y$ (µm from coupon surface, log scale)")
    fig.suptitle("Chemistry-zone boundary vs Lévêque BL — does N=5 cut the BL short?",
                 fontsize=11)
    fig.tight_layout()
    out = OUT/"runtime_E_chemzone_diagnostic.png"
    fig.savefig(out, dpi=140, bbox_inches="tight")
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
