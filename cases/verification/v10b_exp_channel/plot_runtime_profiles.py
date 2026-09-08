#!/usr/bin/env python3
"""Supporting figures for the scaleFoam runtime architecture note.

Produces 4 plots illustrating what happens at each stage:
  A) Velocity development (Phase 1 end)          — U(y) at 5 axial stations
  B) Thermal boundary layer growing on coupon    — T(y) at 5 stations, t=5 and t=24h
  C) Concentration boundary layer (Phase 2, 24h) — C_Ca(y) at 5 stations
  D) Chemistry-active zone on the 2D mesh        — which cells PhreeqcRM solves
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
COUPON_X1 = 0.1524
H_CHANNEL = 5.08e-3
N_LAYERS = 5          # chemistryLayers N
STATIONS_MM = [-10, 0, 10, 40, 76]   # ξ = x − 76.2 mm


def read_scalar(p):
    if not p.exists(): return None
    t = p.read_text()
    m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s*\n\d+\s*\n\(", t)
    if m is None:
        mu = re.search(r"internalField\s+uniform\s+([\deE\.\+\-]+)", t)
        return None
    return np.fromstring(t[m.end():t.find(")", m.end())], sep=" ")


def read_vector(p):
    if not p.exists(): return None
    t = p.read_text()
    m = re.search(r"internalField\s+nonuniform\s+List<vector>\s*\n\d+\s*\n\(", t)
    if m is None:
        mu = re.search(r"internalField\s+uniform\s+\(([\d\seE\.\+\-]+)\)", t)
        return None
    body = t[m.end():t.find(")\n(\n") if "\n)\n(\n" in t else t.find(";", m.end())]
    # Vector entries are like "(ux uy uz) (ux uy uz) ..."
    vals = re.findall(r"\(([^)]+)\)", t[m.end():])
    arr = np.array([list(map(float, v.split())) for v in vals[:t[m.end():].count("(")]])
    # Simpler fallback: use re to get N from header and parse lines
    nmatch = re.search(r"internalField\s+nonuniform\s+List<vector>\s*\n(\d+)\s*\n\(", t)
    n = int(nmatch.group(1))
    start = m.end()
    end = start
    count = 0
    out = np.zeros((n, 3))
    for i, mv in enumerate(re.finditer(r"\(([^)]+)\)", t[start:])):
        if i >= n: break
        out[i] = list(map(float, mv.group(1).split()))
    return out


def load_mesh():
    f0 = ROOT / "0" / "fluid"
    Cx = read_scalar(f0/"Cx")
    Cy = read_scalar(f0/"Cy")
    return Cx, Cy


def load_frame(t, field):
    f = ROOT / str(t) / "fluid" / field
    if field == "U":
        return read_vector(f)
    return read_scalar(f)


def slice_at_x(Cx, Cy, field, x_target):
    """Pick the single axial stripe whose cell-centre x is nearest x_target."""
    x_unique = np.unique(np.round(Cx, 7))
    x_nearest = x_unique[np.argmin(np.abs(x_unique - x_target))]
    m = np.isclose(Cx, x_nearest, atol=1e-7)
    y = Cy[m]
    v = field[m] if field.ndim == 1 else field[m, 0]
    order = np.argsort(y)
    return y[order], v[order]


def shade_chemistry_zone(ax, y_first=0, y_top=None, n_cells=5, grading=30, H=H_CHANNEL):
    """Approximate the wall-normal extent of N chemistry layers."""
    r = grading ** (1.0/39.0)  # 40 cells with grading 30 → ratio between adj cells
    # For simpleGrading G=30 over N_c=40 cells: h1 = H(r-1)/(r^N-1) where r=G^(1/(N-1))
    N_c = 40
    r_true = grading ** (1.0/(N_c - 1))
    h1 = H * (r_true - 1.0) / (r_true**N_c - 1.0)
    # heights of first n_cells
    y_edges = [0.0]
    h = h1
    for i in range(N_LAYERS):
        y_edges.append(y_edges[-1] + h)
        h *= r_true
    ax.axhspan(0, y_edges[-1]*1000, color="tab:red", alpha=0.12,
               label=f"chemistry zone ({n_cells} wall-normal cells)")
    return y_edges[-1]


# ---------------- Figure A: Phase 1 velocity development --------------------

def plot_A_velocity_development(Cx, Cy, out_path):
    U = load_frame(5, "U")
    if U is None:
        print("A: no U field at t=5"); return
    fig, ax = plt.subplots(figsize=(9, 6))
    # Restrict to developed region (Phase 1 at t=5 s, fluid has travelled U*t = 75 mm)
    x_abs = [0.001, 0.010, 0.030, 0.050, 0.076]
    cmap = plt.get_cmap("viridis")
    # Analytical Poiseuille
    y_an = np.linspace(0, H_CHANNEL, 200)
    U_bulk = 0.015
    u_an = 6 * U_bulk * (y_an/H_CHANNEL) * (1 - y_an/H_CHANNEL)
    ax.plot(u_an, y_an*1000, "k--", lw=1.4, alpha=0.7,
            label="analytical Poiseuille\n(fully developed)")
    for i, xa in enumerate(x_abs):
        y, u = slice_at_x(Cx, Cy, U[:,0], xa)
        if len(y) < 3: continue
        ax.plot(u, y*1000, "-", color=cmap(i/len(x_abs)),
                lw=1.6, label=f"x = {xa*1000:.0f} mm")
    ax.set_xlabel(r"$U_x$ (m/s)")
    ax.set_ylabel(r"$y$ (mm from bottom wall)")
    ax.set_ylim(0, H_CHANNEL*1000)
    ax.set_xlim(-0.002, 0.030)
    ax.axvline(0, color="0.5", lw=0.5)
    ax.set_title("Phase 1 velocity profile at t = 5 s — laminar Re = 367\n"
                 "(stations shown are within the Phase 1 propagation zone, x ≤ 76 mm)")
    ax.legend(loc="upper right", fontsize=9); ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(out_path, dpi=140, bbox_inches="tight")
    print(f"wrote {out_path}")


# ---------------- Figure B: Thermal BL on coupon ---------------------------

def plot_B_thermal(Cx, Cy, out_path):
    T5 = load_frame(5, "T")
    T24 = load_frame(86400, "T")
    if T5 is None or T24 is None:
        print("B: missing T fields"); return
    fig, axes = plt.subplots(1, 2, figsize=(14, 5.5), sharey=True)
    cmap = plt.get_cmap("plasma")
    stations = [COUPON_X0 + xi*1e-3 for xi in [0.5, 5, 20, 40, 75]]
    for ax, Tf, title in [(axes[0], T5,  "t = 5 s (end of Phase 1, clean wall)"),
                          (axes[1], T24, "t = 24 h (end of Phase 2, with deposit)")]:
        for i, xa in enumerate(stations):
            y, t_ = slice_at_x(Cx, Cy, Tf, xa)
            if len(y) < 3: continue
            xi = (xa - COUPON_X0)*1000
            ax.plot(t_-273.15, y*1000, "-", color=cmap(i/len(stations)),
                    lw=1.6, label=f"ξ = {xi:.1f} mm")
        shade_chemistry_zone(ax)
        ax.set_xlabel(r"$T$ (°C)")
        ax.set_title(title)
        ax.grid(alpha=0.3)
        ax.legend(loc="best", fontsize=8)
    axes[0].set_ylabel(r"$y$ (mm from coupon surface)")
    axes[0].set_ylim(0, 2.0)   # zoom to near-wall
    fig.suptitle("Temperature profiles normal to coupon wall", fontsize=11)
    fig.tight_layout()
    fig.savefig(out_path, dpi=140, bbox_inches="tight")
    print(f"wrote {out_path}")


# ---------------- Figure C: Ca concentration BL at 24 h --------------------

def plot_C_concentration(Cx, Cy, out_path):
    Ca24 = load_frame(86400, "C_Ca")
    if Ca24 is None: print("C: no Ca"); return
    fig, ax = plt.subplots(figsize=(10, 6))
    cmap = plt.get_cmap("viridis")
    stations = [COUPON_X0 + xi*1e-3 for xi in [0.5, 5, 20, 40, 60, 75]]
    for i, xa in enumerate(stations):
        y, c = slice_at_x(Cx, Cy, Ca24, xa)
        if len(y) < 3: continue
        xi = (xa - COUPON_X0)*1000
        ax.plot(c, y*1000, "-", color=cmap(i/len(stations)),
                lw=1.6, label=f"ξ = {xi:.1f} mm")
    shade_chemistry_zone(ax)
    ax.set_xlabel(r"$c_\mathrm{Ca}$ (mol/m³)")
    ax.set_ylabel(r"$y$ (mm from coupon surface)")
    ax.set_title(r"Ca$^{2+}$ concentration profile normal to wall — t = 24 h"
                 " (high-$\\mathrm{Sc}$ BL is thin, ≤ 0.3 mm)")
    ax.set_ylim(0, 1.5)
    ax.axvline(3.5, color="k", ls=":", lw=0.8, alpha=0.5)
    ax.text(3.45, 1.3, "bulk inlet = 3.5", ha="right", fontsize=8, color="0.4")
    ax.grid(alpha=0.3)
    ax.legend(loc="center right", fontsize=9)
    fig.tight_layout()
    fig.savefig(out_path, dpi=140, bbox_inches="tight")
    print(f"wrote {out_path}")


# ---------------- Figure D: Chemistry-active cells 2D map ------------------

def plot_D_chemistry_zone(Cx, Cy, out_path):
    # Approximate chemistryLayers mask: cells in coupon region AND first N_LAYERS cells
    # from the wall (identified by Cy smallest for each axial slot).
    x_unique = np.unique(np.round(Cx, 7))
    chem_mask = np.zeros_like(Cx, dtype=bool)
    for xi in x_unique:
        col = np.where(np.isclose(Cx, xi, atol=1e-7))[0]
        if xi < COUPON_X0 - 1e-6 or xi > COUPON_X1 + 1e-6:
            continue
        col_sorted = col[np.argsort(Cy[col])]
        chem_mask[col_sorted[:N_LAYERS]] = True
    fig, ax = plt.subplots(figsize=(14, 4))
    ax.scatter(Cx*1000, Cy*1000, c="0.80", s=0.7, marker="s", label="CFD-only cells")
    ax.scatter(Cx[chem_mask]*1000, Cy[chem_mask]*1000,
               c="tab:red", s=0.7, marker="s",
               label=f"PhreeqcRM-active cells ({chem_mask.sum()}/{len(Cx)})")
    ax.axvspan(COUPON_X0*1000, COUPON_X1*1000, color="tab:red", alpha=0.06)
    ax.axvline(COUPON_X0*1000, color="tab:red", lw=0.8, alpha=0.5)
    ax.axvline(COUPON_X1*1000, color="tab:red", lw=0.8, alpha=0.5)
    ax.set_xlabel("x along channel (mm)")
    ax.set_ylabel("y (mm)")
    ax.set_title(f"Chemistry-active cell map — chemistryLayers N = {N_LAYERS} "
                 f"(wall-normal BFS restricted to coupon interface, ADR-046)")
    ax.set_ylim(0, H_CHANNEL*1000)
    ax.legend(loc="upper right", fontsize=9, markerscale=6)
    fig.tight_layout()
    fig.savefig(out_path, dpi=140, bbox_inches="tight")
    print(f"wrote {out_path}")


def main():
    Cx, Cy = load_mesh()
    if Cx is None or Cy is None:
        print("mesh coordinates missing"); return
    print(f"mesh: {len(Cx)} cells, x range {Cx.min()*1000:.1f}–{Cx.max()*1000:.1f} mm")
    plot_A_velocity_development(Cx, Cy, OUT / "runtime_A_velocity.png")
    plot_B_thermal             (Cx, Cy, OUT / "runtime_B_temperature.png")
    plot_C_concentration       (Cx, Cy, OUT / "runtime_C_concentration.png")
    plot_D_chemistry_zone      (Cx, Cy, OUT / "runtime_D_chemistry_zone.png")


if __name__ == "__main__":
    main()
