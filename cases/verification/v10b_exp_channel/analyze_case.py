#!/usr/bin/env python3
"""
Deep-dive plot for a single V-10b case.
Shows T_wall(x), Omega(x), precipitationRate(x), scaleThickness(x)
and overlays the analytical rate law  R = A_r*exp(-Ea/RT)*(Omega-1)^n
evaluated at the CFD T_wall(x) for several (A_r, Ea, n) perturbations,
to visualise how kinetic-parameter choices shape the deposit.
"""
import math, re, sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

CASE = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("matrix/Re367_q52_T70")
COUPON_X0 = 0.0762
COUPON_X1 = 0.1524
N_COUPON  = 80
Vm_calcite = 3.69e-5     # m^3/mol

def read_internal(path: Path) -> np.ndarray:
    txt = path.read_text()
    m = re.search(r'internalField\s+nonuniform\s+List<scalar>\s*\n\d+\s*\n\(', txt)
    if m is None:
        mu = re.search(r'internalField\s+uniform\s+([\deE\.\+\-]+)', txt)
        if mu: return np.full(10480, float(mu.group(1)))
        raise RuntimeError(f"Cannot parse {path}")
    start = m.end()
    end = txt.find(')', start)
    return np.fromstring(txt[start:end], sep=' ')

def read_patch_uniform_or_list(path: Path, patch: str) -> np.ndarray:
    txt = path.read_text()
    m = re.search(rf'{patch}\s*\{{([^}}]*)\}}', txt, re.DOTALL)
    if not m: raise RuntimeError(f"patch {patch} not in {path}")
    block = m.group(1)
    mu = re.search(r'value\s+uniform\s+([\deE\.\+\-]+)', block)
    if mu: return np.full(N_COUPON, float(mu.group(1)))
    mn = re.search(r'value\s+nonuniform\s+List<scalar>\s*\n\d+\s*\n\(', block)
    if mn is None: raise RuntimeError(f"patch {patch} value not parseable")
    start = mn.end(); end = block.find(')', start)
    return np.fromstring(block[start:end], sep=' ')

def latest(case):
    return max(int(p.name) for p in case.iterdir() if p.name.isdigit() and (case/p.name/'fluid/scaleThickness').exists())

def main():
    t = latest(CASE)
    fluid = CASE / str(t) / "fluid"
    solid = CASE / str(t) / "solid"
    print(f"Reading {CASE} at t={t}")

    # --- wall-adjacent fluid cells (80 coupon cells) --------------------------
    scale = read_internal(fluid / "scaleThickness")
    omega = read_internal(fluid / "Omega")
    preci = read_internal(fluid / "precipitationRate")
    Tf    = read_internal(fluid / "T")
    # mask to 80 non-zero scale cells = coupon wall cells
    mask = scale > 1e-14
    assert mask.sum() == 80, f"got {mask.sum()} coupon cells"

    xi_mm = (np.linspace(0, 76.2, 80) + 76.2/80/2)
    h   = scale[mask] * 1e6          # μm
    Om  = omega[mask]
    R   = preci[mask]                # mol/m3/s
    Twf = Tf[mask]                   # fluid-side wall-adjacent T (K)

    # --- solid-side wall T (faces on solid_to_fluid) -----------------------
    Twsolid = read_patch_uniform_or_list(solid / "T", "solid_to_fluid")
    # Also read T on patch side of fluid (fluid_to_solid) for robustness
    Twfluid = read_patch_uniform_or_list(fluid / "T", "fluid_to_solid")

    # The meaningful wall T is the solid_to_fluid face value (interface)
    Twall = Twsolid if np.any(Twsolid != Twsolid[0]) else Twfluid

    # --- analytical rate law R = A_r exp(-Ea/RT) (Omega-1)^n ------------------
    Rgas = 8.314
    variants = [
        ("Ea=48 kJ/mol (true)", 48000, 2.0),
        ("Ea=38 kJ/mol (-21 %)", 38000, 2.0),
        ("Ea=58 kJ/mol (+21 %)", 58000, 2.0),
        ("n=1   (linear)",        48000, 1.0),
        ("n=3   (cubic)",         48000, 3.0),
    ]
    A_r = 1.366

    dy1 = 14.4e-6
    R_surf_cfd = R * dy1     # mol/m2/s
    t_hr = t / 3600.0

    # --- Plot (a): Wall T + Ω along coupon -----------------------------------
    fig, ax = plt.subplots(figsize=(8, 4.8))
    ax.plot(xi_mm, Twall - 273.15, "C0-", lw=2.2)
    ax.set_xlabel("ξ along coupon (mm)")
    ax.set_ylabel(r"$T_\mathrm{wall}$ (°C)", color="C0")
    ax.tick_params(axis="y", labelcolor="C0")
    ax.grid(alpha=0.3)
    ax2 = ax.twinx()
    ax2.plot(xi_mm, Om, "C3-", lw=2.2)
    ax2.set_ylabel(r"$\Omega$  (wall cell)", color="C3")
    ax2.tick_params(axis="y", labelcolor="C3")
    ax.set_title(f"(a) Wall temperature and supersaturation along coupon\n{CASE.name}, t = {t_hr:.1f} h")
    fig.tight_layout()
    out_a = Path(f"v10b_analyze_{CASE.name}_a_Twall_omega.png")
    fig.savefig(out_a, dpi=150)
    plt.close(fig)
    print(f"Wrote {out_a}")

    # --- Plot (b): CFD rate vs rate-law variants at (T,Ω) -------------------
    fig, ax = plt.subplots(figsize=(9, 4.8))
    ax.plot(xi_mm, R_surf_cfd, "k-", lw=2.8, label="CFD  R  (wall cell)")
    for name, Ea, n in variants:
        Rpar = A_r * np.exp(-Ea/(Rgas*Twall)) * np.maximum(Om - 1.0, 0)**n
        ax.plot(xi_mm, Rpar, "--", lw=1.4, label=name)
    ax.set_xlabel("ξ along coupon (mm)")
    ax.set_ylabel(r"surface rate $R$  (mol/(m²·s))")
    ax.set_title(f"(b) Deposit rate: CFD vs rate-law variants at observed $(T,\\Omega)$\n{CASE.name}, t = {t_hr:.1f} h")
    ax.set_yscale("log")
    ax.legend(fontsize=9)
    ax.grid(alpha=0.3, which="both")
    fig.tight_layout()
    out_b = Path(f"v10b_analyze_{CASE.name}_b_rateLaw.png")
    fig.savefig(out_b, dpi=150)
    plt.close(fig)
    print(f"Wrote {out_b}")

    # --- Plot (c): scaleThickness axial profile ------------------------------
    fig, ax = plt.subplots(figsize=(8, 4.8))
    ax.plot(xi_mm, h, "C2-o", ms=3.5, lw=1.6)
    ax.fill_between(xi_mm, 0, h, color="C2", alpha=0.12)
    ax.set_xlabel("ξ along coupon (mm)")
    ax.set_ylabel("scaleThickness δ (μm)")
    ax.set_title(f"(c) Deposit profile\n{CASE.name}, t = {t_hr:.1f} h"
                 f"  (peak {h.max():.0f} μm, mean {h.mean():.0f} μm, ratio {h.max()/h.mean():.2f}×)")
    ax.grid(alpha=0.3)
    fig.tight_layout()
    out_c = Path(f"v10b_analyze_{CASE.name}_c_profile.png")
    fig.savefig(out_c, dpi=150)
    plt.close(fig)
    print(f"Wrote {out_c}")

    # --- Plot (d): Spatial Arrhenius — negative apparent Ea -----------------
    fig, ax = plt.subplots(figsize=(8.5, 4.8))
    mask2 = R_surf_cfd > 1e-10
    sc = ax.scatter(1000.0/Twall, R_surf_cfd, c=xi_mm, cmap="viridis", s=45, edgecolor="k", lw=0.3)
    Ea_local_txt = ""
    if mask2.sum() > 3:
        coef = np.polyfit(1000.0/Twall[mask2], np.log(R_surf_cfd[mask2]), 1)
        slope = coef[0]
        Ea_local = -slope * Rgas
        xfit = np.array([1000.0/Twall.max(), 1000.0/Twall.min()])
        yfit = np.exp(coef[1] + coef[0]*xfit)
        ax.plot(xfit, yfit, "r-", lw=1.6,
                label=f"naive linear fit: $E_a^\\mathrm{{apparent}} ≈ {Ea_local:+.1f}$ kJ/mol")
        print(f"Apparent Ea from spatial T variation along coupon: {Ea_local:.1f} kJ/mol (true +48.0)")
        Ea_local_txt = f"  (fit $E_a^\\mathrm{{apparent}} \\approx {Ea_local:+.1f}$ kJ/mol vs. true $+48$)"
    ax.set_yscale("log")
    ax.set_xlabel(r"$1000/T_\mathrm{wall}$  (K$^{-1}$)")
    ax.set_ylabel(r"CFD surface rate $R$  (mol/(m²·s))")
    ax.set_title(f"(d) Spatial Arrhenius — why in-coupon $T$-variation cannot recover $E_a$\n{CASE.name}, t = {t_hr:.1f} h{Ea_local_txt}")
    cb = fig.colorbar(sc, ax=ax); cb.set_label("ξ (mm) along coupon")
    ax.legend(fontsize=9, loc="upper right")
    ax.grid(alpha=0.3, which="both")
    fig.tight_layout()
    out_d = Path(f"v10b_analyze_{CASE.name}_d_arrhenius.png")
    fig.savefig(out_d, dpi=150)
    plt.close(fig)
    print(f"Wrote {out_d}")

    # CSV dump
    import csv
    with open(f"v10b_analyze_{CASE.name}.csv", "w") as f:
        w = csv.writer(f)
        w.writerow(["xi_mm","T_wall_K","T_wall_C","Omega","R_surf_mol_m2_s","scaleThickness_um"])
        for i in range(80):
            w.writerow([f"{xi_mm[i]:.3f}", f"{Twall[i]:.3f}", f"{Twall[i]-273.15:.2f}",
                        f"{Om[i]:.4f}", f"{R_surf_cfd[i]:.4e}", f"{h[i]:.4f}"])
    print(f"Wrote v10b_analyze_{CASE.name}.csv")

if __name__ == "__main__":
    main()
