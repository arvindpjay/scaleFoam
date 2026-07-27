#!/usr/bin/env python3
"""
V-10b precursor post-processing.

For each Re case:
  - Read sampled nearWall U(x) at y = 6.2e-6 m (first-cell interpolated).
  - Compute local wall shear rate S(x) = u_x(x) / y_sample.
  - Compute k_m^CFD(x) via Leveque with local S(x):
        k_m = D^(2/3) * S^(1/3) / (Gamma(4/3) * (9 * xi)^(1/3))
    where xi = x - x_coupon_start is the distance from the coupon leading edge
    (new concentration BL starts there).
  - Compute k_m^Lev(x) analytical from bulk U and H (README form):
        k_m^Lev = 0.8075 * (U * D^2 / (H * xi))^(1/3)
  - Entry length: first x where centerline u / U_FD >= 0.99,  U_FD = 1.5 * U_bulk.
  - Plot combined figure, write CSV.
"""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# --- problem constants ------------------------------------------------------
H      = 5.08e-3        # channel full gap (m)
D_H    = 2.0 * H        # hydraulic diameter for parallel-plate
NU     = 4.13e-7        # kinematic viscosity of water at 70 C (m^2/s)
D_CA   = 7.9e-10        # Ca++ diffusivity at 25 C (m^2/s) — base for Lev
# Scaled to 70 C via Stokes-Einstein (D proportional to T/mu)
# mu(25)/mu(70) = 8.9e-4/4.04e-4 = 2.20; T70/T25 = 343.15/298.15 = 1.151
# D(70) = D(25) * 1.151 * 2.20 = D(25) * 2.53
D_CA_T = D_CA * 2.53
GAMMA_43 = math.gamma(4.0/3.0)   # ~0.89298
X_COUPON_START = 0.0762          # m — coupon leading edge
X_COUPON_END   = 0.1524          # m

CASES = {
    367:  0.014918,
    735:  0.029881,
    1100: 0.044721,
}

CASE_DIR = Path(__file__).resolve().parent / "matrix"


def read_xy(path: Path) -> np.ndarray:
    """Read OpenFOAM .xy (raw setFormat) — cols: x Ux Uy Uz."""
    return np.loadtxt(path)


def process_case(Re: int, U_bulk: float):
    case = CASE_DIR / f"re{Re}"
    # latest time = folder whose name is a pure int, the largest one
    pp = case / "postProcessing" / "sampleDict"
    tfold = sorted((int(p.name) for p in pp.iterdir() if p.name.isdigit()))
    latest = str(tfold[-1])
    base = pp / latest

    near   = read_xy(base / "nearWall_U.xy")     # y = 6.2e-6
    centr  = read_xy(base / "centerline_U.xy")   # y = 2.54e-3
    inlet_xs  = read_xy(base / "xsec_coupon_in_U.xy")
    mid_xs    = read_xy(base / "xsec_coupon_mid_U.xy")

    x_near = near[:, 0]
    ux_near = near[:, 1]
    y_near = 6.2e-6

    x_c   = centr[:, 0]
    ux_c  = centr[:, 1]

    # --- local wall shear rate from near-wall u (linear profile assumption) -
    S = ux_near / y_near                           # s^-1

    # --- k_m^CFD from Leveque with local S ----------------------------------
    xi = x_near - X_COUPON_START
    mask_coupon = (xi > 0) & (x_near <= X_COUPON_END)
    km_cfd = np.full_like(xi, np.nan)
    km_cfd[mask_coupon] = (
        D_CA_T ** (2.0/3.0) * S[mask_coupon] ** (1.0/3.0)
        / (GAMMA_43 * (9.0 * xi[mask_coupon]) ** (1.0/3.0))
    )

    # --- k_m^Lev analytical (README form) -----------------------------------
    km_lev = np.full_like(xi, np.nan)
    km_lev[mask_coupon] = 0.8075 * (
        U_bulk * D_CA_T**2 / (H * xi[mask_coupon])
    ) ** (1.0/3.0)

    # --- entry length from centerline ---------------------------------------
    U_FD = 1.5 * U_bulk
    frac_c = ux_c / U_FD
    idx99 = np.argmax(frac_c >= 0.99)
    L_hyd_cfd = x_c[idx99] if frac_c[idx99] >= 0.99 else np.nan
    L_hyd_thy = 0.05 * D_H * Re

    # --- coupon-inlet and mid-coupon profiles -------------------------------
    y_in, ux_in = inlet_xs[:, 0], inlet_xs[:, 1]   # note: for midPoint along y, col 0 is still x? check
    # When type=midPoint axis=y, columns are: y_coord, Ux, Uy, Uz
    # Actually OpenFOAM raw setFormat writes distance along axis as col 0.
    # For axis=y, col 0 = y.
    y_mid, ux_mid = mid_xs[:, 0], mid_xs[:, 1]

    # Check flow reversal anywhere
    min_ux_near = ux_near.min()
    min_ux_cent = ux_c.min()

    return {
        "Re": Re,
        "U_bulk": U_bulk,
        "x_near": x_near, "ux_near": ux_near, "S": S,
        "x_c": x_c, "ux_c": ux_c, "U_FD": U_FD,
        "xi": xi, "mask_coupon": mask_coupon,
        "km_cfd": km_cfd, "km_lev": km_lev,
        "L_hyd_cfd": L_hyd_cfd, "L_hyd_thy": L_hyd_thy,
        "y_in": y_in, "ux_in": ux_in,
        "y_mid": y_mid, "ux_mid": ux_mid,
        "min_ux_near": min_ux_near, "min_ux_cent": min_ux_cent,
    }


def main():
    out_dir = Path(__file__).resolve().parent
    results = {Re: process_case(Re, U) for Re, U in CASES.items()}

    # ---------------- Figure 1: k_m(x) along coupon -------------------------
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.2), sharey=True)
    for ax, Re in zip(axes, sorted(CASES)):
        r = results[Re]
        m = r["mask_coupon"]
        x_mm = (r["x_near"][m] - X_COUPON_START) * 1e3
        ax.plot(x_mm, r["km_lev"][m] * 1e6, "k-", label="Lévêque (U_bulk, FD)", lw=2)
        ax.plot(x_mm, r["km_cfd"][m] * 1e6, "C1--", label="CFD-derived (local S)", lw=1.6)
        ax.set_xlabel("ξ = x − 76.2 mm   (mm along coupon)")
        ax.set_title(f"Re = {Re}")
        ax.grid(alpha=0.3)
    axes[0].set_ylabel(r"$k_m(x)$   (μm/s)")
    axes[0].legend(loc="upper right", fontsize=9)
    fig.suptitle("V-10b precursor: $k_m(x)$ along coupon — CFD vs Lévêque (D_Ca @ 70 °C)")
    fig.tight_layout()
    fig.savefig(out_dir / "v10b_precursor_km_leveque.png", dpi=150)
    plt.close(fig)

    # ---------------- Figure 2: wall shear S(x) -----------------------------
    fig, ax = plt.subplots(figsize=(8, 5))
    for Re in sorted(CASES):
        r = results[Re]
        S_FD = 6.0 * r["U_bulk"] / H
        ax.plot(r["x_near"] * 1e3, r["S"], label=f"Re={Re}  (S_FD={S_FD:.1f} s⁻¹)")
        ax.axhline(S_FD, ls=":", alpha=0.4, color=f"C{sorted(CASES).index(Re)}")
    ax.axvline(X_COUPON_START * 1e3, color="k", alpha=0.4, ls="--")
    ax.axvline(X_COUPON_END   * 1e3, color="k", alpha=0.4, ls="--")
    ax.text(X_COUPON_START*1e3 + 2, ax.get_ylim()[1]*0.9, "coupon", fontsize=9)
    ax.set_xlabel("x (mm)")
    ax.set_ylabel(r"local wall shear rate $S$ (s$^{-1}$)")
    ax.set_title("V-10b precursor: wall shear rate along bottom wall")
    ax.grid(alpha=0.3); ax.legend()
    fig.tight_layout()
    fig.savefig(out_dir / "v10b_precursor_shear.png", dpi=150)
    plt.close(fig)

    # ---------------- Figure 3: centerline development ---------------------
    fig, ax = plt.subplots(figsize=(8, 5))
    for Re in sorted(CASES):
        r = results[Re]
        ax.plot(r["x_c"] * 1e3, r["ux_c"] / r["U_FD"],
                label=f"Re={Re}  L_hyd,thy={r['L_hyd_thy']*1e3:.0f} mm")
    ax.axhline(0.99, color="k", ls=":", alpha=0.5)
    ax.axvline(X_COUPON_START * 1e3, color="k", alpha=0.4, ls="--")
    ax.set_xlabel("x (mm)")
    ax.set_ylabel(r"$u_\mathrm{centerline}/U_\mathrm{FD}$")
    ax.set_title("V-10b precursor: centerline velocity development")
    ax.grid(alpha=0.3); ax.legend()
    fig.tight_layout()
    fig.savefig(out_dir / "v10b_precursor_entry.png", dpi=150)
    plt.close(fig)

    # ---------------- Figure 4: cross-section profiles ---------------------
    fig, axes = plt.subplots(1, 2, figsize=(10, 5), sharey=True)
    for Re in sorted(CASES):
        r = results[Re]
        axes[0].plot(r["ux_in"] / r["U_bulk"], r["y_in"] * 1e3, label=f"Re={Re}")
        axes[1].plot(r["ux_mid"] / r["U_bulk"], r["y_mid"] * 1e3, label=f"Re={Re}")
    # Parabolic reference: u/Ub = 6*(y/H)*(1-y/H) for y in [0, H]
    yp = np.linspace(0, H, 200)
    up = 6.0 * (yp / H) * (1.0 - yp / H)
    for ax in axes:
        ax.plot(up, yp * 1e3, "k--", lw=1, label="parabolic (FD)")
        ax.set_xlabel(r"$u_x / U_\mathrm{bulk}$")
        ax.grid(alpha=0.3)
    axes[0].set_ylabel("y (mm)")
    axes[0].set_title("x = 76.2 mm (coupon leading edge)")
    axes[1].set_title("x = 114.3 mm (mid-coupon)")
    axes[0].legend(loc="best", fontsize=9)
    fig.suptitle("V-10b precursor: velocity profiles at the coupon")
    fig.tight_layout()
    fig.savefig(out_dir / "v10b_precursor_profiles.png", dpi=150)
    plt.close(fig)

    # ---------------- CSV summary ------------------------------------------
    # Per-case summary stats
    lines = ["Re,U_bulk,S_FD,S_coupon_in,S_coupon_mid,km_lev_in,km_cfd_in,km_lev_mid,km_cfd_mid,L_hyd_thy_mm,L_hyd_cfd_mm,min_ux_near,min_ux_cent\n"]
    for Re in sorted(CASES):
        r = results[Re]
        S_FD = 6.0 * r["U_bulk"] / H
        # First coupon-interior point (xi>0.5mm to avoid singularity)
        m = r["mask_coupon"]
        xi_m = r["xi"][m]
        S_m  = r["S"][m]
        km_cfd_m = r["km_cfd"][m]
        km_lev_m = r["km_lev"][m]
        # Pick xi = 1 mm and xi = 38 mm (mid-coupon)
        i_in  = np.argmin(np.abs(xi_m - 0.001))
        i_mid = np.argmin(np.abs(xi_m - 0.0381))
        lines.append(
            f"{Re},{r['U_bulk']:.6f},{S_FD:.3f},{S_m[i_in]:.3f},{S_m[i_mid]:.3f},"
            f"{km_lev_m[i_in]*1e6:.4f},{km_cfd_m[i_in]*1e6:.4f},"
            f"{km_lev_m[i_mid]*1e6:.4f},{km_cfd_m[i_mid]*1e6:.4f},"
            f"{r['L_hyd_thy']*1e3:.1f},{(r['L_hyd_cfd'] or float('nan'))*1e3:.1f},"
            f"{r['min_ux_near']:.3e},{r['min_ux_cent']:.3e}\n"
        )
    (out_dir / "v10b_precursor_summary.csv").write_text("".join(lines))

    # ---------------- Text report ------------------------------------------
    report = []
    report.append("V-10b Precursor — Summary")
    report.append("=" * 60)
    report.append(
        f"H = {H*1e3:.3f} mm,  D_h = {D_H*1e3:.3f} mm,  "
        f"nu = {NU:.3e} m²/s (T_bulk = 70 °C)"
    )
    report.append(
        f"D_Ca @ 70 °C = {D_CA_T:.3e} m²/s  "
        f"(Stokes-Einstein × from 25 °C base {D_CA:.2e})"
    )
    report.append("")
    for Re in sorted(CASES):
        r = results[Re]
        S_FD = 6.0 * r["U_bulk"] / H
        m = r["mask_coupon"]
        xi_m = r["xi"][m]
        rat = r["km_cfd"][m] / r["km_lev"][m]
        # percentiles excluding first 1 mm (singularity region)
        inner = xi_m > 0.001
        rat_inner = rat[inner]
        report.append(f"--- Re = {Re}  (U_bulk = {r['U_bulk']:.5f} m/s) ---")
        report.append(
            f"  S_FD                = {S_FD:.3f} s⁻¹"
        )
        report.append(
            f"  S(x=coupon inlet)   = {r['S'][m][0]:.3f} s⁻¹  "
            f"(ratio to S_FD: {r['S'][m][0]/S_FD:.3f})"
        )
        report.append(
            f"  S(x=mid-coupon)     = {r['S'][m][len(r['S'][m])//2]:.3f} s⁻¹  "
            f"(ratio to S_FD: {r['S'][m][len(r['S'][m])//2]/S_FD:.3f})"
        )
        report.append(
            f"  L_hyd (theory)      = {r['L_hyd_thy']*1e3:.1f} mm"
        )
        report.append(
            f"  Entry provides      = {76.2/(r['L_hyd_thy']*1e3)*100:.1f} % of L_hyd"
        )
        report.append(
            f"  min u_x (near-wall) = {r['min_ux_near']:.3e} m/s   "
            f"(reversal if < 0)"
        )
        report.append(
            f"  k_m^CFD / k_m^Lev  mean = {rat_inner.mean():.3f}  "
            f"(xi > 1 mm)"
        )
        report.append(
            f"  k_m^CFD / k_m^Lev  range = [{rat_inner.min():.3f}, {rat_inner.max():.3f}]"
        )
        report.append("")
    (out_dir / "v10b_precursor_report.txt").write_text("\n".join(report))
    print("\n".join(report))
    print("\nArtefacts written:")
    for p in [
        "v10b_precursor_km_leveque.png",
        "v10b_precursor_shear.png",
        "v10b_precursor_entry.png",
        "v10b_precursor_profiles.png",
        "v10b_precursor_summary.csv",
        "v10b_precursor_report.txt",
    ]:
        print(f"  {p}")


if __name__ == "__main__":
    main()
