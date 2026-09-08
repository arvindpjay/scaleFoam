#!/usr/bin/env python3
"""Ca=3.5 baseline: T_substrate (metal surface), T_scale_surface (deposit top,
seen by the fluid), and the thermal drop across the deposit — plotted along ξ
at t=6 h and t=24 h.

T_substrate    = solid_to_fluid patch face T  (solid side of the CHT interface)
T_scale_surface = fluid_to_solid patch face T (fluid side, i.e. top of deposit)
ΔT_scale       = T_substrate - T_scale_surface = q''·δ/κ_scale
"""
import re
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

CASE = Path("/home/andam/scaleFoam/cases/verification/v10b_exp_channel/matrix/"
            "Re367_q52_T70_adr046_fine_full")
OUT = Path(__file__).parent / "presentations" / "2026-04-17"

COUPON_X0 = 0.0762
COUPON_X1 = 0.1524
KAPPA_SCALE = 2.19   # W/mK
QPP = 52000.0         # W/m² at coupon bottom (steady-state => same through deposit)


def read_internal(path: Path):
    t = path.read_text()
    m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s*\n\d+\s*\n\(", t)
    if not m: return None
    s = m.end(); e = t.find(")", s)
    return np.fromstring(t[s:e], sep=" ")


def read_patch_value(path: Path, patch: str):
    """Extract the `value nonuniform List<scalar> (...)` of a patch."""
    t = path.read_text()
    m = re.search(r"^    "+patch+r"\s*\n\s*\{(.*?)\n\s*\}", t, re.M|re.S)
    if not m: return None
    block = m.group(1)
    mm = re.search(r"value\s+nonuniform\s+List<scalar>\s*\n\d+\s*\n\(", block)
    if not mm: return None
    s = mm.end(); e = block.find(")", s)
    return np.fromstring(block[s:e], sep=" ")


def read_patch_face_centres(mesh_root: Path, patch: str):
    """Read face-centre x coord for a patch from constant/polyMesh/boundary."""
    # simpler: use fluid-side Cf if available. Fall back to internalField Cx
    # at the nearest wall row.
    return None  # (not needed — we'll use wall-row x from internalField)


def wall_row_x(case: Path):
    f0 = case / "0" / "fluid"
    Cx = read_internal(f0 / "Cx"); Cy = read_internal(f0 / "Cy")
    x_u = np.unique(np.round(Cx, 7))
    idx = []
    for xi in x_u:
        col = np.where(np.isclose(Cx, xi, atol=1e-7))[0]
        idx.append(col[np.argmin(Cy[col])])
    idx = np.array(idx); idx = idx[np.argsort(Cx[idx])]
    return Cx[idx], idx


def series_at_time(case: Path, t: int):
    # Fluid-side interior wall-cell T (what the fluid "sees" — scale-surface-ish,
    # close to T_scale_surface but not identical; included for reference)
    Cx_wall, idx_wall = wall_row_x(case)
    Tf_int = read_internal(case / str(t) / "fluid" / "T")
    delta_int = read_internal(case / str(t) / "fluid" / "scaleThickness")
    Tf_wall = Tf_int[idx_wall]
    delta_wall = delta_int[idx_wall]

    # Patch face values (these are the interface temperatures)
    Ts_patch = read_patch_value(case / str(t) / "solid" / "T", "solid_to_fluid")
    Tf_patch = read_patch_value(case / str(t) / "fluid" / "T", "fluid_to_solid")

    # The patch is on the coupon bottom of the fluid, uniform axial spacing from
    # x=COUPON_X0 to x=COUPON_X1. Build an x-array of same length.
    n = len(Ts_patch)
    x_patch = np.linspace(COUPON_X0, COUPON_X1, n)
    xi_patch_mm = (x_patch - COUPON_X0) * 1000.0

    xi_wall_mm = (Cx_wall - COUPON_X0) * 1000.0
    return dict(
        xi_wall=xi_wall_mm, Tf_wall=Tf_wall, delta_wall=delta_wall,
        xi_patch=xi_patch_mm, T_sub=Ts_patch, T_scl=Tf_patch,
    )


def main():
    for t in (21600, 86400):
        d = series_at_time(CASE, t)

        m_cp_w = (d["xi_wall"] >= 0) & (d["xi_wall"] <= 76.2)
        xi_w    = d["xi_wall"][m_cp_w]
        Tscl    = d["Tf_wall"][m_cp_w] - 273.15  # fluid wall-cell T ≈ scale surface T
        delta_m = d["delta_wall"][m_cp_w]
        delta   = delta_m * 1e6
        dT      = QPP * delta_m / KAPPA_SCALE    # analytical jump across deposit
        Tsub    = Tscl + dT                      # T_substrate reconstructed

        print(f"\nt={t} s ({t/3600:.0f} h):")
        print(f"  T_scale_surface (fluid wall-cell) max = {Tscl.max():.1f} °C "
              f"at ξ={xi_w[Tscl.argmax()]:.2f} mm")
        print(f"  T_substrate max (= T_scale + q''·δ/κ)  = {Tsub.max():.1f} °C "
              f"(ΔT_scale_max = {dT.max():.2f} K at peak δ)")
        print(f"  δ peak = {delta.max():.1f} µm")

        fig, axes = plt.subplots(2, 2, figsize=(11, 7.5))

        ax = axes[0, 0]
        ax.plot(xi_w, Tsub, "C3-", lw=1.4, label=r"$T_\mathrm{substrate}$ (metal surface)")
        ax.plot(xi_w, Tscl, "C0-", lw=1.4, label=r"$T_\mathrm{scale\,surface}$ (fluid sees)")
        ax.fill_between(xi_w, Tscl, Tsub, color="tab:orange", alpha=0.20,
                        label=r"$\Delta T_\mathrm{scale}=q''\delta/\kappa_\mathrm{scale}$")
        ax.set_xlabel(r"$\xi$ (mm from coupon LE)")
        ax.set_ylabel("T (°C)")
        ax.set_title("(a) Substrate vs scale-surface temperature")
        ax.set_xlim(0, 76.2); ax.grid(alpha=0.3); ax.legend(fontsize=9, loc="best")

        ax = axes[0, 1]
        ax.plot(xi_w, dT, "C3-", lw=1.4)
        ax.set_xlabel(r"$\xi$ (mm)"); ax.set_ylabel(r"$\Delta T_\mathrm{scale}$ (K)")
        ax.set_title(r"(b) $\Delta T_\mathrm{scale}=q''\delta/\kappa_\mathrm{scale}$ "
                     f"— peak {dT.max():.1f} K")
        ax.set_xlim(0, 76.2); ax.grid(alpha=0.3)

        ax = axes[1, 0]
        ax.plot(xi_w, delta, "C2-", lw=1.3)
        ax.set_xlabel(r"$\xi$ (mm)"); ax.set_ylabel(r"$\delta$ (µm)")
        ax.set_title(f"(c) Deposit thickness  —  peak {delta.max():.1f} µm "
                     f"at ξ={xi_w[delta.argmax()]:.2f} mm")
        ax.set_xlim(0, 76.2); ax.grid(alpha=0.3)

        ax = axes[1, 1]
        m_zoom = (xi_w >= 18) & (xi_w <= 30)
        ax.plot(xi_w[m_zoom], Tsub[m_zoom], "C3-o", lw=1.4, ms=3, label="substrate")
        ax.plot(xi_w[m_zoom], Tscl[m_zoom], "C0-o", lw=1.4, ms=3, label="scale surface")
        ax.fill_between(xi_w[m_zoom], Tscl[m_zoom], Tsub[m_zoom],
                        color="tab:orange", alpha=0.25)
        ax.set_xlabel(r"$\xi$ (mm)"); ax.set_ylabel("T (°C)")
        ax.set_title("(d) Peak-deposit zoom (18–30 mm)")
        ax.set_xlim(18, 30); ax.grid(alpha=0.3); ax.legend(fontsize=9)

        fig.suptitle(f"Ca=3.5 baseline: substrate vs scale-surface T at "
                     f"t={t/3600:.0f} h  (Re=367, $q''$=52 kW/m², "
                     f"$\\kappa_\\mathrm{{scale}}$={KAPPA_SCALE} W/mK) — "
                     f"$T_\\mathrm{{sub}}=T_\\mathrm{{scl}}+q''\\delta/\\kappa_\\mathrm{{scale}}$",
                     fontsize=10)
        fig.tight_layout()
        out = OUT / f"ca35_Tprofiles_t{t//3600:02d}h.png"
        fig.savefig(out, dpi=140)
        print(f"  wrote {out}")


if __name__ == "__main__":
    main()
