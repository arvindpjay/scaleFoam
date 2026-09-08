#!/usr/bin/env python3
"""
Generate the three V-10b plots for the 2026-04-17 advisor deck.
Writes PNG files into the presentation folder.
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
RHO_CACO3 = 2710.0  # kg/m^3
VM_CALCITE = 3.69e-5  # m^3/mol
DEPTH = 0.001         # slab depth for 2D (m)


def read_internal(path: Path) -> np.ndarray:
    txt = path.read_text()
    m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s*\n\d+\s*\n\(", txt)
    if m is None:
        mu = re.search(r"internalField\s+uniform\s+([\deE\.\+\-]+)", txt)
        if mu:
            return None  # handled by caller
        raise RuntimeError(f"Cannot parse {path}")
    start = m.end()
    end = txt.find(")", start)
    return np.fromstring(txt[start:end], sep=" ")


def wall_row(case: Path, t: int) -> dict:
    """Extract wall-row fields from fluid region at time t."""
    f = case / str(t) / "fluid"
    f0 = case / "0" / "fluid"
    Cx = read_internal(f0 / "Cx")
    Cy = read_internal(f0 / "Cy")
    Ca = read_internal(f / "C_Ca")
    sc = read_internal(f / "scaleThickness")
    if sc is None:
        sc = np.zeros_like(Cx)
    Om = read_internal(f / "Omega")
    if Om is None:
        Om = np.zeros_like(Cx)
    Tf = read_internal(f / "T")

    # Wall row: smallest y per unique x
    x_unique = np.unique(np.round(Cx, 7))
    idx = []
    for xi in x_unique:
        col = np.where(np.isclose(Cx, xi, atol=1e-7))[0]
        idx.append(col[np.argmin(Cy[col])])
    idx = np.array(idx)
    order = np.argsort(Cx[idx])
    idx = idx[order]

    return {
        "x":  Cx[idx],
        "y":  Cy[idx],
        "Ca": Ca[idx],
        "scale": sc[idx],
        "Omega": Om[idx],
        "T":  Tf[idx],
    }


def latest_time(case: Path) -> int:
    times = sorted(
        int(p.name) for p in case.iterdir()
        if p.name.isdigit() and (case / p.name / "fluid").exists()
    )
    return times[-1]


def times_available(case: Path) -> list:
    return sorted(
        int(p.name) for p in case.iterdir()
        if p.name.isdigit() and (case / p.name / "fluid").exists()
    )


def coupon_mask(x_mm):
    return (x_mm >= COUPON_X0 * 1000) & (x_mm <= COUPON_X1 * 1000)


# ============================================================
# PLOT A: design-midpoint 4-panel (Ca=3.5, prefer fine if avail)
# ============================================================

def plot_design_midpoint(case_dir: Path, label: str, out_path: Path):
    print(f"[A] design-midpoint: {case_dir.name}")
    t_latest = latest_time(case_dir)
    snaps = sorted(set(t for t in times_available(case_dir)
                       if t in {3600, 3605, 21600, 21605, 43200, 43205,
                                64800, 64805, 86400, 86405} or t == t_latest))
    # Pick canonical snapshot set (prefer the ..605 where padding exists)
    tlist = []
    for target in (3600, 21600, 43200, 64800, 86400):
        candidates = [t for t in times_available(case_dir) if abs(t - target) <= 10]
        if candidates:
            tlist.append(min(candidates, key=lambda t: abs(t - target)))
    print(f"    snapshot times: {tlist}")

    # Extract wall-row at each snapshot
    rows = {t: wall_row(case_dir, t) for t in tlist}
    rf = rows[tlist[-1]]  # final
    x_mm = rf["x"] * 1000.0
    cmask = coupon_mask(x_mm)
    xi_mm = x_mm[cmask] - COUPON_X0 * 1000

    # Integrated mass vs time (kg per slab depth)
    mass_t = []
    for t in tlist:
        r = rows[t]
        xr = r["x"]
        xrmm = xr * 1000.0
        m = coupon_mask(xrmm)
        # dx per cell from Cx sorted along coupon
        xc = xr[m]
        sc = r["scale"][m]
        # Assume cells uniform within fine and coarse sub-blocks
        # Use midpoint differences for dx
        if len(xc) > 1:
            dx = np.gradient(xc)
        else:
            dx = np.array([0.0])
        mass = np.sum(sc * dx * DEPTH * RHO_CACO3)  # kg
        mass_t.append(mass)
    mass_t = np.array(mass_t)
    t_arr = np.array(tlist)

    fig, axes = plt.subplots(2, 2, figsize=(12, 8.5))

    # Panel (a) T_wall(xi) at final
    ax = axes[0, 0]
    ax.plot(xi_mm, rf["T"][cmask] - 273.15, "C3-", lw=1.8)
    ax.set_xlabel(r"$\xi$ along coupon (mm)")
    ax.set_ylabel(r"$T_\mathrm{wall}$ (°C)")
    ax.set_title(f"(a) Wall temperature at t = 24 h")
    ax.grid(alpha=0.4)

    # Panel (b) Omega(xi) at final
    ax = axes[0, 1]
    ax.plot(xi_mm, rf["Omega"][cmask], "C0-", lw=1.8)
    ax.axhline(1.0, color="k", ls="--", lw=0.8, alpha=0.5, label=r"$\Omega = 1$")
    ax.set_xlabel(r"$\xi$ along coupon (mm)")
    ax.set_ylabel(r"$\Omega$ at wall")
    ax.set_title("(b) Supersaturation at t = 24 h")
    ax.set_yscale("log")
    ax.legend(fontsize=9)
    ax.grid(alpha=0.4, which="both")

    # Panel (c) delta(xi) at multiple snapshots
    ax = axes[1, 0]
    colors = plt.cm.viridis(np.linspace(0.05, 0.85, len(tlist)))
    for t, c in zip(tlist, colors):
        r = rows[t]
        xrm = r["x"] * 1000.0
        m = coupon_mask(xrm)
        xi_loc = xrm[m] - COUPON_X0 * 1000
        ax.plot(xi_loc, r["scale"][m] * 1e6, color=c, lw=1.5,
                label=f"t = {t/3600:.0f} h")
    ax.set_xlabel(r"$\xi$ along coupon (mm)")
    ax.set_ylabel(r"$\delta$ (µm)")
    ax.set_title("(c) Deposit growth over time")
    ax.set_yscale("log")
    ax.legend(fontsize=9)
    ax.grid(alpha=0.4, which="both")

    # Panel (d) integrated mass vs time
    ax = axes[1, 1]
    ax.plot(t_arr / 3600, mass_t * 1e6, "C2-o", lw=1.8, ms=5)
    ax.set_xlabel("time (h)")
    ax.set_ylabel(r"coupon deposit mass (mg per mm span)")
    ax.set_title("(d) Integrated deposit mass")
    ax.grid(alpha=0.4)

    fig.suptitle(f"V-10b predicted deposit — {label}\n"
                 f"Re = 367, q'' = 52 kW/m², $T_\\mathrm{{bulk}}$ = 70 °C, "
                 f"inlet Ca = 3.5 mol/m³",
                 fontsize=11)
    fig.tight_layout()
    fig.savefig(out_path, dpi=140)
    print(f"    wrote {out_path}")
    return {
        "peak_delta_um": rf["scale"][cmask].max() * 1e6,
        "mean_delta_um": rf["scale"][cmask].mean() * 1e6,
        "peak_T_C": rf["T"][cmask].max() - 273.15,
        "peak_Omega": rf["Omega"][cmask].max(),
        "final_mass_mg": mass_t[-1] * 1e6,
    }


# ============================================================
# PLOT B: Ca-scan overlay (4 cases)
# ============================================================

def plot_ca_scan(cases: dict, out_path: Path):
    """cases = {label: case_path}"""
    print(f"[B] Ca-scan: {list(cases.keys())}")
    fig, ax = plt.subplots(figsize=(9, 6))
    palette = {"Ca=1.5": "tab:purple", "Ca=2.5": "tab:cyan",
               "Ca=3.5": "tab:olive", "Ca=7.0": "tab:red"}
    summary = {}
    for label, path in cases.items():
        t = latest_time(path)
        r = wall_row(path, t)
        x_mm = r["x"] * 1000.0
        m = coupon_mask(x_mm)
        xi = x_mm[m] - COUPON_X0 * 1000
        d_um = r["scale"][m] * 1e6
        d_plot = np.maximum(d_um, 1e-4)  # for log
        ax.plot(xi, d_plot, color=palette.get(label, "k"), lw=1.8, label=label)
        idx_pk = int(np.argmax(d_um))
        summary[label] = {
            "peak_um": float(d_um.max()),
            "xi_peak_mm": float(xi[idx_pk]),
            "mean_um": float(d_um.mean()),
            "Omega_entry": float(r["Omega"][m][0]),
        }
        print(f"    {label}: peak {d_um.max():.2f} um at xi={xi[idx_pk]:.2f} mm, "
              f"mean {d_um.mean():.3f} um, Omega(xi=0.5) = {r['Omega'][m][0]:.2f}")

    ax.set_xlabel(r"$\xi$ along coupon (mm)")
    ax.set_ylabel(r"$\delta$ at t = 24 h (µm)")
    ax.set_yscale("log")
    ax.set_title("Inlet Ca controls deposit peak location — "
                 "Re = 367, q'' = 52 kW/m², $T_\\mathrm{bulk}$ = 70 °C (laminar)")
    ax.legend(loc="upper right", fontsize=10)
    ax.grid(alpha=0.4, which="both")
    fig.tight_layout()
    fig.savefig(out_path, dpi=140)
    print(f"    wrote {out_path}")
    return summary


# ============================================================
# PLOT C: mesh sensitivity (coarse vs fine Ca=3.5)
# ============================================================

def plot_mesh_sensitivity(coarse_path: Path, fine_path: Path, out_path: Path):
    print(f"[C] mesh sensitivity: coarse={coarse_path.name} fine={fine_path.name}")
    tc = latest_time(coarse_path)
    tf = latest_time(fine_path)
    rc = wall_row(coarse_path, tc)
    rf = wall_row(fine_path, tf)
    xc_mm = rc["x"] * 1000.0
    xf_mm = rf["x"] * 1000.0
    mc = coupon_mask(xc_mm)
    mf = coupon_mask(xf_mm)
    xi_c = xc_mm[mc] - COUPON_X0 * 1000
    xi_f = xf_mm[mf] - COUPON_X0 * 1000
    d_c = rc["scale"][mc] * 1e6
    d_f = rf["scale"][mf] * 1e6
    pk_c, pk_f = d_c.max(), d_f.max()
    mean_c, mean_f = d_c.mean(), d_f.mean()
    delta_peak_pct = 100 * (pk_f - pk_c) / pk_c
    delta_mean_pct = 100 * (mean_f - mean_c) / mean_c

    fig, axes = plt.subplots(1, 2, figsize=(13, 5.2))
    ax = axes[0]
    ax.plot(xi_c, d_c, "C3-",  lw=1.8, label=f"coarse ($\\Delta x$ = 0.95 mm coupon)")
    ax.plot(xi_f, d_f, "C0--", lw=1.8, label=f"fine ($\\Delta x$ = 0.20 mm ±5 mm around LE)")
    ax.set_xlabel(r"$\xi$ along coupon (mm)")
    ax.set_ylabel(r"$\delta$ at t = 24 h (µm)")
    ax.set_title("(a) Full coupon")
    ax.set_yscale("log")
    ax.legend(fontsize=9)
    ax.grid(alpha=0.4, which="both")

    ax = axes[1]
    m_zoom_c = xi_c < 10
    m_zoom_f = xi_f < 10
    ax.plot(xi_c[m_zoom_c], d_c[m_zoom_c], "C3-o",  lw=1.8, ms=4, label="coarse")
    ax.plot(xi_f[m_zoom_f], d_f[m_zoom_f], "C0--s", lw=1.8, ms=4, label="fine")
    ax.set_xlabel(r"$\xi$ along coupon (mm)")
    ax.set_ylabel(r"$\delta$ at t = 24 h (µm)")
    ax.set_title(f"(b) First 10 mm zoom")
    ax.legend(fontsize=9)
    ax.grid(alpha=0.4)

    fig.suptitle(
        f"Mesh-convergence check — Ca = 3.5 mol/m³, Re = 367, t = 24 h\n"
        f"Peak $\\delta$: coarse {pk_c:.1f} µm, fine {pk_f:.1f} µm "
        f"(Δ = {delta_peak_pct:+.1f} %) • Mean $\\delta$: coarse {mean_c:.2f} µm, "
        f"fine {mean_f:.2f} µm (Δ = {delta_mean_pct:+.1f} %)",
        fontsize=10,
    )
    fig.tight_layout()
    fig.savefig(out_path, dpi=140)
    print(f"    wrote {out_path}")
    return {
        "coarse_peak_um": pk_c, "fine_peak_um": pk_f,
        "coarse_mean_um": mean_c, "fine_mean_um": mean_f,
        "delta_peak_pct": delta_peak_pct,
        "delta_mean_pct": delta_mean_pct,
    }


def main():
    # Case paths
    coarse_Ca35 = ROOT / "Re367_q52_T70_adr046"
    fine_Ca35   = ROOT / "Re367_q52_T70_adr046_fine"
    ca15        = ROOT / "Re367_q52_T70_adr046_Ca1_50"
    ca25        = ROOT / "Re367_q52_T70_adr046_Ca2_50"
    ca70        = ROOT / "Re367_q52_T70_adr046_Ca7_00"

    print("=" * 60)
    print("V-10b meeting plots — generating three figures")
    print("=" * 60)

    mesh_result = plot_mesh_sensitivity(
        coarse_Ca35, fine_Ca35,
        OUT / "v10b_mesh_sensitivity.png",
    )

    # Mesh is NOT converged (coarse under-resolves by ~80%).
    # Use FINE mesh for design-midpoint, report mesh-convergence separately.
    use_fine = True
    primary_case = fine_Ca35
    primary_label = ("fine-mesh ($\\Delta x$ = 0.2 mm near leading edge)")
    print(f"\nMesh convergence: peak delta = {mesh_result['delta_peak_pct']:+.1f} %")
    print(f"Using {'FINE' if use_fine else 'COARSE'} mesh for design-midpoint plot.\n")

    dm_result = plot_design_midpoint(
        primary_case, primary_label,
        OUT / "v10b_design_midpoint_prediction.png",
    )

    # Ca-scan deferred: prior cases had a hardcoded C_Ca inlet BC bug
    # (all ran with Ca_inlet = 3.5 regardless of pqi). Correctly-configured
    # fine-mesh cases are running in background; plot will be generated
    # in a second pass when they complete.
    ca_summary = {"deferred": "Ca-scan cases rerunning with corrected inlet BC"}

    print("\n" + "=" * 60)
    print("SUMMARY")
    print("=" * 60)
    print(f"Mesh convergence (Ca=3.5):")
    print(f"  coarse peak: {mesh_result['coarse_peak_um']:.2f} um")
    print(f"  fine   peak: {mesh_result['fine_peak_um']:.2f} um")
    print(f"  delta peak:  {mesh_result['delta_peak_pct']:+.1f} %")
    print(f"  delta mean:  {mesh_result['delta_mean_pct']:+.1f} %")
    print(f"  -> using {'FINE' if use_fine else 'COARSE'} mesh for design-midpoint")
    print(f"\nDesign midpoint result:")
    for k, v in dm_result.items():
        print(f"  {k}: {v:.3f}")
    print(f"\nCa-scan result:")
    for label, d in ca_summary.items():
        print(f"  {label}: peak {d['peak_um']:.2f} um at xi={d['xi_peak_mm']:.2f} mm, "
              f"mean {d['mean_um']:.3f} um, Omega(entry)={d['Omega_entry']:.2f}")


if __name__ == "__main__":
    main()
