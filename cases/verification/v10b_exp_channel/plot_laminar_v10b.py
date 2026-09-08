#!/usr/bin/env python3
"""
Recreate V-10b laminar full-channel + boundary-zoom plots using the
fine-mesh Ca=3.5 case at t = 24 h.
"""
import re
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path("/home/andam/scaleFoam/cases/verification/v10b_exp_channel/matrix")
OUT = Path(__file__).parent / "presentations" / "2026-04-17"

CASES = {
    "Ca1_50": ("Re367_q52_T70_adr046_fine_Ca1_50", 1.5),
    "Ca2_50": ("Re367_q52_T70_adr046_fine_Ca2_50", 2.5),
    "Ca3_50": ("Re367_q52_T70_adr046_fine",        3.5),
}

COUPON_X0 = 0.0762
COUPON_X1 = 0.1524


def read_internal(path: Path):
    txt = path.read_text()
    m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s*\n\d+\s*\n\(", txt)
    if m is None:
        mu = re.search(r"internalField\s+uniform\s+([\deE\.\+\-]+)", txt)
        if mu:
            return None
        raise RuntimeError(f"Cannot parse {path}")
    start = m.end()
    end = txt.find(")", start)
    return np.fromstring(txt[start:end], sep=" ")


def wall_row(case: Path, t: int) -> dict:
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
        "Ca": Ca[idx],
        "scale": sc[idx],
        "Omega": Om[idx],
        "T":  Tf[idx],
    }


def latest_time(case: Path) -> int:
    # Prefer the .*05 (padded) snapshot closest to 24 h
    times = sorted(
        int(p.name) for p in case.iterdir()
        if p.name.isdigit() and (case / p.name / "fluid").exists()
    )
    # Pick the largest time ≤ 86410
    return max(t for t in times if t <= 86410)


def shade_regions(ax, ymin=None, ymax=None, label=True):
    x0 = 0
    x1 = COUPON_X0 * 1000
    x2 = COUPON_X1 * 1000
    x3 = 215.9
    ax.axvspan(x0, x1, color="tab:blue",  alpha=0.05)
    ax.axvspan(x1, x2, color="tab:red",   alpha=0.08)
    ax.axvspan(x2, x3, color="tab:gray",  alpha=0.04)
    ax.axvline(x1, color="tab:red", lw=0.8, alpha=0.6)
    ax.axvline(x2, color="tab:red", lw=0.8, alpha=0.6)
    if label:
        y0, y1 = ax.get_ylim()
        yt = y1 - 0.08 * (y1 - y0)
        ax.text((x0 + x1) / 2, yt, "Entry\n(adiabatic)",
                ha="center", va="top", fontsize=7.5, color="0.35")
        ax.text((x1 + x2) / 2, yt, "Heated coupon",
                ha="center", va="top", fontsize=7.5, color="0.35")
        ax.text((x2 + x3) / 2, yt, "Exit",
                ha="center", va="top", fontsize=7.5, color="0.35")


def plot_full_channel(r, out_path: Path, ca_val: float):
    x_mm = r["x"] * 1000.0
    fig, axes = plt.subplots(2, 2, figsize=(11, 7.5))

    ax = axes[0, 0]
    ax.plot(x_mm, r["scale"] * 1e6, "C2-", lw=1.4)
    ax.set_xlabel("x along channel (mm)")
    ax.set_ylabel(r"$\delta$ (µm)")
    ax.set_title("(a) Deposit thickness")
    ax.set_xlim(0, 216)
    ax.grid(alpha=0.4)
    shade_regions(ax)

    ax = axes[0, 1]
    ax.plot(x_mm, r["T"] - 273.15, "C0-", lw=1.4)
    ax.set_xlabel("x along channel (mm)")
    ax.set_ylabel(r"$T_\mathrm{wall}$ (°C)")
    ax.set_title("(b) Wall temperature")
    ax.set_xlim(0, 216)
    ax.grid(alpha=0.4)
    shade_regions(ax)

    ax = axes[1, 0]
    ax.plot(x_mm, r["Ca"], "C2-", lw=1.4)
    ax.set_xlabel("x along channel (mm)")
    ax.set_ylabel(r"$c_\mathrm{Ca,w}$ (mol/m³)")
    ax.set_title(r"(c) Wall Ca$^{2+}$ concentration")
    ax.set_xlim(0, 216)
    ax.grid(alpha=0.4)
    shade_regions(ax)

    ax = axes[1, 1]
    Om_pos = np.maximum(r["Omega"], 1e-3)
    ax.plot(x_mm, Om_pos, "k-", lw=1.4)
    ax.axhline(1.0, color="r", ls="--", lw=0.8, alpha=0.6)
    ax.set_xlabel("x along channel (mm)")
    ax.set_ylabel(r"$\Omega_\mathrm{w}$")
    ax.set_title("(d) Wall supersaturation")
    ax.set_xlim(0, 216)
    ax.set_yscale("log")
    ax.grid(alpha=0.4, which="both")
    shade_regions(ax)

    fig.suptitle(
        f"V-10b Laminar (Re = 367, q'' = 52 kW/m², "
        rf"$T_\mathrm{{b}}$ = 70 °C, H = 5.08 mm, Ca = {ca_val:.1f}, 24 h) — fine mesh",
        fontsize=11,
    )
    fig.tight_layout()
    fig.savefig(out_path, dpi=140)
    print(f"wrote {out_path}")


def shade_zoom(ax):
    x1 = COUPON_X0 * 1000
    ax.axvspan(70, x1, color="tab:blue", alpha=0.08)
    ax.axvspan(x1, 85, color="tab:red",  alpha=0.08)
    ax.axvline(x1, color="tab:red", lw=1.0, alpha=0.7)
    y0, y1 = ax.get_ylim()
    yt = y1 - 0.10 * (y1 - y0)
    ax.text((70 + x1) / 2, yt, "Entry\n(adiabatic)",
            ha="center", va="top", fontsize=8, color="0.35")
    ax.text((x1 + 85) / 2, yt, "Heated\ncoupon",
            ha="center", va="top", fontsize=8, color="0.35")


def plot_boundary_zoom(r, out_path: Path, ca_val: float):
    x_mm = r["x"] * 1000.0
    m = (x_mm >= 70) & (x_mm <= 85)
    xz = x_mm[m]

    fig, axes = plt.subplots(2, 2, figsize=(11, 7.5))

    ax = axes[0, 0]
    ax.plot(xz, r["scale"][m] * 1e6, "C2-o", lw=1.4, ms=3.5)
    ax.set_xlabel("x along channel (mm)")
    ax.set_ylabel(r"$\delta$ (µm)")
    ax.set_title("(a) Deposit thickness")
    ax.set_xlim(70, 85)
    ax.grid(alpha=0.4)
    shade_zoom(ax)

    ax = axes[0, 1]
    ax.plot(xz, r["T"][m] - 273.15, "C0-o", lw=1.4, ms=3.5)
    ax.set_xlabel("x along channel (mm)")
    ax.set_ylabel(r"$T_\mathrm{wall}$ (°C)")
    ax.set_title("(b) Wall temperature")
    ax.set_xlim(70, 85)
    ax.grid(alpha=0.4)
    shade_zoom(ax)

    ax = axes[1, 0]
    ax.plot(xz, r["Ca"][m], "C2-o", lw=1.4, ms=3.5)
    ax.set_xlabel("x along channel (mm)")
    ax.set_ylabel(r"$c_\mathrm{Ca,w}$ (mol/m³)")
    ax.set_title("(c) Wall Ca concentration")
    ax.set_xlim(70, 85)
    ax.grid(alpha=0.4)
    shade_zoom(ax)

    ax = axes[1, 1]
    Om_pos = np.maximum(r["Omega"][m], 1e-3)
    ax.plot(xz, Om_pos, "k-o", lw=1.4, ms=3.5)
    ax.axhline(1.0, color="r", ls="--", lw=0.8, alpha=0.6)
    ax.set_xlabel("x along channel (mm)")
    ax.set_ylabel(r"$\Omega_\mathrm{w}$")
    ax.set_title("(d) Wall supersaturation")
    ax.set_xlim(70, 85)
    ax.set_yscale("log")
    ax.grid(alpha=0.4, which="both")
    shade_zoom(ax)

    fig.suptitle(
        f"Entry–Coupon Boundary Zoom (Re = 367, laminar, H = 5.08 mm, "
        f"Ca = {ca_val:.1f}, 24 h) — fine mesh",
        fontsize=11,
    )
    fig.tight_layout()
    fig.savefig(out_path, dpi=140)
    print(f"wrote {out_path}")


def main():
    for tag, (case_name, ca_val) in CASES.items():
        case = ROOT / case_name
        t = latest_time(case)
        print(f"\ncase: {case.name}   t = {t} s ({t/3600:.2f} h)  Ca = {ca_val}")
        r = wall_row(case, t)
        print(f"  cells: {len(r['x'])}   x range: "
              f"{r['x'].min()*1000:.2f}–{r['x'].max()*1000:.2f} mm")
        print(f"  peak delta: {r['scale'].max()*1e6:.2f} µm  at x = "
              f"{r['x'][np.argmax(r['scale'])]*1000:.2f} mm")

        if tag == "Ca3_50":
            full_name = "v10b_laminar_Re367_full_channel.png"
            zoom_name = "v10b_laminar_boundary_zoom.png"
        else:
            full_name = f"v10b_laminar_Re367_full_channel_{tag}.png"
            zoom_name = f"v10b_laminar_boundary_zoom_{tag}.png"

        plot_full_channel(r, OUT / full_name, ca_val)
        plot_boundary_zoom(r, OUT / zoom_name, ca_val)


if __name__ == "__main__":
    main()
