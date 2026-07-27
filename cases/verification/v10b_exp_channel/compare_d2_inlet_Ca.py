#!/usr/bin/env python3
"""
D2 inlet-Ca scan comparison at D1 geometry (H = 3/4", V-10b-Lext turbulent).

Overlays δ(ξ), T_wall(ξ), c_Ca,w(ξ), Ω(ξ) across the four inlet-Ca variants:
  Ca = 1.5, 2.5, 3.5, 7.0 mol/m³

ADR-042 prediction: peak location should shift from interior (low inlet Ca)
to entrance (high inlet Ca) as the first-heated-cell Ω crosses threshold.

Usage:  python3 compare_d2_inlet_Ca.py
  - Auto-skips variants whose 86405 time dir is not yet written.
  - Runs `postProcess -func writeCellCentres` if Cx/Cy are missing in a case.
  - Runs `scaleFoam -postProcess -func wallShearStress` similarly.
"""
import re
import subprocess
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

BASE = Path("/home/andam/scaleFoam/cases/verification/v10b_exp_channel/matrix")
CASES = [
    ("Ca=1.5",  BASE / "Re6000_q52_T70_turb_Lext_H075_Ca15", "tab:purple"),
    ("Ca=2.5",  BASE / "Re6000_q52_T70_turb_Lext_H075_Ca25", "tab:cyan"),
    ("Ca=3.5",  BASE / "Re6000_q52_T70_turb_Lext_H075",      "tab:blue"),
    ("Ca=7.0",  BASE / "Re6000_q52_T70_turb_Lext_H075_Ca70", "tab:red"),
]
TIME = "86405"
COUPON_X0 = 0.015
COUPON_X1 = 0.215
L_COUPON = COUPON_X1 - COUPON_X0
OUT_DIR = Path("/home/andam/Agents/Claude/PhdResearch/knowledge/claims")


def read_scalar(path: Path) -> np.ndarray:
    txt = path.read_text()
    m = re.search(r'internalField\s+nonuniform\s+List<scalar>\s*\n\d+\s*\n\(', txt)
    if m is None:
        mu = re.search(r'internalField\s+uniform\s+([\deE\.\+\-]+)', txt)
        if mu:
            return np.array([float(mu.group(1))])
        raise RuntimeError(f"cannot parse {path}")
    end = txt.find(')', m.end())
    return np.fromstring(txt[m.end():end], sep=' ')


def run(cmd):
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        print(f"WARN cmd failed: {' '.join(cmd)}\n  {r.stderr.strip()[-300:]}")
    return r


def ensure_geom(case: Path, time: str):
    fluid = case / time / "fluid"
    if (fluid / "Cx").exists() and (fluid / "Cy").exists():
        return True
    run(["postProcess", "-case", str(case), "-func", "writeCellCentres",
         "-region", "fluid", "-time", time])
    return (fluid / "Cx").exists()


def wall_row(case: Path, time: str):
    fluid = case / time / "fluid"
    Cx = read_scalar(fluid / "Cx")
    Cy = read_scalar(fluid / "Cy")
    in_c = (Cx >= COUPON_X0 - 1e-4) & (Cx <= COUPON_X1 + 1e-4)
    yw = Cy[in_c].min()
    mask = in_c & (Cy < yw + 1e-5)
    order = np.argsort(Cx[mask])
    xi = (Cx[mask][order] - COUPON_X0) * 1e3

    T     = read_scalar(fluid / "T")[mask][order] - 273.15
    C_Ca  = read_scalar(fluid / "C_Ca")[mask][order]
    Omega = read_scalar(fluid / "Omega")[mask][order]
    delta = read_scalar(fluid / "scaleThickness")[mask][order]
    return xi, delta, T, C_Ca, Omega


def summary(label, xi, delta):
    d_um = delta * 1e6
    pk = d_um.max()
    idx = int(np.argmax(d_um))
    mean = d_um.mean()
    ratio = (pk / mean) if mean > 1e-12 else float('nan')
    return f"{label:9s}  peak {pk:7.2f} um @ xi = {xi[idx]:6.2f} mm   mean {mean:7.3f} um   p/m {ratio:6.2f}x"


def main():
    avail = []
    for label, case, color in CASES:
        time_dir = case / TIME / "fluid"
        if not time_dir.exists():
            print(f"SKIP {label}: {TIME} not yet written ({case})")
            continue
        if not ensure_geom(case, TIME):
            print(f"SKIP {label}: Cx/Cy generation failed")
            continue
        avail.append((label, case, color))

    if len(avail) < 2:
        print("Not enough completed cases to compare. Exiting.")
        return

    print("=== Deposit at t = 86405 s ===")
    data = []
    for label, case, color in avail:
        xi, delta, T, CCa, Om = wall_row(case, TIME)
        data.append((label, color, xi, delta, T, CCa, Om))
        print(summary(label, xi, delta))
    print()

    # ---- 2x2 figure ----
    fig, axes = plt.subplots(2, 2, figsize=(11, 8.5), constrained_layout=True)

    # (a) deposit
    ax = axes[0, 0]
    for label, color, xi, delta, T, CCa, Om in data:
        d_um = delta * 1e6
        pk = d_um.max(); idx = int(np.argmax(d_um))
        ax.plot(xi, d_um, color=color, lw=1.6,
                label=f"{label}  (peak {pk:.1f} um @ {xi[idx]:.1f} mm)")
    ax.set_ylabel(r"$\delta$ at $t=24$ h [µm]")
    ax.set_title("(a) Deposit thickness")
    ax.legend(fontsize=7, loc="upper right")
    ax.grid(alpha=0.3)

    # (b) T_wall
    ax = axes[0, 1]
    for label, color, xi, delta, T, CCa, Om in data:
        ax.plot(xi, T, color=color, lw=1.6, label=label)
    ax.set_ylabel(r"$T_\mathrm{wall}$ [°C]")
    ax.set_title("(b) Wall temperature")
    ax.legend(fontsize=7)
    ax.grid(alpha=0.3)

    # (c) c_Ca,w
    ax = axes[1, 0]
    for label, color, xi, delta, T, CCa, Om in data:
        ax.plot(xi, CCa, color=color, lw=1.6, label=label)
    ax.set_ylabel(r"$c_{\mathrm{Ca},w}$ [mol/m³]")
    ax.set_xlabel(r"$\xi$ along coupon [mm]")
    ax.set_title("(c) Wall Ca²⁺ concentration")
    ax.legend(fontsize=7)
    ax.grid(alpha=0.3)

    # (d) Omega wall
    ax = axes[1, 1]
    for label, color, xi, delta, T, CCa, Om in data:
        ax.plot(xi, Om, color=color, lw=1.6, label=label)
    ax.axhline(1.0, color="k", ls="--", lw=0.8, alpha=0.5, label=r"$\Omega = 1$ (saturation)")
    ax.set_ylabel(r"$\Omega$ at wall")
    ax.set_xlabel(r"$\xi$ along coupon [mm]")
    ax.set_yscale("log")
    ax.set_title("(d) Saturation index at wall (log y)")
    ax.legend(fontsize=7)
    ax.grid(alpha=0.3, which="both")

    for ax in axes.flat:
        ax.set_xlim(0, L_COUPON * 1e3)

    fig.suptitle(
        f"D2 inlet-Ca scan at D1 geometry  (H=3/4\", Re=6000, q''=52 kW/m², T_bulk=70 °C, 200 mm heated, turb, t=24 h)",
        fontsize=10,
    )

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    out = OUT_DIR / "d2_inlet_Ca_scan.png"
    fig.savefig(out, dpi=150)
    print(f"wrote {out}")

    # Peak-location summary table (for claim-note / ADR use)
    print()
    print("=== Peak location summary (ADR-042 entrance-Ω test) ===")
    print(f"{'Case':9s}  {'xi_peak (mm)':>14s}  {'peak (um)':>10s}  {'mean (um)':>10s}  {'Omega_0.5mm':>12s}")
    for label, color, xi, delta, T, CCa, Om in data:
        d_um = delta * 1e6
        idx_pk = int(np.argmax(d_um))
        Om_entrance = Om[0] if len(Om) else float('nan')
        print(f"{label:9s}  {xi[idx_pk]:>14.2f}  {d_um.max():>10.2f}  {d_um.mean():>10.3f}  {Om_entrance:>12.3f}")


if __name__ == "__main__":
    main()
