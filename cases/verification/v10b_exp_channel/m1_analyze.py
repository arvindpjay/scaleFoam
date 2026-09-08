#!/usr/bin/env python3
"""M1 mesh-convergence sweep — post-processor.

For each of the 8 cases under matrix/M1_sweep/, extracts wall-row δ, Ω, Ca, T,
computes Da_mt and cell-scale zebra, and emits:
  (1) 4×2 matrix overlay of δ(ξ) across all 8 cases
  (2) convergence panel: M1-0_crit vs M1-0_ref
  (3) sweep trend panels: δ_peak vs Re, Ca, q''
  (4) m1_sweep_results.csv
"""
from __future__ import annotations
import csv
import re
from pathlib import Path
from typing import Optional
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path("/home/andam/scaleFoam/cases/verification/v10b_exp_channel/matrix/M1_sweep")
OUT = Path(__file__).parent / "presentations" / "2026-04-17"

COUPON_X0 = 0.0762
COUPON_X1 = 0.1524
H_CHANNEL = 5.08e-3
SC        = 340.0
D_CA      = 1.2e-9  # m²/s at 70 °C

CASES = [
    # (tag, Re, Ca, q''[W/m²])
    ("M1-0_crit",  367, 3.5, 52000),
    ("M1-0_ref",   367, 3.5, 52000),
    ("M1-a_Re200", 200, 3.5, 52000),
    ("M1-b_Re800", 800, 3.5, 52000),
    ("M1-c_Ca1p5", 367, 1.5, 52000),
    ("M1-d_Ca2p5", 367, 2.5, 52000),
    ("M1-e_q39",   367, 3.5, 39000),
    ("M1-f_q65",   367, 3.5, 65000),
]


def read_internal(path: Path) -> Optional[np.ndarray]:
    if not path.exists():
        return None
    txt = path.read_text()
    m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s*\n\d+\s*\n\(", txt)
    if m is None:
        mu = re.search(r"internalField\s+uniform\s+([\deE\.\+\-]+)", txt)
        return None
    start = m.end(); end = txt.find(")", start)
    return np.fromstring(txt[start:end], sep=" ")


def latest_time(case: Path) -> Optional[int]:
    if not case.exists():
        return None
    times = sorted(int(p.name) for p in case.iterdir()
                   if p.name.isdigit() and (case / p.name / "fluid").exists())
    return max(times) if times else None


def wall_row(case: Path, t: int) -> dict:
    f  = case / str(t)  / "fluid"
    f0 = case / "0"     / "fluid"
    Cx = read_internal(f0 / "Cx")
    Cy = read_internal(f0 / "Cy")
    fields = {}
    for name in ("C_Ca", "scaleThickness", "Omega", "T", "precipitationRate"):
        v = read_internal(f / name)
        if v is None:
            fields[name] = np.zeros_like(Cx)
        else:
            fields[name] = v
    x_unique = np.unique(np.round(Cx, 7))
    idx = []
    for xi in x_unique:
        col = np.where(np.isclose(Cx, xi, atol=1e-7))[0]
        idx.append(col[np.argmin(Cy[col])])
    idx = np.array(idx); idx = idx[np.argsort(Cx[idx])]
    out = {"x": Cx[idx]}
    for k, v in fields.items(): out[k] = v[idx]
    return out


def detrended_std_pct(y: np.ndarray) -> float:
    if len(y) < 4:
        return 0.0
    ys = np.convolve(y, np.ones(3)/3, mode="same")
    dev = (y - ys)[1:-1]
    mean = y.mean() if y.mean() != 0 else 1.0
    return float(dev.std()) / abs(mean) * 100.0


def analyze_case(tag: str) -> Optional[dict]:
    case = ROOT / tag
    t = latest_time(case)
    if t is None:
        return None
    r = wall_row(case, t)
    xi = (r["x"] - COUPON_X0) * 1000.0   # mm from coupon LE
    m = (xi >= 0) & (xi <= 76.2)
    if not m.any():
        return None
    delta = r["scaleThickness"][m] * 1e6  # µm
    return dict(
        tag=tag, t_snap=t,
        xi=xi[m], delta=delta,
        Ca_wall=r["C_Ca"][m],
        Omega=r["Omega"][m],
        T_wall=r["T"][m] - 273.15,
        R_wall=r["precipitationRate"][m],
        delta_peak=float(delta.max()),
        xi_peak=float(xi[m][np.argmax(delta)]),
        delta_mean=float(delta.mean()),
        zebra_pct=detrended_std_pct(delta[(xi[m] >= 0) & (xi[m] <= 5)]),
    )


def plot_matrix_overlay(rows: list[dict], out_path: Path):
    fig, axes = plt.subplots(4, 2, figsize=(13, 13), sharex=True)
    for i, (ax, row) in enumerate(zip(axes.flat, rows)):
        if row is None:
            ax.text(0.5, 0.5, "no data", transform=ax.transAxes,
                    ha="center", va="center"); continue
        ax.plot(row["xi"], row["delta"], "C2-", lw=1.2)
        ax.set_title(f"{row['tag']}   t={row['t_snap']/3600:.1f} h   "
                     f"peak={row['delta_peak']:.1f} µm @ {row['xi_peak']:.1f} mm   "
                     f"mean={row['delta_mean']:.1f} µm   zebra(0-5mm)={row['zebra_pct']:.1f}%",
                     fontsize=9)
        ax.set_xlim(0, 76.2)
        ax.set_ylabel("δ (µm)")
        ax.grid(alpha=0.3)
        if i >= 6:
            ax.set_xlabel("ξ (mm from coupon LE)")
    fig.suptitle("M1 sweep — δ(ξ) matrix overlay", fontsize=12)
    fig.tight_layout()
    fig.savefig(out_path, dpi=140, bbox_inches="tight")
    print(f"wrote {out_path}")


def plot_convergence(rows: dict, out_path: Path):
    crit = rows.get("M1-0_crit"); ref = rows.get("M1-0_ref")
    if crit is None or ref is None or crit["delta_peak"] < 1e-3:
        print("convergence panel skipped — missing/empty case"); return
    fig, axes = plt.subplots(1, 2, figsize=(13, 4.5))
    ax = axes[0]
    ax.plot(crit["xi"], crit["delta"], "C0-",  lw=1.3, label="criterion")
    ax.plot(ref["xi"],  ref["delta"],  "C3--", lw=1.3, label="refined (Δx/2, Δy/2)")
    ax.set_xlabel("ξ (mm)"); ax.set_ylabel("δ (µm)")
    ax.set_title("(a) δ(ξ) — full coupon"); ax.legend(); ax.grid(alpha=0.3)
    ax.set_xlim(0, 76.2)
    ax = axes[1]
    m = (crit["xi"] <= 10) & (crit["xi"] >= 0)
    ax.plot(crit["xi"][m], crit["delta"][m], "C0-o",  lw=1.2, ms=3, label="criterion")
    mr = (ref["xi"] <= 10) & (ref["xi"] >= 0)
    ax.plot(ref["xi"][mr], ref["delta"][mr], "C3--o", lw=1.2, ms=3, label="refined")
    ax.set_xlabel("ξ (mm)"); ax.set_ylabel("δ (µm)")
    ax.set_title("(b) zoom 0–10 mm"); ax.legend(); ax.grid(alpha=0.3)
    shift_peak = (ref["delta_peak"] - crit["delta_peak"]) / crit["delta_peak"] * 100.0
    shift_mean = (ref["delta_mean"] - crit["delta_mean"]) / crit["delta_mean"] * 100.0
    fig.suptitle(f"M1 convergence: baseline criterion vs refined "
                 f"[peak shift {shift_peak:+.1f}%, mean shift {shift_mean:+.1f}%]",
                 fontsize=11)
    fig.tight_layout()
    fig.savefig(out_path, dpi=140, bbox_inches="tight")
    print(f"wrote {out_path}")
    return shift_peak, shift_mean


def plot_trends(rows: dict, out_path: Path):
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.3))
    # Re sweep: M1-a(200), M1-0_crit(367), M1-b(800) at Ca=3.5, q=52
    Re_tags = [("M1-a_Re200", 200), ("M1-0_crit", 367), ("M1-b_Re800", 800)]
    Re_d = [(Re, rows[t]["delta_peak"]) for t, Re in Re_tags if rows.get(t)]
    ax = axes[0]
    if Re_d:
        xs, ys = zip(*Re_d)
        ax.plot(xs, ys, "C0-o", ms=6)
    ax.set_xlabel("Re"); ax.set_ylabel(r"$\delta_\mathrm{peak}$ (µm)")
    ax.set_title("(a) Re sweep (Ca=3.5, q''=52)")
    ax.grid(alpha=0.3)

    # Ca sweep: M1-c(1.5), M1-d(2.5), M1-0_crit(3.5) at Re=367, q=52
    Ca_tags = [("M1-c_Ca1p5", 1.5), ("M1-d_Ca2p5", 2.5), ("M1-0_crit", 3.5)]
    Ca_d = [(Ca, rows[t]["delta_peak"]) for t, Ca in Ca_tags if rows.get(t)]
    ax = axes[1]
    if Ca_d:
        xs, ys = zip(*Ca_d)
        ax.plot(xs, ys, "C2-o", ms=6)
    ax.set_xlabel("Ca inlet (mol/m³)"); ax.set_ylabel(r"$\delta_\mathrm{peak}$ (µm)")
    ax.set_title("(b) Ca sweep (Re=367, q''=52)")
    ax.grid(alpha=0.3)

    # q'' sweep: M1-e(39), M1-0_crit(52), M1-f(65) at Re=367, Ca=3.5
    q_tags = [("M1-e_q39", 39), ("M1-0_crit", 52), ("M1-f_q65", 65)]
    q_d = [(q, rows[t]["delta_peak"]) for t, q in q_tags if rows.get(t)]
    ax = axes[2]
    if q_d:
        xs, ys = zip(*q_d)
        ax.plot(xs, ys, "C3-o", ms=6)
    ax.set_xlabel("q'' (kW/m²)"); ax.set_ylabel(r"$\delta_\mathrm{peak}$ (µm)")
    ax.set_title("(c) q'' sweep (Re=367, Ca=3.5)")
    ax.grid(alpha=0.3)

    fig.suptitle("M1 sweep trends (snapshot nearest 6 h)", fontsize=11)
    fig.tight_layout()
    fig.savefig(out_path, dpi=140, bbox_inches="tight")
    print(f"wrote {out_path}")


def write_csv(rows: dict, path: Path):
    keys = ["tag", "Re", "Ca", "qpp_kW", "t_snap_s",
            "delta_peak_um", "xi_peak_mm", "delta_mean_um",
            "zebra_pct", "Ca_wall_min", "Omega_min", "Twall_max_C"]
    with path.open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(keys)
        for tag, Re, Ca, qpp in CASES:
            r = rows.get(tag)
            if r is None:
                w.writerow([tag, Re, Ca, qpp/1000, "", "", "", "", "", "", "", ""]); continue
            w.writerow([tag, Re, Ca, qpp/1000, r["t_snap"],
                        f"{r['delta_peak']:.2f}", f"{r['xi_peak']:.2f}",
                        f"{r['delta_mean']:.2f}", f"{r['zebra_pct']:.2f}",
                        f"{float(r['Ca_wall'].min()):.3f}",
                        f"{float(r['Omega'].min()):.3f}",
                        f"{float(r['T_wall'].max()):.1f}"])
    print(f"wrote {path}")


def main():
    rows = {}
    ordered = []
    for tag, *_ in CASES:
        r = analyze_case(tag)
        rows[tag] = r
        ordered.append(r)
        if r is not None:
            print(f"{tag:<14s} t={r['t_snap']}s peak={r['delta_peak']:.1f}µm "
                  f"@ξ={r['xi_peak']:.1f}mm mean={r['delta_mean']:.1f}µm "
                  f"zebra={r['zebra_pct']:.1f}%")
        else:
            print(f"{tag:<14s} NO DATA")
    plot_matrix_overlay(ordered, OUT / "m1_matrix_overlay.png")
    plot_convergence  (rows,    OUT / "m1_convergence.png")
    plot_trends       (rows,    OUT / "m1_trends.png")
    write_csv         (rows,    OUT / "m1_sweep_results.csv")


if __name__ == "__main__":
    main()
