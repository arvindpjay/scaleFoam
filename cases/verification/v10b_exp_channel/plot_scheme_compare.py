#!/usr/bin/env python3
"""Three-scheme comparison at t=3600 s for V-10b fine mesh Ca=3.5.

linearUpwind (baseline) vs upwind vs limitedLinear 1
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

CASES = [
    ("linearUpwind (baseline)", "Re367_q52_T70_adr046_fine",           "C0", "-"),
    ("upwind",                  "Re367_q52_T70_adr046_fine_upwind_1h", "C3", "--"),
    ("limitedLinear 1",         "Re367_q52_T70_adr046_fine_limLin_1h", "C2", "-."),
]


def read_internal(path: Path):
    if not path.exists(): return None
    txt = path.read_text()
    m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s*\n\d+\s*\n\(", txt)
    if m is None:
        mu = re.search(r"internalField\s+uniform\s+([\deE\.\+\-]+)", txt)
        if mu: return float(mu.group(1))
        return None
    start = m.end(); end = txt.find(")", start)
    return np.fromstring(txt[start:end], sep=" ")


def wall_row(case: Path, t: int):
    f = case / str(t) / "fluid"
    f0 = case / "0" / "fluid"
    Cx = read_internal(f0 / "Cx"); Cy = read_internal(f0 / "Cy")
    fields = {}
    for name in ("C_Ca", "scaleThickness", "Omega", "T", "precipitationRate"):
        v = read_internal(f / name)
        if v is None:
            fields[name] = np.zeros_like(Cx)
        elif np.isscalar(v):
            fields[name] = np.full_like(Cx, v)
        else:
            fields[name] = v
    x_unique = np.unique(np.round(Cx, 7)); idx=[]
    for xi in x_unique:
        col = np.where(np.isclose(Cx, xi, atol=1e-7))[0]
        idx.append(col[np.argmin(Cy[col])])
    idx = np.array(idx); idx = idx[np.argsort(Cx[idx])]
    out = {"x": Cx[idx]}
    for k, v in fields.items(): out[k] = v[idx]
    return out


def pick_t(case: Path, target=3600):
    times = sorted(int(p.name) for p in case.iterdir()
                   if p.name.isdigit() and (case/p.name/"fluid").exists())
    cands = [t for t in times if abs(t - target) <= 10]
    return min(cands, key=lambda t: abs(t-target)) if cands else None


def detrended_std(y):
    if len(y) < 4: return 0.0
    ys = np.convolve(y, np.ones(3)/3, mode="same")
    dev = (y - ys)[1:-1]
    return float(dev.std())


def main():
    rows = {}
    stats = {}
    for label, name, color, ls in CASES:
        case = ROOT/name
        t = pick_t(case, 3600)
        print(f"{label:<26s}  t = {t}")
        r = wall_row(case, t)
        rows[label] = (r, color, ls)

        x_mm = r["x"] * 1000
        m = (x_mm >= COUPON_X0*1000) & (x_mm <= COUPON_X0*1000 + 5.0)
        xi = x_mm[m] - COUPON_X0*1000
        d  = r["scaleThickness"][m] * 1e6
        R  = r["precipitationRate"][m]
        Om = r["Omega"][m]
        Ca = r["C_Ca"][m]

        def pct(name, y):
            std = detrended_std(y)
            mean = np.abs(y[1:-1]).mean()
            return std, (100*std/mean if mean > 0 else 0.0)

        d_std, d_pct   = pct("delta", d)
        R_std, R_pct   = pct("R", R)
        Om_std, Om_pct = pct("Omega", Om)
        Ca_std, Ca_pct = pct("Ca", Ca)

        stats[label] = {
            "peak_um":   float(d.max()),
            "mean_um":   float(d.mean()),
            "d_std_um":  d_std,
            "d_pct":     d_pct,
            "R_pct":     R_pct,
            "Om_pct":    Om_pct,
            "Ca_pct":    Ca_pct,
        }

    # Table
    print()
    print(f"{'scheme':<26s} {'peak δ':>9s} {'mean δ':>9s} {'zebra std':>11s} "
          f"{'δ %':>6s} {'R %':>6s} {'Ω %':>6s} {'Ca %':>6s}")
    for label, s in stats.items():
        print(f"{label:<26s} {s['peak_um']:8.3f}µm {s['mean_um']:8.3f}µm "
              f"{s['d_std_um']:9.4f}µm "
              f"{s['d_pct']:5.2f}% {s['R_pct']:5.2f}% "
              f"{s['Om_pct']:5.2f}% {s['Ca_pct']:5.2f}%")

    # Plot: 2x2 panels
    fig, axes = plt.subplots(2, 2, figsize=(12, 8.5))
    panels = [
        ("scaleThickness",    1e6, r"$\delta$ (µm)",                       axes[0,0], "(a)"),
        ("precipitationRate", 1.0, r"$R$ (mol m$^{-2}$ s$^{-1}$)",         axes[0,1], "(b)"),
        ("Omega",             1.0, r"$\Omega_\mathrm{w}$",                  axes[1,0], "(c)"),
        ("C_Ca",              1.0, r"$c_\mathrm{Ca,w}$ (mol/m³)",           axes[1,1], "(d)"),
    ]

    for field, scale, ylab, ax, tag in panels:
        for label, (r, color, ls) in rows.items():
            x_mm = r["x"] * 1000
            m = (x_mm >= COUPON_X0*1000) & (x_mm <= COUPON_X0*1000 + 5.0)
            xi = x_mm[m] - COUPON_X0*1000
            y  = r[field][m] * scale
            ax.plot(xi, y, color=color, ls=ls, lw=1.5, marker="o", ms=3.5,
                    label=label)
        ax.set_xlabel(r"$\xi$ from LE (mm)")
        ax.set_ylabel(ylab)
        ax.set_title(f"{tag} {field}")
        ax.grid(alpha=0.4)
        ax.legend(fontsize=9, loc="best")

    ax = axes[0, 0]
    lines = []
    for label, _, _, _ in CASES:
        s = stats[label]
        lines.append(f"{label}: zebra {s['d_pct']:.2f}%, peak {s['peak_um']:.2f}µm")
    ax.text(0.02, 0.98, "\n".join(lines), transform=ax.transAxes,
            va="top", fontsize=8.5,
            bbox=dict(fc="white", ec="0.5", alpha=0.9))

    fig.suptitle(
        "V-10b scheme comparison at t = 1 h — baseline fine mesh, Ca = 3.5, "
        "Re = 367, first 5 mm of coupon",
        fontsize=11,
    )
    fig.tight_layout()
    out_path = OUT / "v10b_scheme_compare_1h.png"
    fig.savefig(out_path, dpi=140)
    print(f"\nwrote {out_path}")


if __name__ == "__main__":
    main()
