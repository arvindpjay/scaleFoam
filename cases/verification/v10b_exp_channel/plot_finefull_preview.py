#!/usr/bin/env python3
"""Preview: fine_full limitedLinear 1 vs fine linearUpwind baseline
at matched snapshots (1, 2, 3, 4, 5 h)."""
import re
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path("/home/andam/scaleFoam/cases/verification/v10b_exp_channel/matrix")
OUT = Path(__file__).parent / "presentations" / "2026-04-17"
OUT.mkdir(parents=True, exist_ok=True)

COUPON_X0 = 0.0762

CASES = [
    ("fine (linearUpwind)",       "Re367_q52_T70_adr046_fine",      "C0", "-"),
    ("fine_full (limitedLinear)", "Re367_q52_T70_adr046_fine_full", "C2", "--"),
]
TIMES = [3600, 7200, 10800, 14400, 18000]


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
    for name in ("C_Ca", "scaleThickness", "Omega", "precipitationRate"):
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


def detrended_std(y):
    if len(y) < 4: return 0.0
    ys = np.convolve(y, np.ones(3)/3, mode="same")
    dev = (y - ys)[1:-1]
    mean = y.mean() if y.mean() != 0 else 1.0
    return float(dev.std()) / abs(mean) * 100.0


def main():
    fig, axes = plt.subplots(len(TIMES), 2, figsize=(13, 3*len(TIMES)),
                             sharex="col")

    for i, t in enumerate(TIMES):
        ax_full = axes[i, 0]
        ax_zoom = axes[i, 1]
        for label, name, color, ls in CASES:
            case = ROOT/name
            snap = case / str(t) / "fluid"
            if not snap.exists():
                print(f"  {label:<30s}  t={t}  MISSING")
                continue
            row = wall_row(case, t)
            xi_mm = (row["x"] - COUPON_X0) * 1000.0
            delta_um = row["scaleThickness"] * 1e6
            m = (xi_mm >= 0) & (xi_mm <= 76.2)
            ax_full.plot(xi_mm[m], delta_um[m], color=color, ls=ls,
                         lw=1.0, label=label)
            mz = (xi_mm >= 0) & (xi_mm <= 10)
            ax_zoom.plot(xi_mm[mz], delta_um[mz], color=color, ls=ls,
                         lw=1.2, marker='.', ms=3, label=label)
            mnoise = (xi_mm >= 0) & (xi_mm <= 5)
            zebra = detrended_std(delta_um[mnoise])
            peak = delta_um[m].max() if m.any() else 0
            print(f"  t={t:>5d}  {label:<30s}  peak={peak:6.2f} um  "
                  f"zebra(0-5mm)={zebra:.2f}%")

        ax_full.set_ylabel(f"δ [µm] @ {t/3600:.0f} h")
        ax_full.grid(alpha=0.3)
        ax_zoom.grid(alpha=0.3)
        if i == 0:
            ax_full.legend(loc="best", fontsize=8)
            ax_full.set_title("Full coupon (0–76.2 mm)")
            ax_zoom.set_title("Entrance zoom (0–10 mm)")
        if i == len(TIMES)-1:
            ax_full.set_xlabel("ξ [mm]")
            ax_zoom.set_xlabel("ξ [mm]")

    fig.suptitle("V-10b Ca=3.5 Re=367 — fine (linearUpwind) vs fine_full (limitedLinear 1)")
    fig.tight_layout()
    out = OUT / "v10b_finefull_preview.png"
    fig.savefig(out, dpi=150, bbox_inches="tight")
    print(f"\nSaved: {out}")


if __name__ == "__main__":
    main()
