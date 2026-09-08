#!/usr/bin/env python3
"""
ADR-046 shakedown: compare wall-row Ca and on-coupon scaleThickness between
baseline (buggy chemistryLayers BFS) and fixed (wall-normal BFS) cases.
"""
import re
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path("matrix")
BASE = ROOT / "Re367_q52_T70"
FIX  = ROOT / "Re367_q52_T70_adr046"

COUPON_X0 = 0.0762
COUPON_X1 = 0.1524


def read_internal(path: Path) -> np.ndarray:
    txt = path.read_text()
    m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s*\n\d+\s*\n\(", txt)
    if m is None:
        mu = re.search(r"internalField\s+uniform\s+([\deE\.\+\-]+)", txt)
        if mu:
            return np.full(10480, float(mu.group(1)))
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
    Om = read_internal(f / "Omega")

    # bottom wall row = smallest unique Cy. Bin by x to pick j=0 cell per column.
    x_unique = np.unique(np.round(Cx, 6))
    wall_idx = []
    for x0 in x_unique:
        col = np.where(np.isclose(Cx, x0, atol=1e-6))[0]
        wall_idx.append(col[np.argmin(Cy[col])])
    wall_idx = np.array(wall_idx)

    return {
        "x": Cx[wall_idx],
        "y": Cy[wall_idx],
        "Ca": Ca[wall_idx],
        "scale": sc[wall_idx],
        "Omega": Om[wall_idx],
    }


def main():
    t = 3600
    b = wall_row(BASE, t)
    a = wall_row(FIX, t)
    assert np.allclose(b["x"], a["x"]), "mesh mismatch"
    x_mm = b["x"] * 1000.0

    # --- diagnostics --------------------------------------------------
    upstream = (x_mm > 70) & (x_mm < COUPON_X0 * 1000)
    coupon   = (x_mm >= COUPON_X0 * 1000) & (x_mm <= COUPON_X1 * 1000)

    print(f"=== ADR-046 shakedown @ t={t}s, Re=367, q''=52 kW/m^2 ===\n")
    print(f"Wall-row first cell y_c = {b['y'][0]*1e6:.2f} um  (baseline & fix identical)\n")

    print(f"Upstream window x = 70 - {COUPON_X0*1000:.1f} mm  ({upstream.sum()} cells)")
    print(f"  Ca [mol/m3]   baseline: min={b['Ca'][upstream].min():.3f}  max={b['Ca'][upstream].max():.3f}  std={b['Ca'][upstream].std():.4f}")
    print(f"                fix     : min={a['Ca'][upstream].min():.3f}  max={a['Ca'][upstream].max():.3f}  std={a['Ca'][upstream].std():.4f}")
    print(f"  Omega         baseline: min={b['Omega'][upstream].min():.3f}  max={b['Omega'][upstream].max():.3f}")
    print(f"                fix     : min={a['Omega'][upstream].min():.3f}  max={a['Omega'][upstream].max():.3f}")
    print()

    print(f"On-coupon window x = {COUPON_X0*1000:.1f} - {COUPON_X1*1000:.1f} mm  ({coupon.sum()} cells)")
    print(f"  scaleThickness [um]   baseline: max={b['scale'][coupon].max()*1e6:.3f}  mean={b['scale'][coupon].mean()*1e6:.4f}")
    print(f"                        fix     : max={a['scale'][coupon].max()*1e6:.3f}  mean={a['scale'][coupon].mean()*1e6:.4f}")
    rel_diff_max = abs(b["scale"][coupon].max() - a["scale"][coupon].max()) / max(b["scale"][coupon].max(), 1e-12)
    rel_diff_mean = abs(b["scale"][coupon].mean() - a["scale"][coupon].mean()) / max(b["scale"][coupon].mean(), 1e-12)
    print(f"  rel diff peak: {rel_diff_max*100:.3f} %    rel diff mean: {rel_diff_mean*100:.3f} %")
    print()

    # extra coupon stats for Omega
    print(f"On-coupon Omega        baseline: max={b['Omega'][coupon].max():.3f}  mean={b['Omega'][coupon].mean():.3f}")
    print(f"                       fix     : max={a['Omega'][coupon].max():.3f}  mean={a['Omega'][coupon].mean():.3f}")
    print()

    # --- plot ---------------------------------------------------------
    fig, axes = plt.subplots(2, 2, figsize=(12, 8))
    zoom = (x_mm > 60) & (x_mm < 90)
    xi_mm = x_mm[coupon] - COUPON_X0 * 1000

    # (a) Upstream Ca zoom
    ax = axes[0, 0]
    ax.plot(x_mm[zoom], b["Ca"][zoom], "C3-o", ms=4, lw=1.4, label="baseline (buggy BFS)")
    ax.plot(x_mm[zoom], a["Ca"][zoom], "C0-s", ms=4, lw=1.4, label="fix (wall-normal BFS)")
    ax.axvline(COUPON_X0 * 1000, color="k", ls="--", lw=0.8)
    ax.set_xlabel("x (mm)"); ax.set_ylabel(r"wall-row $c_{Ca}$ (mol/m$^3$)")
    ax.set_title("(a) Wall Ca near entry-coupon boundary")
    ax.legend(loc="lower left", fontsize=9); ax.grid(alpha=0.4)

    # (b) Upstream Omega zoom
    ax = axes[0, 1]
    ax.plot(x_mm[zoom], b["Omega"][zoom], "C3-o", ms=4, lw=1.4, label="baseline")
    ax.plot(x_mm[zoom], a["Omega"][zoom], "C0-s", ms=4, lw=1.4, label="fix")
    ax.axvline(COUPON_X0 * 1000, color="k", ls="--", lw=0.8)
    ax.set_xlabel("x (mm)"); ax.set_ylabel(r"$\Omega$  (wall row)")
    ax.set_title(r"(b) Wall $\Omega$ near entry — leak shows as $\Omega > 0$ upstream")
    ax.legend(fontsize=9); ax.grid(alpha=0.4)

    # (c) On-coupon Omega
    ax = axes[1, 0]
    ax.plot(xi_mm, b["Omega"][coupon], "C3-",  lw=1.6, label="baseline")
    ax.plot(xi_mm, a["Omega"][coupon], "C0--", lw=1.6, label="fix")
    ax.set_xlabel(r"$\xi$ along coupon (mm)"); ax.set_ylabel(r"$\Omega$  (wall row)")
    ax.set_title(r"(c) On-coupon $\Omega$ profile")
    ax.legend(fontsize=9); ax.grid(alpha=0.4)

    # (d) On-coupon scaleThickness
    ax = axes[1, 1]
    ax.plot(xi_mm, b["scale"][coupon] * 1e6, "C3-",  lw=1.6, label="baseline")
    ax.plot(xi_mm, a["scale"][coupon] * 1e6, "C0--", lw=1.6, label="fix")
    ax.set_xlabel(r"$\xi$ along coupon (mm)"); ax.set_ylabel(r"$\delta$ (um)")
    ax.set_title(f"(d) On-coupon deposit profile, t = {t} s")
    ax.legend(fontsize=9); ax.grid(alpha=0.4)

    fig.suptitle(f"ADR-046 shakedown: V-10b laminar Re=367, t={t}s", fontsize=12)
    fig.tight_layout()
    out = Path("adr046_shakedown_Re367.png")
    fig.savefig(out, dpi=140)
    print(f"Plot written: {out}")


if __name__ == "__main__":
    main()
