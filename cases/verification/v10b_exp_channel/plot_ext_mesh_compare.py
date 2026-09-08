#!/usr/bin/env python3
"""
Three-case comparison: baseline fine (5 mm dn fine), ext2x (10 mm),
ext4x (20 mm) — all Ca=3.5, Re=367, T=70 C, q''=52 kW/m^2, t=24 h.

If the leading-edge peak is a numerical artefact of the coarsening jump,
the δ(x) curves should diverge as the jump location moves downstream.
If the peak is real physics, the three curves should collapse within
the first few mm of the coupon.
"""
import re
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path("/home/andam/scaleFoam/cases/verification/v10b_exp_channel/matrix")
OUT = Path(__file__).parent / "presentations" / "2026-04-17"

CASES = [
    ("baseline (5 mm dn fine)", "Re367_q52_T70_adr046_fine",       0.0812, "C0", "-"),
    ("ext2x    (10 mm dn fine)", "Re367_q52_T70_adr046_fine_ext2x", 0.0862, "C1", "--"),
    ("ext4x    (20 mm dn fine)", "Re367_q52_T70_adr046_fine_ext4x", 0.0962, "C3", ":"),
]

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

    return {"x": Cx[idx], "Ca": Ca[idx], "scale": sc[idx],
            "Omega": Om[idx], "T": Tf[idx]}


def latest_time(case: Path) -> int:
    times = sorted(int(p.name) for p in case.iterdir()
                   if p.name.isdigit() and (case / p.name / "fluid").exists())
    return max(t for t in times if t <= 86410)


def coupon_mask(x_mm):
    return (x_mm >= COUPON_X0 * 1000) & (x_mm <= COUPON_X1 * 1000)


def main():
    rows = {}
    summary = []
    print(f"{'case':<30s} {'nx':>5s} {'peak_um':>10s} {'x_pk_mm':>8s} "
          f"{'delta@77':>10s} {'delta@80':>10s} {'delta@85':>10s}")
    for label, name, xb, color, ls in CASES:
        case = ROOT / name
        t = latest_time(case)
        r = wall_row(case, t)
        rows[label] = (r, xb, color, ls)

        x_mm = r["x"] * 1000.0
        m = coupon_mask(x_mm)
        xi = x_mm[m] - COUPON_X0 * 1000  # mm from LE
        d = r["scale"][m] * 1e6
        ipk = int(np.argmax(d))

        def interp_d(x_query):
            return float(np.interp(x_query, xi, d))

        summary.append({
            "label": label,
            "peak_um": float(d.max()),
            "x_pk_mm": float(xi[ipk]),
            "d_at_xi0_6": interp_d(0.6),
            "d_at_xi4":   interp_d(4.0),
            "d_at_xi8_8": interp_d(8.8),
        })
        print(f"{label:<30s} {len(r['x']):>5d} {d.max():>10.2f} "
              f"{xi[ipk]:>8.2f} {interp_d(0.6):>10.2f} "
              f"{interp_d(4.0):>10.2f} {interp_d(8.8):>10.2f}")

    # ================================================================
    # Figure: 2 panels — full coupon + leading-edge zoom
    # ================================================================
    fig, axes = plt.subplots(2, 2, figsize=(13, 9.5))

    for label, (r, xb, color, ls) in rows.items():
        x_mm = r["x"] * 1000.0
        m = coupon_mask(x_mm)
        xi = x_mm[m] - COUPON_X0 * 1000
        d = r["scale"][m] * 1e6
        Om = r["Omega"][m]
        Ca = r["Ca"][m]
        xj_mm = (xb - COUPON_X0) * 1000  # coarsening jump from LE

        axes[0, 0].plot(xi, d, color=color, ls=ls, lw=1.8, label=label)
        axes[0, 0].axvline(xj_mm, color=color, ls=":", lw=0.8, alpha=0.6)

        axes[0, 1].plot(xi, d, color=color, ls=ls, lw=1.5, marker="o",
                        ms=3, label=label)
        axes[0, 1].axvline(xj_mm, color=color, ls=":", lw=0.8, alpha=0.6)

        axes[1, 0].plot(xi, np.maximum(Om, 1e-3), color=color, ls=ls,
                        lw=1.5, marker="o", ms=3, label=label)
        axes[1, 0].axvline(xj_mm, color=color, ls=":", lw=0.8, alpha=0.6)

        axes[1, 1].plot(xi, Ca, color=color, ls=ls, lw=1.5, marker="o",
                        ms=3, label=label)
        axes[1, 1].axvline(xj_mm, color=color, ls=":", lw=0.8, alpha=0.6)

    ax = axes[0, 0]
    ax.set_xlabel(r"$\xi$ along coupon (mm)")
    ax.set_ylabel(r"$\delta$ at t = 24 h (µm)")
    ax.set_title("(a) Deposit thickness, full coupon (log-y)")
    ax.set_yscale("log")
    ax.set_ylim(0.1, 600)
    ax.legend(fontsize=9, loc="upper right")
    ax.grid(alpha=0.4, which="both")

    ax = axes[0, 1]
    ax.set_xlabel(r"$\xi$ along coupon (mm)")
    ax.set_ylabel(r"$\delta$ at t = 24 h (µm)")
    ax.set_title("(b) Deposit thickness, first 25 mm (linear)")
    ax.set_xlim(0, 25)
    ax.legend(fontsize=9, loc="upper right")
    ax.grid(alpha=0.4)

    ax = axes[1, 0]
    ax.set_xlabel(r"$\xi$ along coupon (mm)")
    ax.set_ylabel(r"$\Omega_\mathrm{w}$")
    ax.set_title("(c) Wall supersaturation, first 25 mm")
    ax.set_xlim(0, 25)
    ax.set_yscale("log")
    ax.axhline(1.0, color="k", ls="--", lw=0.8, alpha=0.5)
    ax.legend(fontsize=9, loc="upper right")
    ax.grid(alpha=0.4, which="both")

    ax = axes[1, 1]
    ax.set_xlabel(r"$\xi$ along coupon (mm)")
    ax.set_ylabel(r"$c_\mathrm{Ca,w}$ (mol/m³)")
    ax.set_title("(d) Wall Ca concentration, first 25 mm")
    ax.set_xlim(0, 25)
    ax.legend(fontsize=9, loc="upper right")
    ax.grid(alpha=0.4)

    fig.suptitle(
        "V-10b mesh-extension test — does the leading-edge peak track the coarsening jump?\n"
        "Ca = 3.5 mol/m³, Re = 367, q'' = 52 kW/m², T = 70 °C, t = 24 h. "
        "Dotted verticals = coarsening jump on each curve.",
        fontsize=11,
    )
    fig.tight_layout()
    out_path = OUT / "v10b_ext_mesh_comparison.png"
    fig.savefig(out_path, dpi=140)
    print(f"\nwrote {out_path}")

    # ================================================================
    # Diagnostic summary
    # ================================================================
    print("\n--- Verdict ---")
    peaks = np.array([s["peak_um"] for s in summary])
    x_pks = np.array([s["x_pk_mm"] for s in summary])
    d077  = np.array([s["d_at_xi0_6"] for s in summary])
    d_pct_spread_peak = 100 * (peaks.max() - peaks.min()) / peaks.mean()
    d_pct_spread_077  = 100 * (d077.max()  - d077.min())  / d077.mean()
    print(f"  peak delta range: {peaks.min():.1f}–{peaks.max():.1f} µm  "
          f"({d_pct_spread_peak:.1f} % spread)")
    print(f"  x_peak range    : {x_pks.min():.2f}–{x_pks.max():.2f} mm")
    print(f"  delta(xi=0.6 mm): {d077.min():.1f}–{d077.max():.1f} µm  "
          f"({d_pct_spread_077:.1f} % spread)")
    if d_pct_spread_peak < 5 and d_pct_spread_077 < 5:
        print("  -> curves collapse in first mm -> peak is REAL PHYSICS")
    elif d_pct_spread_peak > 20:
        print("  -> peaks diverge substantially -> NUMERICAL ARTEFACT")
    else:
        print("  -> intermediate: partial mesh dependence, likely both "
              "physical and numerical contributions")


if __name__ == "__main__":
    main()
