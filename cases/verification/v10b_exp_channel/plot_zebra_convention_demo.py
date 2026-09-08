#!/usr/bin/env python3
"""ADR-050 demo plot — single-case illustration of the envelope + sigma_zebra
reporting convention on the ADR-049 smoke case (matched-grading, t=86400 s).

Purpose: produce a didactic figure for Chapter 5 and for internal closure of
the smoothing exploration.  Shows on one axis:

    - raw delta(x) at the wall row (thin grey)
    - Paz 2013 5-cell neighbour moving-average envelope (bold coloured)
    - +/- sigma_zebra(xi) translucent band

Data source: Re367_q52_T70_adr049_smoke at t=86400 s.  Same wall-row extraction
as compare_adr049_smoke.py.

Output: the research repository
"""
from __future__ import annotations
import sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).parent))
from compare_adr049_smoke import (                           # noqa: E402
    wall_row_fluid, _smooth, _running_sigma_zebra,
    COUPON_X0, COUPON_X1, SMOKE, ARCHIVE,
)

OUT = Path(__file__).parent / "presentations" / "2026-04-17"

# CLI: "smoke" (default) or "archive"
LABEL = sys.argv[1] if len(sys.argv) > 1 else "smoke"
CASE_MAP = {
    "smoke":   {
        "case": SMOKE,
        "primary_n": 3,
        "secondary_desc": "n=8 (109.5 mm) + n=10 (110.5 mm) harmonic nodes",
        "interference_x_mm": 110.0,
        "grading_desc": "ADR-049 matched",
        "color": "tab:blue",
    },
    "archive": {
        "case": ARCHIVE,
        "primary_n": 4,
        "secondary_desc": "n=8 + n=12 harmonic content",
        "interference_x_mm": None,
        "grading_desc": "pre-ADR-049 stepped",
        "color": "tab:red",
    },
}
CASE = CASE_MAP[LABEL]["case"]
PRIMARY_N = CASE_MAP[LABEL]["primary_n"]
SECONDARY_DESC = CASE_MAP[LABEL]["secondary_desc"]
INTERFERENCE_X_MM = CASE_MAP[LABEL]["interference_x_mm"]
GRADING_DESC = CASE_MAP[LABEL]["grading_desc"]
LINE_COLOR = CASE_MAP[LABEL]["color"]
OUT_PNG = OUT / f"adr050_zebra_convention_demo_{LABEL}.png"

WINDOW = 5            # 2N+1 with N=2
TARGET_T = 86400


def _pick_t(case: Path, target: int = TARGET_T) -> int:
    ts = sorted(int(p.name) for p in case.iterdir()
                if p.name.isdigit() and (case / p.name / "fluid").exists())
    return min(ts, key=lambda t: abs(t - target))


def main() -> None:
    if not CASE.exists():
        sys.exit(f"ERROR: {CASE} not found")
    t = _pick_t(CASE)
    print(f"{LABEL} case t = {t} s")

    row = wall_row_fluid(CASE, t)
    x_mm = row["x"] * 1e3
    d_um = row["scaleThickness"] * 1e6

    # Restrict to the coupon (reactive zone)
    m = (row["x"] >= COUPON_X0) & (row["x"] <= COUPON_X1)
    x_mm = x_mm[m]
    d_um = d_um[m]
    # Sort by x
    order = np.argsort(x_mm)
    x_mm = x_mm[order]
    d_um = d_um[order]

    env = _smooth(d_um, WINDOW)
    sig = _running_sigma_zebra(d_um, WINDOW)

    # ---- figure --------------------------------------------------------
    fig, ax = plt.subplots(figsize=(9, 4.5), dpi=120)

    ax.plot(x_mm, d_um, color="0.65", lw=0.8, label="raw $\\delta$ (per cell)")
    ax.fill_between(x_mm, env - sig, env + sig,
                    color=LINE_COLOR, alpha=0.18,
                    label=r"envelope $\pm\,\sigma_{\mathrm{zebra}}(\xi)$")
    ax.plot(x_mm, env, color=LINE_COLOR, lw=2.0,
            label=f"Paz 2013 5-cell envelope (N={WINDOW // 2})")

    # Annotations
    d_bar = float(np.mean(env))
    sig_mean = float(np.mean(sig))
    rel = sig_mean / d_bar * 100.0 if d_bar > 0 else 0.0
    ax.text(0.02, 0.96,
            (f"Re$=367$, $q''=52$ kW/m$^2$, $T_b=70$°C, $t=86400$ s\n"
             f"mean envelope $\\bar\\delta = {d_bar:.2f}$ µm\n"
             f"mean $\\sigma_{{\\mathrm{{zebra}}}} = {sig_mean:.3f}$ µm  "
             f"({rel:.1f}% of $\\bar\\delta$)"),
            transform=ax.transAxes, va="top", ha="left",
            fontsize=9, family="sans-serif",
            bbox=dict(facecolor="white", edgecolor="0.7", alpha=0.9))

    ax.set_xlabel("$x$ (mm)  —  coupon leading to trailing edge")
    ax.set_ylabel(r"deposit $\delta$ at wall cell (µm)")
    ax.set_title(
        f"ADR-050 reporting convention (B+C): envelope $\\pm\\,\\sigma_{{\\mathrm{{zebra}}}}$ band\n"
        f"on {GRADING_DESC} case (Paz 2013 5-cell smoother)",
        fontsize=10,
    )
    ax.legend(loc="lower right", fontsize=9, framealpha=0.9)
    ax.grid(True, alpha=0.3)

    ax.set_xlim(COUPON_X0 * 1e3, COUPON_X1 * 1e3)

    # Overlay primary-mode half-wavelength node lines.  Nodes are where
    # the standing wave crosses its mean; they are the positions that
    # land on visible troughs/peaks (alternating).  Half-wavelength
    # spacing gives 2n+1 lines across the coupon including both endpoints.
    L_coupon_mm = (COUPON_X1 - COUPON_X0) * 1e3
    x_LE_mm = COUPON_X0 * 1e3
    lam_half = (L_coupon_mm / PRIMARY_N) / 2
    for k in range(2 * PRIMARY_N + 1):
        ax.axvline(x_LE_mm + k * lam_half, color="tab:orange",
                   lw=0.9, ls="--", alpha=0.55)
    from matplotlib.lines import Line2D
    handles, labels = ax.get_legend_handles_labels()
    handles.append(Line2D([0], [0], color="tab:orange", lw=0.9, ls="--"))
    labels.append(
        fr"$n={PRIMARY_N}$ mode nodes ($\lambda/2={lam_half:.2f}$ mm)"
    )
    # Optional: annotate a specific interference feature (e.g. 110 mm
    # in smoke, where n=8 and n=10 secondary mode nodes coincide)
    if INTERFERENCE_X_MM is not None:
        y_text = float(env.max()) * 0.98
        ax.axvline(INTERFERENCE_X_MM, color="tab:red",
                   lw=1.2, ls="-.", alpha=0.85)
        ax.annotate(
            f"{INTERFERENCE_X_MM:.0f} mm: {SECONDARY_DESC}",
            xy=(INTERFERENCE_X_MM, y_text),
            xytext=(INTERFERENCE_X_MM + 8, y_text + 10),
            fontsize=8, color="tab:red",
            arrowprops=dict(arrowstyle="->", color="tab:red", alpha=0.8),
            bbox=dict(facecolor="white", edgecolor="tab:red", alpha=0.9),
        )
        handles.append(Line2D([0], [0], color="tab:red", lw=1.2, ls="-."))
        labels.append(f"harmonic interference at {INTERFERENCE_X_MM:.0f} mm")
    ax.legend(handles, labels, loc="lower right", fontsize=8, framealpha=0.9)

    fig.tight_layout()
    OUT.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT_PNG, dpi=120)
    print(f"Wrote {OUT_PNG}")


if __name__ == "__main__":
    main()
