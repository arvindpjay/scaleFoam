#!/usr/bin/env python3
"""
Full-channel thermal and velocity boundary layer visualisation.
Produces one stacked figure: U and T fields over the entry + coupon + exit
sections, with the coupon and wall temperature contour overlaid.
"""
import os, re, sys, subprocess
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize

CASE = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("matrix/Re367_q52_T70")
COUPON_X0 = 0.0762
COUPON_X1 = 0.1524

def read_scalar(path: Path) -> np.ndarray:
    txt = path.read_text()
    m = re.search(r'internalField\s+nonuniform\s+List<scalar>\s*\n\d+\s*\n\(', txt)
    if m is None:
        mu = re.search(r'internalField\s+uniform\s+([\deE\.\+\-]+)', txt)
        if mu: return np.full(1, float(mu.group(1)))
        raise RuntimeError(f"cannot parse {path}")
    return np.fromstring(txt[m.end():txt.find(')', m.end())], sep=' ')

def read_vector(path: Path) -> np.ndarray:
    txt = path.read_text()
    m = re.search(r'internalField\s+nonuniform\s+List<vector>\s*\n\d+\s*\n\(', txt)
    if m is None:
        raise RuntimeError(f"cannot parse {path}")
    # each cell has three scalars in "(x y z)" — parse all floats
    payload = txt[m.end():txt.find('\n)', m.end())]
    nums = np.fromstring(payload.replace('(', ' ').replace(')', ' '), sep=' ')
    return nums.reshape(-1, 3)

def latest(case):
    return max(int(p.name) for p in case.iterdir() if p.name.isdigit() and (case/p.name/'fluid/T').exists())

def main():
    t = latest(CASE)
    fluid = CASE / str(t) / "fluid"
    print(f"case = {CASE}, t = {t}")

    # --- ensure cell centres are available -----------------------------------
    if not (fluid / "Cx").exists():
        env = os.environ.copy()
        subprocess.run([
            "bash","-c",
            f"source /usr/lib/openfoam/openfoam2312/etc/bashrc && "
            f"cd {CASE} && postProcess -func writeCellCentres -region fluid -time {t} > /dev/null 2>&1"
        ], env=env)

    Cx = read_scalar(fluid / "Cx")
    Cy = read_scalar(fluid / "Cy")
    T  = read_scalar(fluid / "T")
    U  = read_vector(fluid / "U")
    Ux = U[:, 0]

    print(f"fluid cells: {len(Cx)},  T range {T.min():.1f}..{T.max():.1f} K, |Ux| max {np.abs(Ux).max():.4f}")

    # ---- plot using tricontourf (robust to cell ordering) -------------------
    from matplotlib.tri import Triangulation
    MM_TO_IN = 1.0 / 25.4
    x_in = Cx * 1000 * MM_TO_IN
    y_in = Cy * 1000 * MM_TO_IN
    tri = Triangulation(x_in, y_in)

    # Coupon limits in inches
    COUPON_X0_IN = COUPON_X0 * 1000 * MM_TO_IN   # 3.0"
    COUPON_X1_IN = COUPON_X1 * 1000 * MM_TO_IN   # 6.0"
    H_IN         = 0.200                         # channel gap in inches
    HALF_IN      = 0.100

    aspect_stretch = 8.0    # 8:1 y-exaggeration for visibility

    fig, axes = plt.subplots(2, 1, figsize=(12.5, 6.0), sharex=True)

    # (a) Velocity field — bottom half only
    ax = axes[0]
    Ui = Ux.max()
    levels_u = np.linspace(0, Ui, 40)
    tcf = ax.tricontourf(tri, Ux, levels=levels_u, cmap="viridis")
    CS = ax.tricontour(tri, Ux,
                       levels=[0.1*Ui, 0.25*Ui, 0.5*Ui, 0.75*Ui, 0.95*Ui],
                       colors="white", linewidths=0.7, alpha=0.75)
    ax.clabel(CS, inline=True, fontsize=7, fmt=lambda v: f"{v/Ui*100:.0f}%")
    ax.axvline(COUPON_X0_IN, color="red", lw=0.9, ls="--", alpha=0.7)
    ax.axvline(COUPON_X1_IN, color="red", lw=0.9, ls="--", alpha=0.7)
    ax.text((COUPON_X0_IN+COUPON_X1_IN)/2, 0.01, "COUPON", color="red",
            ha="center", va="bottom", fontsize=9, alpha=0.85)
    cb = fig.colorbar(tcf, ax=ax, pad=0.01)
    cb.set_label(r"$u_x$  (m/s)")
    ax.set_ylabel("y (in)")
    ax.set_aspect(aspect_stretch)
    ax.set_ylim(0, HALF_IN)
    ax.set_title("(top) Velocity field $u_x(x, y)$ — bottom half shown (top half is mirror image)")

    # (b) Temperature field — full channel height
    ax = axes[1]
    TF = (T - 273.15) * 9.0/5.0 + 32.0
    levels_T = np.linspace(TF.min(), TF.max(), 50)
    tcf2 = ax.tricontourf(tri, TF, levels=levels_T, cmap="inferno")
    CS2 = ax.tricontour(tri, TF, levels=[160, 200, 300, 400, 500],
                        colors="white", linewidths=0.7, alpha=0.8)
    ax.clabel(CS2, inline=True, fontsize=7, fmt=lambda v: f"{v:.0f}°F")
    ax.axvline(COUPON_X0_IN, color="cyan", lw=0.9, ls="--", alpha=0.8)
    ax.axvline(COUPON_X1_IN, color="cyan", lw=0.9, ls="--", alpha=0.8)
    ax.text((COUPON_X0_IN+COUPON_X1_IN)/2, 0.01, "COUPON", color="cyan",
            ha="center", va="bottom", fontsize=9, alpha=0.85)
    cb2 = fig.colorbar(tcf2, ax=ax, pad=0.01)
    cb2.set_label(r"T (°F)")
    ax.set_xlabel("x  (in)")
    ax.set_ylabel("y (in)")
    ax.set_aspect(aspect_stretch)
    ax.set_ylim(0, H_IN)
    ax.set_title("(bottom) Temperature field $T(x, y)$  (thermal BL grows only from the coupon leading edge)")

    fig.suptitle(f"V-10b boundary layers: {CASE.name}  (full channel, t = {t/3600:.0f} h)",
                 fontsize=12)
    fig.tight_layout()
    out = Path(f"v10b_bl_{CASE.name}.png")
    fig.savefig(out, dpi=150)
    print(f"Wrote {out}")

if __name__ == "__main__":
    main()
