#!/usr/bin/env python3
"""Time-lapse GIF of V-10b fine_full (limitedLinear 1, uniform 0.2 mm)
full-channel 4-panel plot from 1 h through 24 h."""
import re
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter

ROOT = Path("/home/andam/scaleFoam/cases/verification/v10b_exp_channel/matrix/"
            "Re367_q52_T70_adr046_fine_full")
OUT = Path(__file__).parent / "presentations" / "2026-04-17"

COUPON_X0 = 0.0762
COUPON_X1 = 0.1524


def read_internal(path):
    if not path.exists(): return None
    txt = path.read_text()
    m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s*\n\d+\s*\n\(", txt)
    if m is None:
        mu = re.search(r"internalField\s+uniform\s+([\deE\.\+\-]+)", txt)
        return None
    start = m.end(); end = txt.find(")", start)
    return np.fromstring(txt[start:end], sep=" ")


def wall_row(t):
    f = ROOT / str(t) / "fluid"
    f0 = ROOT / "0" / "fluid"
    Cx = read_internal(f0/"Cx"); Cy = read_internal(f0/"Cy")
    Ca = read_internal(f/"C_Ca")
    sc = read_internal(f/"scaleThickness")
    if sc is None: sc = np.zeros_like(Cx)
    Om = read_internal(f/"Omega")
    if Om is None: Om = np.zeros_like(Cx)
    Tf = read_internal(f/"T")
    xu = np.unique(np.round(Cx, 7))
    idx = []
    for xi in xu:
        col = np.where(np.isclose(Cx, xi, atol=1e-7))[0]
        idx.append(col[np.argmin(Cy[col])])
    idx = np.array(idx); idx = idx[np.argsort(Cx[idx])]
    return {"x": Cx[idx], "Ca": Ca[idx], "scale": sc[idx],
            "Omega": Om[idx], "T": Tf[idx]}


def shade(ax, with_label=False):
    x1 = COUPON_X0*1000; x2 = COUPON_X1*1000
    ax.axvspan(0, x1, color="tab:blue", alpha=0.05)
    ax.axvspan(x1, x2, color="tab:red",  alpha=0.08)
    ax.axvspan(x2, 216, color="tab:gray", alpha=0.04)
    ax.axvline(x1, color="tab:red", lw=0.8, alpha=0.6)
    ax.axvline(x2, color="tab:red", lw=0.8, alpha=0.6)
    if with_label:
        y0, y1 = ax.get_ylim()
        yt = y1 - 0.08*(y1-y0)
        ax.text((0+x1)/2,  yt, "Entry\n(adiabatic)", ha="center", va="top",
                fontsize=7, color="0.35")
        ax.text((x1+x2)/2, yt, "Heated coupon",      ha="center", va="top",
                fontsize=7, color="0.35")
        ax.text((x2+216)/2, yt, "Exit",              ha="center", va="top",
                fontsize=7, color="0.35")


def main():
    times = sorted(int(p.name) for p in ROOT.iterdir()
                   if p.name.isdigit() and (ROOT/p.name/"fluid").exists()
                   and int(p.name) % 3600 == 0 and int(p.name) > 0)
    print(f"frames: {len(times)} ({times[0]}–{times[-1]} s)")

    # Find plot ranges from final frame
    r_end = wall_row(times[-1])
    d_max = r_end["scale"].max() * 1e6 * 1.05
    T_max = (r_end["T"].max() - 273.15) * 1.05
    Ca_max = r_end["Ca"].max() * 1.05
    Om_max = max(r_end["Omega"].max(), 10) * 2

    fig, axes = plt.subplots(2, 2, figsize=(11, 7.5))
    for ax in axes.flat: ax.set_xlim(0, 216); ax.grid(alpha=0.3)
    axes[0,0].set_ylim(0, d_max); axes[0,0].set_ylabel(r"$\delta$ (µm)")
    axes[0,0].set_title("(a) Deposit thickness")
    axes[0,1].set_ylim(65, T_max); axes[0,1].set_ylabel(r"$T_\mathrm{wall}$ (°C)")
    axes[0,1].set_title("(b) Wall temperature")
    axes[1,0].set_ylim(0, Ca_max); axes[1,0].set_ylabel(r"$c_\mathrm{Ca,w}$ (mol/m³)")
    axes[1,0].set_title(r"(c) Wall Ca$^{2+}$ concentration")
    axes[1,0].set_xlabel("x along channel (mm)")
    axes[1,1].set_yscale("log"); axes[1,1].set_ylim(1e-3, Om_max)
    axes[1,1].set_ylabel(r"$\Omega_\mathrm{w}$"); axes[1,1].set_title("(d) Wall supersaturation")
    axes[1,1].set_xlabel("x along channel (mm)")
    axes[1,1].axhline(1.0, color="r", ls="--", lw=0.8, alpha=0.6)
    for ax in axes.flat: shade(ax)

    l_d, = axes[0,0].plot([], [], "C2-", lw=1.4)
    l_T, = axes[0,1].plot([], [], "C0-", lw=1.4)
    l_Ca,= axes[1,0].plot([], [], "C2-", lw=1.4)
    l_Om,= axes[1,1].plot([], [], "k-",  lw=1.4)
    suptitle = fig.suptitle("", fontsize=10)
    peak_txt = axes[0,0].text(0.98, 0.95, "", transform=axes[0,0].transAxes,
                              ha="right", va="top", fontsize=9,
                              bbox=dict(facecolor="white", alpha=0.8, edgecolor="0.7"))

    def update(t):
        r = wall_row(t)
        xm = r["x"]*1000
        l_d.set_data(xm, r["scale"]*1e6)
        l_T.set_data(xm, r["T"]-273.15)
        l_Ca.set_data(xm, r["Ca"])
        l_Om.set_data(xm, np.maximum(r["Omega"], 1e-3))
        ipk = int(np.argmax(r["scale"]))
        xi_pk = (r["x"][ipk] - COUPON_X0)*1000
        d_pk = r["scale"][ipk]*1e6
        suptitle.set_text(
            f"V-10b Laminar fine_full — Re = 367, Ca = 3.5, q'' = 52 kW/m², "
            f"uniform Δx = 0.2 mm, limitedLinear 1   |   t = {t/3600:.0f} h")
        peak_txt.set_text(
            f"peak δ = {d_pk:.0f} µm\nat ξ = {xi_pk:.1f} mm\n"
            f"({xi_pk/76.2*100:.0f}% of coupon)")
        return l_d, l_T, l_Ca, l_Om, suptitle, peak_txt

    fps = 3
    ani = FuncAnimation(fig, update, frames=times, interval=1000/fps, blit=False)
    out = OUT / "v10b_laminar_fineFull_evolution.gif"
    ani.save(out, writer=PillowWriter(fps=fps))
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
