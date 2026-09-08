#!/usr/bin/env python3
"""Test whether δ(ξ,t) on V-10b fine_full is self-similar.

Plots (a) δ(ξ) at selected t, (b) normalized δ/δ_peak(t) overlaid,
(c) peak-location vs t, (d) T_wall at peak vs t.
"""
import re
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path("/home/andam/scaleFoam/cases/verification/v10b_exp_channel/matrix/"
            "Re367_q52_T70_adr046_fine_full")
OUT = Path(__file__).parent / "presentations" / "2026-04-17"
COUPON_X0 = 0.0762


def read_internal(p):
    if not p.exists(): return None
    t = p.read_text()
    m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s*\n\d+\s*\n\(", t)
    if m is None: return None
    return np.fromstring(t[m.end():t.find(")", m.end())], sep=" ")


def wall_row(t):
    f0 = ROOT/"0"/"fluid"; f = ROOT/str(t)/"fluid"
    Cx = read_internal(f0/"Cx"); Cy = read_internal(f0/"Cy")
    d  = read_internal(f/"scaleThickness")
    T  = read_internal(f/"T")
    xu = np.unique(np.round(Cx, 7))
    idx = [np.where(np.isclose(Cx, xi, atol=1e-7))[0][
           np.argmin(Cy[np.where(np.isclose(Cx, xi, atol=1e-7))[0]])] for xi in xu]
    idx = np.array(idx); idx = idx[np.argsort(Cx[idx])]
    return Cx[idx], d[idx], T[idx]


def main():
    times = [3600, 7200, 14400, 28800, 43200, 64800, 86400]
    fig, axes = plt.subplots(2, 2, figsize=(13, 8))
    cmap = plt.get_cmap("viridis")

    # (a) raw δ(ξ) at each t
    ax = axes[0,0]
    d_peaks = []; xi_peaks = []; T_peaks = []; t_h_list = []
    for i, t in enumerate(times):
        x, d, T = wall_row(t)
        xi = (x - COUPON_X0)*1000
        m = (xi>=0) & (xi<=76.2)
        ax.plot(xi[m], d[m]*1e6, color=cmap(i/len(times)),
                lw=1.4, label=f"{t/3600:.0f} h")
        ipk = int(np.argmax(d[m]*1e6))
        d_peaks.append(d[m][ipk]*1e6)
        xi_peaks.append(xi[m][ipk])
        T_peaks.append(T[m][ipk]-273.15)
        t_h_list.append(t/3600)
    ax.set_xlabel("ξ (mm)"); ax.set_ylabel("δ (µm)")
    ax.set_title("(a) δ(ξ) vs time"); ax.legend(ncol=2, fontsize=8); ax.grid(alpha=0.3)

    # (b) normalized δ/δ_peak(t)
    ax = axes[0,1]
    for i, t in enumerate(times):
        x, d, T = wall_row(t)
        xi = (x - COUPON_X0)*1000
        m = (xi>=0) & (xi<=76.2)
        dd = d[m]*1e6
        ax.plot(xi[m], dd/dd.max(), color=cmap(i/len(times)),
                lw=1.4, label=f"{t/3600:.0f} h")
    ax.set_xlabel("ξ (mm)"); ax.set_ylabel(r"$\delta / \delta_\mathrm{peak}(t)$")
    ax.set_title("(b) Normalized profile — collapse test")
    ax.legend(ncol=2, fontsize=8); ax.grid(alpha=0.3); ax.set_ylim(0, 1.08)

    # (c) peak location vs t
    ax = axes[1,0]
    ax.plot(t_h_list, xi_peaks, "C2-o", lw=1.4)
    ax.set_xlabel("t (h)"); ax.set_ylabel(r"$\xi_\mathrm{peak}$ (mm)")
    ax.set_title("(c) Peak location vs time")
    ax.set_ylim(15, 35); ax.grid(alpha=0.3)

    # (d) log-log growth of δ_peak and rate factor
    ax = axes[1,1]
    ax.loglog(t_h_list, d_peaks, "C2-o", lw=1.4, label=r"$\delta_\mathrm{peak}(t)$ (µm)")
    # If δ_peak ~ t^1, growth rate is constant (no T feedback).
    # If δ_peak ~ t^α with α>1, T feedback accelerates.
    t_arr = np.array(t_h_list); d_arr = np.array(d_peaks)
    log_t = np.log(t_arr); log_d = np.log(d_arr)
    slope = np.polyfit(log_t, log_d, 1)[0]
    ax.set_title(f"(d) Peak growth  δ~t^{slope:.2f}")
    ax.set_xlabel("t (h)"); ax.set_ylabel("δ_peak (µm)")
    ax.legend(); ax.grid(alpha=0.3, which="both")

    # Add T_peak annotation
    ax2 = ax.twinx()
    ax2.plot(t_h_list, T_peaks, "C3-s", lw=1.2, ms=5, alpha=0.7)
    ax2.set_ylabel(r"$T_\mathrm{wall}$ at peak (°C)", color="C3")
    ax2.tick_params(axis='y', labelcolor="C3")

    fig.suptitle("V-10b fine_full self-similarity test — is δ(ξ,t) a scaled invariant?",
                 fontsize=11)
    fig.tight_layout()
    out = OUT / "v10b_selfsim_test.png"
    fig.savefig(out, dpi=140, bbox_inches="tight")
    print(f"wrote {out}")
    print(f"\npeak locations (mm): {[f'{x:.2f}' for x in xi_peaks]}")
    print(f"peak growth exponent δ~t^{slope:.3f}")
    print(f"T at peak (°C):      {[f'{T:.0f}' for T in T_peaks]}")


if __name__ == "__main__":
    main()
