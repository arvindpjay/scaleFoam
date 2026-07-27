#!/usr/bin/env python3
"""
V-10b idempotent plot generator.  Runs on whatever matrix cases have
finished so far; skips missing / empty cases silently and annotates
panels accordingly.

Outputs (in this directory):
  v10b_blind_matrix_3x3.png        — 3x3 δ(x) grid, T=70 °C  (Re × q″)
  v10b_klregen_matrix_3x3.png      — 3x3 δ(x) grid, q″=52   (Re × T)
  v10b_Twall_blind_3x3.png         — wall-temperature profile grid (Re × q″)
  v10b_Twall_klregen_3x3.png       — wall-temperature profile grid (Re × T)
  v10b_kl_scatter.png              — 1/k_app vs 1/k_m scatter (expect failure)
  v10b_arrhenius.png               — Ea recovery from T-sweep at each Re
  v10b_matrix_results.csv          — all cases in one table
  v10b_blind_predictions.csv       — subset for fab audit (T=70)
  v10b_arrhenius_recovery.csv      — Ea per Re
"""
from __future__ import annotations
import math, re
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
CASES = ROOT / "matrix"

# --- constants / conversions ------------------------------------------------
RHO_CaCO3   = 2710.0
COUPON_X0   = 0.0762        # m
COUPON_X1   = 0.1524
COUPON_W    = 1.0e-3        # wedge thickness in z
H_FLUID     = 5.08e-3
N_COUPON    = 80
IN_PER_M    = 1000.0 / 25.4
C2F         = lambda c: c * 9.0/5.0 + 32.0

# Matrix map
RES = [367, 735, 1100]
QS  = [39, 52, 65]           # kW/m^2
TCS = [50, 70, 90]           # °C
# For Re×T grid we fix q = 52 kW/m^2.

# --- helpers ---------------------------------------------------------------
def read_internal(path: Path) -> np.ndarray | None:
    if not path.exists(): return None
    txt = path.read_text()
    m = re.search(r'internalField\s+nonuniform\s+List<scalar>\s*\n\d+\s*\n\(', txt)
    if m is None:
        mu = re.search(r'internalField\s+uniform\s+([\deE\.\+\-]+)', txt)
        if mu: return np.full(10480, float(mu.group(1)))
        return None
    return np.fromstring(txt[m.end():txt.find(')', m.end())], sep=' ')

def read_patch_solid_T(path: Path, patch="solid_to_fluid") -> np.ndarray | None:
    if not path.exists(): return None
    txt = path.read_text()
    m = re.search(rf'{patch}\s*\{{([^}}]*)\}}', txt, re.DOTALL)
    if not m: return None
    block = m.group(1)
    mu = re.search(r'value\s+uniform\s+([\deE\.\+\-]+)', block)
    if mu: return np.full(N_COUPON, float(mu.group(1)))
    mn = re.search(r'value\s+nonuniform\s+List<scalar>\s*\n\d+\s*\n\(', block)
    if not mn: return None
    return np.fromstring(block[mn.end():block.find(')', mn.end())], sep=' ')

def latest_with(case: Path, field: str) -> int | None:
    """Largest time directory that has fluid/<field>."""
    if not case.exists(): return None
    ts = [int(p.name) for p in case.iterdir()
          if p.name.isdigit() and (p / "fluid" / field).exists()]
    return max(ts) if ts else None

def summarise(case: Path) -> dict | None:
    t = latest_with(case, "scaleThickness")
    if t is None: return None
    h_internal = read_internal(case / str(t) / "fluid" / "scaleThickness")
    if h_internal is None: return None
    h = h_internal[h_internal > 1e-14]
    if len(h) != N_COUPON:
        return {"time": t, "h": np.zeros(N_COUPON), "mass": 0.0, "partial": True}
    Tw_solid = read_patch_solid_T(case / str(t) / "solid" / "T", "solid_to_fluid")
    if Tw_solid is None or (Tw_solid == Tw_solid[0]).all():
        Tw = read_patch_solid_T(case / str(t) / "fluid" / "T", "fluid_to_solid")
        if Tw is None: Tw = np.full(N_COUPON, 343.0)
    else:
        Tw = Tw_solid
    # fluid internal T at wall-adjacent cells (80 non-zero-scale cells)
    Tf_internal = read_internal(case / str(t) / "fluid" / "T")
    Om_internal = read_internal(case / str(t) / "fluid" / "Omega")
    mask = h_internal > 1e-14
    Tf_wall = Tf_internal[mask] if Tf_internal is not None else None
    Om_wall = Om_internal[mask] if Om_internal is not None else None
    dx = (COUPON_X1 - COUPON_X0) / N_COUPON
    A_f = dx * COUPON_W
    mass = RHO_CaCO3 * h.sum() * A_f
    xi = COUPON_X0 + dx * (np.arange(N_COUPON) + 0.5)
    return dict(time=t, xi=xi, h=h, T_wall=Tw, T_fluid_wall=Tf_wall,
                Omega=Om_wall, mass=mass,
                x_peak=xi[np.argmax(h)], h_peak=h.max(), h_mean=h.mean(),
                T_wall_max=Tw.max(), T_wall_mean=Tw.mean())

def plot_3x3(rows, row_label, cols, col_label, tag_fmt, title, fname,
             ykey="h", yscale=1e6, ylabel="δ (μm)"):
    """Generic 3x3 δ(x) or Tw(x) grid over rows×cols."""
    xi_in = (np.linspace(0, 76.2, 80) + 76.2/80/2) / 25.4
    # Global y-max for shared axis
    data = {}
    ymax = 0
    for i, r in enumerate(rows):
        for j, c in enumerate(cols):
            tag = tag_fmt(r, c)
            s = summarise(CASES / tag)
            data[(i,j)] = (tag, s)
            if s is not None and ykey in s and s[ykey] is not None:
                yv = s[ykey]
                if ykey == "T_wall":
                    yv = C2F(yv - 273.15)      # convert to °F
                else:
                    yv = yv * yscale
                ymax = max(ymax, float(yv.max()))

    fig, axes = plt.subplots(3, 3, figsize=(13, 9), sharex=True, sharey=True)
    for i, r in enumerate(rows):
        for j, c in enumerate(cols):
            ax = axes[i, j]
            tag, s = data[(i, j)]
            if s is None:
                ax.set_title(f"{tag}\n(not started)", fontsize=9, color="gray")
                continue
            yv = s[ykey]
            if yv is None:
                ax.set_title(f"{tag}\n(no {ykey})", fontsize=9, color="gray")
                continue
            if ykey == "T_wall":
                yv = C2F(yv - 273.15)
            else:
                yv = yv * yscale
            ax.plot(xi_in, yv, "C2-", lw=1.5)
            if ykey == "h":
                ax.fill_between(xi_in, 0, yv, color="C2", alpha=0.15)
            done = "done" if s["time"] >= 86000 else f"{s['time']/3600:.1f}h"
            if ykey == "h":
                sub = f"peak {s['h_peak']*1e6:.0f}μm mean {s['h_mean']*1e6:.0f}μm ({s['h_peak']/max(s['h_mean'],1e-12):.2f}×)"
            else:
                Tmax_F = C2F(s['T_wall_max']-273.15); Tmean_F = C2F(s['T_wall_mean']-273.15)
                sub = f"max {Tmax_F:.0f}°F mean {Tmean_F:.0f}°F"
            ax.set_title(f"{row_label}={r}, {col_label}={c}  ({done})\n{sub}", fontsize=8.5)
            ax.grid(alpha=0.3)
    for ax in axes[-1, :]: ax.set_xlabel("ξ along coupon (in)")
    for ax in axes[:, 0]: ax.set_ylabel(ylabel)
    if ymax > 0: axes[0,0].set_ylim(0, ymax*1.05)
    fig.suptitle(title, fontsize=12)
    fig.tight_layout()
    fig.savefig(ROOT / fname, dpi=150)
    plt.close(fig)
    print(f"wrote {fname}")

# --- analyses --------------------------------------------------------------
def collect_all() -> dict:
    out = {}
    for path in CASES.iterdir():
        if not path.is_dir(): continue
        if "_brute" in path.name or "_accel" in path.name: continue
        s = summarise(path)
        if s is None: continue
        out[path.name] = s
    return out

def kl_scatter(data: dict):
    """At each T, plot 1/k_app vs 1/k_m across Re.  Expect negative slope or zero."""
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.5), sharey=True)
    import math
    def nu_T(Tc):   # kinematic viscosity water
        return {50:5.53e-7, 70:4.13e-7, 90:3.25e-7}.get(Tc, 4.13e-7)
    def D_T(Tc):    # Stokes-Einstein Ca diffusivity
        D25 = 7.9e-10
        mu = {50:5.47e-4, 70:4.04e-4, 90:3.14e-4}.get(Tc, 4.04e-4)
        return D25 * (Tc+273.15)/298.15 * (8.9e-4/mu)
    for i, Tc in enumerate(TCS):
        ax = axes[i]
        for Re in RES:
            tag = f"Re{Re}_q52_T{Tc}"
            s = data.get(tag)
            if s is None: continue
            # Mean mass flux on coupon surface (kg/m²/s over 24 h ~ coupon-avg rate)
            flux_kg_m2_s = s["mass"] / ((COUPON_X1-COUPON_X0)*COUPON_W*s["time"])
            flux_mol = flux_kg_m2_s / 0.1001   # mol CaCO3 per m^2 s
            if flux_mol <= 0: continue
            k_app = flux_mol / 3.5e-3  # dividing by inlet Ca=3.5 mol/m^3 for apparent k (s^-1 * m)
            # mid-coupon Lévêque
            nu = nu_T(Tc); D = D_T(Tc)
            U_bulk = Re*nu/(2*H_FLUID)
            xi_mid = (COUPON_X1-COUPON_X0)/2
            k_m = 0.978 * (U_bulk * D**2 / (H_FLUID * xi_mid))**(1/3)
            ax.scatter(1.0/k_m, 1.0/max(k_app, 1e-20), s=60, label=f"Re={Re}")
        ax.set_xlabel(r"$1/k_m$ (s/m)")
        ax.set_title(f"T = {Tc} °C")
        ax.grid(alpha=0.3)
        if i == 0:
            ax.set_ylabel(r"$1/k_\mathrm{app}$ (s/m)")
            ax.legend(fontsize=9)
    fig.suptitle("V-10b K-L regeneration — intentional failure (non-uniform deposit breaks assumption)", fontsize=11)
    fig.tight_layout()
    fig.savefig(ROOT / "v10b_kl_scatter.png", dpi=150)
    plt.close(fig)
    print("wrote v10b_kl_scatter.png")

def arrhenius_recovery(data: dict):
    rows = ["Re,Ea_kJ_mol,true_Ea_kJ_mol,error_pct,R2,n_pts\n"]
    fig, ax = plt.subplots(figsize=(8, 5))
    Rgas = 8.314
    colours = ["C0","C1","C2"]
    for k, Re in enumerate(RES):
        xs, ys, Tcs = [], [], []
        for Tc in TCS:
            tag = f"Re{Re}_q52_T{Tc}"
            s = data.get(tag)
            if s is None or s["mass"] <= 0: continue
            xs.append(1.0/(Tc+273.15))
            ys.append(math.log(s["mass"]))
            Tcs.append(Tc)
        if len(xs) < 2:
            rows.append(f"{Re},NaN,48.00,NaN,NaN,{len(xs)}\n")
            continue
        xs = np.asarray(xs); ys = np.asarray(ys)
        coef = np.polyfit(xs, ys, 1)
        Ea = -coef[0]*Rgas/1000.0
        yp = np.polyval(coef, xs)
        R2 = 1 - np.sum((ys-yp)**2)/max(np.sum((ys-ys.mean())**2), 1e-20)
        ax.plot(xs*1000, ys, "o-", ms=7, color=colours[k],
                label=f"Re={Re}: $E_a$={Ea:+.1f} kJ/mol ({'+' if (Ea-48)>=0 else ''}{(Ea-48)/48*100:.0f}%)")
        ax.plot(xs*1000, yp, "--", color=colours[k], lw=1, alpha=0.6)
        rows.append(f"{Re},{Ea:.2f},48.00,{(Ea-48)/48*100:+.2f},{R2:.3f},{len(xs)}\n")
    ax.set_xlabel(r"$1000/T_\mathrm{bulk}$  (K$^{-1}$)")
    ax.set_ylabel(r"ln(mass at 24 h)  [log kg]")
    ax.set_title("V-10b Arrhenius recovery — $E_a$ from T-sweep at each Re (true 48 kJ/mol)")
    ax.grid(alpha=0.3, which="both")
    ax.legend(fontsize=9)
    fig.tight_layout()
    fig.savefig(ROOT / "v10b_arrhenius.png", dpi=150)
    plt.close(fig)
    (ROOT / "v10b_arrhenius_recovery.csv").write_text("".join(rows))
    print("wrote v10b_arrhenius.png + v10b_arrhenius_recovery.csv")

def write_csvs(data: dict):
    # matrix_results
    hdr = "tag,time_s,mass_kg,peak_x_mm,peak_nm,mean_nm,T_wall_max_K,T_wall_mean_K\n"
    lines = []
    for tag, s in sorted(data.items()):
        lines.append(
            f"{tag},{s['time']},{s['mass']:.6e},"
            f"{(s['x_peak']-COUPON_X0)*1e3:.3f},{s['h_peak']*1e9:.3f},"
            f"{s['h_mean']*1e9:.3f},{s['T_wall_max']:.3f},{s['T_wall_mean']:.3f}\n"
        )
    (ROOT / "v10b_matrix_results.csv").write_text(hdr + "".join(lines))

    # blind_predictions (T=70 subset)
    bh = "case,Re,q_W_m2,T_C,time_s,coupon_mass_kg,peak_x_mm,peak_nm,T_wall_max_K\n"
    bl = []
    for Re in RES:
        for q in QS:
            tag = f"Re{Re}_q{q}_T70"
            s = data.get(tag)
            if s is None: continue
            bl.append(f"{tag},{Re},{q*1000},70,{s['time']},{s['mass']:.6e},"
                      f"{(s['x_peak']-COUPON_X0)*1e3:.3f},{s['h_peak']*1e9:.3f},{s['T_wall_max']:.3f}\n")
    (ROOT / "v10b_blind_predictions.csv").write_text(bh + "".join(bl))
    print("wrote v10b_matrix_results.csv + v10b_blind_predictions.csv")

# --- main ------------------------------------------------------------------
def main():
    data = collect_all()
    print(f"Found {len(data)} cases with data.")

    # Grids
    plot_3x3(RES, "Re", QS, "q″",
             lambda r,c: f"Re{r}_q{c}_T70",
             "V-10b blind prediction — δ(x) at $T_\\mathrm{bulk}$=70 °C",
             "v10b_blind_matrix_3x3.png", ykey="h", ylabel="δ (μm)")

    plot_3x3(RES, "Re", TCS, "T",
             lambda r,c: f"Re{r}_q52_T{c}",
             "V-10b K-L regeneration — δ(x) at q″=52 kW/m²",
             "v10b_klregen_matrix_3x3.png", ykey="h", ylabel="δ (μm)")

    plot_3x3(RES, "Re", QS, "q″",
             lambda r,c: f"Re{r}_q{c}_T70",
             "V-10b wall-temperature profiles — $T_\\mathrm{bulk}$=70 °C",
             "v10b_Twall_blind_3x3.png", ykey="T_wall", ylabel=r"$T_\mathrm{wall}$ (°F)")

    plot_3x3(RES, "Re", TCS, "T",
             lambda r,c: f"Re{r}_q52_T{c}",
             "V-10b wall-temperature profiles — K-L regen (q″=52 kW/m²)",
             "v10b_Twall_klregen_3x3.png", ykey="T_wall", ylabel=r"$T_\mathrm{wall}$ (°F)")

    kl_scatter(data)
    arrhenius_recovery(data)
    write_csvs(data)

if __name__ == "__main__":
    main()
