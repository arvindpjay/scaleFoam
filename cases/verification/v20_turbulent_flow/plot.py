#!/usr/bin/env python3
"""
V-20: turbulent flow and heat transfer on the anchor mesh -- post-processing.

Reads the final time step of each sub-case (re6000/, re12000/), reconstructs
the fluid mesh grid from the writeCellCentres/writeCellVolumes output, and
compares:
  1. the fully developed Fanning friction factor against Petukhov/Blasius
  2. the local Nusselt number against Gnielinski with a developing-flow
     correction (fully developed Gnielinski and Dittus-Boelter reported too)
  3. u+ vs y+ against the log law, at a station near the outlet
  4. T+ vs y+ against Kader's thermal law of the wall, at the same station

Writes v20_turbulent_flow.png/.pdf (4 panels) and results.txt (all numbers
and the PASS/FAIL table). See README.md for the declared bands.

Usage: python3 plot.py   (run from cases/verification/v20_turbulent_flow/)
"""
import os
import sys
import glob
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from post_common import (
    read_scalar_field, read_vector_field, read_patch_scalar, build_grid,
    petukhov_fD, blasius_fD, gnielinski_Nu_fd, gnielinski_Nu_x,
    dittus_boelter, log_law, kader_Tplus,
)

HERE = os.path.dirname(os.path.abspath(__file__))

# --- Fixed fluid/solid properties, identical to the anchor -----------------
RHO = 996.0        # kg/m3
MU = 8.0e-4        # Pa s
CP = 4182.0        # J/(kg K)
PR = 5.43
KF = MU * CP / PR  # W/(m K)
NU = MU / RHO      # m2/s
DH = 0.038         # m, 2H parallel-plate hydraulic diameter
H = 0.019          # m, channel height
DZ = 0.001         # m, front-back depth
QFLUX = 49000.0    # W/m2
NX, NY = 100, 80

CASES = {
    "re6000":  dict(U_in=0.127, Re=RHO * 0.127 * DH / MU, color="#2563EB"),
    "re12000": dict(U_in=0.254, Re=RHO * 0.254 * DH / MU, color="#DC2626"),
}


def latest_time_dir(case_dir):
    times = []
    for d in os.listdir(case_dir):
        try:
            t = float(d)
            if os.path.isdir(os.path.join(case_dir, d, "fluid")):
                times.append(t)
        except ValueError:
            continue
    return max(times)


def process_case(name, cfg):
    case_dir = os.path.join(HERE, name)
    t_final = latest_time_dir(case_dir)
    fdir = os.path.join(case_dir, f"{t_final:g}", "fluid")
    print(f"[{name}] final time = {t_final:g}, reading {fdir}")

    Cx = read_scalar_field(os.path.join(case_dir, "0", "fluid", "Cx"))
    Cy = read_scalar_field(os.path.join(case_dir, "0", "fluid", "Cy"))
    V = read_scalar_field(os.path.join(case_dir, "0", "fluid", "V"))
    x_u, y_u, grid = build_grid(Cx, Cy, NX, NY)

    U = read_vector_field(os.path.join(fdir, "U"))
    T = read_scalar_field(os.path.join(fdir, "T"))
    Ux_g = U[:, 0][grid]     # (NY, NX)
    T_g = T[grid]

    dx = np.mean(np.diff(x_u))
    dy_row = V[grid[:, 0]] / (dx * DZ)   # (NY,), uniform in x by construction

    # bulk (area-mean) velocity per column -- mass-conservation check
    U_bulk = (Ux_g * dy_row[:, None]).sum(axis=0) / dy_row.sum()

    # wall shear from the wall-adjacent cell (first row, y_u[0] above wall)
    y1 = y_u[0]
    tau_w = MU * Ux_g[0, :] / y1                      # Pa, per x-station
    Cf_sim = tau_w / (0.5 * RHO * U_bulk ** 2)

    # wall temperature (coupled interface, boundary field) and bulk temperature
    T_wall = read_patch_scalar(os.path.join(fdir, "T"), "fluid_to_solid")
    if np.isscalar(T_wall):
        T_wall = np.full(NX, T_wall)
    num = (Ux_g * T_g * dy_row[:, None]).sum(axis=0)
    den = (Ux_g * dy_row[:, None]).sum(axis=0)
    T_bulk = num / den

    dT = T_wall - T_bulk
    Nu_sim = QFLUX * DH / (KF * dT)

    # convergence history: plate-average wall temperature vs time
    hist_files = sorted(glob.glob(os.path.join(case_dir, "postProcessing",
                                                "fluid", "wallTAvg", "*",
                                                "surfaceFieldValue*.dat")))
    hist = []
    for hf in hist_files:
        with open(hf) as fh:
            for line in fh:
                if line.startswith("#") or not line.strip():
                    continue
                parts = line.split()
                hist.append((float(parts[0]), float(parts[-1])))
    hist = np.array(sorted(hist))

    return dict(
        x=x_u, y=y_u, grid=grid, Ux_g=Ux_g, T_g=T_g, dy_row=dy_row,
        U_bulk=U_bulk, tau_w=tau_w, Cf_sim=Cf_sim,
        T_wall=T_wall, T_bulk=T_bulk, Nu_sim=Nu_sim, hist=hist,
        t_final=t_final,
    )


def station_profile(res, i_star):
    """u+ vs y+ and T+ vs y+ at column i_star, near-wall half of the channel."""
    y = res["y"]
    mask = y < (H / 2.0)
    u_tau = np.sqrt(res["tau_w"][i_star] / RHO)
    yplus = y[mask] * u_tau / NU
    uplus = res["Ux_g"][mask, i_star] / u_tau
    Tw = res["T_wall"][i_star]
    Tplus = (Tw - res["T_g"][mask, i_star]) * RHO * CP * u_tau / QFLUX
    return yplus, uplus, Tplus, u_tau, Tw


def main():
    results = {}
    for name, cfg in CASES.items():
        results[name] = process_case(name, cfg)
        results[name].update(cfg)

    lines = []
    lines.append("V-20: turbulent flow and heat transfer verification -- results")
    lines.append("=" * 70)
    lines.append(f"Fluid properties: rho={RHO} kg/m3, mu={MU} Pa s, cp={CP} J/(kg K), "
                 f"Pr={PR:.3f}, k_f={KF:.4f} W/(m K), Dh={DH} m")
    lines.append("")

    band_rows = []

    for name, cfg in CASES.items():
        r = results[name]
        Re = cfg["Re"]
        lines.append(f"--- {name}: Re = {Re:.1f}, U_in = {cfg['U_in']} m/s, "
                     f"final time = {r['t_final']:g} s ---")
        lines.append(f"  Mass-conservation check: U_bulk(x) range "
                     f"[{r['U_bulk'].min():.5f}, {r['U_bulk'].max():.5f}] m/s "
                     f"(U_in = {cfg['U_in']} m/s)")

        # --- Band 1: fully developed friction factor -----------------------
        i_fd = NX - 3  # avoid the last 2 columns (outlet zeroGradient)
        x_fd = r["x"][i_fd]
        Cf_fd_sim = r["Cf_sim"][i_fd]
        fD_pet = petukhov_fD(Re)
        fD_bla = blasius_fD(Re)
        Cf_pet = fD_pet / 4.0
        Cf_bla = fD_bla / 4.0
        Cf_ref = 0.5 * (Cf_pet + Cf_bla)
        err1 = abs(Cf_fd_sim - Cf_ref) / Cf_ref * 100
        pass1 = err1 < 5.0
        lines.append(f"  Band 1 -- friction factor at x = {x_fd*1000:.1f} mm "
                     f"(most downstream station used):")
        lines.append(f"    Cf_sim = {Cf_fd_sim:.5f}; Cf_Petukhov = {Cf_pet:.5f}; "
                     f"Cf_Blasius = {Cf_bla:.5f}; mean ref = {Cf_ref:.5f}")
        lines.append(f"    error = {err1:.2f} %  -> {'PASS' if pass1 else 'FAIL'} (band 5 %)")

        # --- Band 2: local Nusselt number -----------------------------------
        Nu_fd_gnie = gnielinski_Nu_fd(Re, PR, fD_pet)
        Nu_db = dittus_boelter(Re, PR)
        valid = (r["x"] > 0.01) & (r["x"] < r["x"][-3])
        Nu_ref_x = gnielinski_Nu_x(r["x"][valid], Re, PR, DH, fD_pet)
        err2_arr = np.abs(r["Nu_sim"][valid] - Nu_ref_x) / Nu_ref_x * 100
        mean_err2 = err2_arr.mean()
        max_err2 = err2_arr.max()
        pass2 = mean_err2 < 10.0
        Nu_fd_sim = r["Nu_sim"][i_fd]
        lines.append(f"  Band 2 -- local Nusselt number (x = 10 to "
                     f"{r['x'][-3]*1000:.0f} mm):")
        lines.append(f"    Nu_fd_Gnielinski = {Nu_fd_gnie:.2f}; "
                     f"Nu_DittusBoelter = {Nu_db:.2f}; "
                     f"Nu_sim(fully developed station) = {Nu_fd_sim:.2f}")
        lines.append(f"    mean |error| = {mean_err2:.2f} %, max |error| = "
                     f"{max_err2:.2f} % -> {'PASS' if pass2 else 'FAIL'} (band 10 %, mean)")
        err_vs_fd = (Nu_fd_sim - Nu_fd_gnie) / Nu_fd_gnie * 100
        err_vs_db = (Nu_fd_sim - Nu_db) / Nu_db * 100
        lines.append(f"    for reference only (not the declared band): "
                     f"Nu_sim vs fully developed Gnielinski (no entrance "
                     f"correction) = {err_vs_fd:+.1f} %; vs Dittus-Boelter = "
                     f"{err_vs_db:+.1f} %")

        # --- Band 3 / 4: near-wall profiles ----------------------------------
        i_star = NX - 3
        yplus, uplus, Tplus, u_tau, Tw = station_profile(r, i_star)
        log_mask = yplus > 30
        if log_mask.sum() > 0:
            u_ref = log_law(yplus[log_mask])
            err3_arr = np.abs(uplus[log_mask] - u_ref) / u_ref * 100
            mean_err3 = err3_arr.mean()
            max_err3 = err3_arr.max()
        else:
            mean_err3 = max_err3 = float("nan")
        pass3 = mean_err3 < 5.0
        lines.append(f"  Band 3 -- u+ vs y+ (log law, y+>30) at x = "
                     f"{r['x'][i_star]*1000:.1f} mm: u_tau = {u_tau:.5f} m/s")
        lines.append(f"    points with y+>30: {int(log_mask.sum())}; "
                     f"mean |error| = {mean_err3:.2f} %, max |error| = "
                     f"{max_err3:.2f} % -> {'PASS' if pass3 else 'FAIL'} (band 5 %)")

        T_ref = kader_Tplus(yplus[yplus > 0.5], PR)
        Tplus_v = Tplus[yplus > 0.5]
        err4_arr = np.abs(Tplus_v - T_ref) / np.maximum(np.abs(T_ref), 1e-6) * 100
        mean_err4 = err4_arr.mean()
        max_err4 = err4_arr.max()
        pass4 = mean_err4 < 15.0
        lines.append(f"  Band 4 -- T+ vs y+ (Kader) at the same station:")
        lines.append(f"    mean |error| = {mean_err4:.2f} %, max |error| = "
                     f"{max_err4:.2f} % -> {'PASS' if pass4 else 'FAIL'} (band 15 %, reported)")

        # --- convergence history ---------------------------------------------
        hist = r["hist"]
        if len(hist) > 2:
            t_end = hist[-1, 0]
            T_end = hist[-1, 1]
            i10 = np.searchsorted(hist[:, 0], t_end - 1.0)
            rate = (T_end - hist[i10, 1]) / (t_end - hist[i10, 0])
            lines.append(f"  Convergence: plate-average wall T = {T_end:.3f} K at "
                         f"t = {t_end:g} s; dT/dt (last 1 s) = {rate:.4f} K/s "
                         f"({rate/(T_end-303.0)*100:.3f} %/s of the total rise "
                         f"above the 303 K inlet)")

        lines.append("")
        band_rows.append((name, err1, pass1, mean_err2, pass2, mean_err3, pass3,
                          mean_err4, pass4))

    with open(os.path.join(HERE, "results.txt"), "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print("\n".join(lines))

    # ---------------------------------------------------------------- plot --
    fig, axes = plt.subplots(2, 2, figsize=(11, 9))
    ax1, ax2, ax3, ax4 = axes.flat

    for name, cfg in CASES.items():
        r = results[name]
        color = cfg["color"]
        Re = cfg["Re"]

        # panel 1: Cf vs x
        ax1.plot(r["x"][:-2] * 1000, r["Cf_sim"][:-2], "-", color=color,
                 label=f"Simulation, Re={Re:.0f}")
        fD_pet = petukhov_fD(Re)
        fD_bla = blasius_fD(Re)
        ax1.axhline(fD_pet / 4.0, color=color, ls="--", lw=1,
                    label=f"Petukhov, Re={Re:.0f}")
        ax1.axhline(fD_bla / 4.0, color=color, ls=":", lw=1,
                    label=f"Blasius, Re={Re:.0f}")

        # panel 2: Nu_x vs x
        valid = (r["x"] > 0.005) & (r["x"] < r["x"][-2])
        ax2.plot(r["x"][valid] * 1000, r["Nu_sim"][valid], "-", color=color,
                 label=f"Simulation, Re={Re:.0f}")
        Nu_ref_x = gnielinski_Nu_x(r["x"][valid], Re, PR, DH, fD_pet)
        ax2.plot(r["x"][valid] * 1000, Nu_ref_x, "--", color=color, lw=1,
                 label=f"Gnielinski (developing), Re={Re:.0f}")

        # panel 3: u+ vs y+
        i_star = NX - 3
        yplus, uplus, Tplus, u_tau, Tw = station_profile(r, i_star)
        ax3.semilogx(yplus, uplus, "o", ms=3, color=color,
                     label=f"Simulation, Re={Re:.0f}")

        # panel 4: T+ vs y+
        ax4.semilogx(yplus[yplus > 0.5], Tplus[yplus > 0.5], "o", ms=3,
                     color=color, label=f"Simulation, Re={Re:.0f}")

    yp = np.logspace(-1, 3, 200)
    yp_log = yp[yp >= 30]
    ax3.semilogx(yp_log, log_law(yp_log), "k--", lw=1.2, label="Log law ($y^+>30$)")
    ax3.semilogx(yp[yp < 5], yp[yp < 5], "k-.", lw=1.2, label="$u^+=y^+$ ($y^+<5$)")

    yp2 = np.logspace(-1, 3, 200)
    ax4.semilogx(yp2, kader_Tplus(yp2, PR), "k--", lw=1.2,
                label="Kader thermal law of the wall")

    ax1.set_xlabel("X (mm)")
    ax1.set_ylabel("Fanning Friction Factor, $C_f$")
    ax1.legend(fontsize=7, loc="best")
    ax1.grid(alpha=0.3)

    ax2.set_xlabel("X (mm)")
    ax2.set_ylabel("Local Nusselt Number, $Nu_x$")
    ax2.legend(fontsize=7, loc="best")
    ax2.grid(alpha=0.3)

    ax3.set_xlabel("$Y^+$")
    ax3.set_ylabel("$U^+$")
    ax3.legend(fontsize=7, loc="best")
    ax3.grid(alpha=0.3, which="both")

    ax4.set_xlabel("$Y^+$")
    ax4.set_ylabel("$T^+$")
    ax4.legend(fontsize=7, loc="best")
    ax4.grid(alpha=0.3, which="both")

    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(HERE, f"v20_turbulent_flow.{ext}"),
                    dpi=150, bbox_inches="tight")
    print("Saved v20_turbulent_flow.png / .pdf")


if __name__ == "__main__":
    main()
