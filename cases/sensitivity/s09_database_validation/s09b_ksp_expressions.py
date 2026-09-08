#!/usr/bin/env python3
"""
S-09b -- Programme row B-05: does the solver's calcite -analytic line matter,
and by how much, against the anchor's own water and wall temperature.

s09_database_validation.py (this directory) compares five databases' CLOSED
FORMS against the Plummer and Busenberg (1982) closed form -- a fit-vs-fit
check. This script adds:

  (a) log Ksp(T) for the three -analytic lines named in programme row B-05
      (project/SCALEFOAM-UPGRADE-PROGRAMME.md) plus the primary experimental
      data points from Plummer and Busenberg (1982) Table 14
      (data/plummer_busenberg_1982_table14.csv; spec section 5), which
      s09_database_validation.py does not use;
  (b) the ratio in Ksp and in Omega_b for the anchor's own water
      (w03_fouling.pqi SOLUTION 0/1) against wall temperature, imposing each
      -analytic line through a PHASES override the same way the regime-map
      figure script in the dissertation repository does;
  (c) the effect on (Omega_b - 1)^2 at the anchor's wall temperature, 92 C.

Requires phreeqpython. Matplotlib Agg backend, writes PNG and PDF beside this
script.
"""

import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path

CASE_DIR = Path(__file__).parent
DATA_CSV = CASE_DIR / "data" / "plummer_busenberg_1982_table14.csv"

# ---------------------------------------------------------------------------
# The three -analytic lines named in programme row B-05
# ---------------------------------------------------------------------------

def pb82(Tc):
    """Plummer and Busenberg (1982) four-term line. EQUATIONS.md section 7."""
    T = np.asarray(Tc, dtype=float) + 273.15
    return -171.9065 - 0.077993 * T + 2839.319 / T + 71.595 * np.log10(T)


def solver3(Tc):
    """The solver's loaded line. chemistry/phreeqc.dat:970."""
    T = np.asarray(Tc, dtype=float) + 273.15
    return 17.118 - 0.046528 * T - 3496.0 / T


def llnl_selfconsistent(Tc):
    """llnl.dat, H+-coupled log_k plus llnl's OWN Ka2 (not P&B's Ka2).
    llnl.dat:10876 (K_H+) and llnl.dat:2097 (Ka2, HCO3- = CO3-2 + H+)."""
    T = np.asarray(Tc, dtype=float) + 273.15
    kh = (-1.4978e2 - 4.837e-2 * T + 4.8974e3 / T
          + 6.0458e1 * np.log10(T) + 7.6464e1 / T**2)
    ka2 = (-6.9958e1 - 3.3526e-2 * T - 7.0846e1 / T
           + 2.8224e1 * np.log10(T) - 1.0849e0 / T**2)
    return kh + ka2


# PHASES override strings, imposed on phreeqpython's bundled database exactly
# as c15_regime_map.py does (redefine Calcite after LoadDatabase; PHREEQC
# takes the last definition seen, the same mechanism createPhreeqcRM.H uses:
# LoadDatabase() then RunFile() on the .pqi, where a PHASES block in the .pqi
# overrides the database's phase entry -- see spec section 3).
PHASES_SOLVER = """PHASES
Calcite
    CaCO3 = CO3-2 + Ca+2
    -log_k -8.48
    -delta_h -2.297 kcal
    -analytic 17.118 -0.046528 -3496
END
"""

PHASES_PB82 = """PHASES
Calcite
    CaCO3 = CO3-2 + Ca+2
    -log_k -8.4798
    -analytic -171.9065 -0.077993 2839.319 71.595
END
"""

# ---------------------------------------------------------------------------
# Primary data: Plummer and Busenberg (1982) Table 14, "Summary of average
# experimental and calculated values of Log Kc, Log KA and Log KV" -- the
# EXACT per-temperature averages, with P&B's own stated standard deviation,
# that their four-term regression (their eq. 57, our "pb82") was fitted
# against (source footnote: "These values used in the regression analysis of
# Table 15"). Loaded from data/plummer_busenberg_1982_table14.csv, a copy of
# the calcite columns of that table (see the CSV header for provenance and
# the cross-check against Table 11's individual runs,
# data/plummer_busenberg_1982_table11.csv, which agree to 0.001-0.006 log
# units at every shared temperature). These are MEASUREMENTS (with P&B's own
# stated uncertainty), not a second fit; the four-term line above is the fit
# TO this data.
# ---------------------------------------------------------------------------

def load_table14(path=DATA_CSV):
    """Returns [(T_degC, log_Kc_exp, std_dev, log_Kc_calc_PB82), ...]."""
    rows = []
    with open(path, newline="") as fh:
        for row in csv.DictReader(l for l in fh if not l.startswith("#")):
            rows.append((float(row["T_degC"]), float(row["log_Kc_exp"]),
                         float(row["std_dev"]), float(row["log_Kc_calc_PB82"])))
    return rows


PB82_TABLE14 = load_table14()
# The B-05 question is 50-90 C.
PB82_5090 = [(t, e, s) for t, e, s, c in PB82_TABLE14 if 50.0 <= t <= 90.0]

# ---------------------------------------------------------------------------
# The anchor's water (w03_fouling.pqi SOLUTION 0/1) and rate law parameters
# ---------------------------------------------------------------------------
WATER = {"temp": 30, "pH": "8.0 charge", "units": "mmol/kgw",
          "Ca": 3.40, "C(4)": "5.95 as HCO3", "Na": 5.95, "Cl": 6.80}
T_WALL_ANCHOR = 92.0  # deg C, D1.11a


def omega_bulk(temps_c, phases_override=None):
    """Saturation ratio of the anchor water at each temperature, PHREEQC
    speciation via phreeqpython, following c15_regime_map.py's method."""
    from phreeqpython import PhreeqPython
    pp = PhreeqPython(database="phreeqc.dat")
    if phases_override is not None:
        pp.ip.run_string(phases_override)
    base = pp.add_solution(WATER)
    out = []
    for t in temps_c:
        s = base.copy()
        s.change_temperature(float(t))
        out.append(10.0 ** s.si("Calcite"))
        s.forget()
    return np.array(out)


def residual_table():
    print("=" * 96)
    print("Residuals against Plummer and Busenberg (1982) Table 14 primary data, 50-90 C")
    print("(the exact per-temperature averages, with P&B's own std dev, that eq.57 was fit to)")
    print("=" * 96)
    header = f"{'T(C)':>6} {'Exp logKc':>10} {'std':>6} {'PB82':>9} {'r_PB82':>8} " \
              f"{'solver3':>9} {'r_solver':>9} {'llnl':>9} {'r_llnl':>8}"
    print(header)
    r_pb, r_sv, r_ll, sds, temps_used = [], [], [], [], []
    for t, m, sd in PB82_5090:
        pb, sv, ll = pb82(t), solver3(t), llnl_selfconsistent(t)
        rpb, rsv, rll = m - pb, m - sv, m - ll
        r_pb.append(rpb); r_sv.append(rsv); r_ll.append(rll)
        sds.append(sd); temps_used.append(t)
        print(f"{t:6.1f} {m:10.4f} {sd:6.3f} {pb:9.4f} {rpb:8.4f} "
              f"{sv:9.4f} {rsv:9.4f} {ll:9.4f} {rll:8.4f}")
    r_pb, r_sv, r_ll, sds = (np.array(r_pb), np.array(r_sv),
                             np.array(r_ll), np.array(sds))
    rms = lambda a: float(np.sqrt(np.mean(a ** 2)))
    chi = lambda a: float(np.mean(np.abs(a / sds)))
    print("-" * 96)
    n = len(temps_used)
    print(f"RMS residual and mean |residual/std_dev|, n={n} points, "
          f"{min(temps_used):.1f}-{max(temps_used):.1f} C:")
    print(f"  PB82 fit itself : RMS {rms(r_pb):.4f}  mean {np.mean(r_pb):+.4f}  "
          f"max|.| {np.max(np.abs(r_pb)):.4f}  mean|resid/std| {chi(r_pb):.2f}")
    print(f"  solver 3-term   : RMS {rms(r_sv):.4f}  mean {np.mean(r_sv):+.4f}  "
          f"max|.| {np.max(np.abs(r_sv)):.4f}  mean|resid/std| {chi(r_sv):.2f}")
    print(f"  llnl self-con   : RMS {rms(r_ll):.4f}  mean {np.mean(r_ll):+.4f}  "
          f"max|.| {np.max(np.abs(r_ll)):.4f}  mean|resid/std| {chi(r_ll):.2f}")
    return temps_used, r_pb, r_sv, r_ll


def main():
    temps_used, r_pb, r_sv, r_ll = residual_table()

    temps_fine = np.arange(25.0, 96.1, 1.0)
    pb_curve = pb82(temps_fine)
    sv_curve = solver3(temps_fine)
    ll_curve = llnl_selfconsistent(temps_fine)

    data_t = [t for t, e, s, c in PB82_TABLE14]
    data_mean = np.array([e for t, e, s, c in PB82_TABLE14])
    data_std = np.array([s for t, e, s, c in PB82_TABLE14])

    print()
    print("=" * 90)
    print("(b) Omega_b(T) on the anchor's own water, three -analytic lines imposed via PHASES")
    print("=" * 90)
    temps_wall = np.array([40, 50, 60, 70, 80, 90, 92, 96], dtype=float)
    om_pb = omega_bulk(temps_wall, PHASES_PB82)
    om_sv = omega_bulk(temps_wall, PHASES_SOLVER)
    ratio_ksp = 10 ** (solver3(temps_wall) - pb82(temps_wall))
    ratio_omega = om_sv / om_pb
    print(f"{'T(C)':>6} {'Omega_PB82':>11} {'Omega_solver':>13} "
          f"{'Ksp ratio sv/PB':>16} {'Omega ratio sv/PB':>18}")
    for i, t in enumerate(temps_wall):
        print(f"{t:6.1f} {om_pb[i]:11.3f} {om_sv[i]:13.3f} "
              f"{ratio_ksp[i]:16.4f} {ratio_omega[i]:18.4f}")

    i92 = int(np.where(temps_wall == 92.0)[0][0])
    print()
    print("=" * 90)
    print(f"(c) Effect on (Omega_b - 1)^2 at the anchor's wall temperature, {T_WALL_ANCHOR} C")
    print("=" * 90)
    drive_pb = (om_pb[i92] - 1.0) ** 2
    drive_sv = (om_sv[i92] - 1.0) ** 2
    print(f"  Omega_b, PB82 four-term line   : {om_pb[i92]:.3f}")
    print(f"  Omega_b, solver three-term line: {om_sv[i92]:.3f}")
    print(f"  (Omega-1)^2, PB82              : {drive_pb:.3f}")
    print(f"  (Omega-1)^2, solver            : {drive_sv:.3f}")
    print(f"  ratio (solver / PB82)          : {drive_sv / drive_pb:.4f}")
    print(f"  => at fixed A_r, the solver's rate law runs "
          f"{drive_sv / drive_pb:.2f}x too fast at 92 C relative to the")
    print(f"     four-term expression, so adopting PB82 at fixed A_r would "
          f"UNDERpredict by {drive_pb / drive_sv:.3f}x")

    # ------------------------------------------------------------------ figure
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.3))

    ax = axes[0]
    ax.errorbar(data_t, data_mean, yerr=data_std,
                fmt="o", ms=3.2, color="black", ecolor="#888888", elinewidth=0.8,
                capsize=2, label="P&B (1982) Table 14, primary data", zorder=6)
    ax.plot(temps_fine, pb_curve, "-", lw=1.8, color="#1B7837",
            label="P&B (1982) four-term (EQUATIONS.md)")
    ax.plot(temps_fine, sv_curve, "--", lw=1.6, color="#C0392B",
            label="solver three-term (phreeqc.dat:970)")
    ax.plot(temps_fine, ll_curve, ":", lw=1.6, color="#2C6FBB",
            label="llnl.dat, self-consistent")
    ax.axvspan(90, 96, color="#F3F4F6", alpha=0.7, lw=0)
    ax.text(93, -8.45, "extrapolated\n(A2)", fontsize=6.3, color="#6B7280", ha="center")
    ax.set_xlim(50, 96)
    ax.set_ylim(-9.55, -8.60)
    ax.set_xlabel(r"temperature ($^\circ$C)")
    ax.set_ylabel(r"$\log_{10} K_{sp}$ (calcite)")
    ax.set_title("(a) three lines vs primary data, 50-96 $^\\circ$C", fontsize=8.5, loc="left")
    ax.legend(fontsize=6.3, loc="lower left", frameon=True)
    ax.grid(alpha=0.25, lw=0.5)

    ax = axes[1]
    ax.plot(temps_wall, ratio_ksp, "o-", color="#C0392B", ms=4, label=r"$K_{sp}$ ratio (solver/PB82)")
    ax.plot(temps_wall, ratio_omega, "s--", color="#2C6FBB", ms=4, label=r"$\Omega_b$ ratio (solver/PB82)")
    ax.axhline(1.0, color="#9CA3AF", lw=0.7, ls=":")
    ax.axvline(92, color="#6B7280", lw=0.7, ls="--")
    ax.text(92.3, ax.get_ylim()[0] + 0.05 * (ax.get_ylim()[1] - ax.get_ylim()[0]),
            "92 $^\\circ$C\nanchor wall", fontsize=6.3, color="#374151")
    ax.set_xlabel(r"wall temperature ($^\circ$C)")
    ax.set_ylabel("ratio, solver line / PB82 line")
    ax.set_title("(b) $K_{sp}$ and $\\Omega_b$ ratio, anchor water", fontsize=8.5, loc="left")
    ax.legend(fontsize=6.8, loc="upper left", frameon=True)
    ax.grid(alpha=0.25, lw=0.5)

    ax = axes[2]
    bars = ax.bar(["PB82\nfour-term", "solver\nthree-term"],
                  [drive_pb, drive_sv], color=["#1B7837", "#C0392B"], width=0.55)
    for b, v in zip(bars, [drive_pb, drive_sv]):
        ax.text(b.get_x() + b.get_width() / 2, v, f"{v:.2f}", ha="center",
                va="bottom", fontsize=8)
    ax.set_ylabel(r"$(\Omega_b - 1)^2$ at $T_w = 92^\circ$C")
    ax.set_title(f"(c) driving force at the anchor wall, ratio {drive_sv/drive_pb:.2f}x",
                fontsize=8.5, loc="left")
    ax.grid(alpha=0.25, lw=0.5, axis="y")

    fig.suptitle("Programme row B-05: calcite $K_{sp}$ above 60 $^\\circ$C, database comparison",
                 fontsize=9.5, y=1.02)
    fig.tight_layout()
    for ext in ("pdf", "png"):
        out = CASE_DIR / f"s09b_ksp_expressions.{ext}"
        fig.savefig(out, dpi=150, bbox_inches="tight")
        print(f"\nwrote: {out}")


if __name__ == "__main__":
    main()
