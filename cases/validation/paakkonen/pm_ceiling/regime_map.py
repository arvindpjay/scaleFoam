#!/usr/bin/env python3
"""
Every measured Pääkkönen point we hold, expressed as a fraction of the model's
own transport ceiling at that condition.

The ceiling is the flux a duct correlation carries to a wall sitting at calcite
equilibrium:

    ceiling = k_m,CC(U, wall-temperature properties) * (c_bulk - c_eq,wall)

with Chilton-Colburn Sh = 0.023 Re^0.8 Sc^0.33 on the test section's 30 mm hydraulic
diameter, the solver's own nu and D_Ca, and c_eq,wall from a closed-parcel
PHREEQC equilibration of that point's own water with calcite at that point's
plate-mean wall temperature.  Rates are on the wet-layer basis (ADR-067).

WALL TEMPERATURE.  Two bases, one per point, and each row names its own.

  Constant-flux points (2016 Fig. 5, 2016 Fig. 8, the 2015 worked example).
  The solver's own plate-mean wall temperature at that velocity, scaled
  linearly in heat flux on the wall-minus-inlet difference from the 49.3 kW/m2
  legs.  Where a leg exists at the point's own flux the scaling reproduces it:
  334.622 K predicted against the 334.623 K of pm_matrix's 57.6 kW/m2 leg at
  0.27 m/s, and 339.840 / 344.545 / 346.360 K predicted against 339.840 /
  344.541 / 346.366 K for the 52.5, 59.2 and 61.8 kW/m2 legs at 0.20 m/s.  It
  also agrees with the test section: at 59 kW/m2 the scaled values are 71.25, 62.24,
  57.58 and 53.70 C against the plate means of Paakkonen 2016 Fig. 9(a)'s own
  surface-temperature curves, 70.28, 63.40, 58.54 and 54.94 C, a largest
  difference of 1.3 K.  Both numbers are carried in the table.

  Held-wall-temperature points (2012 Fig. 9).  These runs held the initial wall
  temperature at 75, 80 or 85 C and let the heat flux take whatever value that
  needed, so the flux scaling above does not describe them.  Their surface
  temperature is taken as the stated initial wall temperature minus 10 K.
  ASSUMPTION: the test section's thermocouple sits 2 mm inside the block and the record
  (PAAKKONEN-MATCH-EXECUTION.md section 3) puts it about 10 K above the
  modelled surface; the offset is applied as a constant across all three series
  and all four velocities, which it need not be.

SOURCES.
  2016 Fig. 5   writing/figures/data/paakkonen2016_fig5_digitised.csv, the EXP
                curve of all four panels at all four Reynolds labels.
  2012 Fig. 9   writing/figures/data/paakkonen2012_fig9_wallT.csv, panel (a)
                for the rate and panel (b) for that point's own heat flux.
                The printed ordinate is a fouling-resistance rate in
                m2K/(W s); it reaches the wet-layer mass basis through
                lambda_f * rho_f = 1067, the test section's own deposit property pair.
  2015 example  Pääkkönen 2015 section 4.1.2 and 2012 Table 1, 0.267 m/s at
                57.6 kW/m2, with the second run at the same condition.
  2016 Fig. 8   the calcium series, slopes converted the same way; the three
                waters are pm_matrix/water/compositions.csv.

    python3 regime_map.py            # writes regime_map.csv and prints the table
"""

import csv
import glob
import importlib.util
import io
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ANCHOR = os.path.abspath(os.path.join(HERE, "..", "pm_anchor"))
MATRIX = os.path.abspath(os.path.join(HERE, "..", "pm_matrix"))
# The digitised measurement files live in the PhdResearch tree.  PM_FIGURE_DATA
# names it outright; otherwise the first PhdResearch checkout under the home
# directory that carries the digitised files is used, so the script travels with
# the repository rather than with one machine's directory layout.
def _find_data():
    env = os.environ.get("PM_FIGURE_DATA")
    if env:
        return os.path.expanduser(env)
    hits = sorted(glob.glob(os.path.expanduser(
        "~/*/*/PhdResearch/writing/figures/data")) + glob.glob(
        os.path.expanduser("~/PhdResearch/writing/figures/data")))
    for h in hits:
        if os.path.exists(os.path.join(h,
                                       "paakkonen2016_fig5_digitised.csv")):
            return h
    sys.exit("digitised data not found; set PM_FIGURE_DATA")


DATA = _find_data()
READER_DB = os.path.join(ANCHOR, "water", "phreeqc_reader.dat")

M_CACO3 = 0.1000869
WET = 5.48
LAMBDA_RHO_F = 1067.0          # W/(m K) x kg/m3, the test section's deposit pair
D_H = 0.030
MU_F, RHO_F = 8.0e-4, 996.0
NU = MU_F / RHO_F
D_REF, T_REF, EMU_OVER_R = 7.9e-10, 298.15, 1725.6
T_IN = 303.0                   # K, every leg's inlet

# The solver's own plate-mean wall temperature and plate-mean wall shear at
# 49.3 kW/m2, from pm_anchor/results.csv (d54_v0xx).
LEG = {0.20: dict(T=337.594, tau=0.1741594),
       0.27: dict(T=330.066, tau=0.2905066),
       0.33: dict(T=326.174, tau=0.4071987),
       0.40: dict(T=322.925, tau=0.5644008)}
Q_LEG = 49300.0

# Pääkkönen 2016 Fig. 9(a)'s own surface-temperature curves at 59 kW/m2,
# plate mean by trapezoid over the digitised span.
RIG_T59 = {0.20: 343.431, 0.27: 336.547, 0.33: 331.689, 0.40: 328.089}

RE_LABEL = {0.20: 6000, 0.27: 8000, 0.33: 10000, 0.40: 12000}
V_FOR_RE = {6000: 0.20, 8000: 0.27, 10000: 0.33, 12000: 0.40}

# key -> (bulk calcium mol/m3, PHREEQC solution block)
WATERS = {
    "base": (3.384514, """
SOLUTION 1
    temp      30.0
    units     mmol/kgw
    pH        8.10
    Ca        3.40
    C(4)      5.95 charge
    Na        5.95
    Cl        6.80
END"""),
    "ca20": (1.990939, """
SOLUTION 1
    temp      30.0
    units     mmol/kgw
    pH        8.10
    Ca        2.00
    C(4)      5.95 charge
    Na        5.95
    Cl        4.00
END"""),
    "ca48": (4.778019, """
SOLUTION 1
    temp      30.0
    units     mmol/kgw
    pH        8.10
    Ca        4.80
    C(4)      5.95 charge
    Na        5.95
    Cl        9.60
END"""),
}
WATERS["ca34"] = WATERS["base"]


def d_ca(T):
    return D_REF * (T / T_REF) * math.exp(EMU_OVER_R * (1.0 / T_REF - 1.0 / T))


TC_OFFSET = 10.0                # K, thermocouple 2 mm inside the block


def wall_T(p):
    """The surface temperature of one point, on the basis its row names.

    A constant-flux point takes the solver's plate-mean wall temperature at its
    velocity, scaled linearly in flux on the wall-minus-inlet difference.  A
    held-wall-temperature point takes its stated initial wall temperature less
    the thermocouple offset."""
    if p.get("Tw_init_C") is not None:
        return ((p["Tw_init_C"] - TC_OFFSET) + 273.15,
                f"stated initial wall temperature {p['Tw_init_C']:.0f} C less "
                f"the {TC_OFFSET:.0f} K thermocouple offset")
    return (T_IN + (LEG[p["u"]]["T"] - T_IN) * p["q"] / Q_LEG,
            "solver plate mean at this velocity, scaled linearly in flux")


def k_m_cc(u, T):
    d = d_ca(T)
    re = u * D_H / NU
    sc = NU / d
    return 0.023 * re ** 0.8 * sc ** 0.33 * d / D_H, re, sc, d


_EQ_CACHE = {}


def c_eq_wall(water, T_c):
    key = (water, round(T_c, 4))
    if key in _EQ_CACHE:
        return _EQ_CACHE[key]
    from phreeqpython.viphreeqc import VIPhreeqc
    ip = VIPhreeqc()
    ip.create_iphreeqc()
    ip.load_database(READER_DB)
    if ip.get_error_string():
        sys.exit("database load failed:\n" + ip.get_error_string())
    ip.run_string(f"""
SELECTED_OUTPUT 1
    -reset false
    -high_precision true
    -totals Ca
USER_PUNCH 1
    -headings Calcite_ppt_mmol SolnVol_L
    10 PUNCH (EQUI("Calcite") - 10.0) * 1000
    20 PUNCH SOLN_VOL
{WATERS[water][1]}
USE solution 1
REACTION_TEMPERATURE 1
    {T_c:.4f}
EQUILIBRIUM_PHASES 1
    Calcite 0.0 10.0
END
""")
    if ip.get_error_string():
        sys.exit("equilibration failed:\n" + ip.get_error_string())
    arr = ip.get_selected_output_array()
    d = dict(zip(list(arr[0]), arr[-1]))
    ca_key = [k for k in arr[0] if str(k).startswith("Ca(")][0]
    out = (d[ca_key] * 1000.0 / d["SolnVol_L"], d["Calcite_ppt_mmol"])
    _EQ_CACHE[key] = out
    return out


def points():
    """Every measured point: source, panel, condition, velocity, flux, water,
    measured wet rate in 1e-6 kg/(m2 s), and its bound if one is printed."""
    out = []

    # --- 2016 Fig. 5, every panel, the EXP curve -------------------------
    with open(os.path.join(DATA, "paakkonen2016_fig5_digitised.csv")) as fh:
        for r in csv.DictReader(fh):
            if r["curve"] != "EXP":
                continue
            u = V_FOR_RE[int(float(r["Re"]))]
            q = float(r["panel_q_kW_m2"]) * 1000.0
            out.append(dict(
                source="Paakkonen 2016 Fig. 5",
                panel=f"{r['panel_q_kW_m2']} kW/m2 panel",
                cond=f"{u:.2f} m/s (test section label {r['Re']}), "
                     f"{float(r['panel_q_kW_m2']):.1f} kW/m2",
                u=u, q=q, water="base",
                meas=float(r["rate_e6_kg_m2s"]),
                bound=float(r["bound95_e6"]) if r["bound95_e6"] else None,
                note=r["note"]))

    # --- 2012 Fig. 9, panel a for the rate, panel b for the flux ---------
    lines = [l for l in open(os.path.join(DATA,
                                          "paakkonen2012_fig9_wallT.csv"))
             if not l.startswith("#")]
    rows = list(csv.DictReader(io.StringIO("".join(lines))))
    flux = {(r["curve"], r["condition_v_m_s"]): float(r["x"])
            for r in rows if r["panel"] == "b"}
    near = {0.2: 0.20, 0.267: 0.27, 0.333: 0.33, 0.4: 0.40}
    for r in rows:
        if r["panel"] != "a":
            continue
        v = float(r["condition_v_m_s"])
        q = flux[(r["curve"], r["condition_v_m_s"])]
        out.append(dict(
            source="Paakkonen 2012 Fig. 9",
            panel=f"(a) rate, (b) flux; Tw,init {r['condition_Tw_init_C']} C",
            cond=f"{v:.3f} m/s, {q/1000:.1f} kW/m2, "
                 f"Tw,init {r['condition_Tw_init_C']} C",
            u=near[v], q=q, water="base",
            Tw_init_C=float(r["condition_Tw_init_C"]),
            meas=float(r["y"]) * LAMBDA_RHO_F * 1e6,
            bound=((float(r["y_high"]) - float(r["y"])) * LAMBDA_RHO_F * 1e6
                   if r["y_high"] else None),
            note=r["note"][:60]))

    # --- the 2015 worked example and its replicate -----------------------
    for meas, bound, lab in ((5.60, 1.00, "worked example"),
                             (3.20, None, "replicate at the same condition")):
        out.append(dict(
            source="Paakkonen 2015 sec 4.1.2 / 2012 Table 1",
            panel=lab, cond="0.267 m/s, 57.6 kW/m2",
            u=0.27, q=57600.0, water="base", meas=meas, bound=bound,
            note=lab))

    # --- 2016 Fig. 8, the calcium series ---------------------------------
    for water, ca, meas in (("ca20", 2.0, 0.8434), ("ca34", 3.4, 1.9457),
                            ("ca48", 4.8, 2.1620)):
        out.append(dict(
            source="Paakkonen 2016 Fig. 8",
            panel=f"Rf(t) slope, Ca {ca} mmol/L",
            cond=f"0.20 m/s, 55.0 kW/m2, Ca {ca} mmol/L",
            u=0.20, q=55000.0, water=water, meas=meas, bound=None,
            note="slope converted through lambda_f*rho_f = 1067"))
    return out


COLS = ["source", "panel", "condition", "u_m_s", "tau_w_Pa", "q_kW_m2",
        "water", "T_wall_K", "T_wall_C", "T_wall_basis", "rig_T59_C",
        "c_bulk_mol_m3", "c_eq_wall_mol_m3", "calcite_ppt_mmol_kgw",
        "Re_Dh", "Sc", "k_m_CC_m_s", "ceiling_wet_e6", "measured_wet_e6",
        "bound_e6", "fraction_of_ceiling", "note"]


def main():
    rows = []
    for p in points():
        T, basis = wall_T(p)
        km, re, sc, dd = k_m_cc(p["u"], T)
        cb = WATERS[p["water"]][0]
        ceq, ppt = c_eq_wall(p["water"], T - 273.15)
        ceiling = km * (cb - ceq) * M_CACO3 * WET * 1e6
        rows.append(dict(
            source=p["source"], panel=p["panel"], condition=p["cond"],
            u_m_s=f"{p['u']:.2f}",
            tau_w_Pa=f"{LEG[p['u']]['tau']:.5f}",
            q_kW_m2=f"{p['q']/1000:.1f}", water=p["water"],
            T_wall_K=f"{T:.3f}", T_wall_C=f"{T-273.15:.3f}",
            T_wall_basis=basis,
            rig_T59_C=f"{RIG_T59[p['u']]-273.15:.3f}",
            c_bulk_mol_m3=f"{cb:.6f}", c_eq_wall_mol_m3=f"{ceq:.6f}",
            calcite_ppt_mmol_kgw=f"{ppt:.4f}",
            Re_Dh=f"{re:.0f}", Sc=f"{sc:.1f}", k_m_CC_m_s=f"{km:.5e}",
            ceiling_wet_e6=f"{ceiling:.4f}",
            measured_wet_e6=f"{p['meas']:.4f}",
            bound_e6=(f"{p['bound']:.3f}" if p["bound"] else ""),
            fraction_of_ceiling=f"{p['meas']/ceiling:.4f}",
            note=p["note"]))

    with open(os.path.join(HERE, "regime_map.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLS)
        w.writeheader()
        for r in rows:
            w.writerow(r)

    print(f"{'source':24s} {'condition':44s} {'T_w C':>7s} {'ceiling':>8s} "
          f"{'measured':>9s} {'fraction':>9s}")
    print("-" * 106)
    for r in sorted(rows, key=lambda r: -float(r["fraction_of_ceiling"])):
        print(f"{r['source'][:24]:24s} {r['condition'][:44]:44s} "
              f"{float(r['T_wall_C']):7.2f} {float(r['ceiling_wet_e6']):8.3f} "
              f"{float(r['measured_wet_e6']):9.3f} "
              f"{float(r['fraction_of_ceiling']):9.4f}")
    over = [r for r in rows if float(r["fraction_of_ceiling"]) > 1.0]
    print()
    print(f"{len(rows)} points; {len(over)} above their own ceiling:")
    for r in over:
        print(f"  {r['source']}, {r['condition']}: "
              f"{float(r['fraction_of_ceiling']):.3f}")
    print()
    print("wrote regime_map.csv")


if __name__ == "__main__":
    main()
