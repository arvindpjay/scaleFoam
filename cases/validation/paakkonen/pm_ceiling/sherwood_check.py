#!/usr/bin/env python3
"""
The Sherwood check: what mass-transfer coefficient the model delivers at the
wall, set beside two duct correlations and beside the pure-diffusion ceiling.

The question is whether the level gap at the rebuilt anchor is a transport
ceiling or a kinetic shortfall.  Batch E answers it by driving the rate law far
above the surface kinetics and measuring what the transport delivers.  This file
answers the same question from the base legs alone, with no further runs.

  1. The coefficient the model delivers.  The plate-mean deposition flux in
     mol/(m2 s), divided by the plate-mean difference between the bulk calcium
     and the wall-row calcium in mol/m3.  The bulk is the inlet value of the
     base water, 3.384514 mol/m3 (pm_anchor/water/compositions.csv, row base),
     which the precursor converted from mmol/kgw through its own reported
     solution volume.

  2. Two duct correlations on the test section's hydraulic diameter of 30 mm,
     Chilton-Colburn Sh = 0.023 Re^0.8 Sc^0.33 and
     Berger-Hau      Sh = 0.0165 Re^0.86 Sc^0.33,
     each on bulk-temperature and on wall-temperature properties.

  3. The pure-diffusion ceiling, the flux a correlation coefficient would carry
     if the wall sat at calcite equilibrium: k_m,corr * (c_bulk - c_eq,wall),
     with c_eq,wall from one PHREEQC equilibration of a closed parcel of the
     base water with calcite at each leg's plate-mean wall temperature.

The solver's own property functions supply nu and D_Ca.

  nu     8.0e-4 / 996 = 8.0321e-7 m2/s, CONSTANT: the fluid carries
         transport const with mu 8.0e-4 Pa s and rhoConst 996 kg/m3
         (constant.orig/fluid/thermophysicalProperties).  It does not vary with
         temperature anywhere in the solver, so the wall-property columns move
         only through D_Ca.
  D_Ca   7.9e-10 m2/s at 298.15 K (speciesProperties, C_Ca), scaled by the
         Stokes-Einstein factor of fluid/cEqn.H,
             D(T)/D_ref = (T/298.15) * exp(1725.6 * (1/298.15 - 1/T)),
         whose 1725.6 K is fitted to a water-viscosity ratio of 2.895 between
         25 and 92 C.  The reference viscosity inside that fit is 8.9e-4 Pa s,
         which is the viscosity of water at 25 C rather than the 8.0e-4 the
         momentum equation carries; the mismatch is reported below.

    python3 sherwood_check.py
"""

import importlib.util
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ANCHOR = os.path.abspath(os.path.join(HERE, "..", "pm_anchor"))
# Track M0 ran its legs in its own worktree, and the time directories and
# postProcessing trees are not carried in git, so the fields are read from
# there.  Its results.csv in this tree carries the same rates to the digit.
ANCHOR_RUNS = os.environ.get(
    "PM_ANCHOR_RUNS",
    os.path.expanduser("~/scaleFoam-wt/pm-anchor/cases/validation/paakkonen/"
                       "pm_anchor"))
# The standalone reader needs the two blocks its older parser rejects removed,
# which is exactly what pm_anchor/water/reader_db.py writes; the calcite line is
# the four-term Plummer and Busenberg regression of ADR-073, unchanged.
READER_DB = os.path.abspath(os.path.join(HERE, "..", "pm_anchor", "water",
                                         "phreeqc_reader.dat"))

_spec = importlib.util.spec_from_file_location(
    "pma_post", os.path.join(ANCHOR, "post.py"))
pma = importlib.util.module_from_spec(_spec)
sys.modules["pma_post"] = pma
_spec.loader.exec_module(pma)
pma.HERE = ANCHOR_RUNS

M_CACO3 = 0.1000869           # kg/mol
WET = 5.48                    # ADR-067
D_H = 0.030                   # m, the test section's duct hydraulic diameter
MU_F, RHO_F = 8.0e-4, 996.0   # thermophysicalProperties, transport const
NU = MU_F / RHO_F
D_REF, T_REF = 7.9e-10, 298.15
EMU_OVER_R = 1725.6
T_BULK = 303.0                # K, the inlet temperature every leg carries
C_BULK = 3.384514             # mol/m3, base water
SOLN_VOL = 1.004575           # L per kgw, base water

LEGS = [(0.20, "d54_v020", 7.40), (0.27, "d54_v027", 0.90),
        (0.33, "d54_v033", 0.65), (0.40, "d54_v040", 0.40)]


def d_ca(T):
    """The solver's own diffusivity at temperature T, fluid/cEqn.H."""
    return D_REF * (T / T_REF) * math.exp(EMU_OVER_R * (1.0 / T_REF - 1.0 / T))


def mu_implied(T):
    """The water viscosity implied by that same Stokes-Einstein fit, for the
    record: mu(T)/8.9e-4 = exp(1725.6 * (1/T - 1/298.15))."""
    return 8.9e-4 * math.exp(EMU_OVER_R * (1.0 / T - 1.0 / T_REF))


def sh_chilton(re, sc):
    return 0.023 * re ** 0.8 * sc ** 0.33


def sh_berger(re, sc):
    return 0.0165 * re ** 0.86 * sc ** 0.33


def c_eq_wall(T_c):
    """Calcium left, and calcite precipitated, when a closed parcel of the base
    water reaches calcite equilibrium at T_c degrees Celsius."""
    from phreeqpython.viphreeqc import VIPhreeqc
    ip = VIPhreeqc()
    ip.create_iphreeqc()
    ip.load_database(READER_DB)
    if ip.get_error_string():
        sys.exit("database load failed:\n" + ip.get_error_string())
    inp = f"""
SELECTED_OUTPUT 1
    -reset false
    -high_precision true
    -temperature true
    -totals Ca
    -si Calcite
USER_PUNCH 1
    -headings Calcite_ppt_mmol SolnVol_L
    10 PUNCH (EQUI("Calcite") - 10.0) * 1000
    20 PUNCH SOLN_VOL
SOLUTION 1
    temp      30.0
    units     mmol/kgw
    pH        8.10
    Ca        3.40
    C(4)      5.95 charge
    Na        5.95
    Cl        6.80
END
USE solution 1
REACTION_TEMPERATURE 1
    {T_c:.4f}
EQUILIBRIUM_PHASES 1
    Calcite 0.0 10.0
END
"""
    ip.run_string(inp)
    if ip.get_error_string():
        sys.exit("equilibration failed:\n" + ip.get_error_string())
    arr = ip.get_selected_output_array()
    hdr, row = list(arr[0]), arr[-1]
    d = dict(zip(hdr, row))
    ca_key = [k for k in hdr if k.startswith("Ca(")][0]
    return (d[ca_key], d["Calcite_ppt_mmol"], d["SolnVol_L"])


def main():
    print("=" * 118)
    print("THE SHERWOOD CHECK on the base legs (declared calibration, no shear "
          "factor, pm_anchor)")
    print(f"nu = {NU:.4e} m2/s, constant (transport const, mu {MU_F} Pa s, "
          f"rho {RHO_F} kg/m3); D_h = {D_H*1000:.0f} mm; bulk calcium "
          f"{C_BULK:.6f} mol/m3")
    print(f"D_Ca(298.15 K) = {D_REF:.3e} m2/s, scaled by the "
          f"Stokes-Einstein factor of fluid/cEqn.H")
    print("=" * 118)

    rows = []
    for u, case, meas_wet in LEGS:
        d = pma.collect(case)
        if d.get("status") != "ok":
            sys.exit(f"{case}: {d.get('status')}")
        rate = d["rate"]
        tw = d["T_mean"]
        cw = d["c_wall_mean"]
        j = rate / M_CACO3
        dc = C_BULK - cw
        km_eff = j / dc
        re = u * D_H / NU
        rows.append(dict(u=u, case=case, meas_wet=meas_wet, rate=rate, tw=tw,
                         cw=cw, j=j, dc=dc, km_eff=km_eff, re=re,
                         depl=d["ca_depletion_pct"], om=d["omega_wall_mean"]))

    print()
    print("What the model delivers")
    hdr = (f"  {'U m/s':>6s} {'Re(D_h)':>8s} {'T_w C':>7s} "
           f"{'rate kg/(m2 s)':>15s} {'J mol/(m2 s)':>13s} "
           f"{'c_wall mol/m3':>14s} {'c_b - c_w':>10s} "
           f"{'k_m,eff m/s':>12s}")
    print(hdr)
    print("  " + "-" * (len(hdr) - 2))
    for r in rows:
        print(f"  {r['u']:6.2f} {r['re']:8.0f} {r['tw']-273.15:7.3f} "
              f"{r['rate']:15.6e} {r['j']:13.6e} {r['cw']:14.6f} "
              f"{r['dc']:10.6f} {r['km_eff']:12.5e}")

    for basis in ("bulk", "wall"):
        print()
        print(f"Against the correlations on {basis}-temperature properties")
        hdr = (f"  {'U m/s':>6s} {'T K':>7s} {'D_Ca m2/s':>11s} {'Sc':>8s} "
               f"{'Sh CC':>8s} {'k_m CC m/s':>11s} {'ours/CC':>8s} "
               f"{'Sh BH':>8s} {'k_m BH m/s':>11s} {'ours/BH':>8s}")
        print(hdr)
        print("  " + "-" * (len(hdr) - 2))
        for r in rows:
            T = T_BULK if basis == "bulk" else r["tw"]
            dd = d_ca(T)
            sc = NU / dd
            scc, sbh = sh_chilton(r["re"], sc), sh_berger(r["re"], sc)
            kcc, kbh = scc * dd / D_H, sbh * dd / D_H
            r[f"k_cc_{basis}"], r[f"k_bh_{basis}"] = kcc, kbh
            r[f"D_{basis}"], r[f"Sc_{basis}"] = dd, sc
            print(f"  {r['u']:6.2f} {T:7.2f} {dd:11.4e} {sc:8.1f} "
                  f"{scc:8.2f} {kcc:11.4e} {r['km_eff']/kcc:8.4f} "
                  f"{sbh:8.2f} {kbh:11.4e} {r['km_eff']/kbh:8.4f}")

    print()
    print("The pure-diffusion ceiling: a closed parcel of the base water taken "
          "to the plate-mean wall temperature")
    print("and equilibrated with calcite, carried to the wall at the "
          "correlation coefficient on wall-temperature properties")
    hdr = (f"  {'U m/s':>6s} {'T_w C':>7s} {'c_eq mol/m3':>12s} "
           f"{'calcite ppt mmol':>17s} {'c_b - c_eq':>11s} "
           f"{'ceiling CC wet':>15s} {'measured wet':>13s} {'CC/meas':>8s} "
           f"{'ceiling BH wet':>15s} {'BH/meas':>8s}")
    print(hdr)
    print("  " + "-" * (len(hdr) - 2))
    for r in rows:
        ca_molal, ppt_mmol, vol = c_eq_wall(r["tw"] - 273.15)
        ceq = ca_molal * 1000.0 / vol           # mol/kgw -> mol/m3 of solution
        dce = C_BULK - ceq
        cc = r["k_cc_wall"] * dce * M_CACO3 * WET * 1e6
        bh = r["k_bh_wall"] * dce * M_CACO3 * WET * 1e6
        r.update(ceq=ceq, ppt_mmol=ppt_mmol, ceil_cc=cc, ceil_bh=bh)
        print(f"  {r['u']:6.2f} {r['tw']-273.15:7.3f} {ceq:12.6f} "
              f"{ppt_mmol:17.4f} {dce:11.6f} {cc:15.4f} {r['meas_wet']:13.2f} "
              f"{cc/r['meas_wet']:8.3f} {bh:15.4f} {bh/r['meas_wet']:8.3f}")

    # --- batch E, the ceiling measured rather than correlated ----------
    _s = importlib.util.spec_from_file_location(
        "pmc_post", os.path.join(HERE, "post.py"))
    pmc = importlib.util.module_from_spec(_s)
    sys.modules["pmc_post"] = pmc
    _s.loader.exec_module(pmc)

    E_LEGS = [("ce100_v020", 0.20, 7.40, "100"),
              ("ce1000_v020", 0.20, 7.40, "1000"),
              ("ce1000_v040", 0.40, 0.40, "1000"),
              ("ce1000_v027_q576", 0.27, 5.60, "1000")]
    print()
    print("Batch E: the ceiling measured by driving the rate law far above the "
          "surface kinetics")
    hdr = (f"  {'leg':20s} {'A_r x':>6s} {'U m/s':>6s} "
           f"{'rate kg/(m2 s)':>15s} {'wet':>9s} {'of measured':>12s} "
           f"{'Omega_w':>8s} {'c_wall mol/m3':>14s} {'depletion':>10s} "
           f"{'k_m,eff m/s':>12s} {'linearity':>10s}")
    print(hdr)
    print("  " + "-" * (len(hdr) - 2))
    got = {}
    for case, u, meas, mult in E_LEGS:
        d = pmc.collect(case)
        if d.get("status") != "ok":
            print(f"  {case:20s} {mult:>6s} {u:6.2f}  {d.get('status')}")
            continue
        km = (d["rate"] / M_CACO3) / (C_BULK - d["c_wall_mean"])
        got[case] = d
        print(f"  {case:20s} {mult:>6s} {u:6.2f} {d['rate']:15.6e} "
              f"{d['rate_wet']*1e6:9.4f} {d['rate_wet']*1e6/meas:12.3f} "
              f"{d['omega_wall_mean']:8.3f} {d['c_wall_mean']:14.6f} "
              f"{d['ca_depletion_pct']:9.2f} % {km:12.4e} "
              f"{d['lin_ratio']:10.6f}")

    a, b = got.get("ce100_v020"), got.get("ce1000_v020")
    if a and b:
        print()
        print(f"  The 100 and 1000 legs at 0.20 m/s DO NOT agree: "
              f"{b['rate']/a['rate']:.4f} between them, an elasticity of "
              f"{math.log(b['rate']/a['rate'])/math.log(10):.4f} in A_r,")
        print(f"  so the 1000 leg has approached the ceiling without reaching "
              f"it.  Its plate-mean wall saturation ratio is "
              f"{b['omega_wall_mean']:.3f} against the base leg's "
              f"{pmc.collect('base_v020')['omega_wall_mean']:.3f},")
        print(f"  and the flux the wall would carry at calcite equilibrium on "
              f"the same coefficient is ")
        ceq = [r for r in rows if r["u"] == 0.20][0]["ceq"]
        km_b = (b["rate"] / M_CACO3) / (C_BULK - b["c_wall_mean"])
        eq_flux = km_b * (C_BULK - ceq) * M_CACO3 * WET * 1e6
        print(f"  {eq_flux:.4f} x 1e-6 wet, {eq_flux/7.40:.3f} of the measured "
              f"7.40, which brackets the ceiling from above.")

    c, e = got.get("ce1000_v020"), got.get("ce1000_v040")
    if c and e:
        print()
        print(f"  The velocity ratio AT the ceiling, "
              f"rate(0.40)/rate(0.20) = {e['rate']/c['rate']:.4f}, against the "
              f"measured 0.0541 and the declared set's 0.5177.")
        print(f"  Driving the case into transport limitation moves the "
              f"velocity dependence towards one, away from the measurement.")

    print()
    print(f"  The Stokes-Einstein fit inside D(T) carries a reference "
          f"viscosity of 8.9e-4 Pa s at 25 C, against the {MU_F} the momentum "
          f"equation holds")
    print(f"  at every temperature.  At 64.44 C that fit implies "
          f"{mu_implied(337.594):.4e} Pa s, so the solver's nu is "
          f"{NU/(mu_implied(337.594)/RHO_F):.2f} times the water value there "
          f"and every Sc and Re above carries that.")


if __name__ == "__main__":
    main()
