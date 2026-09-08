#!/usr/bin/env python3
"""
The chemistry-off flow and heat check for the rebuilt Paakkonen anchor.

The anchor's calibration ties a rate constant to a driving force computed from
a flow and thermal field.  This reads that field on the rebuilt geometry with
the wall reaction switched off and sets it against the closed-form and
correlation results for turbulent channel flow, so that a later disagreement in
the deposition rate can be read as chemistry rather than hydrodynamics.

Bands are declared before the run, in the specification's section 4.1 for the
0.18 m/s check and in its section 11 for the 0.20 m/s check that replaced it
when the velocity set moved to the 2012 values:

    velocity   plate-mean wall T   maximum wall T   y+ max   bulk rise
    0.18 m/s   60 to 75 C          below 87 C       below 1  0.692 K +/- 5 %
    0.20 m/s   57 to 72 C          below 87 C       below 1  0.623 K +/- 5 %

The 0.20 m/s temperature band is the 0.18 m/s band carried across on the two
quantities that set it: the fully developed wall-to-bulk difference falls from
48.90 to 44.34 K, and the thermal entrance enhancement measured at 0.18 m/s is
1.306.

Correlations are evaluated on the hydraulic diameter of the meshed
two-dimensional domain, Dh = 2H = 38 mm, which is the basis V-20 uses; the
test section's own Reynolds label rests on its duct diameter of 30 mm and both are
reported.

    python3 flow_check.py [case]
"""

import importlib.util
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
STUDY = os.path.abspath(os.path.join(HERE, "..", "m1a_mesh_study"))

_spec = importlib.util.spec_from_file_location(
    "m1a_post", os.path.join(STUDY, "post.py"))
mp = importlib.util.module_from_spec(_spec)
sys.modules["m1a_post"] = mp
_spec.loader.exec_module(mp)

RHO, MU, CP, KF = 996.0, 8.0e-4, 4182.0, 0.616
NU = MU / RHO
PR = MU * CP / KF
DH = 0.038          # 2H, the meshed domain's hydraulic diameter
DH_RIG = 0.030      # the test section's duct diameter, for its Reynolds label
H_CHANNEL = 0.019
L_PLATE = 0.200
Q = 49300.0
T_IN = 303.0
NW, SEG_FRAC = 30, 0.35

BANDS = {
    0.18: {"T_mean_C": (60.0, 75.0), "T_max_C": (None, 87.0),
           "yplus_max": (None, 1.0), "bulk_rise_K": (0.692 * 0.95,
                                                     0.692 * 1.05)},
    0.20: {"T_mean_C": (57.0, 72.0), "T_max_C": (None, 87.0),
           "yplus_max": (None, 1.0), "bulk_rise_K": (0.6229 * 0.95,
                                                     0.6229 * 1.05)},
}
CASE_VELOCITY = {"flow_v018": 0.18, "flow_v020": 0.20}


def first_cell():
    seg = SEG_FRAC * H_CHANNEL
    r = 50.0 ** (1.0 / (NW - 1))
    return seg * (r - 1.0) / (r ** NW - 1.0)


def correlations(u):
    re = u * DH / NU
    f_p = (0.790 * math.log(re) - 1.64) ** -2
    f_b = 0.316 * re ** -0.25
    cf = f_p / 4.0
    utau = u * math.sqrt(cf / 2.0)
    nu_g = ((f_p / 8.0) * (re - 1000.0) * PR
            / (1.0 + 12.7 * math.sqrt(f_p / 8.0) * (PR ** (2.0 / 3.0) - 1.0)))
    nu_db = 0.023 * re ** 0.8 * PR ** 0.4
    h = nu_g * KF / DH
    return dict(Re=re, Re_rig=u * DH_RIG / NU, f_petukhov=f_p, f_blasius=f_b,
                Cf=cf, tau_w=0.5 * RHO * cf * u * u, u_tau=utau, Nu_G=nu_g,
                Nu_DB=nu_db, h=h, dT_fd=Q / h,
                yplus_first=0.5 * first_cell() * utau / NU)


def bulk_rise(u):
    return Q * L_PLATE / (RHO * u * H_CHANNEL * CP)


def main():
    case = sys.argv[1] if len(sys.argv) > 1 else "flow_v020"
    path = os.path.join(HERE, case)
    u = CASE_VELOCITY[case]
    bands = BANDS[u]
    ref = correlations(u)

    idx, xs = mp.wall_row(path)
    if not idx:
        sys.exit(f"{case}: no cell centres; run the case first")
    t, tf = mp.field_at(path, None, "T")
    _, uf = mp.field_at(path, None, "U")
    uf = mp.read_vector_field(os.path.join(path, f"{t:g}", "fluid", "U"))
    if tf is None or uf is None:
        sys.exit(f"{case}: no field written")

    tw = [tf[i] for i in idx]
    dy1 = first_cell()
    yp, tau = [], []
    for i in idx:
        mag = math.hypot(uf[i][0], uf[i][1])
        tw_local = MU * mag / (0.5 * dy1)
        tau.append(tw_local)
        yp.append(dy1 * math.sqrt(tw_local / RHO) / NU)

    cy = mp.read_field(os.path.join(path, f"{t:g}", "fluid", "Cy"))
    cx = mp.read_field(os.path.join(path, f"{t:g}", "fluid", "Cx"))
    xmax = max(cx)
    out_idx = [i for i, x in enumerate(cx) if abs(x - xmax) < 1e-12]
    in_idx = [i for i, x in enumerate(cx) if abs(x - min(cx)) < 1e-12]

    # Mixing-cup temperature: mass-flux weighted over the column, so the
    # face area of each cell has to enter.  The mesh is one cell thick and
    # uniform in x, so the face area is proportional to the cell volume, which
    # the writeCellVolumes function object supplies.  The controlDict function
    # object weightedAreaAverage(phi) weights by phi and by area together and
    # therefore over-weights the large core cells of a graded mesh; it is a
    # convergence monitor here and not the reported rise.
    vol = mp.read_field(os.path.join(path, f"{t:g}", "fluid", "V"))
    if vol is None:
        sys.exit(f"{case}: no cell volumes; run\n  postProcess -region fluid "
                 f"-func writeCellVolumes -latestTime\nin the case first")

    def mixing_cup(sel):
        num = sum(tf[i] * uf[i][0] * vol[i] for i in sel)
        den = sum(uf[i][0] * vol[i] for i in sel)
        return num / den

    t_out, t_in = mixing_cup(out_idx), mixing_cup(in_idx)

    res = {
        "T_mean_C": sum(tw) / len(tw) - 273.15,
        "T_max_C": max(tw) - 273.15,
        "T_min_C": min(tw) - 273.15,
        "yplus_mean": sum(yp) / len(yp),
        "yplus_max": max(yp),
        "tau_w_mean": sum(tau) / len(tau),
        "tau_w_max": max(tau),
        "bulk_rise_K": t_out - t_in,
    }

    print("=" * 84)
    print(f"Flow and heat check, {case}, chemistry off, t = {t:g} s")
    print(f"U = {u} m/s; Re = {ref['Re']:.0f} on 2H = 38 mm, "
          f"{ref['Re_rig']:.0f} on the test section's 30 mm; Pr = {PR:.3f}")
    print("=" * 84)
    print("Correlation references (declared before the run):")
    print(f"  Petukhov Darcy friction factor         {ref['f_petukhov']:.5f}")
    print(f"  Blasius Darcy friction factor          {ref['f_blasius']:.5f}")
    print(f"  Fanning Cf                             {ref['Cf']:.5f}")
    print(f"  wall shear 0.5 rho Cf U^2              {ref['tau_w']:.5f} Pa")
    print(f"  friction velocity                      {ref['u_tau']:.5f} m/s")
    print(f"  y+ at the first cell centre            {ref['yplus_first']:.4f}")
    print(f"  Gnielinski Nu (fully developed)        {ref['Nu_G']:.2f}")
    print(f"  Dittus-Boelter Nu                      {ref['Nu_DB']:.2f}")
    print(f"  h from Gnielinski                      {ref['h']:.1f} W/(m2 K)")
    print(f"  fully developed wall-to-bulk q''/h     {ref['dT_fd']:.2f} K "
          f"(wall {T_IN - 273.15 + ref['dT_fd']:.2f} C)")
    print(f"  bulk rise over the plate               {bulk_rise(u):.4f} K")
    print()
    print("Simulation:")
    print(f"  plate-mean wall temperature            {res['T_mean_C']:.3f} C")
    print(f"  maximum wall temperature               {res['T_max_C']:.3f} C")
    print(f"  minimum wall temperature               {res['T_min_C']:.3f} C")
    print(f"  y+ mean / maximum                      {res['yplus_mean']:.4f} "
          f"/ {res['yplus_max']:.4f}")
    print(f"  wall shear mean / maximum              "
          f"{res['tau_w_mean']:.5f} / {res['tau_w_max']:.5f} Pa")
    print(f"  bulk rise inlet to outlet              "
          f"{res['bulk_rise_K']:.4f} K")
    print()
    enh = ref['dT_fd'] / (res['T_mean_C'] - (T_IN - 273.15))
    print(f"  entrance enhancement q''/h over the measured mean difference: "
          f"{enh:.3f}")
    print(f"  wall shear against Petukhov: "
          f"{res['tau_w_mean']/ref['tau_w']:.4f}")
    print()
    print("Bands (specification section 4.1, declared before the run):")
    ok = True
    for key, (lo, hi) in bands.items():
        v = res[key]
        good = (lo is None or v >= lo) and (hi is None or v <= hi)
        ok = ok and good
        rng = (f"{lo:.4f} to {hi:.4f}" if lo is not None else f"below {hi:.2f}")
        print(f"  {key:24s} {v:10.4f}   band {rng:20s} "
              f"{'PASS' if good else 'FAIL'}")
    print()
    print(f"Overall: {'all bands met' if ok else 'at least one band missed'}")
    print()
    print("Context: the mesh study's level 2 gives a plate mean of 81.9 C at "
          "0.127 m/s with a\nmaximum of 91.67 C (ADR-088, w03t_reanchor_c); "
          "the test section's stated surface temperature\nrange across its whole matrix "
          "is 60 to 87 C (Paakkonen 2015 section 3.1).")


if __name__ == "__main__":
    main()
