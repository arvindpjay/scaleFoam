#!/usr/bin/env python3
"""
Rebuilt Paakkonen anchor: post-processing for every leg.

The rate is measured exactly as the mesh study measures it, as the slope of the
plate-averaged areal deposit between the endpoints of the 605 to 1205 s window.
The readers and the metric are imported from ../m1a_mesh_study/post.py so that
the rebuilt family and the old one cannot drift apart.

Reported per leg, as the specification's section 4.8 lists it:

  * the rate on the CaCO3 basis, in kg/(m2 s) and in um/day of dense calcite;
  * the rate on the wet-layer basis, the CaCO3 figure times 5.48 (ADR-067),
    which is the basis Paakkonen 2016 Fig. 5 is drawn on;
  * the plate-mean, deposit-weighted and maximum wall temperature, each
    labelled with its basis, since the rate law's exponential acts on a field
    over the hundred reacting cells and no single number is the wall
    temperature;
  * wall saturation ratio, mean and maximum;
  * calcium along the wall row, inlet cell to outlet cell, and the depletion
    between them;
  * the linearity statistic over the window;
  * conservation of all six transported species over the whole run;
  * first-cell y+ and wall shear stress on the reacting wall;
  * the axial deposit profile's peak location.

    python3 post.py                 # every leg that has run, into results.csv
    python3 post.py d54_v018        # one leg, with its instantaneous rate
"""

import glob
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

WET_FACTOR = 5.48          # ADR-067: wet layer at porosity 0.93 over CaCO3
TARGET = 1.3468e-6         # kg/(m2 s), CaCO3 basis, ADR-067 Decision 1
LEVEL2_RATE = 2.8763681921734654e-07   # m1a_mesh_study/results.csv
NW = 30                    # wall-segment cells, held across the family

# Every leg of the family, in report order.  The base velocity set is the 2012
# one (specification section 11); the 0.18 to 0.35 m/s legs are the 2015
# relabelling, priced as a supplementary series.
BASE_RUNS = ["d54_v020", "d54_v027", "d54_v033", "d54_v040",
             "f147_v020", "f147_v027", "f147_v033", "f147_v040",
             "sym54_v020", "sym54_v027", "sym54_v033", "sym54_v040",
             "w1_v020", "w2_v020", "oldgeom_ref"]
LABEL2015_RUNS = ["d54_v018", "d54_v024", "d54_v029", "d54_v035"]
RUNS = BASE_RUNS + LABEL2015_RUNS

VELOCITY = {"v018": 0.18, "v020": 0.20, "v024": 0.24, "v027": 0.27,
            "v029": 0.29, "v033": 0.33, "v035": 0.35, "v040": 0.40}
RIG_LABEL = {0.20: "6000", 0.27: "8000", 0.33: "10000", 0.40: "12000",
             0.18: "6000 (2015)", 0.24: "8000 (2015)",
             0.29: "10000 (2015)", 0.35: "12000 (2015)"}

# Channel height and wall-segment fraction per leg, for the first-cell height.
GEOM = {"sym": (0.0095, 0.70), "old": (0.019, 0.35), "": (0.019, 0.35)}


def first_cell(case):
    if case.startswith("sym"):
        h, f = GEOM["sym"]
    else:
        h, f = GEOM[""]
    seg = f * h
    r = 50.0 ** (1.0 / (NW - 1))
    return seg * (r - 1.0) / (r ** NW - 1.0)


def conservation(case):
    """First and last row of the species conservation check, as a percentage
    change over the whole run."""
    p = os.path.join(case, "conservationCheck_fluid.dat")
    if not os.path.exists(p):
        return {}
    head, rows = None, []
    for line in open(p):
        if line.startswith("#"):
            head = line.lstrip("#").split()
            continue
        if line.strip():
            rows.append([float(v) for v in line.split()])
    if head is None or len(rows) < 2:
        return {}
    out = {}
    for j, name in enumerate(head):
        if not name.startswith("C_"):
            continue
        name = name.split("_total")[0]
        a, b = rows[0][j], rows[-1][j]
        if a != 0:
            out[name] = (b - a) / a * 100.0
    return out


def collect(case):
    d = {"case": case}
    path = os.path.join(HERE, case)
    if not os.path.isdir(path):
        d["status"] = "missing"
        return d
    area = mp.wall_area(path)
    if area is None:
        d["status"] = "no wallArea output"
        return d
    d["area"] = area
    dy1 = first_cell(case)
    d["dy1"] = dy1

    s = mp.read_series(path, "calciteIntegral")
    d["nsamples"] = len(s)
    d["t_last"] = s[-1][0] if s else None
    r = mp.windowed_rate(s, area, mp.WIN0, mp.WIN1)
    if r is None:
        d["status"] = (f"window {mp.WIN0:.0f}-{mp.WIN1:.0f} s not covered "
                       f"(last sample {d['t_last']})")
        return d
    d["rate"], d["ta"], d["tb"] = r
    d["um_day"] = d["rate"] * mp.DAY / mp.RHO_CALCITE * 1e6
    d["rate_wet"] = d["rate"] * WET_FACTOR
    d["ratio_target"] = d["rate"] / TARGET
    lin = mp.linearity(s, area, mp.WIN0, mp.WIN1)
    if lin:
        d["lin_ratio"], d["lin_mean"] = lin

    idx, xs = mp.wall_row(path)
    if not idx:
        d["status"] = "no cell centres"
        return d
    d["nwall"] = len(idx)

    _, t1 = mp.field_at(path, mp.WIN1, "calciteMoles")
    _, t0 = mp.field_at(path, mp.WIN0, "calciteMoles")
    growth = None
    if t1 and t0 and len(t1) > 1 and len(t0) > 1:
        growth = [(t1[i] - t0[i]) * dy1 * mp.M_CACO3 for i in idx]
        d["peak_x"] = xs[max(range(len(growth)), key=lambda k: growth[k])]

    _, tf = mp.field_at(path, mp.WIN1, "T")
    if tf and len(tf) > 1:
        tw = [tf[i] for i in idx]
        d["T_mean"] = sum(tw) / len(tw)
        d["T_max"] = max(tw)
        d["T_min"] = min(tw)
        if growth and sum(growth) > 0:
            d["T_wtd"] = sum(t * g for t, g in zip(tw, growth)) / sum(growth)
    _, om = mp.field_at(path, mp.WIN1, "Omega")
    if om and len(om) > 1:
        d["omega_wall_max"] = max(om[i] for i in idx)
        d["omega_wall_mean"] = sum(om[i] for i in idx) / len(idx)
    _, cw = mp.field_at(path, mp.WIN1, "C_Ca")
    if cw and len(cw) > 1:
        row = [cw[i] for i in idx]
        d["c_wall_mean"] = sum(row) / len(row)
        d["c_wall_in"], d["c_wall_out"] = row[0], row[-1]
        d["ca_depletion_pct"] = (row[0] - row[-1]) / row[0] * 100.0

    yp = mp.wall_yplus(path, idx, dy1, mp.WIN1)
    if yp:
        d["yplus_mean"] = sum(yp) / len(yp)
        d["yplus_max"] = max(yp)
        d["tau_w_mean"] = sum(mp.RHO_F * (y * mp.MU_F / mp.RHO_F / dy1) ** 2
                              for y in yp) / len(yp)

    for k, v in conservation(path).items():
        d[f"cons_{k}_pct"] = v
    d["status"] = "ok"
    return d


COLS = ["case", "rate", "rate_wet", "um_day", "ratio_target", "lin_ratio",
        "T_mean", "T_wtd", "T_max", "T_min", "omega_wall_mean",
        "omega_wall_max", "c_wall_in", "c_wall_out", "ca_depletion_pct",
        "yplus_mean", "yplus_max", "tau_w_mean", "peak_x", "area", "dy1",
        "nwall", "nsamples", "t_last", "ta", "tb",
        "cons_C_Ca_pct", "cons_C_C4_pct", "cons_C_Na_pct", "cons_C_Cl_pct",
        "cons_C_Hex_pct", "cons_C_Oex_pct", "status"]


def one(case):
    d = collect(case)
    print(f"case      {case}")
    print(f"status    {d.get('status')}")
    if d.get("status") != "ok":
        return
    print(f"rate      {d['rate']:.6e} kg/m2s CaCO3 over {d['ta']:.0f} to "
          f"{d['tb']:.0f} s   ({d['um_day']:.4f} um/day dense)")
    print(f"          {d['rate_wet']:.6e} kg/m2s wet layer   "
          f"({d['ratio_target']:.4f} of the target)")
    print(f"linearity {d.get('lin_ratio', float('nan')):.6f} max/min")
    print(f"T_wall    plate mean {d.get('T_mean', float('nan'))-273.15:.3f} C, "
          f"deposit-weighted {d.get('T_wtd', float('nan'))-273.15:.3f} C, "
          f"max {d.get('T_max', float('nan'))-273.15:.3f} C")
    print(f"Omega_w   mean {d.get('omega_wall_mean', float('nan')):.3f}, "
          f"max {d.get('omega_wall_max', float('nan')):.3f}")
    print(f"Ca wall   {d.get('c_wall_in', float('nan')):.4f} to "
          f"{d.get('c_wall_out', float('nan')):.4f} mol/m3 "
          f"({d.get('ca_depletion_pct', float('nan')):.2f} % depletion)")
    print(f"y+        mean {d.get('yplus_mean', float('nan')):.4f}, "
          f"max {d.get('yplus_max', float('nan')):.4f}")
    cons = {k: v for k, v in d.items() if k.startswith("cons_")}
    if cons:
        print("conservation, % over the whole run:")
        for k, v in cons.items():
            print(f"    {k[5:-4]:8s} {v:+.4f}")
    print()
    s = mp.read_series(os.path.join(HERE, case), "calciteIntegral")
    print("instantaneous rate, kg/m2s CaCO3, interval by interval")
    for (t0, m0), (t1, m1) in zip(s[:-1], s[1:]):
        if t1 > t0:
            print(f"  {t0:7.1f} - {t1:7.1f}   "
                  f"{(m1 - m0) * mp.M_CACO3 / d['area'] / (t1 - t0):.6e}")


def main():
    if len(sys.argv) > 1:
        for c in sys.argv[1:]:
            one(c)
        return
    res = {c: collect(c) for c in RUNS}

    print("=" * 118)
    print("Rebuilt Paakkonen anchor: rates on the 605 to 1205 s window, "
          "slope of the plate-averaged areal deposit")
    print(f"Target (ADR-067): {TARGET:.4e} kg/(m2 s) CaCO3 = "
          f"{TARGET*WET_FACTOR:.4e} wet layer = 42.9 um/day dense, +/- 15 %")
    print("=" * 118)
    hdr = (f"{'run':12s} {'rate CaCO3':>13s} {'rate wet':>12s} {'um/day':>9s} "
           f"{'of target':>10s} {'T_w mean C':>11s} {'T_w max C':>10s} "
           f"{'Om_w mean':>10s} {'Ca dep %':>9s} {'lin':>9s}  status")
    print(hdr)
    print("-" * len(hdr))
    for c in RUNS:
        d = res[c]
        if d.get("status") != "ok":
            print(f"{c:12s} {'':>13s} {'':>12s} {'':>9s} {'':>10s} {'':>11s} "
                  f"{'':>10s} {'':>10s} {'':>9s} {'':>9s}  {d.get('status')}")
            continue
        print(f"{c:12s} {d['rate']:13.6e} {d['rate_wet']:12.5e} "
              f"{d['um_day']:9.4f} {d['ratio_target']:10.4f} "
              f"{d.get('T_mean', float('nan'))-273.15:11.3f} "
              f"{d.get('T_max', float('nan'))-273.15:10.3f} "
              f"{d.get('omega_wall_mean', float('nan')):10.3f} "
              f"{d.get('ca_depletion_pct', float('nan')):9.2f} "
              f"{d.get('lin_ratio', float('nan')):9.6f}  ok")

    def ratio(a, b):
        if res[a].get("status") == "ok" and res[b].get("status") == "ok":
            return res[a]["rate"] / res[b]["rate"]
        return None

    print()
    print("=" * 118)
    print("TARGET T2: the velocity dependence, rate(0.40 m/s) / rate(0.20 m/s)")
    print("=" * 118)
    print(f"  measured, Paakkonen 2016 Fig. 5, 50 kW/m2 panel      "
          f"0.40 / 7.40 = 0.054")
    for label, a, b in (("declared calibration, Ea 54 kJ/mol",
                         "d54_v040", "d54_v020"),
                        ("anchor-fitted, Ea 147.7 kJ/mol",
                         "f147_v040", "f147_v020"),
                        ("symmetry bound, Ea 54 kJ/mol",
                         "sym54_v040", "sym54_v020"),
                        ("2015 labels, Ea 54 kJ/mol, 0.35 over 0.18 m/s",
                         "d54_v035", "d54_v018")):
        r = ratio(a, b)
        if r is not None:
            print(f"  {label:52s} {r:.4f}")

    print()
    print("BOUNDS, as ratios to the base leg d54_v020")
    for label, c in (("symmetry, both walls heated", "sym54_v020"),
                     ("closed recipe water", "w1_v020"),
                     ("open-air equilibrated water", "w2_v020"),
                     ("2015 label at 0.18 m/s", "d54_v018")):
        r = ratio(c, "d54_v020")
        if r is not None:
            print(f"  {label:52s} {r:.4f}")

    if res["oldgeom_ref"].get("status") == "ok":
        r = res["oldgeom_ref"]["rate"]
        print()
        print(f"REFERENCE LEG against the mesh study's level 2 "
              f"({LEVEL2_RATE:.6e} kg/(m2 s)):")
        print(f"  oldgeom_ref {r:.6e}, "
              f"{(r/LEVEL2_RATE - 1)*100:+.3f} %")

    with open(os.path.join(HERE, "results.csv"), "w") as fh:
        fh.write(",".join(COLS) + "\n")
        for c in RUNS:
            fh.write(",".join(str(res[c].get(k, "")) for k in COLS) + "\n")
    print()
    print("wrote results.csv")


if __name__ == "__main__":
    main()
