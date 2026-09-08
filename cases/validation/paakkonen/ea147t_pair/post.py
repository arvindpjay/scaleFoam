#!/usr/bin/env python3
"""
EA147T pair post-processing: the Reynolds ratio and its Arrhenius reference.

The rate is measured exactly as the mesh study measures it -- the slope of the
plate-averaged areal deposit between the endpoints of the 605 to 1205 s window,
from the calciteIntegral function object and the wall area, with the kinetic
reactant's initial charge removed by taking a slope rather than an integral
divided by elapsed time.  The readers and the metric are imported from
../m1a_mesh_study/post.py rather than restated here, so the two families cannot
drift apart.

What this script adds is the temperature side of the comparison.  The rate law
is A_r exp(-Ea/(R T)) (Omega - 1)^n evaluated cell by cell, and with
chemistryTemperature at its default the T it is handed is the temperature at the
wall-adjacent fluid cell centre (phreeqcStep.H packs T[globalI] with a zero
correction on a bare face).  So the wall temperature of a run is a field over
the hundred reacting cells, not a single number, and the pure-Arrhenius
reference ratio depends on which summary of that field is used.  Three are
reported: the plate mean, the deposit-weighted mean, and the maximum.  The plate
mean is the primary one and the others bound it.

    python3 post.py            # the pair: table, ratio, results.csv, ratio.csv
    python3 post.py re6000     # one case only, used while A_r is being landed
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

R_GAS = 8.314           # J/(mol K)
E_A = 147700.0          # J/mol, this pair
E_A_REF = 54000.0       # J/mol, the mesh study's own pair
NW = 30                 # wall-segment cells: level 2 of the mesh study

RUNS = ["re6000", "re12000"]

# References, all on the 605 to 1205 s window unless stated.
REF = {
    "measured, Paakkonen Fig. 5": 0.054,
    "reset basis, 147.7 kJ/mol (ADR-067)": 0.207,
    "transported basis, 54 kJ/mol (ADR-085)": 0.361,
}
# The wall temperatures the earlier pair's Arrhenius reference was formed on.
T_ADR085 = (355.75, 334.15)      # K, 82.6 and 61.0 deg C


def arrhenius_ratio(t_hi_re, t_lo_re, ea):
    """rate(Re 12000)/rate(Re 6000) from the rate law's exponential alone."""
    return math.exp(-ea / R_GAS * (1.0 / t_hi_re - 1.0 / t_lo_re))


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
    d["dy1"] = mp.first_cell(NW)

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
        growth = [(t1[i] - t0[i]) * d["dy1"] * mp.M_CACO3 for i in idx]
        d["profile"] = growth
        d["profile_x"] = xs
        d["peak_x"] = xs[max(range(len(growth)), key=lambda k: growth[k])]

    _, tf = mp.field_at(path, mp.WIN1, "T")
    if tf and len(tf) > 1:
        tw = [tf[i] for i in idx]
        d["T_mean"] = sum(tw) / len(tw)
        d["T_max"] = max(tw)
        d["T_min"] = min(tw)
        if growth and sum(growth) > 0:
            d["T_wtd"] = (sum(t * g for t, g in zip(tw, growth))
                          / sum(growth))
    _, om = mp.field_at(path, mp.WIN1, "Omega")
    if om and len(om) > 1:
        d["omega_wall_max"] = max(om[i] for i in idx)
        d["omega_wall_mean"] = sum(om[i] for i in idx) / len(idx)
    _, cw = mp.field_at(path, mp.WIN1, "C_Ca")
    if cw and len(cw) > 1:
        d["c_wall_mean"] = sum(cw[i] for i in idx) / len(idx)
    d["status"] = "ok"
    return d


def one(case):
    """One case, with its instantaneous rate interval by interval.  Used while
    A_r is being landed on the Re 6000 operating point, when the pair does not
    yet exist."""
    d = collect(case)
    print(f"case      {case}")
    print(f"status    {d.get('status')}")
    if d.get("status") != "ok":
        return
    print(f"rate      {d['rate']:.6e} kg/m2s over "
          f"{d['ta']:.0f} to {d['tb']:.0f} s   ({d['um_day']:.4f} um/day)")
    print(f"linearity {d.get('lin_ratio', float('nan')):.6f} max/min "
          f"inside the window")
    print(f"T_wall    mean {d.get('T_mean', float('nan')) - 273.15:.3f} C, "
          f"max {d.get('T_max', float('nan')) - 273.15:.3f} C")
    print(f"Omega_w   max {d.get('omega_wall_max', float('nan')):.3f}, "
          f"mean {d.get('omega_wall_mean', float('nan')):.3f}")
    print()
    s = mp.read_series(os.path.join(HERE, case), "calciteIntegral")
    area = d["area"]
    print("instantaneous rate, kg/m2s, interval by interval")
    for (t0, m0), (t1, m1) in zip(s[:-1], s[1:]):
        if t1 > t0:
            print(f"  {t0:7.1f} - {t1:7.1f}   "
                  f"{(m1 - m0) * mp.M_CACO3 / area / (t1 - t0):.6e}")


def main():
    if len(sys.argv) > 1:
        for c in sys.argv[1:]:
            one(c)
        return
    res = {c: collect(c) for c in RUNS}

    print("=" * 96)
    print(f"EA147T pair: Ea = {E_A:.0f} J/mol on the transported-excess "
          f"basis, window {mp.WIN0:.0f} to {mp.WIN1:.0f} s")
    print("Rate = slope of the plate-averaged areal deposit between the "
          "window endpoints (../m1a_mesh_study/post.py).")
    print("=" * 96)
    hdr = (f"{'run':10s} {'rate [kg/m2s]':>15s} {'um/day':>10s} "
           f"{'lin max/min':>12s} {'T_w mean [C]':>13s} {'T_w max [C]':>12s} "
           f"{'Omega_w max':>12s} {'peak x [mm]':>12s}  status")
    print(hdr)
    print("-" * len(hdr))
    for c in RUNS:
        d = res[c]
        if d.get("status") != "ok":
            print(f"{c:10s} {'':>15s} {'':>10s} {'':>12s} {'':>13s} "
                  f"{'':>12s} {'':>12s} {'':>12s}  {d.get('status')}")
            continue
        print(f"{c:10s} {d['rate']:15.6e} {d['um_day']:10.4f} "
              f"{d.get('lin_ratio', float('nan')):12.6f} "
              f"{d.get('T_mean', float('nan')) - 273.15:13.3f} "
              f"{d.get('T_max', float('nan')) - 273.15:12.3f} "
              f"{d.get('omega_wall_max', float('nan')):12.3f} "
              f"{d.get('peak_x', float('nan')) * 1e3:12.2f}  ok")

    a, b = res["re6000"], res["re12000"]
    if a.get("status") != "ok" or b.get("status") != "ok":
        print("\nBoth halves of the pair are needed for the ratio; "
              "one is not available.")
        return

    rs = b["rate"] / a["rate"]
    print()
    print("=" * 96)
    print("REYNOLDS RATIO AND THE ARRHENIUS REFERENCE")
    print("=" * 96)
    print(f"solver ratio r_s = rate(Re 12000)/rate(Re 6000) = {rs:.5f}  "
          f"({b['rate']:.6e} / {a['rate']:.6e} kg/m2s)")
    print()
    print(f"{'wall temperature summary':28s} {'T(6000) [C]':>12s} "
          f"{'T(12000) [C]':>13s} {'r_A at 147.7':>13s} {'r_A at 54':>11s} "
          f"{'damping r_s/r_A':>16s}")
    rows = [("plate mean (primary)", "T_mean"),
            ("deposit-weighted mean", "T_wtd"),
            ("plate maximum", "T_max")]
    out = {}
    for label, key in rows:
        if key not in a or key not in b:
            continue
        ra = arrhenius_ratio(b[key], a[key], E_A)
        r54 = arrhenius_ratio(b[key], a[key], E_A_REF)
        out[key] = (a[key], b[key], ra, r54, rs / ra)
        print(f"{label:28s} {a[key]-273.15:12.3f} {b[key]-273.15:13.3f} "
              f"{ra:13.5f} {r54:11.5f} {rs/ra:16.3f}")
    ra085 = arrhenius_ratio(T_ADR085[1], T_ADR085[0], E_A)
    r54085 = arrhenius_ratio(T_ADR085[1], T_ADR085[0], E_A_REF)
    print(f"{'ADR-085 (82.6 / 61.0 C)':28s} {T_ADR085[0]-273.15:12.3f} "
          f"{T_ADR085[1]-273.15:13.3f} {ra085:13.5f} {r54085:11.5f} "
          f"{rs/ra085:16.3f}")

    print()
    print("Against the record:")
    for k, v in REF.items():
        print(f"  {k:44s} r_s = {v:.3f}")
    print(f"  {'this pair, 147.7 kJ/mol, transported basis':44s} "
          f"r_s = {rs:.3f}")

    with open(os.path.join(HERE, "results.csv"), "w") as fh:
        cols = ["case", "rate", "um_day", "lin_ratio", "T_mean", "T_wtd",
                "T_max", "T_min", "omega_wall_max", "omega_wall_mean",
                "c_wall_mean", "peak_x", "nwall", "nsamples", "t_last",
                "status"]
        fh.write(",".join(cols) + "\n")
        for c in RUNS:
            fh.write(",".join(str(res[c].get(k, "")) for k in cols) + "\n")
    with open(os.path.join(HERE, "ratio.csv"), "w") as fh:
        fh.write("basis,T_re6000_K,T_re12000_K,r_s,r_A_147700,r_A_54000,"
                 "damping\n")
        for label, key in rows:
            if key not in out:
                continue
            t6, t12, ra, r54, dm = out[key]
            fh.write(f"{label},{t6:.4f},{t12:.4f},{rs:.6f},{ra:.6f},"
                     f"{r54:.6f},{dm:.6f}\n")
        fh.write(f"ADR-085 temperatures,{T_ADR085[0]:.4f},{T_ADR085[1]:.4f},"
                 f"{rs:.6f},{ra085:.6f},{r54085:.6f},{rs/ra085:.6f}\n")
    print()
    print("wrote results.csv and ratio.csv")


if __name__ == "__main__":
    main()
