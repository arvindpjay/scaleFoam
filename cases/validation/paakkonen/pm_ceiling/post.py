#!/usr/bin/env python3
"""
pm_ceiling: post-processing for the shear-factor legs and the ceiling ladder.

The rate and every field statistic are read by track M0's own reader, imported
from ../pm_anchor/post.py, so the two families cannot drift apart: the metric is
the slope of the plate-averaged areal deposit on the 605 to 1205 s window, on
the CaCO3 basis, with the wet-layer figure at 5.48 times that (ADR-067).

What this file adds is the reporting the work order asks for:

  * the target-T2 table for batch A, each velocity carrying the measured point
    and its bound, the value and the ratio for each calibration with and
    without the factor, whether it sits inside the bound, and the end ratio
    against the measured 0.054;
  * the exponent sweep as rate against m, with the m that closes T2 on the
    declared calibration by interpolation;
  * the worked-example rates against their target;
  * the ceiling ladder as a rate ratio to the base leg, one row per lever;
  * batch D, the pre-exponential landed on the 0.27 to 0.40 m/s series rather
    than on the suspect 0.20 m/s point, with and without the shear factor, and
    the flux and worked-example legs run at the two landed values;
  * the factor each leg actually applied, read from the leg's own log, since
    the computed wall shear is what the solver used.

    python3 post.py                 # every leg that has run, into results.csv
    python3 post.py sf_d54_v040     # one leg, with its instantaneous rate
"""

import importlib.util
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ANCHOR = os.path.abspath(os.path.join(HERE, "..", "pm_anchor"))

_spec = importlib.util.spec_from_file_location(
    "pma_post", os.path.join(ANCHOR, "post.py"))
pma = importlib.util.module_from_spec(_spec)
sys.modules["pma_post"] = pma
_spec.loader.exec_module(pma)
mp = pma.mp

# The reader walks pma.HERE, so it is pointed here; every leg's first cell is
# supplied by the table below because one leg refines the wall-normal mesh.
pma.HERE = HERE

WET = pma.WET_FACTOR
TARGET = pma.TARGET                    # kg/(m2 s) CaCO3 at 0.20 m/s, 49.3 kW/m2

# dy1 per leg [m].  Level 2 everywhere except the level-3 mesh leg, whose value
# is the anchor generator's own first_cell on a 60-cell wall segment.
DY1_L2 = 1.70823879181607e-05
DY1_L3 = 8.695393e-06
DY1 = {"mesh_l3": DY1_L3}


def first_cell(case):
    return DY1.get(case, DY1_L2)


pma.first_cell = first_cell

VEL = {"v020": 0.20, "v027": 0.27, "v033": 0.33, "v040": 0.40}
RE_LABEL = {0.20: "6000", 0.27: "8000", 0.33: "10000", 0.40: "12000"}

BATCH_A = ["sf_d54_v020", "sf_d54_v027", "sf_d54_v033", "sf_d54_v040",
           "sf_f147_v020", "sf_f147_v027", "sf_f147_v033", "sf_f147_v040"]
BATCH_B = ["msw_d54_v040_m050", "msw_d54_v040_m187",
           "we_d54_v027_q576", "we_f147_v027_q576"]
LADDER = ["cd_dy1", "cd_3dy1", "sct_050", "sct_090", "sct_100",
          "mesh_l3", "ksp_3term", "dt_off", "sub_20mm"]
BATCH_C = ["base_v020"] + LADDER

# Batch D's legs carry pre-exponentials measured during the landing, so the
# generator records each one in d_legs.csv as it builds it and this file reads
# the roster from there.  Nothing about batch D is typed in twice.
D_LEDGER = os.path.join(HERE, "d_legs.csv")


def load_d_legs():
    """case -> dict(velocity, e_a, a_r, flux, shear_m, purpose), in build
    order."""
    out = {}
    if not os.path.exists(D_LEDGER):
        return out
    import csv as _csv
    with open(D_LEDGER) as fh:
        for r in _csv.DictReader(fh):
            out[r["case"]] = dict(
                velocity=float(r["velocity"]), e_a=int(r["e_a"]),
                a_r=r["a_r"], flux=float(r["flux"]),
                shear_m=(None if r["shear_m"] in ("None", "")
                         else float(r["shear_m"])),
                purpose=r["purpose"])
    return out


# Which attempt of each landing was accepted.  Every attempt keeps its own case
# directory, so the record carries the whole landing rather than only its last
# step; this file names the prefix each set's reported numbers come from.
D_ACCEPT = os.path.join(HERE, "d_landing.json")


def load_accepted():
    import json
    if not os.path.exists(D_ACCEPT):
        return {}
    return json.load(open(D_ACCEPT))


ACCEPTED = load_accepted()
D_LEGS = load_d_legs()
BATCH_D = list(D_LEGS)
RUNS = BATCH_A + BATCH_B + BATCH_C + BATCH_D

LEVER = {
    "base_v020": "none (the ladder base)",
    "cd_dy1": "chemistryDepth 17.0824 um, one first cell",
    "cd_3dy1": "chemistryDepth 51.2472 um, three first cells",
    "sct_050": "turbulent Schmidt number 0.5",
    "sct_090": "turbulent Schmidt number 0.9",
    "sct_100": "turbulent Schmidt number 1.0",
    "mesh_l3": "wall-normal mesh at level 3, dy1 8.6954 um",
    "ksp_3term": "three-term Ellis (1959) calcite line",
    "dt_off": "temperatureDependentD false",
    "sub_20mm": "20 mm substrate, 10 wall-normal cells",
}

M_EXPONENT = {"msw_d54_v040_m050": 0.5, "msw_d54_v040_m187": 1.87}

# Paakkonen 2016 Fig. 5, the 50 kW/m2 panel, experimental points and their
# plotted bounds, wet-layer basis in 1e-6 kg/(m2 s).
# writing/figures/data/paakkonen2016_fig5_digitised.csv
MEASURED_WET = {0.20: (7.40, 1.1), 0.27: (0.90, 0.3),
                0.33: (0.65, 0.35), 0.40: (0.40, 0.2)}

# The test section's worked example, Paakkonen 2012 Table 1: 0.267 m/s at 57.6 kW/m2.
WE_WET, WE_WET_BOUND = 5.6e-6, 1.0e-6

# Track M0's own legs, the reference every batch-A leg is read against.
M0 = {}


def load_m0():
    p = os.path.join(ANCHOR, "results.csv")
    if not os.path.exists(p):
        return
    rows = open(p).read().strip().split("\n")
    head = rows[0].split(",")
    for line in rows[1:]:
        v = line.split(",")
        d = dict(zip(head, v))
        if d.get("status") == "ok":
            M0[d["case"]] = {k: (float(x) if x not in ("", "ok") else x)
                             for k, x in d.items() if k != "case"}


def shear_from_log(case):
    """The wall shear and the factor the leg actually applied, from its own
    production log, and whether the clip ever bound."""
    p = os.path.join(HERE, case, "log.scaleFoam.phase2")
    if not os.path.exists(p):
        return {}
    pat = re.compile(r"Wall-shear factor: tau_w = \[([^,]+), ([^\]]+)\] Pa, "
                     r"f = \[([^,]+), ([^\]]+)\]")
    last, clipped = None, False
    with open(p) as fh:
        for line in fh:
            m = pat.search(line)
            if m:
                last = tuple(float(m.group(i)) for i in (1, 2, 3, 4))
                if "CLIPPED" in line:
                    clipped = True
    if last is None:
        return {}
    return dict(sf_tau_min=last[0], sf_tau_max=last[1],
                sf_f_min=last[2], sf_f_max=last[3], sf_clipped=clipped)


def collect(case):
    d = pma.collect(case)
    d.update(shear_from_log(case))
    return d


COLS = pma.COLS[:-1] + ["sf_tau_min", "sf_tau_max", "sf_f_min", "sf_f_max",
                        "sf_clipped", "status"]


def fmt(x, spec="10.4f"):
    return "-" if x is None else format(x, spec)


def table_a(res):
    print()
    print("=" * 128)
    print("TARGET T2, the velocity dependence at 49.3 kW/m2, against "
          "Paakkonen 2016 Fig. 5's 50 kW/m2 panel")
    print("Rates on the WET-LAYER basis (the basis Fig. 5 is drawn on); the "
          "CaCO3 figure is this divided by 5.48")
    print("=" * 128)
    hdr = (f"{'U m/s':>6s} {'Re':>6s} {'measured':>10s} {'bound':>8s} "
           f"{'d54 off':>10s} {'d54 on':>10s} {'f applied':>10s} "
           f"{'f147 off':>10s} {'f147 on':>10s} {'in bound':>18s}")
    print(hdr)
    print("-" * len(hdr))
    for u in (0.20, 0.27, 0.33, 0.40):
        tag = f"v{int(round(u*100)):03d}"
        meas, bnd = MEASURED_WET[u]
        row = [f"{u:6.2f} {RE_LABEL[u]:>6s} {meas:10.2f} {bnd:8.2f}"]
        inb = []
        for pre, lab in (("d54", "declared"), ("f147", "anchor-fitted")):
            off = M0.get(f"{pre}_{tag}", {}).get("rate_wet")
            on = res.get(f"sf_{pre}_{tag}", {}).get("rate_wet")
            fap = res.get(f"sf_{pre}_{tag}", {}).get("sf_f_max")
            row.append(f"{off*1e6:10.4f}" if off else f"{'-':>10s}")
            row.append(f"{on*1e6:10.4f}" if on else f"{'-':>10s}")
            if pre == "d54":
                row.append(f"{fap:10.4f}" if fap else f"{'-':>10s}")
            if on and abs(on * 1e6 - meas) <= bnd:
                inb.append(lab + " with factor")
            if off and abs(off * 1e6 - meas) <= bnd:
                inb.append(lab + " without")
        print(" ".join(row) + f" {', '.join(inb) if inb else 'none':>18s}")

    print()
    print("End ratio, rate(0.40 m/s) / rate(0.20 m/s), against the measured "
          "0.400 / 7.400 = 0.0541")
    for label, a, b, src in (
            ("declared calibration, no factor", "d54_v040", "d54_v020", M0),
            ("declared calibration, factor m = 1",
             "sf_d54_v040", "sf_d54_v020", res),
            ("anchor-fitted, no factor", "f147_v040", "f147_v020", M0),
            ("anchor-fitted, factor m = 1",
             "sf_f147_v040", "sf_f147_v020", res)):
        ra = src.get(a, {}).get("rate")
        rb = src.get(b, {}).get("rate")
        if ra and rb:
            r = ra / rb
            print(f"  {label:44s} {r:.4f}   ({r/0.0541:.2f} times the "
                  f"measured ratio)")

    print()
    print("The 0.20 m/s legs against track M0's own, which the factor should "
          "leave unmoved because tau_ref is that leg's wall shear")
    for pre in ("d54", "f147"):
        a = res.get(f"sf_{pre}_v020", {}).get("rate")
        b = M0.get(f"{pre}_v020", {}).get("rate")
        if a and b:
            print(f"  sf_{pre}_v020 {a:.6e} against {pre}_v020 {b:.6e}   "
                  f"{(a/b - 1)*100:+.3f} %")


def table_b(res):
    print()
    print("=" * 100)
    print("THE EXPONENT SWEEP at 0.40 m/s, declared calibration")
    print("=" * 100)
    pts = []
    base = M0.get("d54_v040", {}).get("rate")
    ref = M0.get("d54_v020", {}).get("rate")
    if base and ref:
        pts.append((0.0, base))
        print(f"  m = 0.00 (no factor)   {base:.6e} kg/(m2 s)   "
              f"T2 ratio {base/ref:.4f}")
    for case in ("msw_d54_v040_m050", "sf_d54_v040", "msw_d54_v040_m187"):
        r = res.get(case, {}).get("rate")
        if not r:
            continue
        m = M_EXPONENT.get(case, 1.0)
        pts.append((m, r))
        num = res.get("sf_d54_v020", {}).get("rate") or ref
        print(f"  m = {m:4.2f}              {r:.6e} kg/(m2 s)   "
              f"T2 ratio {r/num:.4f}")

    # The m that puts the end ratio on the measured 0.0541, by interpolation in
    # log rate against m, which is what a power law in the shear ratio gives.
    num = res.get("sf_d54_v020", {}).get("rate") or ref
    if num and len(pts) >= 2:
        want = 0.0541 * num
        pts = sorted(pts)
        got = None
        for (m0, r0), (m1, r1) in zip(pts[:-1], pts[1:]):
            if (r0 - want) * (r1 - want) <= 0 and r0 > 0 and r1 > 0:
                import math
                lw, l0, l1 = math.log(want), math.log(r0), math.log(r1)
                got = m0 + (m1 - m0) * (lw - l0) / (l1 - l0)
                break
        if got is None:
            import math
            (m0, r0), (m1, r1) = pts[-2], pts[-1]
            lw, l0, l1 = math.log(want), math.log(r0), math.log(r1)
            got = m0 + (m1 - m0) * (lw - l0) / (l1 - l0)
            print(f"  the sweep does not bracket the measured ratio; "
                  f"extrapolating the last two points gives m = {got:.3f}")
        else:
            print(f"  m that closes T2 on the declared calibration, by "
                  f"interpolation:  m = {got:.3f}")

    print()
    print("=" * 100)
    print("THE WORKED-EXAMPLE CONDITION, Paakkonen 2012 Table 1")
    print("Run at 0.27 m/s against the example's 0.267 m/s, 1.1 % above it "
          "and inside the test section's +/- 10 % on velocity")
    print(f"Target {WE_WET*1e6:.2f} +/- {WE_WET_BOUND*1e6:.2f} x 1e-6 "
          f"kg/(m2 s) wet layer = {WE_WET/WET*1e6:.3f} x 1e-6 CaCO3")
    print("=" * 100)
    for case, lab in (("we_d54_v027_q576", "declared, factor m = 1"),
                      ("we_f147_v027_q576", "anchor-fitted, factor m = 1")):
        d = res.get(case, {})
        if d.get("status") != "ok":
            continue
        w = d["rate_wet"]
        inside = abs(w - WE_WET) <= WE_WET_BOUND
        print(f"  {lab:32s} {w*1e6:8.4f} x 1e-6 wet   "
              f"({d['rate']*1e6:7.4f} CaCO3)   "
              f"{w/WE_WET:6.3f} of target   "
              f"{'inside the bound' if inside else 'outside the bound'}")


def table_c(res):
    print()
    print("=" * 118)
    print("THE CEILING LADDER at 0.20 m/s, 49.3 kW/m2, declared calibration, "
          "factor off, one change per leg")
    print("=" * 118)
    base = res.get("base_v020", {})
    if base.get("status") != "ok":
        print("  the base leg has not run")
        return
    b = base["rate"]
    m0 = M0.get("d54_v020", {}).get("rate")
    if m0:
        print(f"  base_v020 {b:.6e} against pm_anchor/d54_v020 {m0:.6e}   "
              f"{(b/m0 - 1)*100:+.3f} %")
    print()
    hdr = (f"{'leg':12s} {'lever':44s} {'rate kg/(m2 s)':>16s} "
           f"{'ratio to base':>14s} {'T_w mean C':>11s} {'Ca dep %':>9s}")
    print(hdr)
    print("-" * len(hdr))
    print(f"{'base_v020':12s} {LEVER['base_v020']:44s} {b:16.6e} "
          f"{1.0:14.4f} {base.get('T_mean', float('nan'))-273.15:11.3f} "
          f"{base.get('ca_depletion_pct', float('nan')):9.2f}")
    for c in LADDER:
        d = res.get(c, {})
        if d.get("status") != "ok":
            print(f"{c:12s} {LEVER[c]:44s} {'':>16s} {'':>14s} {'':>11s} "
                  f"{'':>9s}  {d.get('status', 'not run')}")
            continue
        print(f"{c:12s} {LEVER[c]:44s} {d['rate']:16.6e} "
              f"{d['rate']/b:14.4f} "
              f"{d.get('T_mean', float('nan'))-273.15:11.3f} "
              f"{d.get('ca_depletion_pct', float('nan')):9.2f}")
    print()
    print("  RNG k-epsilon: not available.  The shipped model carries only "
          "high-Reynolds-number wall functions and this mesh resolves the "
          "wall to y+ of about 0.28, so the wall functions would sit inside "
          "the viscous sublayer and the leg would measure the wall treatment.")


# The series the landing is done on.  The matrix track found every Reynolds-6000
# point of Paakkonen 2016 Fig. 5 sitting three to four times above the test section's own
# Fig. 8 resistance slope at 0.20 m/s and 55 kW/m2, so the 0.20 m/s column is
# treated as suspect and the pre-exponential is landed on the rest of the
# series.
D_SERIES = [(0.27, 0.90, 0.30), (0.33, 0.65, 0.35), (0.40, 0.40, 0.20)]

# The flux targets at 0.27 m/s, wet-layer basis in 1e-6 kg/(m2 s).  The two
# points at 52.5 kW/m2 are two digitised points of the same panel.
D_FLUX = {57600.0: [(5.60, 1.00), (3.20, None)],
          59200.0: [(2.90, 0.60)],
          52500.0: [(1.80, 0.90), (0.95, 0.30)],
          49300.0: [(0.90, 0.30)]}


def _geomean(xs):
    import math
    return math.exp(sum(math.log(x) for x in xs) / len(xs))


def d_landing(res, prefix, label):
    """One landed set: the three series points, their ratios and the geometric
    mean the landing criterion is written on."""
    rows = []
    for u, meas, bnd in D_SERIES:
        c = f"{prefix}_v{int(round(u*100)):03d}"
        d = res.get(c, {})
        if d.get("status") != "ok":
            return None
        w = d["rate_wet"] * 1e6
        rows.append((u, c, meas, bnd, w, w / meas, abs(w - meas) <= bnd))
    g = _geomean([r[5] for r in rows])
    print()
    print(f"{label}")
    ar = D_LEGS.get(rows[0][1], {}).get("a_r", "?")
    print(f"  pre-exponential {ar} mol/(m2 s) at Ea 147,700 J/mol")
    hdr = (f"  {'U m/s':>6s} {'Re':>6s} {'measured':>9s} {'bound':>7s} "
           f"{'ours wet':>9s} {'ratio':>7s}  verdict")
    print(hdr)
    print("  " + "-" * (len(hdr) - 2))
    for u, c, meas, bnd, w, r, ins in rows:
        print(f"  {u:6.2f} {RE_LABEL[u]:>6s} {meas:9.2f} {bnd:7.2f} {w:9.4f} "
              f"{r:7.4f}  {'inside the bound' if ins else 'outside the bound'}")
    print(f"  geometric mean of the three ratios {g:.4f}"
          f"   ({(g - 1) * 100:+.2f} % from the landing criterion of one)")
    return dict(rows=rows, geomean=g, a_r=ar)


def table_d(res):
    if not D_LEGS:
        return
    print()
    print("=" * 118)
    print("BATCH D, the pre-exponential landed on the 0.27 to 0.40 m/s series")
    print("The matrix track found every Reynolds-6000 point of Paakkonen 2016 "
          "Fig. 5 sitting three to four times")
    print("above the test section's own Fig. 8 resistance slope at 0.20 m/s and "
          "55 kW/m2, so that column is treated as suspect.")
    print("=" * 118)

    d1 = d_landing(res, ACCEPTED.get("d1", "d1"),
                   "D1, landed without the shear factor")
    d2 = d_landing(res, ACCEPTED.get("d2", "d2"),
                   "D2, landed with the shear factor at m = 1, "
                   "tau_ref 0.17416 Pa")

    print()
    print("-" * 118)
    print("D3, the flux and worked-example conditions at each landed "
          "pre-exponential, all at 0.27 m/s")
    print("-" * 118)
    hdr = (f"  {'leg':22s} {'q kW/m2':>8s} {'set':>26s} {'ours wet':>9s} "
           f"{'target':>16s} {'ratio':>7s}  verdict")
    print(hdr)
    print("  " + "-" * (len(hdr) - 2))
    for c, meta in D_LEGS.items():
        if not c.startswith("d3_"):
            continue
        d = res.get(c, {})
        if d.get("status") != "ok":
            print(f"  {c:22s} {meta['flux']/1000:8.1f} "
                  f"{'':>26s} {'':>9s} {'':>16s} {'':>7s}  "
                  f"{d.get('status', 'not run')}")
            continue
        w = d["rate_wet"] * 1e6
        setlab = (f"Ea {meta['e_a']//1000} kJ/mol, "
                  f"{'factor m = 1' if meta['shear_m'] else 'no factor'}")
        tg = D_FLUX.get(meta["flux"], [])
        if not tg:
            print(f"  {c:22s} {meta['flux']/1000:8.1f} {setlab:>26s} "
                  f"{w:9.4f} {'-':>16s} {'-':>7s}")
            continue
        for k, (meas, bnd) in enumerate(tg):
            tlab = f"{meas:.2f}" + (f" +/- {bnd:.2f}" if bnd else " (replicate)")
            ins = "-" if bnd is None else (
                "inside the bound" if abs(w - meas) <= bnd
                else "outside the bound")
            print(f"  {c if k == 0 else '':22s} "
                  f"{meta['flux']/1000 if k == 0 else '':>8} "
                  f"{setlab if k == 0 else '':>26s} "
                  f"{w if k == 0 else '':>9} {tlab:>16s} "
                  f"{w/meas:7.4f}  {ins}")

    print()
    print("  TARGET T3 at 0.27 m/s, the flux ratio 49.3 -> 59.2 kW/m2, "
          "measured 0.90 -> 2.90 = 3.22")
    for lab, lo, hi, src in (
            ("declared, Ea 54 kJ/mol, no factor",
             "d54_v027", "d3_d54_v027_q592", "mix"),
            ("D1 landed, Ea 147.7 kJ/mol, no factor",
             "d1_v027", "d3_d1_v027_q592", "res"),
            ("D2 landed, Ea 147.7 kJ/mol, factor m = 1",
             "d2_v027", "d3_d2_v027_q592", "res")):
        a = (M0 if src == "mix" else res).get(lo, {}).get("rate")
        b = res.get(hi, {}).get("rate")
        if a and b:
            print(f"    {lab:44s} {b/a:6.3f}   "
                  f"({b/a/3.222:.2f} times the measured ratio)")
    print()
    print("  and the flux ratio 49.3 -> 52.5 kW/m2, measured 0.90 -> 1.80 "
          "and 0.95, so 2.00 and 1.06")
    for lab, lo, hi, src in (
            ("declared, Ea 54 kJ/mol, no factor",
             "d54_v027", "d3_d54_v027_q525", "mix"),
            ("D1 landed, Ea 147.7 kJ/mol, no factor",
             "d1_v027", "d3_d1_v027_q525", "res"),
            ("D2 landed, Ea 147.7 kJ/mol, factor m = 1",
             "d2_v027", "d3_d2_v027_q525", "res")):
        a = (M0 if src == "mix" else res).get(lo, {}).get("rate")
        b = res.get(hi, {}).get("rate")
        if a and b:
            print(f"    {lab:44s} {b/a:6.3f}")


def main():
    load_m0()
    if len(sys.argv) > 1:
        for c in sys.argv[1:]:
            pma.one(c)
            for k, v in shear_from_log(c).items():
                print(f"  {k:12s} {v}")
        return

    res = {c: collect(c) for c in RUNS}

    print("=" * 128)
    print("pm_ceiling: rates on the 605 to 1205 s window, slope of the "
          "plate-averaged areal deposit")
    print(f"Target at 0.20 m/s, 49.3 kW/m2 (ADR-067): {TARGET:.4e} "
          f"kg/(m2 s) CaCO3 = {TARGET*WET:.4e} wet layer, +/- 15 %")
    print("=" * 128)
    hdr = (f"{'leg':20s} {'rate CaCO3':>13s} {'rate wet':>12s} {'um/day':>9s} "
           f"{'of target':>10s} {'T_w mean C':>11s} {'tau_w Pa':>9s} "
           f"{'f min':>8s} {'f max':>8s} {'lin':>9s}  status")
    print(hdr)
    print("-" * len(hdr))
    for c in RUNS:
        d = res[c]
        if d.get("status") != "ok":
            print(f"{c:20s} {'':>13s} {'':>12s} {'':>9s} {'':>10s} {'':>11s} "
                  f"{'':>9s} {'':>8s} {'':>8s} {'':>9s}  {d.get('status')}")
            continue
        print(f"{c:20s} {d['rate']:13.6e} {d['rate_wet']:12.5e} "
              f"{d['um_day']:9.4f} {d['ratio_target']:10.4f} "
              f"{d.get('T_mean', float('nan'))-273.15:11.3f} "
              f"{d.get('tau_w_mean', float('nan')):9.5f} "
              f"{fmt(d.get('sf_f_min'), '8.4f'):>8s} "
              f"{fmt(d.get('sf_f_max'), '8.4f'):>8s} "
              f"{d.get('lin_ratio', float('nan')):9.6f}  "
              f"{'CLIPPED' if d.get('sf_clipped') else 'ok'}")

    table_a(res)
    table_b(res)
    table_c(res)
    table_d(res)

    with open(os.path.join(HERE, "results.csv"), "w") as fh:
        fh.write(",".join(COLS) + "\n")
        for c in RUNS:
            fh.write(",".join(str(res[c].get(k, "")) for k in COLS) + "\n")
    print()
    print("wrote results.csv")


if __name__ == "__main__":
    main()
