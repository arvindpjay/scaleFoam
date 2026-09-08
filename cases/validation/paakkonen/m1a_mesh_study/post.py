#!/usr/bin/env python3
"""
M1a mesh study post-processing.

Computes, for every run of the family:

  * the plate-averaged calcium carbonate deposition rate over the common
    metric window, as a SLOPE between the window endpoints;
  * the linearity statistic over that window;
  * the wall-row local deposit profile and its peak location;
  * the wall mass-transfer diagnostic;

and, across the mesh family: the observed order of accuracy with the
unequal-ratio formula, the extrapolated rate, and a Grid Convergence Index
if and only if the observed order lies between 1 and 2.

Why the rate is a slope and not the integral divided by the elapsed time.
The kinetic reactant is initialised at m0 = 0.01 mol per litre of solution
in the wall cell row, so calciteMoles carries an offset equal to
m0 * V_wallrow, which is proportional to dy1 and therefore CHANGES BY A
FACTOR OF SEVEN ACROSS THIS MESH FAMILY.  Dividing the integral by the
elapsed time, as the anchor's own post_matched_window.py does, adds that
offset to the rate; on the anchor's own 18,000 s window the offset is 0.2 %
of the accumulated deposit and does not matter, but on this study's window
it is several times the signal and would dominate the mesh comparison.
The slope between the window endpoints removes it exactly.

    python3 post.py            # table to stdout, results.csv beside it
"""

import glob
import math
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))

M_CACO3 = 0.1000869        # kg/mol
RHO_CALCITE = 2710.0       # kg/m3, the solver's dense-calcite convention
DAY = 86400.0
D_REF = 7.9e-10            # m2/s, C_Ca reference diffusivity
D_HYD = 2 * 0.019          # m, hydraulic diameter of the parallel-plate channel
C_BULK = 3.40              # mol/m3, inlet calcium (3.40 mmol/kgw)
MU_F = 8.0e-4              # Pa s, constant transport of the fluid thermo
RHO_F = 996.0              # kg/m3, rhoConst of the fluid thermo

WIN0, WIN1 = 605.0, 1205.0        # the common metric window, s
WIN1_EXT = 1805.0                 # the extended window, mesh levels only

MESH_LEVELS = ["level1", "level2", "level3"]
DEPTH_LINE = [("depth_34um", 34.16e-6), ("depth_57um", 57.0e-6),
              ("level2", 114.0e-6), ("depth_228um", 228.0e-6)]
RE_PAIR = [("level2", "re12000_level2"),
           ("level3", "re12000_level3")]
ALL_RUNS = MESH_LEVELS + ["ab_linearUpwind", "depth_34um", "depth_57um",
                          "depth_228um", "repeat_level1", "level3_p1check",
                          "re12000_level2", "re12000_level3", "re12000_level4"]

# first cell height and a_v, from the generator's own formula
CHANNEL_H, SEG_FRAC, SEG_EXP = 0.019, 0.35, 50.0
NW = {"level1": 15, "level2": 30, "level3": 60, "level4b": 90,
      "level4": 118, "re12000_level3": 60,
      "ab_linearUpwind": 30, "depth_34um": 30, "depth_57um": 30,
      "depth_228um": 30, "repeat_level1": 15,
      "re12000_level2": 30, "level3_p1check": 60}


def first_cell(n):
    seg = SEG_FRAC * CHANNEL_H
    r = SEG_EXP ** (1.0 / (n - 1))
    return seg * (r - 1.0) / (r ** n - 1.0)


# ----------------------------------------------------------------- readers

def read_series(case, fo):
    """All samples of a function object, across restarts."""
    pat = os.path.join(case, "postProcessing", "**", fo, "*", "*.dat")
    rows = []
    for f in glob.glob(pat, recursive=True):
        for line in open(f):
            if line.startswith("#") or not line.strip():
                continue
            p = line.split()
            try:
                rows.append((float(p[0]), float(p[-1])))
            except (ValueError, IndexError):
                pass
    return sorted(set(rows))


def wall_area(case):
    pat = os.path.join(case, "postProcessing", "**", "wallArea", "*", "*.dat")
    for f in glob.glob(pat, recursive=True):
        for line in open(f):
            if "area" in line.lower():
                try:
                    return float(line.split()[-1])
                except ValueError:
                    pass
    return None


_NUM = r"[-+0-9.eE]+"


def read_field(path):
    """internalField of an OpenFOAM scalar volField -> list of floats."""
    if not os.path.exists(path):
        return None
    txt = open(path).read()
    m = re.search(r"internalField\s+uniform\s+(" + _NUM + r")\s*;", txt)
    if m:
        return [float(m.group(1))]          # uniform: caller expands
    m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s*\n?\s*(\d+)\s*"
                  r"\(", txt)
    if not m:
        return None
    n = int(m.group(1))
    start = txt.index("(", m.end() - 1) + 1
    end = txt.index(")", start)
    vals = [float(v) for v in txt[start:end].split()]
    if len(vals) != n:
        raise RuntimeError(f"{path}: expected {n} values, read {len(vals)}")
    return vals


def read_vector_field(path):
    """internalField of an OpenFOAM vector volField -> list of 3-tuples."""
    if not os.path.exists(path):
        return None
    txt = open(path).read()
    m = re.search(r"internalField\s+nonuniform\s+List<vector>\s*\n?\s*(\d+)"
                  r"\s*\(", txt)
    if not m:
        return None
    start = txt.index("(", m.end() - 1) + 1
    end = txt.index("\n)\n", start)
    return [tuple(float(x) for x in v.split())
            for v in re.findall(r"\(([^)]*)\)", txt[start:end])]


def wall_yplus(case, idx, dy1, t):
    """First-cell y+ on the reacting wall, from the wall-adjacent velocity.

    The wall value is zero and the cell centre sits at dy1/2, so the wall
    shear is mu*|U_1|/(dy1/2) as long as the first cell is inside the viscous
    sublayer, which is the property being checked.  The OpenFOAM yPlus and
    wallShearStress function objects cannot be used here: run as postProcess
    on this multi-region case they do not find the turbulence model in the
    database.
    """
    ts = times(case)
    if not ts:
        return None
    td = min(ts, key=lambda r: abs(r[0] - t))[1]
    u = read_vector_field(os.path.join(case, td, "fluid", "U"))
    if not u:
        return None
    nu = MU_F / RHO_F
    out = []
    for i in idx:
        mag = math.hypot(u[i][0], u[i][1])
        utau = math.sqrt(MU_F * mag / (0.5 * dy1) / RHO_F)
        out.append(dy1 * utau / nu)
    return out


def times(case):
    ts = []
    for d in os.listdir(case):
        if re.fullmatch(r"\d+(\.\d+)?", d) and os.path.isdir(
                os.path.join(case, d)):
            ts.append((float(d), d))
    return sorted(ts)


def field_at(case, t_target, name, tol=1.0):
    """Read a fluid field at the time directory closest to t_target.
    t_target None means the latest time."""
    ts = times(case)
    if not ts:
        return None, None
    if t_target is None:
        best = ts[-1]
    else:
        best = min(ts, key=lambda r: abs(r[0] - t_target))
        if abs(best[0] - t_target) > tol:
            return None, None
    p = os.path.join(case, best[1], "fluid", name)
    return best[0], read_field(p)


def wall_row(case):
    """Indices of the wall-adjacent fluid cells, ordered by x, from the mesh."""
    t, cy = field_at(case, None, "Cy")
    _, cx = field_at(case, None, "Cx")
    if cy is None or cx is None or len(cy) < 2:
        return None, None
    ymin = min(cy)
    idx = [i for i, y in enumerate(cy) if abs(y - ymin) < 1e-12]
    idx.sort(key=lambda i: cx[i])
    return idx, [cx[i] for i in idx]


# ---------------------------------------------------------------- metrics

def windowed_rate(series, area, t0, t1, tol=30.0):
    """Slope of the areal deposit between the two window endpoints."""
    if not series:
        return None
    a = min(series, key=lambda r: abs(r[0] - t0))
    b = min(series, key=lambda r: abs(r[0] - t1))
    if abs(a[0] - t0) > tol or abs(b[0] - t1) > tol or b[0] <= a[0]:
        return None
    return ((b[1] - a[1]) * M_CACO3 / area) / (b[0] - a[0]), a[0], b[0]


def linearity(series, area, t0, t1):
    """max/min of the instantaneous rate inside the window."""
    pts = [(t, m) for t, m in series if t0 - 1 <= t <= t1 + 1]
    if len(pts) < 3:
        return None
    rates = []
    for (ta, ma), (tb, mb) in zip(pts[:-1], pts[1:]):
        if tb > ta:
            rates.append((mb - ma) * M_CACO3 / area / (tb - ta))
    rates = [r for r in rates if r > 0]
    if not rates:
        return None
    return max(rates) / min(rates), sum(rates) / len(rates)


def observed_order(h, f):
    """Roache/Celik unequal-ratio observed order for three levels, fine
    first (h1 < h2 < h3)."""
    e21, e32 = f[1] - f[0], f[2] - f[1]
    if e21 == 0 or e32 == 0:
        return None
    r21, r32 = h[1] / h[0], h[2] / h[1]
    s = 1.0 if e32 / e21 > 0 else -1.0
    p = 2.0
    for _ in range(500):
        try:
            q = math.log((r21 ** p - s) / (r32 ** p - s))
            pn = abs(math.log(abs(e32 / e21)) + q) / math.log(r21)
        except (ValueError, ZeroDivisionError):
            return None
        if abs(pn - p) < 1e-12:
            p = pn
            break
        p = 0.5 * (p + pn)
    return p


def richardson(h, f, p):
    r21 = h[1] / h[0]
    fext = f[0] + (f[0] - f[1]) / (r21 ** p - 1.0)
    gci = 1.25 * abs((f[0] - f[1]) / f[0]) / (r21 ** p - 1.0)
    return fext, gci


# ------------------------------------------------------------------- main

def collect(case):
    d = {"case": case}
    if not os.path.isdir(case):
        d["status"] = "missing"
        return d
    area = wall_area(case)
    if area is None:
        d["status"] = "no wallArea output"
        return d
    d["area"] = area
    d["dy1"] = first_cell(NW[case])
    d["a_v"] = 1.0 / d["dy1"]

    s = read_series(case, "calciteIntegral")
    d["nsamples"] = len(s)
    d["t_last"] = s[-1][0] if s else None

    r = windowed_rate(s, area, WIN0, WIN1)
    if r is None:
        d["status"] = (f"window {WIN0:.0f}-{WIN1:.0f} s not covered "
                       f"(last sample {d['t_last']})")
        return d
    d["rate"], d["ta"], d["tb"] = r
    d["um_day"] = d["rate"] * DAY / RHO_CALCITE * 1e6

    r2 = windowed_rate(s, area, WIN0, WIN1_EXT)
    if r2:
        d["rate_ext"] = r2[0]

    lin = linearity(s, area, WIN0, WIN1)
    if lin:
        d["lin_ratio"], d["lin_mean"] = lin

    idx, xs = wall_row(case)
    if idx:
        d["nwall"] = len(idx)
        _, cy_all = field_at(case, None, "Cy")
        d["ncells"] = len(cy_all) if cy_all else None
        ncells = d.get("ncells")
        idxset = set(idx)

        def expand(v):
            """A uniform internalField is stored as one value."""
            if v is not None and len(v) == 1 and ncells:
                return v * ncells
            return v

        t1, c1 = field_at(case, WIN1, "calciteMoles")
        t0, c0 = field_at(case, WIN0, "calciteMoles")
        c1, c0 = expand(c1), expand(c0)
        if c1 and c0 and len(c1) > 1 and len(c0) > 1:
            g = [(c1[i] - c0[i]) * d["dy1"] * M_CACO3 for i in idx]
            d["profile"] = g
            d["profile_x"] = xs
            d["peak_x"] = xs[max(range(len(g)), key=lambda k: g[k])]
            d["profile_t"] = (t0, t1)
            # deposit outside the wall row: must be zero
            other = [c1[i] for i in range(len(c1)) if i not in idxset]
            d["offrow_max"] = max(other) if other else 0.0
        yp = wall_yplus(case, idx, d["dy1"], WIN1)
        if yp:
            d["yplus_mean"] = sum(yp) / len(yp)
            d["yplus_max"] = max(yp)
        _, om = field_at(case, WIN1, "Omega")
        om = expand(om)
        if om and len(om) > 1:
            d["omega_wall_max"] = max(om[i] for i in idx)
        _, cw = field_at(case, WIN1, "C_Ca")
        cw = expand(cw)
        if cw and len(cw) > 1:
            cwall = [cw[i] for i in idx]
            d["c_wall_mean"] = sum(cwall) / len(cwall)
        _, pr = field_at(case, WIN1, "precipitationRate")
        pr = expand(pr)
        if pr and len(pr) > 1 and cw:
            flux = [pr[i] * d["dy1"] for i in idx]          # mol/(m2 s)
            d["flux_mean"] = sum(flux) / len(flux)
            # The reaction shuts off once the near-wall layer is stripped, so
            # the mass-transfer coefficient is formed over the reacting cells
            # only; averaging it over the whole plate would divide a flux that
            # is zero downstream by a deficit that is not.
            react = [k for k in range(len(idx)) if flux[k] > 0]
            d["n_reacting"] = len(react)
            if react:
                d["x_react_end"] = xs[max(react)]
                num = sum(flux[k] for k in react)
                den = sum(C_BULK - cw[idx[k]] for k in react)
                if den > 0:
                    d["k_m"] = num / den
                    d["Sh"] = d["k_m"] * D_HYD / D_REF
    d["status"] = "ok"
    return d


def profile_norm(a, b):
    """Relative L2 difference of two equal-length wall-row profiles."""
    num = math.sqrt(sum((x - y) ** 2 for x, y in zip(a, b)))
    den = math.sqrt(sum(y * y for y in b))
    return num / den if den > 0 else float("nan")


def main():
    os.chdir(HERE)
    res = {c: collect(c) for c in ALL_RUNS}

    print("=" * 100)
    print("M1a mesh study: plate-averaged deposition rate over the common "
          f"window {WIN0:.0f} to {WIN1:.0f} s")
    print("The rate is the SLOPE between the window endpoints, not the "
          "integral over the elapsed time (see the docstring).")
    print("=" * 100)
    hdr = (f"{'run':17s} {'dy1 [um]':>9s} {'a_v [1/m]':>10s} "
           f"{'rate [kg/m2s]':>14s} {'um/day':>10s} {'lin max/min':>12s} "
           f"{'peak x [mm]':>12s} {'Omega_w max':>12s} {'Sh':>9s} "
           f"{'react cells':>12s}  status")
    print(hdr)
    print("-" * len(hdr))
    for c in ALL_RUNS:
        d = res[c]
        if d.get("status") != "ok":
            print(f"{c:17s} {'':>9s} {'':>10s} {'':>14s} {'':>10s} "
                  f"{'':>12s} {'':>12s} {'':>12s} {'':>9s} {'':>12s}"
                  f"  {d.get('status')}")
            continue
        print(f"{c:17s} {d['dy1']*1e6:9.4f} {d['a_v']:10.1f} "
              f"{d['rate']:14.6e} {d['um_day']:10.4f} "
              f"{d.get('lin_ratio', float('nan')):12.5f} "
              f"{d.get('peak_x', float('nan'))*1e3:12.2f} "
              f"{d.get('omega_wall_max', float('nan')):12.3f} "
              f"{d.get('Sh', float('nan')):9.2f} "
              f"{d.get('n_reacting', -1):12d}  ok")

    # ---- mesh family ----
    print()
    print("=" * 100)
    print("MESH FAMILY")
    print("=" * 100)
    ok = [c for c in MESH_LEVELS if res[c].get("status") == "ok"]
    if len(ok) >= 2:
        print(f"{'pair':22s} {'ratio dy1':>10s} {'rate change':>13s} "
              f"{'on A_r (x4.6)':>15s} {'profile L2':>12s} "
              f"{'peak shift [mm]':>16s}")
        for a, b in zip(ok[:-1], ok[1:]):
            da, db = res[a], res[b]
            dr = (db["rate"] - da["rate"]) / da["rate"]
            pl = (profile_norm(da["profile"], db["profile"])
                  if "profile" in da and "profile" in db else float("nan"))
            ps = ((db.get("peak_x", float("nan"))
                   - da.get("peak_x", float("nan"))) * 1e3)
            print(f"{a+' -> '+b:22s} {da['dy1']/db['dy1']:10.4f} "
                  f"{dr*100:12.3f} % {dr*100/0.217:14.2f} % "
                  f"{pl*100:11.3f} % {ps:16.3f}")

    if len(ok) >= 3:
        print()
        for i in range(len(ok) - 2):
            trio = ok[i:i + 3][::-1]          # fine first
            h = [res[c]["dy1"] for c in trio]
            f = [res[c]["rate"] for c in trio]
            p = observed_order(h, f)
            label = " / ".join(trio)
            if p is None:
                print(f"observed order on {label}: not computable "
                      f"(a difference is zero)")
                continue
            print(f"observed order p on {label} (fine first) = {p:.4f}")
            if 1.0 <= p <= 2.0:
                fext, gci = richardson(h, f, p)
                print(f"    asymptotic range: YES. extrapolated rate "
                      f"{fext:.6e} kg/m2s, GCI on the finest level "
                      f"{gci*100:.3f} %, on A_r {gci*100/0.217:.2f} %")
            else:
                print("    asymptotic range: NO. No extrapolation and no "
                      "Grid Convergence Index is quoted; the differences "
                      "between levels are reported as differences.")

    # ---- falsifier ----
    print()
    fired = False
    for a, b in zip(ok[:-1], ok[1:]):
        ratio = res[b]["rate"] / res[a]["rate"]
        if ratio > 2.0 or ratio < 0.5:
            fired = True
            print(f"FALSIFIER FIRED: {a} -> {b} changes the rate by "
                  f"{ratio:.3f}x, beyond the factor of two of ADR-069.")
    if not fired and ok:
        print("Falsifier (a rate changing by more than about twice between "
              "levels): NOT fired.")

    # ---- A/B on the convection scheme ----
    print()
    print("=" * 100)
    print("SCHEME A/B AT LEVEL 2, DEPTH LINE, AND RUN-TO-RUN SCATTER")
    print("=" * 100)
    if res["level2"].get("status") == "ok" and \
            res["ab_linearUpwind"].get("status") == "ok":
        a, b = res["level2"]["rate"], res["ab_linearUpwind"]["rate"]
        print(f"level2 (Gauss limitedLinear 1)     {a:.6e} kg/m2s")
        print(f"ab_linearUpwind (Gauss linearUpwind) {b:.6e} kg/m2s")
        print(f"scheme difference                  {(b-a)/a*100:+.3f} % "
              f"of the limitedLinear value")

    print()
    print(f"{'chemistryDepth [um]':>20s} {'zone cells/col':>15s} "
          f"{'rate [kg/m2s]':>15s} {'ratio to 114 um':>17s}")
    base = res["level2"]["rate"] if res["level2"].get("status") == "ok" else None
    zone_cells = {"depth_34um": 2, "depth_57um": 3, "level2": 5,
                  "depth_228um": 8}
    for name, dep in DEPTH_LINE:
        d = res[name]
        if d.get("status") != "ok":
            print(f"{dep*1e6:20.2f} {zone_cells[name]:15d} "
                  f"{'-':>15s} {d.get('status'):>17s}")
            continue
        rat = d["rate"] / base if base else float("nan")
        print(f"{dep*1e6:20.2f} {zone_cells[name]:15d} "
              f"{d['rate']:15.6e} {rat:17.4f}")

    print()
    if res["level1"].get("status") == "ok" and \
            res["repeat_level1"].get("status") == "ok":
        a, b = res["level1"]["rate"], res["repeat_level1"]["rate"]
        print(f"run-to-run scatter at level1 (phreeqcThreads 1): "
              f"{(b-a)/a*100:+.6f} % "
              f"({a:.8e} against {b:.8e} kg/m2s)")
    if res["level3"].get("status") == "ok" and \
            res.get("level3_p1check", {}).get("status") == "ok":  # not run here
        a, b = res["level3"]["rate"], res["level3_p1check"]["rate"]
        print(f"raised pressure-solver limit in flow development, cost at "
              f"level3: {(b-a)/a*100:+.4f} % "
              f"({b:.8e} against {a:.8e} kg/m2s). level4 and re12000_level4 "
              f"need that treatment to run at all; every other run uses the "
              f"shipped limit of 200.")

    # ---- Reynolds ratio, and its mesh sensitivity ----
    print()
    print("=" * 100)
    print("REYNOLDS RATIO AND ITS MESH SENSITIVITY")
    print("=" * 100)
    ratios = {}
    for lo, hi in RE_PAIR:
        a, b = res.get(lo, {}), res.get(hi, {})
        if a.get("status") == "ok" and b.get("status") == "ok":
            ratios[lo] = b["rate"] / a["rate"]
            print(f"{lo}: rate(Re 12000)/rate(Re 6000) = {ratios[lo]:.5f}  "
                  f"({b['rate']:.6e} / {a['rate']:.6e} kg/m2s)")
        else:
            print(f"{lo}: Reynolds pair not available "
                  f"({b.get('status', 'not run')})")
    if len(ratios) == 2:
        r2, r4 = ratios["level2"], ratios["level3"]
        print(f"mesh sensitivity of the Reynolds ratio, level2 to level3: "
              f"{(r4 - r2) / r2 * 100:+.3f} % "
              f"(tolerance 5 %, AC5)")
        print("The transport damping D is this ratio divided by the pure "
              "Arrhenius ratio at the same two wall temperatures, so the "
              "Arrhenius factor cancels in the level-to-level comparison and "
              "the number above is the mesh sensitivity of D itself.")
    else:
        print("AC5 not measured: the Reynolds pair was not run to completion.")

    # ---- csv ----
    cols = ["case", "dy1", "a_v", "rate", "rate_ext", "um_day", "lin_ratio",
            "peak_x", "omega_wall_max", "c_wall_mean", "flux_mean", "k_m",
            "Sh", "yplus_mean", "yplus_max", "n_reacting", "x_react_end",
            "offrow_max", "ncells",
            "nwall", "nsamples", "t_last", "status"]
    with open("results.csv", "w") as fh:
        fh.write(",".join(cols) + "\n")
        for c in ALL_RUNS:
            d = res[c]
            fh.write(",".join(str(d.get(k, "")) for k in cols) + "\n")
    with open("profiles.csv", "w") as fh:
        fh.write("case,x_m,areal_deposit_kg_m2\n")
        for c in ALL_RUNS:
            d = res[c]
            if "profile" in d:
                for x, g in zip(d["profile_x"], d["profile"]):
                    fh.write(f"{c},{x:.8e},{g:.8e}\n")
    print()
    print("wrote results.csv and profiles.csv")


if __name__ == "__main__":
    main()
