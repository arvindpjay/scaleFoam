#!/usr/bin/env python3
"""
pm_accel: collect the numbers the figure and the evidence note quote.

Writes three CSVs beside this file:

  results_unaccel.csv   the unaccelerated reference rf54_v027_q576: the
                        plate-mean metal-side interface temperature and the
                        plate-mean deposit thickness from that run's own
                        function objects, every 50 s, and the plate-mean
                        wall-row calcium from its written snapshots
  results_accel.csv     the accelerated run a01_rf54_accel, one row per
                        macro-step landing, from foulingAcceleration.dat, with
                        the unaccelerated reference interpolated onto the same
                        fouling times and the agreement in per cent
  results_diag.csv      the restart diagnostics d01_repro (before the repair)
                        and d02_fixed (after it): the maximum precipitation
                        rate from foulingAcceleration.dat and the plate-mean
                        wall-row calcium from the written snapshots

The wall row is found geometrically, from the cell-centre field Cy written by
postProcess -func writeCellCentres: it is the row of cells whose centre lies
below half the first cell height of the heated wall.  No cell ordering is
assumed.

Usage: ./collect.py
"""

import os
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
RF = Path(os.environ.get(
    "RF_CASES",
    str(Path.home() / "scaleFoam-wt/pm-rf/cases/validation/paakkonen/pm_rf")))

# Each accelerated run and the unaccelerated run it is compared against.
PAIRS = [
    ("a01_rf54_accel", "rf54_v027_q576"),
    ("a02_rf147_accel", "rf147_v027_q576"),
]
UNACCEL = RF / "rf54_v027_q576"
QPP = 57600.0


def read_internal(path):
    txt = Path(path).read_text()
    m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s*\n(\d+)\s*\n\(",
                  txt)
    if m:
        n = int(m.group(1))
        start = m.end()
        end = txt.index(")", start)
        v = [float(x) for x in txt[start:end].split()]
        assert len(v) == n
        return v
    m = re.search(r"internalField\s+uniform\s+([-\d.eE+]+)\s*;", txt)
    if m:
        return None
    raise RuntimeError(f"{path}: no internalField")


def time_dirs(case, region="fluid"):
    out = []
    for d in os.listdir(case):
        try:
            t = float(d)
        except ValueError:
            continue
        if (Path(case) / d / region).is_dir():
            out.append((t, d))
    return sorted(out)


# Every run in this family and its two references share one mesh: the anchor
# family's 100 by 80 fluid block over a 100 by 5 solid block.  A restart carries
# no cell-centre field of its own, so one written by any run on that mesh is
# used, named here so the fallback is visible rather than silent.
CY_FALLBACK = Path(os.environ.get(
    "CY_FILE", str(RF / "rf147_v027_q576" / "4805" / "fluid" / "Cy")))


def find_cy(case):
    for t, d in reversed(time_dirs(case)):
        p = Path(case) / d / "fluid" / "Cy"
        if p.exists():
            return read_internal(p)
    if CY_FALLBACK.exists():
        return read_internal(CY_FALLBACK)
    return None


def wall_row(cy):
    ymin = min(cy)
    return [i for i, y in enumerate(cy) if y < 1.5 * ymin]


def fo_series(case, region, name):
    """A function-object surfaceFieldValue series as (t, value) pairs."""
    base = Path(case) / "postProcessing" / region / name
    if not base.is_dir():
        return []
    rows = []
    for start in sorted(base.iterdir(), key=lambda p: float(p.name)):
        f = start / "surfaceFieldValue.dat"
        if not f.exists():
            continue
        for line in f.read_text().splitlines():
            if line.startswith("#") or not line.strip():
                continue
            p = line.split()
            rows.append((float(p[0]), float(p[-1])))
    rows.sort()
    return rows


def interp(series, t):
    if not series:
        return None
    xs = [a for a, _ in series]
    ys = [b for _, b in series]
    if t <= xs[0]:
        return ys[0]
    if t >= xs[-1]:
        return ys[-1]
    lo, hi = 0, len(xs) - 1
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if xs[mid] <= t:
            lo = mid
        else:
            hi = mid
    f = (t - xs[lo]) / (xs[hi] - xs[lo])
    return ys[lo] + f * (ys[hi] - ys[lo])


def read_dat(path):
    rows = []
    for line in Path(path).read_text().splitlines():
        if line.startswith("#") or not line.strip():
            continue
        rows.append([float(v) for v in line.split()])
    return rows


def wallrow_ca_history(case):
    cy = find_cy(case)
    if cy is None:
        return []
    wall = wall_row(cy)
    out = []
    for t, d in time_dirs(case):
        p = Path(case) / d / "fluid" / "C_Ca"
        if not p.exists():
            continue
        ca = read_internal(p)
        if ca is None:
            continue
        out.append((t, sum(ca[i] for i in wall) / len(wall)))
    return out


def compare(run, ref):
    """One accelerated run against its unaccelerated reference."""
    case = RF / ref
    tsolid = fo_series(case, "solid", "interfaceTsolid")
    delta = fo_series(case, "fluid", "depositThickness")
    if not tsolid:
        print(f"collect: {ref} has no function-object output")
        return
    Tw0 = tsolid[0][1]
    ca_un = dict(wallrow_ca_history(case))

    tag = "" if run == PAIRS[0][0] else "_" + run
    with open(HERE / f"results_unaccel{tag}.csv", "w") as f:
        f.write("time_s,T_solid_K,Rf_solid_side,delta_mean_m,wallrow_Ca\n")
        for t, T in tsolid:
            f.write(f"{t},{T:.9f},{(T-Tw0)/QPP:.9e},"
                    f"{interp(delta, t):.9e},"
                    f"{ca_un.get(t, float('nan')):.9f}\n")

    acc = HERE / run / "foulingAcceleration.dat"
    if not acc.exists():
        print(f"collect: {run} has not landed yet")
        return

    rows = read_dat(acc)
    tref_end = tsolid[-1][0]
    worst = 0.0
    n = 0
    with open(HERE / f"results_accel{tag}.csv", "w") as f:
        f.write("step,fouling_time_s,flow_time_s,dtFoul_s,delta_max_m,"
                "delta_mean_m,max_rate,T_fluid_K,T_solid_K,wallrow_Ca,"
                "equil_steps,equil_drift,Rf_accel,Rf_unaccel,Rf_rel_pct,"
                "delta_unaccel_m,delta_rel_pct,in_reference\n")
        for r in rows:
            t = r[1]
            inref = 1 if t <= tref_end + 1e-6 else 0
            rfa = (r[8] - Tw0) / QPP
            rfu = (interp(tsolid, t) - Tw0) / QPP
            du = interp(delta, t)
            rel = 100.0 * abs(rfa - rfu) / rfu if rfu > 0 else float("nan")
            drel = 100.0 * abs(r[5] - du) / du if du > 0 else float("nan")
            if inref and rfu > 0:
                worst = max(worst, rel)
                n += 1
            f.write(",".join(f"{v:.9g}" for v in r) +
                    f",{rfa:.9e},{rfu:.9e},{rel:.6f},{du:.9e},{drel:.6f},"
                    f"{inref}\n")

    # The deposition rate over the compared window, plate mean, on both runs.
    inref_rows = [r for r in rows if r[1] <= tref_end + 1e-6]
    t0, t1 = inref_rows[0][1], inref_rows[-1][1]
    d0a = inref_rows[0][5]
    d1a = inref_rows[-1][5]
    d0u, d1u = interp(delta, t0), interp(delta, t1)
    ra = (d1a - d0a) / (t1 - t0)
    ru = (d1u - d0u) / (t1 - t0)
    rf1a = (inref_rows[-1][8] - Tw0) / QPP
    rf1u = (interp(tsolid, t1) - Tw0) / QPP
    last = rows[-1]
    with open(HERE / f"acceptance{tag}.txt", "w") as f:
        for line in (
            f"run                    {run} against {ref}",
            f"compared window        {t0:.1f} to {t1:.1f} s of fouling clock,"
            f" {n} landings",
            f"reference reaches      {tref_end:.1f} s",
            f"worst landing, R_f     {worst:.3f} %",
            f"end of window, R_f     {rf1a:.6e} against {rf1u:.6e}, "
            f"{100*abs(rf1a-rf1u)/rf1u:.3f} %",
            f"deposition rate        {ra:.6e} against {ru:.6e} m/s, "
            f"{100*abs(ra-ru)/ru:.3f} %",
            f"fouling clock          {last[1]:.1f} s",
            f"flow clock             {last[2]:.1f} s",
            f"clock ratio            {last[1]/last[2]:.1f}",
            f"macro-steps            {int(last[0])}",
        ):
            print(line)
            f.write(line + "\n")
    print("")


def main():
    for run, ref in PAIRS:
        if (HERE / run).is_dir():
            compare(run, ref)

    # ---- the two diagnostics ----------------------------------------
    with open(HERE / "results_diag.csv", "w") as f:
        f.write("run,fouling_time_s,dtFoul_s,delta_max_m,max_rate,wallrow_Ca\n")
        for run in ("d01_repro", "d02_fixed"):
            case = HERE / run
            dat = case / "foulingAcceleration.dat"
            if not dat.exists():
                continue
            ca = dict(wallrow_ca_history(case))
            for r in read_dat(dat):
                t = r[1]
                rate = r[4] if len(r) <= 6 else r[6]
                dmax = r[3] if len(r) <= 6 else r[4]
                f.write(f"{run},{t:.9g},{r[2] if len(r)<=6 else r[3]:.9g},"
                        f"{dmax:.9e},{rate:.9e},"
                        f"{ca.get(t, float('nan')):.9f}\n")
    print("collect: wrote results_unaccel*.csv, results_accel*.csv, "
          "acceptance*.txt and results_diag.csv")
    return 0


if __name__ == "__main__":
    sys.exit(main())
