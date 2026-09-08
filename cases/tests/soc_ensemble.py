#!/usr/bin/env python3
"""Ensemble post-processing for the stochastic onset and coverage closure.

WHAT IT IS FOR.  With the closure on, two runs that differ only in onsetSeed
give two different deposit profiles.  The model's prediction is therefore no
longer one profile but a band, and the band is the quantity an experiment
scatters around.  This script turns a set of run directories into that band:
per axial station the mean deposit thickness, its standard deviation and its
5 to 95 per cent range; the position of the deposit front as a distribution
over the runs; and the jaggedness of each profile, which is what the coverage
time is meant to reduce.

HOW IT FINDS THE WALL.  Everything comes from the mesh itself: the named
patch's entry in constant/<region>/polyMesh/boundary gives its face range, the
owner list gives the cell behind each of those faces, and the points and faces
give each face its centre and its area.  Nothing is inferred from a coordinate
threshold and nothing is required of the case beyond the mesh it ran on, so a
graded or a curved wall is handled the same way as a flat one.

THE JAGGEDNESS INDEX.  J = sum |delta_(i+1) - delta_i| / max delta over the
stations, the total variation of the profile normalised by its peak.  A smooth
profile with one maximum has J of about 2; cell-scale steps push it above that
in proportion to the size of the steps.  Quoting it against the deterministic
run is what makes it a measurement of the closure's effect.

Usage:

    python3 soc_ensemble.py --runs run_seed*/ --patch heater \\
        [--region fluid] [--field scaleThickness] [--axis x] \\
        [--front-fraction 0.1] [--front-from high] \\
        [--deterministic run_det/] [--out soc_ensemble]

Spec: the research repository section 2.5
"""
import argparse
import os
import re
import sys

import numpy as np


# --------------------------------------------------------------------------
# OpenFOAM ascii readers.  Only the three forms this script needs.
# --------------------------------------------------------------------------
def _strip(text):
    """Remove C and C++ comments so the parsers do not trip on the header."""
    text = re.sub(r"/\*.*?\*/", " ", text, flags=re.S)
    return re.sub(r"//[^\n]*", " ", text)


def read_scalar_field(path):
    txt = open(path).read()
    m = re.search(
        r"internalField\s+nonuniform\s+List<scalar>\s*\n(\d+)\s*\n\((.*?)\n\)",
        txt, re.S)
    if m:
        return np.array([float(x) for x in m.group(2).split()])
    m = re.search(r"internalField\s+uniform\s+([-\d.eE+]+)\s*;", txt)
    if m:
        return np.array([float(m.group(1))])
    raise RuntimeError(f"cannot parse a scalar internalField in {path}")


def read_vector_field(path):
    txt = open(path).read()
    m = re.search(
        r"internalField\s+nonuniform\s+List<vector>\s*\n(\d+)\s*\n\((.*?)\n\)",
        txt, re.S)
    if not m:
        raise RuntimeError(f"cannot parse a vector internalField in {path}")
    trip = re.findall(r"\(\s*([-\d.eE+]+)\s+([-\d.eE+]+)\s+([-\d.eE+]+)\s*\)",
                      m.group(2))
    return np.array([[float(a), float(b), float(c)] for a, b, c in trip])


def read_label_list(path):
    """A plain List<label> file: owner, neighbour."""
    txt = _strip(open(path).read())
    m = re.search(r"\n\s*(\d+)\s*\n\(", txt)
    if not m:
        raise RuntimeError(f"cannot parse a label list in {path}")
    body = txt[m.end():]
    body = body[:body.index(")")]
    return np.array([int(x) for x in body.split()], dtype=np.int64)


def patch_face_range(boundary_path, patch):
    txt = _strip(open(boundary_path).read())
    m = re.search(
        patch + r"\s*\{(.*?)\}", txt, re.S)
    if not m:
        raise RuntimeError(f"patch '{patch}' not found in {boundary_path}")
    body = m.group(1)
    nf = int(re.search(r"nFaces\s+(\d+)\s*;", body).group(1))
    sf = int(re.search(r"startFace\s+(\d+)\s*;", body).group(1))
    return sf, nf


def mesh_instance(run, region):
    """polyMesh may sit under constant/<region> or under a time directory."""
    cands = [os.path.join(run, "constant", region, "polyMesh"),
             os.path.join(run, "constant", "polyMesh")]
    for c in cands:
        if os.path.isdir(c):
            return c
    raise RuntimeError(f"no polyMesh for region '{region}' under {run}")


def time_dirs(run, region):
    out = []
    for d in os.listdir(run):
        p = os.path.join(run, d, region)
        if not os.path.isdir(p):
            continue
        try:
            out.append((float(d), d))
        except ValueError:
            pass
    return sorted(out)


def _list_body(txt):
    """The body of an OpenFOAM ascii List, comments already removed."""
    m = re.search(r"\n\s*(\d+)\s*\n\(", txt)
    if not m:
        raise RuntimeError("cannot find a list body")
    body = txt[m.end():]
    return body[:body.rindex(")")]


def read_points(poly):
    txt = _strip(open(os.path.join(poly, "points")).read())
    trip = re.findall(r"\(\s*([-\d.eE+]+)\s+([-\d.eE+]+)\s+([-\d.eE+]+)\s*\)",
                      _list_body(txt))
    return np.array([[float(a), float(b), float(c)] for a, b, c in trip])


def read_faces(poly):
    txt = _strip(open(os.path.join(poly, "faces")).read())
    return [np.array([int(v) for v in g[1].split()], dtype=np.int64)
            for g in re.findall(r"(\d+)\(([^)]*)\)", _list_body(txt))]


def patch_face_geometry(run, region, patch):
    """Centres and areas of the named patch's faces, in patch face order,
    computed from the mesh itself.  Nothing is required of the case beyond
    the mesh it ran on."""
    poly = mesh_instance(run, region)
    sf, nf = patch_face_range(os.path.join(poly, "boundary"), patch)
    P = read_points(poly)
    F = read_faces(poly)

    centres = np.zeros((nf, 3))
    areas = np.zeros(nf)
    for j in range(nf):
        v = P[F[sf + j]]
        c0 = v.mean(axis=0)
        a = np.zeros(3)
        cw = np.zeros(3)
        for e in range(len(v)):
            tri = 0.5 * np.cross(v[e] - c0, v[(e + 1) % len(v)] - c0)
            a += tri
            cw += np.linalg.norm(tri) * (v[e] + v[(e + 1) % len(v)] + c0) / 3.0
        mag = np.linalg.norm(a)
        areas[j] = mag
        centres[j] = cw / mag if mag > 0 else c0
    return centres, areas


def wall_profile(run, region, patch, field, axis, at_time):
    poly = mesh_instance(run, region)
    sf, nf = patch_face_range(os.path.join(poly, "boundary"), patch)
    owner = read_label_list(os.path.join(poly, "owner"))
    cells = owner[sf:sf + nf]

    tds = time_dirs(run, region)
    if not tds:
        raise RuntimeError(f"no written times under {run}")
    if at_time is None:
        tsel, dsel = tds[-1]
    else:
        tsel, dsel = min(tds, key=lambda td: abs(td[0] - at_time))

    fpath = os.path.join(run, dsel, region, field)
    if not os.path.exists(fpath):
        raise RuntimeError(f"{field} not written at t = {tsel} in {run}")
    val = read_scalar_field(fpath)
    ncells = int(owner.max()) + 1
    if val.size == 1:
        val = np.full(ncells, val[0])

    centres, _areas = patch_face_geometry(run, region, patch)
    icomp = {"x": 0, "y": 1, "z": 2}[axis]
    x = centres[:, icomp]
    order = np.argsort(x)
    return tsel, x[order], val[cells][order]


def front_position(x, d, fraction, from_end):
    """First station, scanning from the stated end, whose thickness exceeds a
    fraction of the profile's peak.  On a heated wall whose deposit starts at
    the hot end, scanning from the cold end gives the position the front has
    reached."""
    peak = d.max()
    if peak <= 0:
        return float("nan")
    thr = fraction * peak
    idx = range(d.size - 1, -1, -1) if from_end == "high" else range(d.size)
    for i in idx:
        if d[i] >= thr:
            return float(x[i])
    return float("nan")


def jaggedness(d):
    peak = d.max()
    if peak <= 0:
        return float("nan")
    return float(np.sum(np.abs(np.diff(d))) / peak)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--runs", nargs="+", required=True,
                    help="run directories, one per seed")
    ap.add_argument("--patch", required=True, help="wall patch name")
    ap.add_argument("--region", default="fluid")
    ap.add_argument("--field", default="scaleThickness",
                    help="deposit field (default scaleThickness)")
    ap.add_argument("--axis", default="x", choices=["x", "y", "z"])
    ap.add_argument("--time", type=float, default=None,
                    help="written time to read (default the last one)")
    ap.add_argument("--front-fraction", type=float, default=0.1,
                    help="fraction of the peak that defines the front")
    ap.add_argument("--front-from", default="high", choices=["high", "low"],
                    help="end of the axis the front is scanned from; on a wall "
                         "heated at low x the cold end is 'high'")
    ap.add_argument("--deterministic", default=None,
                    help="a run with the closure off, for comparison")
    ap.add_argument("--out", default="soc_ensemble",
                    help="stem for the CSV and PNG written")
    args = ap.parse_args()

    profiles = []
    xref = None
    for run in args.runs:
        t, x, d = wall_profile(run, args.region, args.patch, args.field,
                               args.axis, args.time)
        if xref is None:
            xref = x
            tref = t
        elif x.shape != xref.shape or not np.allclose(x, xref):
            raise RuntimeError(
                f"{run} has a different wall station set; every run in an "
                f"ensemble must share one mesh")
        profiles.append(d)
        print(f"  read {run}: t = {t} s, {d.size} stations, "
              f"peak {d.max():.4e} m")

    P = np.vstack(profiles)
    mean = P.mean(axis=0)
    sd = P.std(axis=0, ddof=1) if P.shape[0] > 1 else np.zeros_like(mean)
    p05 = np.percentile(P, 5, axis=0)
    p95 = np.percentile(P, 95, axis=0)

    fronts = np.array([front_position(xref, d, args.front_fraction,
                                      args.front_from) for d in P])
    jags = np.array([jaggedness(d) for d in P])

    det = None
    if args.deterministic:
        _t, xd, dd = wall_profile(args.deterministic, args.region, args.patch,
                                  args.field, args.axis, args.time)
        if dd.shape == mean.shape:
            det = dd
            det_front = front_position(xd, dd, args.front_fraction,
                                       args.front_from)
            det_jag = jaggedness(dd)

    # --- the per-station table ---------------------------------------------
    csv = args.out + ".csv"
    with open(csv, "w") as fh:
        head = (f"{args.axis}[m],mean[m],sd[m],p05[m],p95[m]"
                + (",deterministic[m]" if det is not None else "") + "\n")
        fh.write(head)
        for i in range(xref.size):
            row = [xref[i], mean[i], sd[i], p05[i], p95[i]]
            if det is not None:
                row.append(det[i])
            fh.write(",".join(f"{v:.10e}" for v in row) + "\n")

    # --- the per-run scalars ------------------------------------------------
    rcsv = args.out + "_runs.csv"
    with open(rcsv, "w") as fh:
        fh.write("run,front_position[m],jaggedness[-],peak[m],"
                 "total_thickness[m]\n")
        for run, d, f, j in zip(args.runs, P, fronts, jags):
            fh.write(f"{run},{f:.10e},{j:.6f},{d.max():.10e},"
                     f"{d.sum():.10e}\n")
        if det is not None:
            fh.write(f"{args.deterministic},{det_front:.10e},"
                     f"{det_jag:.6f},{det.max():.10e},{det.sum():.10e}\n")

    print("")
    print(f"  ensemble of {P.shape[0]} runs at t = {tref} s")
    print(f"  peak of the mean profile       {mean.max():.4e} m")
    print(f"  widest 5 to 95 band            {np.max(p95 - p05):.4e} m "
          f"at {args.axis} = {xref[np.argmax(p95 - p05)]:.4f} m")
    print(f"  front position                 mean {np.nanmean(fronts):.4f} m, "
          f"sd {np.nanstd(fronts, ddof=1) if fronts.size > 1 else 0.0:.4f} m, "
          f"range [{np.nanmin(fronts):.4f}, {np.nanmax(fronts):.4f}] m "
          f"at {args.front_fraction:.2f} of the peak")
    print(f"  jaggedness index J             mean {jags.mean():.3f}, "
          f"range [{jags.min():.3f}, {jags.max():.3f}]")
    if det is not None:
        print(f"  deterministic run              front {det_front:.4f} m, "
              f"J = {det_jag:.3f}")
    print(f"  wrote {csv} and {rcsv}")

    # --- the figure ---------------------------------------------------------
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("  matplotlib not available; no figure written")
        return 0

    fig, ax = plt.subplots(1, 2, figsize=(11.0, 4.2))

    xs = xref * 1e3
    for d in P:
        ax[0].plot(xs, d * 1e6, color="0.75", lw=0.7, zorder=1)
    ax[0].fill_between(xs, p05 * 1e6, p95 * 1e6, color="tab:blue", alpha=0.25,
                       lw=0, zorder=2, label="5 to 95 per cent")
    ax[0].plot(xs, mean * 1e6, color="tab:blue", lw=2.0, zorder=3,
               label=f"ensemble mean, {P.shape[0]} seeds")
    if det is not None:
        ax[0].plot(xs, det * 1e6, color="k", lw=1.4, ls="--", zorder=4,
                   label="deterministic")
    ax[0].set_xlabel(f"{args.axis.upper()} [mm]")
    ax[0].set_ylabel("Deposit thickness [um]")
    ax[0].set_title("Deposit profile and its band")
    ax[0].legend(frameon=False, fontsize=8)
    ax[0].grid(alpha=0.3)

    finite = fronts[np.isfinite(fronts)]
    if finite.size:
        ax[1].hist(finite * 1e3, bins=min(12, max(3, finite.size // 2)),
                   color="tab:blue", alpha=0.7, edgecolor="k", lw=0.5)
    if det is not None and np.isfinite(det_front):
        ax[1].axvline(det_front * 1e3, color="k", ls="--", lw=1.4,
                      label="deterministic")
        ax[1].legend(frameon=False, fontsize=8)
    ax[1].set_xlabel(f"Front position [mm] at "
                     f"{args.front_fraction:.0%} of the peak")
    ax[1].set_ylabel("Runs")
    ax[1].set_title("Front position over the ensemble")
    jtxt = f"J = {jags.mean():.2f} +/- {jags.std(ddof=1) if jags.size > 1 else 0.0:.2f}"
    if det is not None:
        jtxt += f"\ndeterministic J = {det_jag:.2f}"
    ax[1].annotate(jtxt, xy=(0.98, 0.96), xycoords="axes fraction",
                   ha="right", va="top", fontsize=8)
    ax[1].grid(alpha=0.3)

    fig.tight_layout()
    png = args.out + ".png"
    fig.savefig(png, dpi=160)
    fig.savefig(args.out + ".pdf")
    print(f"  wrote {png} and {args.out}.pdf")
    return 0


if __name__ == "__main__":
    sys.exit(main())
