#!/usr/bin/env python3
"""
EA147T pair: the activation-energy test on the transported-excess basis.

The record holds two measurements of the Reynolds-ratio damping that differ in
two things at once: 147,700 J/mol on the superseded water-inventory-reset basis
(damping 5.22, cases ../ea147_re6000 and ../ea147_re12000), and 54,000 J/mol on
the transported-excess basis of ADR-079 (damping 1.18, runs level2 and
re12000_level2 of ../m1a_mesh_study).  This directory runs 147,700 J/mol on the
transported basis so that the activation energy is the only difference.

The case mechanics are the mesh study's own, unchanged: this script imports
../m1a_mesh_study/m1a_generate.py and overrides exactly five things.

  * the output directory, so the runs land here;
  * the pre-exponential A_r;
  * the activation energy E_a;
  * the run list, which is the two runs of the pair on the level-2 mesh;
  * two comment lines of the generated Allrun, so that a run script names the
    family it belongs to.

Everything else -- the three-segment wall-normal grading at 30/20/30 cells, the
a_v = 1/dy1 rescaling, chemistryDepth 114 um, the four-term calcite solubility
line taken from the repository's chemistry/phreeqc.dat at run time, the
transported C_Hex and C_Oex seeded from PhreeqcRM's own equilibration, Strang
splitting with chemistryInterval 1 at a 0.1 s flow step, endTime 1205 s and the
605 to 1205 s metric window -- is whatever the mesh study does, because it is
the mesh study's code that writes it.

Usage:
    python3 ea147t_generate.py --ar 7.8322e13
    python3 ea147t_generate.py --ar 7.8322e13 --only re6000
"""

import argparse
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
STUDY = os.path.abspath(os.path.join(HERE, "..", "m1a_mesh_study"))
sys.path.insert(0, STUDY)

import m1a_generate as m1a          # noqa: E402

# The two seed values for the transported excess components, mol/m3, as
# produced by the mesh study's seed_excess.sh from this same anchor's
# SOLUTION 1.  The water is identical in every run of both families, so the
# seed carries over; seed_excess.sh here regenerates it from scratch.
HEX_SEED = 5.754175400000
OEX_SEED = 17.857484000000

E_A = 147700          # J/mol, the apparent value of Paakkonen et al. 2016
ENDTIME = 1205.0      # s, the mesh study's own end time
THREADS = 1           # ADR-074: four threads are not reproducible run to run

# Level 2 of the mesh study: the anchor's own wall-normal mesh.
NW, NM = 30, 20

RUNS = [("re6000", 6000), ("re12000", 12000)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ar", required=True,
                    help="pre-exponential A_r in mol/(m2 s), written to the "
                         "-parms line verbatim, e.g. 7.8322e13")
    ap.add_argument("--ea", type=int, default=E_A, help="activation energy, "
                    "J/mol")
    ap.add_argument("--endtime", type=float, default=ENDTIME)
    ap.add_argument("--threads", type=int, default=THREADS)
    ap.add_argument("--anchor", default=m1a.DEFAULT_ANCHOR)
    ap.add_argument("--only", nargs="*", default=None)
    args = ap.parse_args()

    if not os.path.isdir(args.anchor):
        sys.exit(f"anchor case not found: {args.anchor}")

    # The five overrides.  A_r is carried as a string so that it reaches the
    # -parms line in the exponent form it was given in rather than as a
    # fifteen-digit decimal.
    m1a.HERE = HERE
    m1a.A_R = args.ar
    m1a.E_A = args.ea
    m1a.SEED["C_Hex"] = HEX_SEED
    m1a.SEED["C_Oex"] = OEX_SEED
    m1a.ALLRUN = (m1a.ALLRUN
                  .replace('# M1a mesh study, run "{name}"',
                           '# EA147T pair, run "{name}"')
                  .replace("# Parameters (see ../README.md and the M1a "
                           "specification):",
                           "# Parameters (see ../README.md and "
                           "../m1a_mesh_study/README.md):"))

    want = set(args.only) if args.only else None
    rows = []
    for name, re in RUNS:
        if want is not None and name not in want:
            continue
        rows.append(m1a.make_run(
            name, NW, NM, args.anchor, args.endtime, args.threads,
            reynolds=re, excess=True,
            purpose=(f"EA147T pair at Re = {re}: the activation-energy test "
                     f"on the transported-excess basis.")))

    print(f"A_r = {args.ar} mol/(m2 s), E_a = {args.ea} J/mol, "
          f"endTime = {args.endtime} s")
    print(f"{'run':12s} {'Re':>6s} {'Ny':>5s} {'cells':>7s} {'dy1 [um]':>10s} "
          f"{'a_v [1/m]':>12s} {'zone cells':>11s}")
    for r in rows:
        print(f"{r['name']:12s} {r['re']:6d} {r['ny']:5d} {r['cells']:7d} "
              f"{r['dy1']*1e6:10.4f} {r['a_v']:12.1f} {r['nchem']:11d}")


if __name__ == "__main__":
    main()
