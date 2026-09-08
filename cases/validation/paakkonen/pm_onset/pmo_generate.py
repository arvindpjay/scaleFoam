#!/usr/bin/env python3
"""
Generate the onset legs on the rebuilt Paakkonen anchor.

Track M3 of the Paakkonen match programme (ADR-094).  Specification:
the onset-shear specification in the PhdResearch repository; the mesh,
the water and every other mechanic come from
the rebuilt-anchor specification through the anchor's own generator.

Each leg is one of track M0's legs with the induction gate on, the wall-shear
term on the induction time at a declared exponent, and NOTHING else changed.
The ceiling ladder's generator does the same for its own levers, so this file
imports it and adds only what the onset needs.

THE SUBSTRATE IS 20 mm HERE, AND THAT IS THIS FAMILY'S ONE DEPARTURE FROM THE
REBUILT ANCHOR.  The anchor keeps 2 mm of 316L for the reasons
REBUILT-ANCHOR-SPEC.md section 1.3 gives, the first of which is that it leaves
the reference leg a clean reproduction of the old mesh study.  Onset asks
different questions of the same block, and section 10 of ONSET-SHEAR-SPEC.md
records the four reasons the test section's own 20 mm block is the default here:

  1. the test section's block IS 20 mm (Paakkonen 2012, section 2.1), with its
     thermocouples 2 mm inside it;
  2. an induction time is read while the wall is still finding its steady
     state, and the slab's thermal response time L^2/alpha is a hundred times
     longer at 20 mm than at 2 mm, where a clean-plate rate is read at steady
     state and the thickness cancels;
  3. a face that scales first diverts its flux sideways through the metal
     towards its bare neighbour, and the lateral conduction path that
     diversion travels is what the block thickness sets; at 2 mm the case
     would measure the mesh rather than the physics;
  4. it costs nothing on a clean plate: the ceiling ladder priced it at 0.9962
     of the base rate with the plate-mean wall temperature 0.02 K higher
     (pm_ceiling/sub_20mm), so the family stays comparable with the rest of
     the programme.

    python3 pmo_generate.py --list
    python3 pmo_generate.py --all
    python3 pmo_generate.py --only on_d54_v020
"""

import argparse
import csv
import importlib.util
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
CEILING = os.path.abspath(os.path.join(HERE, "..", "pm_ceiling"))

_spec = importlib.util.spec_from_file_location(
    "pmc_generate", os.path.join(CEILING, "pmc_generate.py"))
pmc = importlib.util.module_from_spec(_spec)
sys.modules["pmc_generate"] = pmc
_spec.loader.exec_module(pmc)
pmg = pmc.pmg

# Both generators write into their own module's HERE, so both are redirected.
pmg.HERE = HERE
pmc.HERE = HERE

# The declared calibration of ADR-065 and the anchor-fitted pair, as the
# ceiling ladder carries them.
DECLARED = pmc.DECLARED
TAU_REF = pmc.TAU_REF

# The substrate every leg of this family runs on: the test section's own block.
SUBSTRATE = 0.020
SUBSTRATE_CELLS = 10

# The gate's shipped constants.  A calibration replaces them leg by leg once
# calibrate_onset.py has run; until then a leg that names None carries the
# shipped provisional fit to Turner and Smith (1998).
IND_A = None
IND_B = None

# name, velocity [m/s], calibration, flux [W/m2], onset shear exponent p,
# purpose
LEGS = [
    ("on_d54_v020", 0.20, DECLARED, 49300.0, None,
     "declared calibration at the reference shear, gate on, no shear term: "
     "the leg every other onset leg is read against"),
    ("on_d54_v027", 0.27, DECLARED, 49300.0, None,
     "declared calibration at 0.27 m/s, gate on, no shear term"),
    ("onp_d54_v027", 0.27, DECLARED, 49300.0, "FITTED",
     "the same leg with the fitted onset shear exponent"),
    ("onp_d54_v033", 0.33, DECLARED, 49300.0, "FITTED",
     "0.33 m/s with the fitted exponent; the corrected digitisation puts this "
     "curve at 205.0 min and it is one of the three the exponent is fitted "
     "on"),
    ("onp_d54_v040", 0.40, DECLARED, 49300.0, "FITTED",
     "0.40 m/s with the fitted exponent; the test section's own curve never crosses "
     "its detection threshold there, so the measurement is a lower bound"),
]


def patch_allrun_onset(dst, p_exp, tau_ref, ind_a=None, ind_b=None):
    """Append the gate's keys to the species dictionary the Allrun composes,
    beside the line that already appends the diffusivity switch."""
    path = os.path.join(dst, "Allrun")
    txt = open(path).read()
    anchor = 'echo "temperatureDependentD       true;" ' \
             '>> constant/fluid/speciesProperties'
    if anchor not in txt:
        raise SystemExit("could not find the species append block in " + path)
    lines = [anchor,
             'echo "inductionGate               true;"'
             ' >> constant/fluid/speciesProperties',
             'echo "inductionOmegaMin           1.0;"'
             ' >> constant/fluid/speciesProperties']
    if ind_a is not None:
        lines.append('echo "inductionA                  %r;"'
                     ' >> constant/fluid/speciesProperties' % ind_a)
    if ind_b is not None:
        lines.append('echo "inductionB                  %r;"'
                     ' >> constant/fluid/speciesProperties' % ind_b)
    if p_exp is not None:
        lines += [
            'echo "inductionShearExponent      %r;"'
            ' >> constant/fluid/speciesProperties' % p_exp,
            'echo "inductionShearTauRef        %r;"'
            ' >> constant/fluid/speciesProperties' % tau_ref,
        ]
    open(path, "w").write(txt.replace(anchor, "\n".join(lines), 1))


def build(name, velocity, calib, flux, p_exp, purpose, fitted_p=None):
    if p_exp == "FITTED":
        if fitted_p is None:
            raise SystemExit(
                "%s asks for the fitted onset exponent and none was given.  "
                "Run calibrate_onset.py first and pass --p <value>." % name)
        p_exp = fitted_p

    info = pmc.build(name, velocity, calib, flux, None,
                     {"substrate": SUBSTRATE}, purpose)
    patch_allrun_onset(os.path.join(HERE, name), p_exp, TAU_REF,
                       ind_a=IND_A, ind_b=IND_B)
    info["onset_p"] = "-" if p_exp is None else p_exp
    info["substrate_mm"] = SUBSTRATE*1e3
    return info


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--list", action="store_true")
    ap.add_argument("--only", nargs="*")
    ap.add_argument("--p", type=float, default=None,
                    help="the fitted onset shear exponent")
    args = ap.parse_args()

    if args.list or not (args.all or args.only):
        for row in LEGS:
            print("%-14s U=%.2f q=%.0f p=%s  %s"
                  % (row[0], row[1], row[3], row[4], row[5]))
        return 0

    wanted = LEGS if args.all else [r for r in LEGS if r[0] in args.only]
    out = []
    for name, u, calib, flux, p_exp, purpose in wanted:
        out.append(build(name, u, calib, flux, p_exp, purpose,
                         fitted_p=args.p))
        print("built", name)

    if out:
        with open(os.path.join(HERE, "legs.csv"), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=sorted(out[0]))
            w.writeheader()
            for r in out:
                w.writerow(r)
    return 0


if __name__ == "__main__":
    sys.exit(main())
