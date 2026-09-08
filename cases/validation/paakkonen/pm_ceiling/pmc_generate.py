#!/usr/bin/env python3
"""
Generate the ceiling ladder and the wall-shear-factor legs on the rebuilt
Paakkonen anchor.

Track M4 of the Paakkonen match programme (ADR-094).  Specifications:
the shear-factor specification and the rebuilt-anchor specification
in the PhdResearch repository.  Work order: IMPLEMENTATION-PLAN.md beside this
file.

Every leg here is one of track M0's legs with a controlled set of changes and
nothing else, so this script imports ../pm_anchor/pm_generate.py and calls its
own make_run with the destination redirected.  What this file adds on top is
exactly the list below, one lever per leg:

  * the wall-shear factor keys (shearFactor, tau_ref, exponent, source),
    appended to the species dictionary the case's Allrun composes;
  * the turbulent Schmidt number;
  * chemistryDepth;
  * temperatureDependentD;
  * the wall-normal mesh, by adding a heating configuration whose wall segment
    carries the mesh study's level-3 cell count, so that a_v = 1/dy1 is
    re-derived by the anchor's own generator and never typed in;
  * the calcite solubility line, by writing a case-local database with the
    three-term Ellis (1959) fit in place of the four-term Plummer and
    Busenberg (1982) one;
  * the substrate thickness.

Batch D lands the pre-exponential on the 0.27, 0.33 and 0.40 m/s series
rather than on the 0.20 m/s point, because the matrix track found every
Reynolds-6000 point of Paakkonen 2016 Fig. 5 sitting three to four times above
the test section's own Fig. 8 resistance slope at the same condition.  Its legs carry
pre-exponentials that are measured during the landing, so they are built one at
a time through --custom and recorded in d_legs.csv as they are built.

    python3 pmc_generate.py --all
    python3 pmc_generate.py --only sf_d54_v020 sf_d54_v040
    python3 pmc_generate.py --list
    python3 pmc_generate.py --custom d1a1_v027 0.27 147700 1.40e15 49300 none
"""

import argparse
import importlib.util
import os
import re
import shutil
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ANCHOR = os.path.abspath(os.path.join(HERE, "..", "pm_anchor"))

_spec = importlib.util.spec_from_file_location(
    "pm_generate", os.path.join(ANCHOR, "pm_generate.py"))
pmg = importlib.util.module_from_spec(_spec)
sys.modules["pm_generate"] = pmg
_spec.loader.exec_module(pmg)

# make_run writes into pmg.HERE; everything else it reads (the level-2
# template, the precursor profiles, the water table) is already absolute to
# pm_anchor and stays there.
pmg.HERE = HERE

# --- the declared reference wall shear ------------------------------------
# Plate-mean wall shear stress of the 0.20 m/s chemistry-off flow check on the
# rebuilt anchor mesh, pm_anchor/flow_v020, reported in pm_anchor/results.csv
# as tau_w_mean of d54_v020 (0.1741593823918317 Pa).  Held for every leg, so
# the factor is one at 0.20 m/s and the prefactor keeps its calibrated meaning
# there.  Orchestrator decision, 5 September 2026.
TAU_REF = 0.17416

# The mesh study's level 3, as a heating configuration of the anchor's own
# generator.  Wall segment 60 cells at expansion 50 over the same 0.35 of the
# 19 mm channel, mid segment 40, outer segment 60: Ny = 160 and
# dy1 = 8.696 um, half of level 2's 17.082 um.  a_v = 1/dy1 follows from the
# mesh inside make_run and is never typed in.
pmg.HEATING["oneside_l3"] = (
    0.019, ((0.35, 60, 50.0), (0.30, 40, 1.0), (0.35, 60, 0.02)), "wall")

# Ellis (1959), the three-term line this project ran before ADR-073 adopted
# the four-term Plummer and Busenberg (1982) regression.
ELLIS_LINE = "-analytic 17.118 -0.046528 -3496"

DECLARED = (54000, "1.366")          # ADR-065: Ea from Turner and Smith
FITTED = (147700, "3.6914e14")       # landed on the rebuilt anchor by M0

# name, velocity, (Ea, A_r), flux, shear m or None, extra levers, purpose
LEGS = [
    # --- Batch A: the shear factor at m = 1 on both parameter sets ---------
    ("sf_d54_v020", 0.20, DECLARED, 49300.0, 1.0, {},
     "shear factor at the reference condition, declared calibration"),
    ("sf_d54_v027", 0.27, DECLARED, 49300.0, 1.0, {},
     "shear factor, declared calibration"),
    ("sf_d54_v033", 0.33, DECLARED, 49300.0, 1.0, {},
     "shear factor, declared calibration"),
    ("sf_d54_v040", 0.40, DECLARED, 49300.0, 1.0, {},
     "shear factor, declared calibration"),
    ("sf_f147_v020", 0.20, FITTED, 49300.0, 1.0, {},
     "shear factor at the reference condition, anchor-fitted calibration"),
    ("sf_f147_v027", 0.27, FITTED, 49300.0, 1.0, {},
     "shear factor, anchor-fitted calibration"),
    ("sf_f147_v033", 0.33, FITTED, 49300.0, 1.0, {},
     "shear factor, anchor-fitted calibration"),
    ("sf_f147_v040", 0.40, FITTED, 49300.0, 1.0, {},
     "shear factor, anchor-fitted calibration"),

    # --- Batch B: the exponent sweep and the worked-example condition ------
    ("msw_d54_v040_m050", 0.40, DECLARED, 49300.0, 0.5, {},
     "exponent sweep, m = 0.5"),
    ("msw_d54_v040_m187", 0.40, DECLARED, 49300.0, 1.87, {},
     "exponent sweep, m = 1.87"),
    ("we_d54_v027_q576", 0.27, DECLARED, 57600.0, 1.0, {},
     "worked-example condition, declared calibration"),
    ("we_f147_v027_q576", 0.27, FITTED, 57600.0, 1.0, {},
     "worked-example condition, anchor-fitted calibration"),

    # --- Batch C: the ceiling ladder, factor off, one change per leg -------
    ("base_v020", 0.20, DECLARED, 49300.0, None, {},
     "ladder base, this build's reproduction of pm_anchor/d54_v020"),
    ("cd_dy1", 0.20, DECLARED, 49300.0, None, {"chem_depth": 17.0824e-6},
     "chemistryDepth at one first cell"),
    ("cd_3dy1", 0.20, DECLARED, 49300.0, None, {"chem_depth": 51.2472e-6},
     "chemistryDepth at three first cells"),
    ("sct_050", 0.20, DECLARED, 49300.0, None, {"sct": 0.5},
     "turbulent Schmidt number 0.5"),
    ("sct_090", 0.20, DECLARED, 49300.0, None, {"sct": 0.9},
     "turbulent Schmidt number 0.9"),
    ("sct_100", 0.20, DECLARED, 49300.0, None, {"sct": 1.0},
     "turbulent Schmidt number 1.0"),
    ("mesh_l3", 0.20, DECLARED, 49300.0, None, {"heating": "oneside_l3"},
     "near-wall mesh at the mesh study's level 3"),
    ("ksp_3term", 0.20, DECLARED, 49300.0, None, {"three_term": True},
     "three-term Ellis calcite solubility line"),
    ("dt_off", 0.20, DECLARED, 49300.0, None, {"temp_dep_d": False},
     "temperature-dependent diffusivity off"),
    ("sub_20mm", 0.20, DECLARED, 49300.0, None, {"substrate": 0.020},
     "20 mm substrate, the test section's own block thickness"),
]

BATCH = {"A": [l[0] for l in LEGS[:8]],
         "B": [l[0] for l in LEGS[8:12]],
         "C": [l[0] for l in LEGS[12:]]}


# ------------------------------------------------------------------ patches

def _sub_file(path, pattern, repl, count=1):
    txt = open(path).read()
    new, n = re.subn(pattern, repl, txt, count=count, flags=re.M)
    if n != count:
        raise SystemExit(f"pattern {pattern!r} matched {n} times in {path}")
    open(path, "w").write(new)


def patch_species(dst, sct=None, chem_depth=None):
    """Sct and chemistryDepth live in the species dictionary the Allrun
    composes from speciesProperties.base."""
    p = os.path.join(dst, "speciesProperties.base")
    if sct is not None:
        _sub_file(p, r"^Sct\s+\S+;.*$",
                  f"Sct                         {sct};"
                  f"   // ceiling ladder lever")
    if chem_depth is not None:
        _sub_file(p, r"^chemistryDepth\s+\S+;.*$",
                  f"chemistryDepth              {chem_depth:.7g};"
                  f"   // m, ceiling ladder lever")


def patch_allrun_species(dst, shear=None, temp_dep_d=True):
    """The shear-factor keys and temperatureDependentD are appended to the
    species dictionary by the Allrun, beside the line that already appends the
    diffusivity switch."""
    p = os.path.join(dst, "Allrun")
    txt = open(p).read()
    anchor = 'echo "temperatureDependentD       true;" ' \
             '>> constant/fluid/speciesProperties'
    if anchor not in txt:
        raise SystemExit(f"could not find the species append block in {p}")
    lines = [f'echo "temperatureDependentD       '
             f'{"true" if temp_dep_d else "false"};" '
             f'>> constant/fluid/speciesProperties']
    if shear is not None:
        m, tau_ref = shear
        lines += [
            'echo "shearFactor                 true;"'
            ' >> constant/fluid/speciesProperties',
            f'echo "shearFactorTauRef           {tau_ref};"'
            ' >> constant/fluid/speciesProperties',
            f'echo "shearFactorExponent         {m};"'
            ' >> constant/fluid/speciesProperties',
            'echo "shearFactorSource           wallShearStress;"'
            ' >> constant/fluid/speciesProperties',
        ]
    open(p, "w").write(txt.replace(anchor, "\n".join(lines), 1))


def patch_three_term(dst):
    """A case-local database carrying the three-term Ellis (1959) calcite line,
    and an Allrun that copies it in place of the repository's."""
    src = os.path.abspath(os.path.join(ANCHOR, "..", "..", "..", "..",
                                       "chemistry", "phreeqc.dat"))
    out = os.path.join(dst, "phreeqc_ellis.dat")
    txt = open(src, encoding="latin-1").read()
    pat = re.compile(r"^(\tCaCO3 = CO3-2 \+ Ca\+2\n\t-log_k -8\.48\n"
                     r"\t-delta_h -2\.297 kcal\n)\t-analytic [^\n]*$", re.M)
    new, n = pat.subn(
        r"\1\t" + ELLIS_LINE + "   # Ellis (1959) three-term fit, the "
        "ceiling ladder's solubility lever; the family's own line is the "
        "four-term Plummer and Busenberg (1982) regression of ADR-073", txt)
    if n != 1:
        raise SystemExit(f"calcite analytic line matched {n} times in {src}")
    open(out, "w", encoding="latin-1").write(new)
    _sub_file(os.path.join(dst, "Allrun"),
              r"^cp \.\./\.\./\.\./\.\./\.\./chemistry/phreeqc\.dat constant/$",
              "cp phreeqc_ellis.dat constant/phreeqc.dat"
              "   # three-term Ellis line, ceiling ladder lever")


def patch_substrate(dst, thickness, ncells=10):
    """The solid block's thickness and its wall-normal cell count."""
    p = os.path.join(dst, "system", "blockMeshDict")
    _sub_file(p, r"^yBot    -\S+;$", f"yBot    -{thickness};")
    _sub_file(p, r"^//   Solid:  -\S+ < y < 0 m   \(2 mm AISI 316L\)$",
              f"//   Solid:  -{thickness} < y < 0 m   "
              f"({thickness*1e3:.0f} mm AISI 316L, the test section's own block "
              f"thickness; ceiling ladder lever)")
    _sub_file(p, r"^    // Solid: (\d+) x 5$",
              lambda m: f"    // Solid: {m.group(1)} x {ncells}, "
                        f"{thickness*1e3:.0f} mm substrate")
    _sub_file(p, r"^    hex \(0 1 2 3 6 7 8 9\) \((\d+) 5 1\)",
              lambda m: f"    hex (0 1 2 3 6 7 8 9) ({m.group(1)} "
                        f"{ncells} 1)")


def patch_timestep(dst, deltat=None, chem_interval=None):
    """The production phase's transport time step and the number of steps
    between chemistry calls.

    The case's own Allrun sets both through foamDictionary at the head of each
    phase, so editing controlDict alone changes nothing; the second occurrence
    of each entry is the production phase and is the one moved here.  Phase 1,
    the five-second flow development at deltaT 0.005 s, is left alone.

    `chemistryInterval` is a COUNT OF TIME STEPS, read as a label in
    scaleFoam.C, so the simulated interval between chemistry calls is
    chemistryInterval * deltaT.  The family's own production setting is
    deltaT 0.1 s with chemistryInterval 1, one call every 0.1 s."""
    p = os.path.join(dst, "Allrun")
    txt = open(p).read()
    if deltat is not None:
        old = "foamDictionary system/controlDict -entry deltaT -set 0.1"
        if txt.count(old) != 1:
            raise SystemExit(f"production deltaT line matched "
                             f"{txt.count(old)} times in {p}")
        txt = txt.replace(
            old, f"foamDictionary system/controlDict -entry deltaT "
                 f"-set {deltat}   # cost rung: transport time step")
    if chem_interval is not None:
        old = ("foamDictionary system/controlDict -entry chemistryInterval "
               "-set 1\nfoamDictionary system/controlDict -entry "
               "splittingMethod -set Strang")
        if txt.count(old) != 1:
            raise SystemExit(f"production chemistryInterval line matched "
                             f"{txt.count(old)} times in {p}")
        txt = txt.replace(
            old, f"foamDictionary system/controlDict -entry "
                 f"chemistryInterval -set {chem_interval}"
                 f"   # cost rung: time steps between chemistry calls\n"
                 f"foamDictionary system/controlDict -entry splittingMethod "
                 f"-set Strang")
    open(p, "w").write(txt)


def patch_p1_maxiter(dst, maxiter=2000):
    """The pressure equation's GAMG iteration limit during flow development.
    With the shipped 200 the development phase does not converge once the first
    cell is at or below about 8.7 um (m1a_generate.py, P1_MAXITER)."""
    p = os.path.join(dst, "system", "fluid", "fvSolution")
    _sub_file(p, r"^(\s*)maxIter\s+200;", r"\g<1>maxIter         %d;" % maxiter,
              count=2)


# ------------------------------------------------------------------- driver

def build(name, velocity, calib, flux, shear_m, levers, purpose):
    e_a, a_r = calib
    heating = levers.get("heating", "oneside")
    substrate = levers.get("substrate")

    old_solid, old_prec, old_depth = pmg.SOLID_T, pmg.PRECURSOR, pmg.CHEM_DEPTH
    if levers.get("chem_depth") is not None:
        # Set on the anchor's generator as well as in the dictionary, so the
        # cell count the case header quotes is the one the run selects.
        pmg.CHEM_DEPTH = levers["chem_depth"]
    if substrate is not None:
        pmg.SOLID_T = substrate
    if heating == "oneside_l3":
        # The profile transfers cell for cell, so a refined wall-normal mesh
        # reads its own precursor.  precursor/make_l3_precursor.py builds it.
        pmg.PRECURSOR = os.path.join(HERE, "precursor")
    try:
        info = pmg.make_run(name, velocity, e_a, a_r, heating, "base", "on",
                            flux=flux, endtime=1205.0, threads=4,
                            purpose=purpose)
    finally:
        pmg.SOLID_T, pmg.PRECURSOR, pmg.CHEM_DEPTH = (
            old_solid, old_prec, old_depth)

    patch_species(os.path.join(HERE, name),
                  sct=levers.get("sct"), chem_depth=levers.get("chem_depth"))
    patch_allrun_species(os.path.join(HERE, name),
                         shear=None if shear_m is None else (shear_m, TAU_REF),
                         temp_dep_d=levers.get("temp_dep_d", True))
    if levers.get("three_term"):
        patch_three_term(os.path.join(HERE, name))
    if substrate is not None:
        patch_substrate(os.path.join(HERE, name), substrate)
    if heating == "oneside_l3":
        patch_p1_maxiter(os.path.join(HERE, name))
    if levers.get("deltat") is not None or levers.get("chem_interval") \
            is not None:
        patch_timestep(os.path.join(HERE, name),
                       deltat=levers.get("deltat"),
                       chem_interval=levers.get("chem_interval"))

    info["shear_m"] = shear_m
    info["flux"] = flux
    info["levers"] = ",".join(f"{k}={v}" for k, v in sorted(levers.items())) \
        or "-"
    info["purpose"] = purpose
    return info


D_LEDGER = os.path.join(HERE, "d_legs.csv")


def record_d_leg(info, purpose):
    """Batch D's legs carry pre-exponentials that are measured during the
    landing, so each one is appended to a ledger as it is built and the
    post-processing reads its metadata from there."""
    new = not os.path.exists(D_LEDGER)
    with open(D_LEDGER, "a") as fh:
        if new:
            fh.write("case,velocity,e_a,a_r,flux,shear_m,dy1,a_v,purpose\n")
        fh.write(f"{info['name']},{info['velocity']},{info['e_a']},"
                 f"{info['a_r']},{info['flux']},{info['shear_m']},"
                 f"{info['dy1']},{info['a_v']},\"{purpose}\"\n")


def build_custom(name, velocity, e_a, a_r, flux, shear_m, purpose,
                 levers=None):
    info = build(name, velocity, (int(e_a), a_r), float(flux), shear_m,
                 levers or {}, purpose)
    record_d_leg(info, purpose)
    return info


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--batch", nargs="*", default=None, choices=list(BATCH))
    ap.add_argument("--only", nargs="*", default=None)
    ap.add_argument("--list", action="store_true")
    ap.add_argument("--custom", nargs="*", default=None,
                    metavar="NAME U EA AR FLUX M",
                    help="one batch-D leg: name, velocity m/s, activation "
                         "energy J/mol, pre-exponential mol/(m2 s), heat flux "
                         "W/m2, and the shear exponent or the word none")
    ap.add_argument("--purpose", default="batch D leg")
    ap.add_argument("--deltat", type=float, default=None,
                    help="transport time step, s")
    ap.add_argument("--chem-interval", type=int, default=None,
                    help="time steps between chemistry calls")
    args = ap.parse_args()

    if args.list:
        for (n, v, c, q, m, lv, p) in LEGS:
            print(f"{n:20s} {v:5.2f} m/s  Ea {c[0]:6d}  A_r {c[1]:>10s}  "
                  f"q {q/1000:5.1f} kW/m2  m {str(m):>4s}  {p}")
        return

    if args.custom:
        if len(args.custom) != 6:
            sys.exit("--custom takes NAME U EA AR FLUX M")
        n, u, ea, ar, q, m = args.custom
        lv = {}
        if args.deltat is not None:
            lv["deltat"] = args.deltat
        if args.chem_interval is not None:
            lv["chem_interval"] = args.chem_interval
        rows = [build_custom(n, float(u), ea, ar, q,
                             None if m.lower() == "none" else float(m),
                             args.purpose, lv)]
        for r in rows:
            print(f"{r['name']:20s} {r['velocity']:5.2f} m/s  "
                  f"q {r['flux']/1000:5.1f} kW/m2  Ea {r['e_a']}  "
                  f"A_r {r['a_r']}  m {r['shear_m']}  "
                  f"dy1 {r['dy1']*1e6:.4f} um  a_v {r['a_v']:.1f}")
        return

    want = None
    if args.only:
        want = set(args.only)
    elif args.batch:
        want = set(sum((BATCH[b] for b in args.batch), []))
    elif not args.all:
        sys.exit("give --all, --batch or --only")

    rows = []
    for (n, v, c, q, m, lv, p) in LEGS:
        if want is not None and n not in want:
            continue
        rows.append(build(n, v, c, q, m, lv, p))

    print(f"{'leg':20s} {'U':>5s} {'q kW/m2':>8s} {'Ea':>7s} {'A_r':>11s} "
          f"{'m':>5s} {'Ny':>4s} {'dy1 um':>8s} {'a_v 1/m':>10s} "
          f"{'zone':>5s}  levers")
    for r in rows:
        print(f"{r['name']:20s} {r['velocity']:5.2f} {r['flux']/1000:8.1f} "
              f"{r['e_a']:7d} {r['a_r']:>11s} {str(r['shear_m']):>5s} "
              f"{r['ny']:4d} {r['dy1']*1e6:8.4f} {r['a_v']:10.1f} "
              f"{r['nchem']:5d}  {r['levers']}")


if __name__ == "__main__":
    main()
