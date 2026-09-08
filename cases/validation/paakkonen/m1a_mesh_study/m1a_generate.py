#!/usr/bin/env python3
"""
M1a mesh study: generate the case family from the calibration anchor.

Programme row B-01; specification the research repository

Every run directory produced here is the anchor case
(cases/validation/paakkonen/w03t_matched_window) with a controlled set of
changes and nothing else:

  * blockMeshDict            wall-normal cell counts only (axial mesh held)
  * speciesProperties.base   chemistryDepth in metres replaces chemistryLayers
  * w03_fouling.pqi          a_v = 1/dy1 rescaled per level; Ea = 54000 J/mol
  * system/fluid/fvSchemes   species div scheme (limitedLinear, or the A/B leg)
  * system/controlDict       endTime, Strang, chemistryInterval 1, FO sampling

The a_v rescaling is not optional: a_v * dy1 = 1 is what makes the volumetric
sink in the wall cell row equivalent to a surface flux, so holding a_v fixed
while refining would sweep the surface rate under the name of a mesh study.

Usage:
    python3 m1a_generate.py [--endtime 3605] [--anchor <path>]
"""

import argparse
import math
import os
import re
import shutil
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_ANCHOR = os.path.abspath(
    os.path.join(HERE, "..", "w03t_matched_window"))

# --- fixed physics and numerics for the whole family ---
A_R = 1.366           # mol/(m2 s), ADR-067 Decision 6: carried, not re-fitted
E_A = 54000           # J/mol, effective Turner and Smith value, ADR-065
N_ORDER = 2           # ADR-064
CHEM_DEPTH = 114e-6   # m, ADR-069 Decision 3
DELTAT = 0.1          # s, production flow step, ADR-072
WRITEINT = 300        # s, field writes; 605 s is hit exactly (5 + 2*300)
FO_INTERVAL = 50      # s, function-object sampling of the calcite integral

# --- geometry of the anchor's fluid block (m) ---
CHANNEL_H = 0.019
SEG_FRAC = (0.35, 0.30, 0.35)
SEG_EXP = (50.0, 1.0, 0.02)


def first_cell(n, frac=SEG_FRAC[0], length=CHANNEL_H, exp_ratio=SEG_EXP[0]):
    """First cell height of a blockMesh simpleGrading segment."""
    seg = frac * length
    r = exp_ratio ** (1.0 / (n - 1))
    return seg * (r - 1.0) / (r ** n - 1.0), r


def cell_geometry(n):
    """Return (heights, face positions, cell centres) of the wall segment."""
    h1, r = first_cell(n)
    heights = [h1 * r ** k for k in range(n)]
    faces, centres, acc = [], [], 0.0
    for h in heights:
        centres.append(acc + 0.5 * h)
        acc += h
        faces.append(acc)
    return heights, faces, centres


def zone_cells(n, depth):
    """Cells selected by chemistryDepth: cell centre within `depth` of the
    wall face centre (createPhreeqcRM.H:296-317)."""
    _, faces, centres = cell_geometry(n)
    k = sum(1 for c in centres if c <= depth)
    return k, (faces[k - 1] if k else 0.0)


# --- the mesh family: wall-segment cell counts, mid-segment cell counts ---
# Runs whose flow-development phase carries no reaction; see PHASE1_ZERO.
ZERO_PHASE1 = set()

# Runs whose flow-development phase raises the GAMG iteration limit on the
# pressure equation.  With the shipped limit of 200 the pressure equation does
# not converge during flow development once the first cell is at or below
# about 8.7 um: level3 hits the limit on 609 occasions and recovers, level4
# hits it and does not, and the velocity field it then hands to the species
# equations is bad enough that PhreeqcRM cannot speciate the result.  Phase 2
# runs with frozenFlow and solves no pressure equation at all, so the setting
# touches only the development phase.
P1_MAXITER = {"level4": 2000, "level4b": 2000, "re12000_level4": 2000,
              "re12000_level4b": 2000, "level3_p1check": 2000}

# The intended fourth level, level4 at a 4.46 um first cell, cannot be run:
# see the case README.  level4b is the fourth level that can be, at a reduced
# refinement ratio of 1.49 from level3 instead of 1.95.  Both are generated,
# level4 so that the attempt and its failure stay in the record.
LEVELS = [
    ("level1", 15, 10),
    ("level2", 30, 20),   # the anchor's own mesh
    ("level3", 60, 40),
    ("level4b", 90, 60),  # attempted, unrunnable: see the case README
    ("level4", 118, 79),  # attempted, unrunnable: see the case README
]

SPECIES = ("C_Ca", "C_C4", "C_Na", "C_Cl")
EXCESS = ("C_Hex", "C_Oex")
D_EXCESS = "2.3e-9"     # water self-diffusion at 298.15 K, provisional
# Seed values for the transported excess components, mol/m3, taken from
# PhreeqcRM's own equilibration of this case's SOLUTION 1 (seed_excess.sh).
# The water is identical in every run of the family, so one seed serves all.
SEED = {"C_Hex": None, "C_Oex": None}

# Inlet conditions per Reynolds number, taken from the project's existing
# ea147_re6000 / ea147_re12000 pair so that the two families are set up the
# same way: only the inlet U, k and omega of changeDictionaryDict change.
RE_INLET = {
    6000:  dict(U="0.127", k="6.0e-5", omega="5.33"),
    12000: dict(U="0.2530", k="2.4e-4", omega="10.63"),
}
LIMITED = "Gauss limitedLinear 1"
UPWIND = "Gauss linearUpwind default"


def block_lines(nw, nm):
    """The fluid hex entry for blockMeshDict."""
    ny = 2 * nw + nm
    return f"""    hex (3 2 4 5 9 8 10 11) (100 {ny} 1)
    simpleGrading
    (
        1
        (
            ({SEG_FRAC[0]} {nw} {SEG_EXP[0]})
            ({SEG_FRAC[1]} {nm} {SEG_EXP[1]})
            ({SEG_FRAC[2]} {nw} {SEG_EXP[2]})
        )
        1
    )"""


def write_blockmesh(anchor_text, nw, nm, path):
    """Replace the fluid block of the anchor's blockMeshDict."""
    start = anchor_text.index("    hex (3 2 4 5 9 8 10 11)")
    end = anchor_text.index(");", start)
    head = anchor_text[:start]
    tail = anchor_text[end:]
    ny = 2 * nw + nm
    dy1, r = first_cell(nw)
    note = (f"    // M1a level: wall segments {nw} cells, middle {nm}, "
            f"Ny = {ny}\n"
            f"    // first cell dy1 = {dy1*1e6:.4f} um, "
            f"segment ratio r = {r:.6f}, a_v = {1.0/dy1:.1f} 1/m\n")
    with open(path, "w") as fh:
        fh.write(head + note + block_lines(nw, nm) + "\n" + tail)


def write_species_props(anchor_text, path, depth, excess):
    """chemistryDepth in metres replaces the legacy chemistryLayers; with
    `excess`, two transported excess components replace the ADR-018
    water-inventory reset (B-06).  The solver derives that from the species
    list itself: C_Hex and C_Oex map to PhreeqcRM's own H and O components
    and the reset is then not consulted."""
    out = []
    for line in anchor_text.splitlines():
        if line.strip().startswith("chemistryLayers"):
            out.append(f"chemistryDepth              {depth:.6g};"
                       f"   // m, fixed in metres (ADR-069)")
        elif excess and line.strip().startswith("species"):
            out.append("species (" + " ".join(SPECIES + EXCESS) + ");")
        else:
            out.append(line)
    if excess:
        out += ["",
                "// Transported excess H and O (B-06) in place of the ADR-018",
                "// water-inventory reset.  No measured diffusivity exists for",
                "// this bookkeeping quantity; water's own self-diffusion",
                "// coefficient is used, provisionally."]
        for name, pq in zip(EXCESS, ("H", "O")):
            out.append(f"{name} {{ D D [0 2 -1 0 0 0 0] {D_EXCESS}; "
                       f"phreeqcName {pq}; }}")
    with open(path, "w") as fh:
        fh.write("\n".join(out) + "\n")


def write_pqi(anchor_text, path, a_v):
    out = []
    for line in anchor_text.splitlines():
        if line.strip().startswith("-parms"):
            out.append(f"        -parms  {A_R}  {E_A}  {N_ORDER}  {a_v:.1f}")
        else:
            out.append(line)
    with open(path, "w") as fh:
        fh.write("\n".join(out) + "\n")


def write_fvschemes(anchor_text, path, scheme, excess):
    out = []
    for line in anchor_text.splitlines():
        stripped = line.strip()
        replaced = False
        for sp in SPECIES:
            if stripped.startswith(f"div(phiV,{sp})"):
                out.append(f"    div(phiV,{sp})  {scheme};")
                if excess and sp == SPECIES[-1]:
                    for e in EXCESS:
                        out.append(f"    div(phiV,{e})  {scheme};")
                replaced = True
                break
        if not replaced:
            out.append(line)
    with open(path, "w") as fh:
        fh.write("\n".join(out) + "\n")


def add_excess_fields(dst, anchor, seed):
    """0.orig fields, changeDictionaryDict entries and the fvSolution solver
    selector for the two transported excess components, from C_Ca's."""
    src = open(os.path.join(anchor, "0.orig", "C_Ca")).read()
    for name in EXCESS:
        txt = src.replace("object      C_Ca;", f"object      {name};")
        txt = re.sub(r"internalField\s+uniform\s+\S+;",
                     f"internalField   uniform {seed[name]:.12e};", txt)
        with open(os.path.join(dst, "0.orig", name), "w") as fh:
            fh.write(txt)

    cd = os.path.join(dst, "system", "fluid", "changeDictionaryDict")
    txt = open(cd).read()
    m = re.search(r"\nC_Ca\n\{.*?\n\}\n", txt, re.S)
    block = m.group(0)
    add = ""
    for name in EXCESS:
        b = block.replace("\nC_Ca\n", f"\n{name}\n")
        b = b.replace("uniform 3.4;", f"uniform {seed[name]:.12e};")
        add += b
    open(cd, "w").write(txt[:m.end()] + add + txt[m.end():])

    fs = os.path.join(dst, "system", "fluid", "fvSolution")
    txt = open(fs).read().replace("C_Ca|C_C4|C_Na|C_Cl)",
                                  "C_Ca|C_C4|C_Na|C_Cl|C_Hex|C_Oex)")
    open(fs, "w").write(txt)


def set_reynolds(path, re):
    """Rewrite the inlet U, k and omega of changeDictionaryDict for `re`."""
    if re == 6000:
        return
    v = RE_INLET[re]
    base = RE_INLET[6000]
    txt = open(path).read()
    txt = txt.replace(f"uniform ({base['U']} 0 0)", f"uniform ({v['U']} 0 0)")
    txt = txt.replace(f"uniform {base['k']};", f"uniform {v['k']};")
    txt = txt.replace(f"uniform {base['omega']};", f"uniform {v['omega']};")
    open(path, "w").write(txt)


def write_controldict(anchor_text, path):
    """Function objects sample on runTime so the deposit series is dense
    while field writes stay rare."""
    text = anchor_text
    text = text.replace("        executeControl  writeTime;\n"
                        "        writeControl    writeTime;\n",
                        f"        executeControl  runTime;\n"
                        f"        executeInterval {FO_INTERVAL};\n"
                        f"        writeControl    runTime;\n"
                        f"        writeInterval   {FO_INTERVAL};\n")
    with open(path, "w") as fh:
        fh.write(text)


ALLRUN = """#!/bin/bash
cd "${{0%/*}}" || exit 1
. ${{WM_PROJECT_DIR:?}}/bin/tools/RunFunctions

# ============================================================
# M1a mesh study, run "{name}"
#
# {purpose}
#
# Parameters (see ../README.md and the M1a specification):
#   wall-normal cells   {nw} / {nm} / {nw}  -> Ny = {ny}
#   first cell dy1      {dy1_um:.4f} um
#   a_v = 1/dy1         {a_v:.1f} 1/m        (rescaled per level)
#   A_r                 {a_r} mol/(m2 s)
#   Ea                  {e_a} J/mol
#   n                   {n_order}
#   chemistryDepth      {depth_um:.4f} um    ({nchem} cells per column,
#                       zone outer face {zone_um:.2f} um)
#   species div scheme  {scheme}
#   Reynolds number     {re}
#   splitting           Strang, chemistryInterval 1, deltaT {deltat} s
#   production window   605 s to {endtime} s
#   phase-1 reaction    {phase1_note}
#   phase-1 p_rgh limit {p1_maxiter}
#   H and O bookkeeping {excess_note}
#   phreeqcThreads      {threads}
# ============================================================

ENDTIME={endtime}
WRITEINT={writeint}
THREADS={threads}

echo "=== M1a {name}: Ny = {ny}, dy1 = {dy1_um:.4f} um, a_v = {a_v:.1f} ==="

# Reproduce from scratch: runApplication skips a step whose log exists, so a
# partial previous run would otherwise be carried silently into this one.
./Allclean > /dev/null 2>&1

runApplication blockMesh
runApplication topoSet
restore0Dir
runApplication splitMeshRegions -cellZones -overwrite

rm -f 0/solid/{{U,p_rgh,C_Ca,C_C4,C_Na,C_Cl,k,omega,nut,cellToRegion}}
rm -f 0/fluid/cellToRegion

cp constant.orig/regionProperties constant/
cp constant.orig/g constant/
cp constant.orig/fluid/thermophysicalProperties constant/fluid/
cp constant.orig/fluid/turbulenceProperties constant/fluid/
cp constant.orig/solid/thermophysicalProperties constant/solid/

cp ../../../../../chemistry/phreeqc.dat constant/

# Transport model: the anchor's locked settings, with D(T)
sed "s/^phreeqcThreads.*/phreeqcThreads      $THREADS;/" speciesProperties.base \\
    > constant/fluid/speciesProperties
echo "" >> constant/fluid/speciesProperties
echo "temperatureDependentD       true;" >> constant/fluid/speciesProperties

cp w03_fouling.pqi constant/w03_fouling.pqi
{phase1_pqi}
runApplication -s fluid changeDictionary -region fluid
runApplication -s solid changeDictionary -region solid

# --- Phase 1: flow development (0 to 5 s), as the anchor runs it ---
echo "=== Phase 1: flow development (0 to 5 s) ==="
foamDictionary system/controlDict -entry endTime -set 5
foamDictionary system/controlDict -entry deltaT -set 0.005
foamDictionary system/controlDict -entry writeInterval -set 5
foamDictionary system/controlDict -entry startFrom -set startTime
foamDictionary system/controlDict -entry chemistryInterval -set 1
foamDictionary system/controlDict -entry splittingMethod -set SNIA
foamDictionary system/controlDict -entry purgeWrite -set 0
foamDictionary system/fluid/fvSolution -entry PIMPLE/frozenFlow -set false

stdbuf -oL -eL scaleFoam > log.scaleFoam.phase1 2>&1
if [ $? -ne 0 ]; then
    echo "ERROR: Phase 1 failed -- see log.scaleFoam.phase1"
    exit 1
fi
echo "Phase 1 complete."
{phase1_restore}

# --- Phase 2: production, 5 s to ENDTIME, Strang with chemistry every step ---
echo "=== Phase 2: 5 to ${{ENDTIME}} s, Strang, chemistryInterval 1, dt={deltat} ==="
foamDictionary system/controlDict -entry endTime -set $ENDTIME
foamDictionary system/controlDict -entry deltaT -set {deltat}
foamDictionary system/controlDict -entry writeInterval -set $WRITEINT
foamDictionary system/controlDict -entry startFrom -set latestTime
foamDictionary system/controlDict -entry chemistryInterval -set 1
foamDictionary system/controlDict -entry splittingMethod -set Strang
foamDictionary system/controlDict -entry purgeWrite -set 0
foamDictionary system/fluid/fvSolution -entry PIMPLE/frozenFlow -set true

START=$(date +%s)
stdbuf -oL -eL scaleFoam > log.scaleFoam.phase2 2>&1
RC=$?
END=$(date +%s)

if [ $RC -ne 0 ]; then
    echo "ERROR: Phase 2 failed -- see log.scaleFoam.phase2"
    exit 1
fi
echo "Phase 2 complete. Wall clock: $((END - START)) s"

# Cell centres, so the wall-adjacent row is identified from the mesh
# rather than from an assumed cell ordering.
postProcess -region fluid -func writeCellCentres -latestTime \\
    > log.writeCellCentres 2>&1

echo "Snapshots:"
ls -d [0-9]* 2>/dev/null | sort -g | tr '\\n' ' '
echo ""
"""

ALLCLEAN = """#!/bin/bash
cd "${0%/*}" || exit 1
. ${WM_PROJECT_DIR:?}/bin/tools/CleanFunctions

cleanCase
rm -rf constant/fluid constant/solid constant/polyMesh constant/regionProperties
rm -f constant/g constant/phreeqc.dat constant/w03_fouling.pqi
rm -rf 0 processor* postProcessing
rm -f log.* conservationCheck_*.dat
"""


PHASE1_ZERO = """
# Flow development runs with the reaction switched off (A_r = 0).  The
# initial velocity field is zero, so during the first fraction of a second
# the downstream near-wall fluid is heated with no replenishment; on the
# finest meshes that strips the calcium from a 4.5 um cell far enough for
# PhreeqcRM to fail to speciate it ("Activity of water has not converged"),
# and the run aborts before any production time is reached.  Development is
# a hydrodynamic and thermal initialisation, not part of the measurement
# window, and the equivalence of the two phase-1 treatments is measured on
# the coarsest mesh rather than assumed (see the case README).
sed "s/-parms  [^ ]*  /-parms  0  /" w03_fouling.pqi > constant/w03_fouling.pqi
"""

PHASE1_RESTORE = """
# Restore the calibrated rate for the production phase.
cp w03_fouling.pqi constant/w03_fouling.pqi
"""


def make_run(name, nw, nm, anchor, endtime, threads,
             depth=CHEM_DEPTH, scheme=LIMITED, purpose="", reynolds=6000,
             zero_phase1=False, excess=False):
    dst = os.path.join(HERE, name)
    os.makedirs(dst, exist_ok=True)

    for sub in ("0.orig", "constant.orig", "system"):
        s = os.path.join(anchor, sub)
        d = os.path.join(dst, sub)
        if os.path.exists(d):
            shutil.rmtree(d)
        shutil.copytree(s, d)

    dy1, _ = first_cell(nw)
    a_v = 1.0 / dy1
    nchem, zone = zone_cells(nw, depth)

    with open(os.path.join(anchor, "system", "blockMeshDict")) as fh:
        write_blockmesh(fh.read(), nw, nm,
                        os.path.join(dst, "system", "blockMeshDict"))
    with open(os.path.join(anchor, "speciesProperties.base")) as fh:
        write_species_props(fh.read(),
                            os.path.join(dst, "speciesProperties.base"), depth,
                            excess)
    with open(os.path.join(anchor, "w03_fouling.pqi")) as fh:
        write_pqi(fh.read(), os.path.join(dst, "w03_fouling.pqi"), a_v)
    with open(os.path.join(anchor, "system", "fluid", "fvSchemes")) as fh:
        write_fvschemes(fh.read(),
                        os.path.join(dst, "system", "fluid", "fvSchemes"),
                        scheme, excess)
    with open(os.path.join(anchor, "system", "controlDict")) as fh:
        write_controldict(fh.read(),
                          os.path.join(dst, "system", "controlDict"))
    set_reynolds(os.path.join(dst, "system", "fluid", "changeDictionaryDict"),
                 reynolds)
    if excess:
        add_excess_fields(dst, anchor, SEED)
    if name in P1_MAXITER:
        fp = os.path.join(dst, "system", "fluid", "fvSolution")
        txt = open(fp).read().replace("maxIter         200;",
                                      f"maxIter         {P1_MAXITER[name]};")
        open(fp, "w").write(txt)

    allrun = ALLRUN.format(
        name=name, purpose=purpose, nw=nw, nm=nm, ny=2 * nw + nm,
        dy1_um=dy1 * 1e6, a_v=a_v, a_r=A_R, e_a=E_A, n_order=N_ORDER,
        depth_um=depth * 1e6, nchem=nchem, zone_um=zone * 1e6,
        scheme=scheme, deltat=DELTAT, endtime=endtime, writeint=WRITEINT,
        threads=threads, re=reynolds,
        phase1_pqi=(PHASE1_ZERO if zero_phase1 else ""),
        phase1_restore=(PHASE1_RESTORE if zero_phase1 else ""),
        phase1_note=("A_r = 0, restored for phase 2" if zero_phase1
                     else "as calibrated"),
        p1_maxiter=P1_MAXITER.get(name, 200),
        excess_note=("transported C_Hex and C_Oex (B-06)" if excess
                     else "ADR-018 water-inventory reset"))
    p = os.path.join(dst, "Allrun")
    with open(p, "w") as fh:
        fh.write(allrun)
    os.chmod(p, 0o755)
    p = os.path.join(dst, "Allclean")
    with open(p, "w") as fh:
        fh.write(ALLCLEAN)
    os.chmod(p, 0o755)

    return dict(name=name, nw=nw, nm=nm, ny=2 * nw + nm, dy1=dy1, a_v=a_v,
                depth=depth, nchem=nchem, zone=zone, scheme=scheme,
                re=reynolds,
                cells=100 * (2 * nw + nm))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--endtime", type=float, default=3605.0)
    ap.add_argument("--depth-endtime", type=float, default=None,
                    help="endTime for the A/B leg, the depth line and the "
                         "repeat run (default: same as --endtime)")
    ap.add_argument("--threads", type=int, default=1)
    ap.add_argument("--excess", action="store_true",
                    help="transported excess H and O (B-06) in place of the "
                         "ADR-018 water-inventory reset")
    ap.add_argument("--hex-seed", type=float, default=None)
    ap.add_argument("--oex-seed", type=float, default=None)
    ap.add_argument("--anchor", default=DEFAULT_ANCHOR)
    ap.add_argument("--only", nargs="*", default=None,
                    help="generate only these runs; without it every run is "
                         "regenerated, which would overwrite the dictionaries "
                         "of a case that is running")
    args = ap.parse_args()

    if not os.path.isdir(args.anchor):
        sys.exit(f"anchor case not found: {args.anchor}")
    dep_end = args.depth_endtime or args.endtime

    if args.excess:
        if args.hex_seed is None or args.oex_seed is None:
            sys.exit("--excess needs --hex-seed and --oex-seed "
                     "(run seed_excess.sh to obtain them)")
        SEED["C_Hex"] = args.hex_seed
        SEED["C_Oex"] = args.oex_seed

    want = set(args.only) if args.only else None

    def wanted(n):
        return want is None or n in want

    rows = []
    for name, nw, nm in LEVELS:
        if not wanted(name):
            continue
        rows.append(make_run(name, nw, nm, args.anchor, args.endtime,
                             args.threads, excess=args.excess,
                             zero_phase1=(name in ZERO_PHASE1),
                             purpose=f"Mesh family, run {name}."))

    # What the raised pressure-solver limit is worth, measured at level3,
    # the finest mesh on which the shipped limit still produced a run.
    if wanted("level3_p1check"):
        rows.append(make_run("level3_p1check", 60, 40, args.anchor,
                             args.endtime, args.threads, excess=args.excess,
                             purpose="level3 with the raised GAMG iteration "
                                     "limit in the development phase, to "
                                     "price that treatment."))

    # A/B on the convection scheme, at the anchor's own mesh (level 2)
    if wanted("ab_linearUpwind"):
        rows.append(make_run("ab_linearUpwind", 30, 20, args.anchor,
                             dep_end, args.threads, scheme=UPWIND,
                             excess=args.excess,
                             purpose="A/B leg: the anchor's non-TVD species "
                                     "scheme at level 2, everything else "
                                     "held."))

    # Chemistry-depth line at level 2
    for label, d in (("depth_34um", 34.16e-6),
                     ("depth_57um", 57e-6),
                     ("depth_228um", 228e-6)):
        if not wanted(label):
            continue
        rows.append(make_run(label, 30, 20, args.anchor, dep_end,
                             args.threads, depth=d, excess=args.excess,
                             purpose="Chemistry-depth line at level 2. The "
                                     "114 um point is level2 itself."))

    # Reproducibility repeat of the coarsest level
    if wanted("repeat_level1"):
        rows.append(make_run("repeat_level1", 15, 10, args.anchor, dep_end,
                             args.threads, excess=args.excess,
                             purpose="Bit-identical repeat of level1, to "
                                     "measure run-to-run scatter."))

    # Reynolds pair: the same two mesh levels at Re = 12000, so that the
    # model's Reynolds ratio can be compared between a coarse and a fine
    # near-wall mesh.  Only the inlet U, k and omega change.
    for label, nw, nm in (("re12000_level2", 30, 20),
                          ("re12000_level3", 60, 40),
                          ("re12000_level4b", 90, 60),
                          ("re12000_level4", 118, 79)):
        if not wanted(label):
            continue
        rows.append(make_run(label, nw, nm, args.anchor, dep_end,
                             args.threads, reynolds=12000, excess=args.excess,
                             zero_phase1=(label in ZERO_PHASE1),
                             purpose="Reynolds pair at Re = 12000, for the "
                                     "mesh sensitivity of the model's "
                                     "Reynolds ratio."))

    print(f"{'run':18s} {'Re':>6s} {'Ny':>5s} {'cells':>7s} {'dy1 [um]':>10s} "
          f"{'a_v [1/m]':>12s} {'depth [um]':>11s} {'zone cells':>11s} "
          f"{'zone face [um]':>15s}  scheme")
    for r in rows:
        print(f"{r['name']:18s} {r['re']:6d} {r['ny']:5d} {r['cells']:7d} "
              f"{r['dy1']*1e6:10.4f} {r['a_v']:12.1f} "
              f"{r['depth']*1e6:11.3f} {r['nchem']:11d} "
              f"{r['zone']*1e6:15.2f}  {r['scheme']}")

    ds = [first_cell(nw)[0] for _, nw, _ in LEVELS]
    print()
    for i in range(len(ds) - 1):
        print(f"refinement ratio dy1({LEVELS[i][0]})/dy1({LEVELS[i+1][0]}) "
              f"= {ds[i]/ds[i+1]:.4f}")
    print(f"mean ratio = "
          f"{math.exp(sum(math.log(ds[i]/ds[i+1]) for i in range(3))/3):.4f}")


if __name__ == "__main__":
    main()
