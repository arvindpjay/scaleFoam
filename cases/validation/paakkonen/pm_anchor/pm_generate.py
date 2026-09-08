#!/usr/bin/env python3
"""
Generate the rebuilt Paakkonen anchor's case family.

Specification: the rebuilt-anchor specification (PhdResearch), track M0
of the Paakkonen match programme, ADR-094.

Every run directory produced here is the mesh study's level 2
(../m1a_mesh_study/level2) with a controlled set of changes and nothing else:

  * system/blockMeshDict        200 mm plate from x = 0, 100 uniform axial
                                cells; the fluid block's height and grading for
                                the one-sided or the symmetry construction; the
                                top patch type
  * 0.orig                      internal fields for the leg's velocity,
                                turbulence and water
  * system/fluid/changeDictionaryDict
                                the inlet U, k and omega as the precursor's
                                fully developed profiles; the species inlet
                                values; the top patch entries
  * system/solid/changeDictionaryDict     the heat flux
  * w03_fouling.pqi             the -parms line, the two SOLUTION blocks and
                                the header
  * system/controlDict          endTime, the function objects, and the
                                chemistry interval for a chemistry-off leg
  * Allrun, Allclean            the two-phase pattern, header rewritten

Held from level 2 and never touched here: the wall-normal grading and its
first cell of 17.0824 um, a_v = 1/dy1, kOmegaSST with the low-Reynolds-number
wall set, Sct 0.7, chemistryDepth 114 um, Strang splitting with
chemistryInterval 1, the four-term calcite line, transported excess hydrogen
and oxygen, temperatureDependentD, frozen flow after development, dt 0.1 s,
zero gravity, the plain coupled interface and reaction order 2.

a_v is derived from the mesh as 1/dy1 and is never a command-line argument:
a_v * dy1 = 1 is what makes the volumetric sink in the wall cell row equivalent
to a surface flux.

    python3 pm_generate.py --name d54_v018 --velocity 0.18
    python3 pm_generate.py --name sym54_v035 --velocity 0.35 --heating symmetry
    python3 pm_generate.py --name flow_v018 --velocity 0.18 --chemistry off
    python3 pm_generate.py --all
"""

import argparse
import csv
import math
import os
import re
import shutil
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
TEMPLATE = os.path.abspath(os.path.join(HERE, "..", "m1a_mesh_study", "level2"))
PRECURSOR = os.path.join(HERE, "precursor")
WATER_CSV = os.path.join(HERE, "water", "compositions.csv")
SEED_CSV = os.path.join(HERE, "water", "seeds.csv")

# --- fixed physics and numerics for the whole family ---
N_ORDER = 2               # ADR-064
CHEM_DEPTH = 114e-6       # m, ADR-069 Decision 3
DELTAT = 0.1              # s, production flow step, ADR-072
WRITEINT = 300            # s; 605 s is hit exactly (5 + 2*300)
FO_INTERVAL = 50          # s, function-object sampling
T_INLET = 303             # K, Paakkonen 2012 section 2.3
DEV_END, DEV_DT = 5, 0.005

# --- geometry (m) ---
X_PLATE = 0.200
NX = 100
SOLID_T = 0.002
RHO, MU, CP = 996.0, 8.0e-4, 4182.0
NU = MU / RHO
DH_RIG = 0.030

# --- the deposit's own thermal resistance (track M1) -------------------------
# Off for every M0 leg, so a case generated without --feedback is what it was.
# On, the interface is the corrected scaleResistanceCoupledMixed of ADR-081 and
# programme row A-12 (verification case v14_thermal_feedback), and the deposit
# carries the layer properties Paakkonen 2015 section 4.1.1 measured: porosity
# 0.93 and an effective conductivity of 0.97 W/(m K).  The solver forms the
# effective conductivity by the parallel law eps*kw + (1-eps)*ks, so the solid
# phase conductivity below is the one that returns 0.97 at that porosity, and
# scaleThickness becomes the thickness of the WET layer, which is what the
# paper's fouling resistance is built on.
# kappaScale is quoted to eight significant figures on purpose: changeDictionary
# rewrites the patch dictionaries at the case's writePrecision of 8, so a longer
# number reaches the boundary condition truncated and the condition's own
# agreement check against speciesProperties then fires on the truncation.  At
# eight figures the two are the same double and the check is silent.
DEPOSIT_EPS = 0.93
DEPOSIT_KW = 0.66
DEPOSIT_KS = 5.0885714    # (0.97 - eps*kw)/(1 - eps), to eight figures
DEPOSIT_KEFF = DEPOSIT_EPS * DEPOSIT_KW + (1.0 - DEPOSIT_EPS) * DEPOSIT_KS
MOLAR_VOLUME = 36.93e-6   # m3/mol, calcite, phreeqc.dat

HEATING = {
    # name: (channel height, grading segments, top patch type)
    "oneside": (0.019, ((0.35, 30, 50.0), (0.30, 20, 1.0), (0.35, 30, 0.02)),
                "wall"),
    "symmetry": (0.0095, ((0.70, 30, 50.0), (0.30, 3, 1.0)), "symmetryPlane"),
}

SPECIES = ("C_Ca", "C_C4", "C_Na", "C_Cl")
EXCESS = ("C_Hex", "C_Oex")
PQ_NAME = {"C_Ca": "Ca", "C_C4": "C(4)", "C_Na": "Na", "C_Cl": "Cl"}

# The test section's own Reynolds labels.  Paakkonen 2016 ties them to the 2012 velocity
# set: Fig. 8's caption reads "v = 0.2 m/s (Re = 6000), q = 55 kW/m2" and
# section 4.3 repeats "v = 0.2 m/s (i.e., Re = 6000)".  On the 30 mm hydraulic
# diameter that is nu = 1.0e-6 m2/s, which maps 8000, 10000 and 12000 onto
# 0.267, 0.333 and 0.40 m/s, the 2012 set to within a rounding.  The 2015 set
# 0.18/0.24/0.29/0.35 is that paper's own relabelling of the same campaign and
# is priced here by the single 0.18 m/s bound leg.
RIG_LABEL = {0.20: 6000, 0.27: 8000, 0.33: 10000, 0.40: 12000,
             0.18: "6000 (2015 label)", 0.24: "8000 (2015 label)",
             0.29: "10000 (2015 label)", 0.35: "12000 (2015 label)",
             0.127: "6000 (old basis)"}

# The family, as the implementation plan lists it.
# A_r for the anchor-fitted set is landed on the base velocity's own rate; the
# value below is the prior estimate carried from ea147t_pair, replaced by the
# landing before the three remaining velocity legs run.
AR_147 = "4.9520e13"

FAMILY = [
    # name,          velocity, Ea,     A_r,      heating,    water,     chem
    ("flow_v020",    0.20, 54000, "1.366",  "oneside",  "base",    "off"),
    ("d54_v020",     0.20, 54000, "1.366",  "oneside",  "base",    "on"),
    ("d54_v027",     0.27, 54000, "1.366",  "oneside",  "base",    "on"),
    ("d54_v033",     0.33, 54000, "1.366",  "oneside",  "base",    "on"),
    ("d54_v040",     0.40, 54000, "1.366",  "oneside",  "base",    "on"),
    ("f147_v020",    0.20, 147700, AR_147,  "oneside",  "base",    "on"),
    ("f147_v027",    0.27, 147700, AR_147,  "oneside",  "base",    "on"),
    ("f147_v033",    0.33, 147700, AR_147,  "oneside",  "base",    "on"),
    ("f147_v040",    0.40, 147700, AR_147,  "oneside",  "base",    "on"),
    ("sym54_v020",   0.20, 54000, "1.366",  "symmetry", "base",    "on"),
    ("sym54_v027",   0.27, 54000, "1.366",  "symmetry", "base",    "on"),
    ("sym54_v033",   0.33, 54000, "1.366",  "symmetry", "base",    "on"),
    ("sym54_v040",   0.40, 54000, "1.366",  "symmetry", "base",    "on"),
    ("w1_v020",      0.20, 54000, "1.366",  "oneside",  "closed",  "on"),
    ("w2_v020",      0.20, 54000, "1.366",  "oneside",  "openair", "on"),
    # The 2015 relabelling, priced by one leg at its own base velocity.
    ("d54_v018",     0.18, 54000, "1.366",  "oneside",  "base",    "on"),
]


# ----------------------------------------------------------------- geometry

def first_cell(frac, height, ncells, expansion):
    """First cell height and cell-to-cell ratio of a simpleGrading segment."""
    seg = frac * height
    r = expansion ** (1.0 / (ncells - 1))
    return seg * (r - 1.0) / (r ** ncells - 1.0), r


def zone_cells(frac, height, ncells, expansion, depth):
    """Cells whose centre lies within `depth` of the wall, and the outer face
    of that zone (createPhreeqcRM.H:296-317)."""
    h1, r = first_cell(frac, height, ncells, expansion)
    acc, n, face = 0.0, 0, 0.0
    for k in range(ncells):
        h = h1 * r ** k
        if acc + 0.5 * h <= depth:
            n += 1
            face = acc + h
        acc += h
    return n, face


def inlet_k_omega(u):
    k = 1.5 * (0.05 * u) ** 2
    return k, math.sqrt(k) / (0.09 ** 0.25 * 0.07 * DH_RIG)


# ------------------------------------------------------------------- water

def read_water():
    with open(WATER_CSV) as fh:
        return {r["key"]: r for r in csv.DictReader(fh)}


# PhreeqcRM's excess hydrogen and oxygen have no hand-written value: they are
# read off the library's own initial equilibration of the case's SOLUTION 1 by
# seed_excess.sh, following w03t_reanchor_c.  Before that pass has been run for
# a given water, the placeholder below is written and the generator says so, so
# that an unseeded case cannot be run by accident.
PLACEHOLDER = "SEED_PENDING"


def read_seeds():
    if not os.path.exists(SEED_CSV):
        return {}
    with open(SEED_CSV) as fh:
        return {r["key"]: r for r in csv.DictReader(fh)}


def seed_value(water, name):
    s = read_seeds().get(water)
    if not s:
        return PLACEHOLDER
    return f"{float(s[name]):.12e}"


# ------------------------------------------------------------------ writers

def geometry_header(velocity, heating, water, flux, feedback=False):
    height, _, top = HEATING[heating]
    w = read_water()[water]
    return (
        f"// Rebuilt Paakkonen anchor (ADR-094, track M0)\n"
        f"//   Fluid:   0 < y < {height} m   "
        f"({height*1e3:.1f} mm channel, top boundary {top})\n"
        f"//   Solid:  -{SOLID_T} < y < 0 m   (2 mm AISI 316L)\n"
        f"//   Plate:   0 < x < {X_PLATE} m   heated over its whole outer "
        f"face at {flux/1000:.1f} kW/m2, adiabatic elsewhere\n"
        f"//   Inlet:   fully developed profile from pm_anchor/precursor, "
        f"T = {T_INLET} K\n"
        f"//   Label:   U = {velocity} m/s; the test section's Reynolds label "
        f"{RIG_LABEL.get(velocity, '?')} on D_h = 30 mm\n"
        f"//   Water:   {water}, pH {w['pH']}, total C(4) "
        f"{float(w['total_C4_mmol_kgw']):.4f} mmol/kgw, Omega "
        f"{float(w['Omega']):.3f}\n"
        + (f"//   Deposit: resistance ON, porosity {DEPOSIT_EPS}, "
           f"kappa_eff {DEPOSIT_KEFF:.4f} W/(m K) "
           f"(Paakkonen 2015 section 4.1.1)\n" if feedback else ""))


def write_blockmesh(path, velocity, heating, flux):
    height, segs, top = HEATING[heating]
    ny = sum(s[1] for s in segs)
    dy1, r = first_cell(segs[0][0], height, segs[0][1], segs[0][2])
    grade = "\n".join(f"            ({f} {n} {e})" for f, n, e in segs)
    txt = f"""FoamFile
{{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      blockMeshDict;
}}

{geometry_header(velocity, heating, "base", flux).rstrip()}
//   Wall-normal: Ny = {ny}, first cell dy1 = {dy1*1e6:.4f} um,
//   segment ratio r = {r:.6f}, a_v = 1/dy1 = {1.0/dy1:.1f} 1/m
//   Axial: {NX} uniform cells of {X_PLATE/NX*1e3:.2f} mm

scale   1;

yBot    -{SOLID_T};
yInt     0;
yTop     {height};

xIn      0;
xOut     {X_PLATE};

zFront   0;
zBack    0.001;

vertices
(
    ($xIn  $yBot $zFront)   // 0
    ($xOut $yBot $zFront)   // 1
    ($xOut $yInt $zFront)   // 2
    ($xIn  $yInt $zFront)   // 3
    ($xOut $yTop $zFront)   // 4
    ($xIn  $yTop $zFront)   // 5

    ($xIn  $yBot $zBack)    // 6
    ($xOut $yBot $zBack)    // 7
    ($xOut $yInt $zBack)    // 8
    ($xIn  $yInt $zBack)    // 9
    ($xOut $yTop $zBack)    // 10
    ($xIn  $yTop $zBack)    // 11
);

blocks
(
    // Solid: {NX} x 5
    hex (0 1 2 3 6 7 8 9) ({NX} 5 1) simpleGrading (1 1 1)

    // Fluid: {NX} x {ny}, wall-normal distribution held from level 2
    hex (3 2 4 5 9 8 10 11) ({NX} {ny} 1)
    simpleGrading
    (
        1
        (
{grade}
        )
        1
    )
);

edges
(
);

boundary
(
    inlet
    {{
        type patch;
        faces
        (
            (3 9 11 5)
        );
    }}
    outlet
    {{
        type patch;
        faces
        (
            (2 4 10 8)
        );
    }}
    top
    {{
        type {top};
        faces
        (
            (5 11 10 4)
        );
    }}
    heatedWall
    {{
        type wall;
        faces
        (
            (0 1 7 6)
        );
    }}
    solidInlet
    {{
        type wall;
        faces
        (
            (0 6 9 3)
        );
    }}
    solidOutlet
    {{
        type wall;
        faces
        (
            (1 2 8 7)
        );
    }}
    frontAndBack
    {{
        type empty;
        faces
        (
            (0 3 2 1)
            (3 5 4 2)
            (6 7 8 9)
            (9 8 10 11)
        );
    }}
);

mergePatchPairs
(
);
"""
    open(path, "w").write(txt)
    return dy1, ny


def profile_entry(field, columns):
    return f"""            type            fixedProfile;
            profile         csvFile;
            profileCoeffs
            {{
                nHeaderLine         1;
                refColumn           0;
                componentColumns    {columns};
                separator           ",";
                mergeSeparators     no;
                file                "$FOAM_CASE/profile_{field}.csv";
                outOfBounds         clamp;
                interpolationScheme linear;
            }}
            direction       (0 1 0);
            origin          0;"""


def write_fluid_cd(path, velocity, heating, water, chemistry,
                   feedback=False):
    height, segs, top = HEATING[heating]
    k, om = inlet_k_omega(velocity)
    w = read_water()[water]
    symm = (top == "symmetryPlane")

    def blk(name, inlet, outlet, topentry, wallentry, extra=""):
        return f"""
{name}
{{
    boundaryField
    {{
        inlet
        {{
{inlet}
        }}
        outlet
        {{
{outlet}
        }}
        top
        {{
{topentry}
        }}
        "fluid_to_solid"
        {{
{wallentry}
        }}
        frontAndBack
        {{
            type            empty;
        }}
    }}
}}
{extra}"""

    def t_sym(fallback):
        return "            type            symmetryPlane;" if symm else fallback

    zg = "            type            zeroGradient;"
    txt = f"""FoamFile
{{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      changeDictionaryDict;
}}

{geometry_header(velocity, heating, water, 49300, feedback).rstrip()}
//   Inlet U, k and omega are the precursor's fully developed profiles, read
//   by fixedProfile from profile_*.csv in the case root; the uniform values
//   quoted here are the internal-field initial condition and the precursor's
//   own inlet condition: k = {k:.6e} m2/s2, omega = {om:.6f} 1/s
"""
    txt += blk("U",
               profile_entry("U", "(1 2 3)"),
               zg,
               t_sym("            type            noSlip;"),
               "            type            noSlip;")
    if feedback:
        t_wall = ("            type            "
                  "scaleResistanceCoupledMixed;\n"
                  "            Tnbr            T;\n"
                  "            kappaMethod     fluidThermo;\n"
                  f"            kappaScale      {DEPOSIT_KS:.7f};\n"
                  f"            value           uniform {T_INLET};")
    else:
        t_wall = ("            type            "
                  "compressible::turbulentTemperatureCoupledBaffleMixed;\n"
                  "            Tnbr            T;\n"
                  "            kappaMethod     fluidThermo;\n"
                  f"            value           uniform {T_INLET};")
    txt += blk("T",
               f"            type            fixedValue;\n"
               f"            value           uniform {T_INLET};",
               zg,
               t_sym(zg),
               t_wall)
    fx = ("            type            fixedFluxPressure;\n"
          "            value           uniform 1e5;")
    txt += blk("p_rgh",
               zg,
               "            type            fixedValue;\n"
               "            value           uniform 1e5;",
               t_sym(fx), fx)
    calc = ("            type            calculated;\n"
            "            value           uniform 1e5;")
    txt += blk("p", calc, calc, t_sym(calc), calc)
    txt += blk("k",
               profile_entry("k", "(1)"),
               zg,
               t_sym(f"            type            kLowReWallFunction;\n"
                     f"            value           uniform {k:.6e};"),
               f"            type            kLowReWallFunction;\n"
               f"            value           uniform {k:.6e};")
    txt += blk("omega",
               profile_entry("omega", "(1)"),
               zg,
               t_sym(f"            type            omegaWallFunction;\n"
                     f"            value           uniform {om:.6f};"),
               f"            type            omegaWallFunction;\n"
               f"            value           uniform {om:.6f};")
    calc0 = ("            type            calculated;\n"
             "            value           uniform 0;")
    txt += blk("nut", calc0, calc0,
               t_sym("            type            nutLowReWallFunction;\n"
                     "            value           uniform 0;"),
               "            type            nutLowReWallFunction;\n"
               "            value           uniform 0;")
    txt += blk("alphat", calc0, calc0,
               t_sym("            type            "
                     "compressible::alphatWallFunction;\n"
                     "            Prt             0.85;\n"
                     "            value           uniform 0;"),
               "            type            "
               "compressible::alphatWallFunction;\n"
               "            Prt             0.85;\n"
               "            value           uniform 0;")

    if feedback:
        # splitMeshRegions creates the interface patch after 0.orig is
        # restored, and gives every field it did not find an entry for a
        # calculated boundary of zero.  scaleThickness is one of them, so its
        # patch faces would read zero while the wall cells carry the deposit,
        # and the plate average the function object reads would be zero with
        # them.  changeDictionary runs after the split, so the entry is set
        # here.  The interface condition itself reads patchInternalField and
        # is unaffected either way.
        txt += blk("scaleThickness", zg, zg, t_sym(zg), zg)

    for name in SPECIES:
        val = float(w[f"{name}_mol_m3"])
        txt += blk(name,
                   f"            type            fixedValue;\n"
                   f"            value           uniform {val:.9f};",
                   zg, t_sym(zg), zg)
    for name in EXCESS:
        txt += blk(name,
                   "            type            fixedValue;\n"
                   f"            value           uniform "
                   f"{seed_value(water, name)};",
                   zg, t_sym(zg), zg)
    open(path, "w").write(txt)


def write_solid_cd(path, flux, feedback=False):
    if feedback:
        t_wall = (f"""            type            scaleResistanceCoupledMixed;
            Tnbr            T;
            kappaMethod     solidThermo;
            kappaScale      {DEPOSIT_KS:.7f};
            value           uniform {T_INLET};""")
    else:
        t_wall = (f"""            type            compressible::turbulentTemperatureCoupledBaffleMixed;
            Tnbr            T;
            kappaMethod     solidThermo;
            value           uniform {T_INLET};""")
    open(path, "w").write(f"""FoamFile
{{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      changeDictionaryDict;
}}

T
{{
    boundaryField
    {{
        heatedWall
        {{
            type            externalWallHeatFluxTemperature;
            mode            flux;
            q               uniform {flux};
            kappaMethod     solidThermo;
            value           uniform {T_INLET};
        }}
        solidInlet
        {{
            type            zeroGradient;
        }}
        solidOutlet
        {{
            type            zeroGradient;
        }}
        "solid_to_fluid"
        {{
{t_wall}
        }}
        frontAndBack
        {{
            type            empty;
        }}
    }}
}}
""")


def write_initial_fields(dst, velocity, water, heating="oneside"):
    """Internal fields for the leg, and, in the symmetry construction, an
    explicit entry for the top patch.  The template's 0.orig files carry a
    single wildcard boundary entry, and splitMeshRegions reads them before
    changeDictionary runs, so a zeroGradient wildcard on a symmetryPlane patch
    stops the region split before the case ever reaches the solver."""
    k, om = inlet_k_omega(velocity)
    w = read_water()[water]
    uni = {"U": f"({velocity} 0 0)", "k": f"{k:.6e}", "omega": f"{om:.6f}",
           "T": str(T_INLET)}
    for name in SPECIES:
        uni[name] = f"{float(w[f'{name}_mol_m3']):.9f}"
    for name in EXCESS:
        uni[name] = seed_value(water, name)
    for name, val in uni.items():
        p = os.path.join(dst, "0.orig", name)
        txt = open(p).read()
        txt = re.sub(r"internalField\s+uniform\s+(\([^)]*\)|[^;]+);",
                     f"internalField   uniform {val};", txt, count=1)
        open(p, "w").write(txt)

    if HEATING[heating][2] != "symmetryPlane":
        return
    # Every field, including the ones whose internal value does not change:
    # splitMeshRegions reads all of them.
    for name in sorted(os.listdir(os.path.join(dst, "0.orig"))):
        p = os.path.join(dst, "0.orig", name)
        txt = open(p).read()
        if "symmetryPlane" in txt:
            continue
        txt = txt.replace("boundaryField\n{\n",
                          "boundaryField\n{\n    top\n    {\n"
                          "        type            symmetryPlane;\n"
                          "    }\n\n", 1)
        open(p, "w").write(txt)


PQI_HEAD = """# Rebuilt Paakkonen anchor (ADR-094, track M0): wall reaction and water.
#
# Rate expression, evaluated in the wall cell row and converted to a
# volumetric sink by a_v = 1/dy1:
#
#   R_wall = A_r * exp(-Ea/(R*T)) * (Omega - 1)^n   [mol/(m2 s)]
#
# PARM(1) = A_r [mol/(m2 s)], PARM(2) = Ea [J/mol],
# PARM(3) = n [-],            PARM(4) = a_v [1/m] = 1/dy1
#
# EXECUTED VALUES IN THIS FILE
#   A_r  = {a_r} mol/(m2 s)
#   Ea   = {e_a} J/mol   ({e_a_label})
#   n    = {n_order}     (ADR-064, fixed on regime grounds)
#   a_v  = {a_v:.1f} 1/m   (dy1 = {dy1_um:.4f} um)
#
# TARGET, on the CaCO3 basis (ADR-067 Decision 1, unrounded)
#   1.3468e-06 kg/(m2 s) = 42.9 um/day of dense calcite at 2710 kg/m3,
#   which is 7.38e-06 kg/(m2 s) on the wet-layer basis of Paakkonen 2016
#   Fig. 5 (porosity 0.93, conversion factor 5.48).  Bound +/- 15 %.
#
# WATER: {water_key}, {water_label}
#   Speciated at 30 C by the precursor in pm_anchor/water/ on the project's
#   own database (four-term Plummer and Busenberg calcite line, ADR-073):
#   pH {ph}, total C(4) {c4:.5f} mmol/kgw, SI_calcite {si}, Omega {omega}.
#   Transported closed: the loop is closed between reservoir and test section
#   and one pass over the plate takes about a second, so no gas exchange
#   occurs inside the modelled domain.
#
# References:
#   Paakkonen et al. (2012), Int. J. Heat Mass Transfer 55, 6927-6937
#   Paakkonen et al. (2015), Int. J. Heat Mass Transfer 83, 84-98
#   Paakkonen et al. (2016), Int. J. Heat Mass Transfer 97, 618-630
#   Turner and Smith (1979), converted, ADR-065

RATES
Calcite
    -start
1  REM Wall reaction for CaCO3 crystallisation fouling
2  REM R_wall = A_r * exp(-Ea/(R*TK)) * (Omega-1)^n  [mol/(m2 s)]
3  REM PARM(1) = A_r [mol/(m2 s)], PARM(2) = Ea [J/mol]
4  REM PARM(3) = n [-], PARM(4) = a_v = A_face/V_cell [1/m]
10 moles = 0
20 IF SI("Calcite") <= 0 THEN GOTO 200
30 omega = SR("Calcite")
40 IF omega <= 1.0 THEN GOTO 200
50 k_eff = PARM(1) * EXP(-PARM(2) / (8.314 * TK))
60 rate_wall = k_eff * (omega - 1)^PARM(3)
70 REM Convert surface rate [mol/(m2 s)] to moles per litre per TIME
80 REM moles = -rate_wall [mol/(m2 s)] * a_v [1/m] / 1000 [m3/L] * TIME [s]
90 moles = -rate_wall * PARM(4) / 1000 * TIME
200 SAVE moles
    -end
END
"""

PQI_WATER = """
# SOLUTION 0: inlet
SOLUTION 0    {water_label}
    temp      30.0
    pH        {ph}
    units     mmol/kgw
    Ca        {ca:.5f}
    C(4)      {c4:.5f}
    Na        {na:.5f}
    Cl        {cl:.5f}
END

# SOLUTION 1: domain initial condition, identical composition
SOLUTION 1    {water_label}
    temp      30.0
    pH        {ph}
    units     mmol/kgw
    Ca        {ca:.5f}
    C(4)      {c4:.5f}
    Na        {na:.5f}
    Cl        {cl:.5f}
END
"""

PQI_KIN = """
# KINETICS 1: the wall reaction, with the executed parameters
KINETICS 1
    Calcite
        -tol    1e-8
        -m0     0.01
        -m      0.01
        -parms  {a_r}  {e_a}  {n_order}  {a_v:.1f}
END

SELECTED_OUTPUT 1
    -reset              false
    -si                 Calcite
    -totals             Ca  C(4)
    -kinetic_reactants  Calcite
END

USER_PUNCH 1
    -headings   Omega  pH_out  KIN_Calcite
    10  PUNCH 10^(SI("Calcite"))
    20  PUNCH -LA("H+")
    30  PUNCH KIN("Calcite")
END
"""

CHEM_OFF_NOTE = """#
# CHEMISTRY OFF.  This leg carries A_r = 0, so the wall reaction returns zero
# moles at every call, and controlDict sets chemistryInterval to 1e6 so
# PhreeqcRM is consulted once at start-up and never again.  Everything else is
# the production leg's own configuration, including the six transported
# species and the KINETICS zone, so the flow and thermal fields checked here
# are produced by the same machinery the production legs run.  This follows
# the idiom of cases/verification/v09_dissolving_wall and v20_turbulent_flow.
"""


def write_pqi(path, e_a, a_r, a_v, dy1, water, chemistry):
    w = read_water()[water]
    fields = dict(
        a_r=a_r, e_a=e_a, n_order=N_ORDER, a_v=a_v, dy1_um=dy1 * 1e6,
        e_a_label=("effective Turner and Smith value, ADR-065" if e_a == 54000
                   else "apparent value of Paakkonen et al. 2016"),
        water_key=water, water_label=w["description"],
        ph=w["pH"], si=w["SI_calcite"], omega=w["Omega"],
        c4=float(w["total_C4_mmol_kgw"]),
        ca=float(w["C_Ca_mol_m3"]) * float(w["soln_vol_L_per_kgw"]),
        na=float(w["C_Na_mol_m3"]) * float(w["soln_vol_L_per_kgw"]),
        cl=float(w["C_Cl_mol_m3"]) * float(w["soln_vol_L_per_kgw"]),
    )
    txt = PQI_HEAD.format(**fields)
    if chemistry == "off":
        txt += CHEM_OFF_NOTE
    txt += PQI_WATER.format(**fields) + PQI_KIN.format(**fields)
    open(path, "w").write(txt)


def write_controldict(path, endtime, chemistry, heating, feedback=False):
    interval = 1000000 if chemistry == "off" else 1
    writeint = 20 if chemistry == "off" else WRITEINT
    extra = ""
    if feedback:
        # The measurand of track M1.  Every entry is read at the same 50 s
        # interval as calciteIntegral and wallArea, so R_f(t) by the three
        # routes and the interface energy balance share one time base.
        #
        #   wallArea            fluid-side face-averaged interface temperature
        #                       (kept from the anchor family; post.py reads it)
        #   interfaceTsolid     solid-side face-averaged interface temperature
        #   depositThickness    plate-averaged scaleThickness, the WET layer
        #   interfaceQfluid     heat flux through the interface, fluid side
        #   solidQ              heat flux through the heater face and through
        #                       the interface, solid side, one row per patch
        #
        # The three flux integrals are the energy balance: what goes into the
        # plate has to come out through the water.  The two solid patches share
        # one function object because the wallHeatFlux object registers a field
        # under its own type name, and two of them on one mesh collide.
        extra = f"""    interfaceTsolid
    {{
        region          solid;
        type            surfaceFieldValue;
        libs            ( fieldFunctionObjects );
        regionType      patch;
        name            solid_to_fluid;
        operation       areaAverage;
        writeArea       true;
        fields          ( T );
        writeFields     false;
        writeToFile     true;
        log             true;
        executeControl  runTime;
        executeInterval {FO_INTERVAL};
        writeControl    runTime;
        writeInterval   {FO_INTERVAL};
    }}
    depositThickness
    {{
        region          fluid;
        type            surfaceFieldValue;
        libs            ( fieldFunctionObjects );
        regionType      patch;
        name            fluid_to_solid;
        operation       areaAverage;
        writeArea       true;
        fields          ( scaleThickness );
        writeFields     false;
        writeToFile     true;
        log             true;
        executeControl  runTime;
        executeInterval {FO_INTERVAL};
        writeControl    runTime;
        writeInterval   {FO_INTERVAL};
    }}
    depositThicknessMax
    {{
        region          fluid;
        type            surfaceFieldValue;
        libs            ( fieldFunctionObjects );
        regionType      patch;
        name            fluid_to_solid;
        operation       max;
        fields          ( scaleThickness );
        writeFields     false;
        writeToFile     true;
        log             true;
        executeControl  runTime;
        executeInterval {FO_INTERVAL};
        writeControl    runTime;
        writeInterval   {FO_INTERVAL};
    }}
    interfaceQfluid
    {{
        region          fluid;
        type            wallHeatFlux;
        libs            ( fieldFunctionObjects );
        patches         ( fluid_to_solid );
        writeToFile     true;
        log             false;
        executeControl  runTime;
        executeInterval {FO_INTERVAL};
        writeControl    none;
    }}
    solidQ
    {{
        region          solid;
        type            wallHeatFlux;
        libs            ( fieldFunctionObjects );
        patches         ( heatedWall solid_to_fluid );
        writeToFile     true;
        log             false;
        executeControl  runTime;
        executeInterval {FO_INTERVAL};
        writeControl    none;
    }}
"""
    if chemistry == "off":
        extra += """    wallShear
    {
        type            wallShearStress;
        libs            ( fieldFunctionObjects );
        region          fluid;
        patches         ( "fluid_to_solid" );
        executeControl  writeTime;
        writeControl    writeTime;
    }
    yPlusField
    {
        type            yPlus;
        libs            ( fieldFunctionObjects );
        region          fluid;
        executeControl  writeTime;
        writeControl    writeTime;
    }
    bulkTOut
    {
        region          fluid;
        type            surfaceFieldValue;
        libs            ( fieldFunctionObjects );
        regionType      patch;
        name            outlet;
        operation       weightedAreaAverage;
        weightField     phi;
        fields          ( T );
        writeFields     false;
        writeToFile     true;
        log             true;
        executeControl  timeStep;
        executeInterval 20;
        writeControl    timeStep;
        writeInterval   20;
    }
"""
    open(path, "w").write(f"""FoamFile
{{
    version         2;
    format          ascii;
    class           dictionary;
    object          controlDict;
}}

application     scaleFoam;

startFrom       latestTime;
startTime       0;
stopAt          endTime;
endTime         {endtime};
deltaT          {DELTAT};

writeControl    adjustableRunTime;
writeInterval   {writeint};
purgeWrite      0;
writeFormat     ascii;
writePrecision  8;
writeCompression off;
timeFormat      general;
timePrecision   8;
runTimeModifiable true;
adjustTimeStep  no;

chemistryInterval {interval};
splittingMethod Strang;

functions
{{
    calciteIntegral
    {{
        region          fluid;
        type            volFieldValue;
        libs            ( fieldFunctionObjects );
        fields          ( calciteMoles );
        operation       volIntegrate;
        regionType      all;
        writeFields     false;
        writeToFile     true;
        log             true;
        executeControl  runTime;
        executeInterval {FO_INTERVAL};
        writeControl    runTime;
        writeInterval   {FO_INTERVAL};
    }}
    wallArea
    {{
        region          fluid;
        type            surfaceFieldValue;
        libs            ( fieldFunctionObjects );
        regionType      patch;
        name            fluid_to_solid;
        operation       areaAverage;
        writeArea       true;
        fields          ( T );
        writeFields     false;
        writeToFile     true;
        log             true;
        executeControl  runTime;
        executeInterval {FO_INTERVAL};
        writeControl    runTime;
        writeInterval   {FO_INTERVAL};
    }}
{extra}}}
""")


ALLRUN = """#!/bin/bash
cd "${{0%/*}}" || exit 1
. ${{WM_PROJECT_DIR:?}}/bin/tools/RunFunctions

# ============================================================
# Rebuilt Paakkonen anchor (ADR-094, track M0), run "{name}"
#
# {purpose}
#
# Geometry
#   fluid     0 < y < {height} m ({height_mm:.1f} mm channel, top {top})
#   solid    -0.002 < y < 0 m (2 mm AISI 316L)
#   plate     0 < x < 0.200 m, heated over its whole outer face
#   inlet     fully developed profile from ../precursor/{prec}
#
# Parameters
#   inlet velocity      {velocity} m/s   (test section's Reynolds label {label},
#                       on the 2015 hydraulic diameter of 30 mm)
#   heat flux           {flux} W/m2
#   water               {water} (pH {ph}, total C(4) {c4:.4f} mmol/kgw,
#                       Omega {omega})
#   A_r                 {a_r} mol/(m2 s)
#   Ea                  {e_a} J/mol
#   n                   {n_order}
#   wall-normal cells   Ny = {ny}, dy1 = {dy1_um:.4f} um
#   a_v = 1/dy1         {a_v:.1f} 1/m
#   chemistryDepth      {depth_um:.4f} um   ({nchem} cells per column,
#                       zone outer face {zone_um:.2f} um)
#   Sct                 0.7
#   splitting           Strang, chemistryInterval {chem_int}, deltaT {deltat} s
#   metric window       605 s to {endtime} s
#   phreeqcThreads      {threads}
# ============================================================

ENDTIME={endtime}
WRITEINT={writeint}
THREADS={threads}

echo "=== {name}: U = {velocity} m/s, Ea = {e_a}, A_r = {a_r}, water {water} ==="

./Allclean > /dev/null 2>&1

runApplication blockMesh
runApplication topoSet
restore0Dir
runApplication splitMeshRegions -cellZones -overwrite

rm -f 0/solid/{{U,p_rgh,C_Ca,C_C4,C_Na,C_Cl,C_Hex,C_Oex,k,omega,nut,cellToRegion,scaleThickness}}
rm -f 0/fluid/cellToRegion

cp constant.orig/regionProperties constant/
cp constant.orig/g constant/
cp constant.orig/fluid/thermophysicalProperties constant/fluid/
cp constant.orig/fluid/turbulenceProperties constant/fluid/
cp constant.orig/solid/thermophysicalProperties constant/solid/

cp ../../../../../chemistry/phreeqc.dat constant/

sed "s/^phreeqcThreads.*/phreeqcThreads      $THREADS;/" speciesProperties.base \\
    > constant/fluid/speciesProperties
echo "" >> constant/fluid/speciesProperties
echo "temperatureDependentD       true;" >> constant/fluid/speciesProperties

cp {pqi} constant/{pqi}

runApplication -s fluid changeDictionary -region fluid
runApplication -s solid changeDictionary -region solid

# --- Phase 1: flow development ---
echo "=== Phase 1: development (0 to {dev_end} s) ==="
foamDictionary system/controlDict -entry endTime -set {dev_end}
foamDictionary system/controlDict -entry deltaT -set {dev_dt}
foamDictionary system/controlDict -entry writeInterval -set {dev_end}
foamDictionary system/controlDict -entry startFrom -set startTime
foamDictionary system/controlDict -entry chemistryInterval -set {chem_int}
foamDictionary system/controlDict -entry splittingMethod -set SNIA
foamDictionary system/controlDict -entry purgeWrite -set 0
foamDictionary system/fluid/fvSolution -entry PIMPLE/frozenFlow -set false

stdbuf -oL -eL scaleFoam > log.scaleFoam.phase1 2>&1
if [ $? -ne 0 ]; then
    echo "ERROR: Phase 1 failed -- see log.scaleFoam.phase1"
    exit 1
fi
echo "Phase 1 complete."

# --- Phase 2: production ---
echo "=== Phase 2: {dev_end} to ${{ENDTIME}} s, {phase2_note} ==="
foamDictionary system/controlDict -entry endTime -set $ENDTIME
foamDictionary system/controlDict -entry deltaT -set {phase2_dt}
foamDictionary system/controlDict -entry writeInterval -set $WRITEINT
foamDictionary system/controlDict -entry startFrom -set latestTime
foamDictionary system/controlDict -entry chemistryInterval -set {chem_int}
foamDictionary system/controlDict -entry splittingMethod -set {phase2_split}
foamDictionary system/controlDict -entry purgeWrite -set 0
foamDictionary system/fluid/fvSolution -entry PIMPLE/frozenFlow -set {frozen}

START=$(date +%s)
stdbuf -oL -eL scaleFoam > log.scaleFoam.phase2 2>&1
RC=$?
END=$(date +%s)

if [ $RC -ne 0 ]; then
    echo "ERROR: Phase 2 failed -- see log.scaleFoam.phase2"
    exit 1
fi
echo "Phase 2 complete. Wall clock: $((END - START)) s"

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
rm -f constant/g constant/phreeqc.dat constant/*.pqi
rm -rf 0 processor* postProcessing
rm -f log.* conservationCheck_*.dat
"""


def make_run(name, velocity, e_a, a_r, heating, water, chemistry,
             flux=49300.0, endtime=1205.0, threads=4, purpose="",
             feedback=False, outdir=None):
    dst = os.path.join(outdir or HERE, name)
    os.makedirs(dst, exist_ok=True)
    for sub in ("0.orig", "constant.orig", "system"):
        s, d = os.path.join(TEMPLATE, sub), os.path.join(dst, sub)
        if os.path.exists(d):
            shutil.rmtree(d)
        shutil.copytree(s, d)
    sp = open(os.path.join(TEMPLATE, "speciesProperties.base")).read()
    if feedback:
        # The one source of truth for the deposit basis (ADR-081 Decision 1).
        # The patch dictionaries repeat kappaScale and the boundary condition
        # warns if they disagree, so both are written from DEPOSIT_KS.
        sp += f"""
// The deposit's own basis, track M1.  Paakkonen 2015 section 4.1.1 measured a
// layer of porosity {DEPOSIT_EPS} at 1100 kg/m3 conducting {DEPOSIT_KEFF:.2f} W/(m K).  The
// solver forms the effective conductivity by the parallel law
// eps*kappa_water + (1-eps)*kappa_solid, so kappaScale below is the solid
// phase value that returns the measured {DEPOSIT_KEFF:.4f} W/(m K) at that porosity, and
// scaleThickness becomes the thickness of the wet layer.
//   V_m/(1-eps) = {MOLAR_VOLUME/(1.0-DEPOSIT_EPS):.6e} m3 of layer per mole of calcite
depositPorosity             {DEPOSIT_EPS};
kappaWater                  {DEPOSIT_KW};
kappaScale                  {DEPOSIT_KS:.7f};
molarVolume                 {MOLAR_VOLUME};
"""
    open(os.path.join(dst, "speciesProperties.base"), "w").write(sp)

    if feedback:
        # scaleThickness is registered with a calculated boundary by default,
        # so its patch faces would read zero and the plate average would be
        # zero with it.  Written here with zeroGradient, correctBoundaryConditions
        # carries the wall-row cell value onto the face and the function object
        # reads the plate average.  The internal field is zero either way and
        # the interface condition reads patchInternalField, so nothing the
        # solver computes changes.
        open(os.path.join(dst, "0.orig", "scaleThickness"), "w").write(
            """FoamFile
{
    version     2.0;
    format      ascii;
    class       volScalarField;
    object      scaleThickness;
}

dimensions      [0 1 0 0 0 0 0];

internalField   uniform 0;

boundaryField
{
    ".*"
    {
        type            zeroGradient;
    }
}
""")

    height, segs, top = HEATING[heating]
    dy1, ny = write_blockmesh(os.path.join(dst, "system", "blockMeshDict"),
                              velocity, heating, flux)
    a_v = 1.0 / dy1
    nchem, zone = zone_cells(segs[0][0], height, segs[0][1], segs[0][2],
                             CHEM_DEPTH)

    write_fluid_cd(os.path.join(dst, "system", "fluid", "changeDictionaryDict"),
                   velocity, heating, water, chemistry, feedback)
    write_solid_cd(os.path.join(dst, "system", "solid", "changeDictionaryDict"),
                   flux, feedback)
    write_initial_fields(dst, velocity, water, heating)

    pqi = "w03_fouling.pqi"
    if chemistry == "off":
        a_r = "0"
    write_pqi(os.path.join(dst, pqi), e_a, a_r, a_v, dy1, water, chemistry)

    write_controldict(os.path.join(dst, "system", "controlDict"),
                      endtime, chemistry, heating, feedback)

    prec = f"{heating}_v{int(round(velocity*1000)):03d}"
    for f in ("profile_U.csv", "profile_k.csv", "profile_omega.csv"):
        shutil.copy(os.path.join(PRECURSOR, prec, f), os.path.join(dst, f))

    w = read_water()[water]
    allrun = ALLRUN.format(
        name=name, purpose=purpose or f"Velocity leg at {velocity} m/s.",
        height=height, height_mm=height * 1e3, top=top, prec=prec,
        velocity=velocity, label=RIG_LABEL.get(velocity, "-"), flux=flux,
        water=water, ph=w["pH"], c4=float(w["total_C4_mmol_kgw"]),
        omega=w["Omega"], a_r=a_r, e_a=e_a, n_order=N_ORDER, ny=ny,
        dy1_um=dy1 * 1e6, a_v=a_v, depth_um=CHEM_DEPTH * 1e6, nchem=nchem,
        zone_um=zone * 1e6, deltat=DELTAT, endtime=endtime,
        writeint=(5 if chemistry == 'off' else WRITEINT),
        threads=threads, pqi=pqi,
        chem_int=(1000000 if chemistry == "off" else 1),
        dev_end=DEV_END, dev_dt=DEV_DT,
        phase2_note=("transient, frozenFlow false, chemistry off"
                     if chemistry == "off"
                     else f"Strang, chemistryInterval 1, dt={DELTAT}"),
        phase2_dt=(DEV_DT if chemistry == "off" else DELTAT),
        phase2_split=("SNIA" if chemistry == "off" else "Strang"),
        frozen=("false" if chemistry == "off" else "true"))
    p = os.path.join(dst, "Allrun")
    open(p, "w").write(allrun)
    os.chmod(p, 0o755)
    p = os.path.join(dst, "Allclean")
    open(p, "w").write(ALLCLEAN)
    os.chmod(p, 0o755)

    return dict(name=name, velocity=velocity, e_a=e_a, a_r=a_r,
                heating=heating, water=water, chemistry=chemistry, ny=ny,
                dy1=dy1, a_v=a_v, nchem=nchem, zone=zone,
                cells=NX * ny, endtime=endtime)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--name")
    ap.add_argument("--velocity", type=float, default=0.18)
    ap.add_argument("--flux", type=float, default=49300.0)
    ap.add_argument("--water", default="base")
    ap.add_argument("--ea", type=int, default=54000)
    ap.add_argument("--ar", default="1.366")
    ap.add_argument("--heating", choices=list(HEATING), default="oneside")
    ap.add_argument("--chemistry", choices=("on", "off"), default="on")
    ap.add_argument("--endtime", type=float, default=1205.0)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--feedback", choices=("on", "off"), default="off",
                    help="the deposit's own thermal resistance, ADR-081")
    ap.add_argument("--outdir", default=None,
                    help="directory the run folder is written into "
                         "(default: this case folder)")
    ap.add_argument("--purpose", default="")
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--only", nargs="*", default=None)
    args = ap.parse_args()

    if not os.path.isdir(TEMPLATE):
        sys.exit(f"template case not found: {TEMPLATE}")
    if not os.path.exists(WATER_CSV):
        sys.exit(f"water table not found: {WATER_CSV}\n"
                 f"run water/reader_db.py then water/run_precursor.py")

    rows = []
    if args.all or args.only:
        want = set(args.only) if args.only else None
        for (name, vel, ea, ar, heat, water, chem) in FAMILY:
            if want is not None and name not in want:
                continue
            rows.append(make_run(
                name, vel, ea, ar, heat, water, chem,
                endtime=(60.0 if chem == "off" else args.endtime),
                threads=args.threads))
    else:
        if not args.name:
            sys.exit("--name is required without --all")
        rows.append(make_run(
            args.name, args.velocity, args.ea, args.ar, args.heating,
            args.water, args.chemistry, flux=args.flux,
            endtime=(60.0 if args.chemistry == "off" else args.endtime),
            threads=args.threads, purpose=args.purpose,
            feedback=(args.feedback == "on"), outdir=args.outdir))

    print(f"{'run':14s} {'U':>6s} {'heating':>9s} {'water':>8s} {'Ea':>7s} "
          f"{'A_r':>11s} {'Ny':>4s} {'cells':>7s} {'dy1 [um]':>9s} "
          f"{'a_v [1/m]':>11s} {'zone':>5s} {'endTime':>8s}")
    for r in rows:
        print(f"{r['name']:14s} {r['velocity']:6.3f} {r['heating']:>9s} "
              f"{r['water']:>8s} {r['e_a']:7d} {r['a_r']:>11s} {r['ny']:4d} "
              f"{r['cells']:7d} {r['dy1']*1e6:9.4f} {r['a_v']:11.1f} "
              f"{r['nchem']:5d} {r['endtime']:8.1f}")


if __name__ == "__main__":
    main()
