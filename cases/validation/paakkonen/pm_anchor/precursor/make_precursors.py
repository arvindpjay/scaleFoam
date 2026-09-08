#!/usr/bin/env python3
"""
Fully developed inlet profiles for the rebuilt Paakkonen anchor.

The test section's test section is preceded by a 0.54 m approach channel and its own
paper states the consequence plainly: "the experiments are fully developed
hydrodynamically but developing thermally" (Paakkonen et al. 2012, section
2.1).  The production case therefore meshes the 200 mm plate alone and is
handed a fully developed momentum field at x = 0, with a uniform 303 K inlet
temperature so the thermal layer starts at the plate's leading edge.

Each precursor is a streamwise-periodic channel of ten axial cells on the
production case's own wall-normal distribution, driven to a prescribed bulk
velocity by a meanVelocityForce fvOption and closed by kOmegaSST with the same
low-Reynolds-number wall treatment.  Periodicity makes the solution
x-independent, so the converged profile is the fully developed one by
construction.  simpleFoam is used because the anchor's thermophysics holds
density and viscosity constant, which decouples the momentum field from
temperature and makes the incompressible profile the compressible one.

    python3 make_precursors.py            # writes every case
    python3 make_precursors.py --only oneside_v018
"""

import argparse
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))

RHO = 996.0
MU = 8.0e-4
NU = MU / RHO
DH_RIG = 0.030          # m, the test section's hydraulic diameter (2015 section 3.1)
CMU = 0.09
INTENSITY = 0.05        # the anchor's own inlet turbulence intensity

# The 2012 velocity set.  Paakkonen 2016 ties its own Reynolds labels to it:
# Fig. 8's caption reads "v = 0.2 m/s (Re = 6000)" and section 4.3 repeats it,
# which on the 30 mm hydraulic diameter is nu = 1.0e-6 m2/s, and that maps
# 8000, 10000 and 12000 onto 0.267, 0.333 and 0.40 m/s.
VELOCITIES = (0.18, 0.20, 0.24, 0.27, 0.29, 0.33, 0.35, 0.40)

# (name, channel height, grading segments as (fraction, cells, expansion), top type)
CONFIGS = {
    "oneside": (0.019, ((0.35, 30, 50.0), (0.30, 20, 1.0), (0.35, 30, 0.02)),
                "wall"),
    "symmetry": (0.0095, ((0.70, 30, 50.0), (0.30, 3, 1.0)), "symmetryPlane"),
}

LX, NX = 0.020, 10


def inlet_k_omega(u):
    k = 1.5 * (INTENSITY * u) ** 2
    ell = 0.07 * DH_RIG
    return k, math.sqrt(k) / (CMU ** 0.25 * ell)


def head(cls, obj):
    return (f"FoamFile\n{{\n    version     2.0;\n    format      ascii;\n"
            f"    class       {cls};\n    object      {obj};\n}}\n\n")


def blockmesh(height, segs, top, tag):
    ny = sum(s[1] for s in segs)
    grade = "\n".join(f"            ({f} {n} {e})" for f, n, e in segs)
    return f"""{head('dictionary', 'blockMeshDict')}// Rebuilt Paakkonen anchor (track M0): inlet-profile precursor, {tag}
//   Streamwise-periodic channel, {LX*1e3:.0f} mm long, {NX} axial cells
//   Channel height {height*1e3:.1f} mm, Ny = {ny}, wall-normal distribution
//   identical to the production case's fluid block
//   Driven by meanVelocityForce; the converged profile is fully developed

scale   1;

vertices
(
    (0    0        0)
    ({LX} 0        0)
    ({LX} {height} 0)
    (0    {height} 0)
    (0    0        0.001)
    ({LX} 0        0.001)
    ({LX} {height} 0.001)
    (0    {height} 0.001)
);

blocks
(
    hex (0 1 2 3 4 5 6 7) ({NX} {ny} 1)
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
        type            cyclic;
        neighbourPatch  outlet;
        faces           ((0 4 7 3));
    }}
    outlet
    {{
        type            cyclic;
        neighbourPatch  inlet;
        faces           ((1 2 6 5));
    }}
    bottomWall
    {{
        type            wall;
        faces           ((0 1 5 4));
    }}
    topWall
    {{
        type            {top};
        faces           ((3 7 6 2));
    }}
    frontAndBack
    {{
        type            empty;
        faces           ((0 3 2 1) (4 5 6 7));
    }}
);

mergePatchPairs
(
);
"""


def field(obj, cls, dims, internal, top, top_entry, wall_entry):
    return f"""{head(cls, obj)}dimensions      {dims};

internalField   uniform {internal};

boundaryField
{{
    "(inlet|outlet)"
    {{
        type            cyclic;
    }}
    bottomWall
    {{
{wall_entry}
    }}
    topWall
    {{
{top_entry if top != 'wall' else wall_entry}
    }}
    frontAndBack
    {{
        type            empty;
    }}
}}
"""


SYMM = "        type            symmetryPlane;"


def write_case(config, u):
    height, segs, top = CONFIGS[config]
    name = f"{config}_v{int(round(u*1000)):03d}"
    dst = os.path.join(HERE, name)
    for sub in ("0", "constant", "system"):
        os.makedirs(os.path.join(dst, sub), exist_ok=True)

    k, om = inlet_k_omega(u)

    open(os.path.join(dst, "system", "blockMeshDict"), "w").write(
        blockmesh(height, segs, top, name))

    open(os.path.join(dst, "0", "U"), "w").write(
        field("U", "volVectorField", "[0 1 -1 0 0 0 0]", f"({u} 0 0)", top,
              SYMM, "        type            noSlip;"))
    open(os.path.join(dst, "0", "p"), "w").write(
        field("p", "volScalarField", "[0 2 -2 0 0 0 0]", "0", top,
              SYMM, "        type            zeroGradient;"))
    open(os.path.join(dst, "0", "k"), "w").write(
        field("k", "volScalarField", "[0 2 -2 0 0 0 0]", f"{k:.6e}", top,
              SYMM,
              f"        type            kLowReWallFunction;\n"
              f"        value           uniform {k:.6e};"))
    open(os.path.join(dst, "0", "omega"), "w").write(
        field("omega", "volScalarField", "[0 0 -1 0 0 0 0]", f"{om:.6f}", top,
              SYMM,
              f"        type            omegaWallFunction;\n"
              f"        value           uniform {om:.6f};"))
    open(os.path.join(dst, "0", "nut"), "w").write(
        field("nut", "volScalarField", "[0 2 -1 0 0 0 0]", "0", top,
              SYMM,
              "        type            nutLowReWallFunction;\n"
              "        value           uniform 0;"))

    open(os.path.join(dst, "constant", "transportProperties"), "w").write(
        f"""{head('dictionary', 'transportProperties')}// Kinematic viscosity of the anchor's own fluid: mu = {MU} Pa s,
// rho = {RHO} kg/m3, both held constant by its thermophysical model.
transportModel  Newtonian;
nu              [0 2 -1 0 0 0 0] {NU:.8e};
""")
    open(os.path.join(dst, "constant", "turbulenceProperties"), "w").write(
        f"""{head('dictionary', 'turbulenceProperties')}simulationType  RAS;

RAS
{{
    RASModel        kOmegaSST;
    turbulence      on;
    printCoeffs     on;
}}
""")
    open(os.path.join(dst, "constant", "fvOptions"), "w").write(
        f"""{head('dictionary', 'fvOptions')}// The bulk velocity is the test section's controlled variable, so it is imposed
// directly and the streamwise pressure gradient follows.
momentumSource
{{
    type            meanVelocityForce;
    selectionMode   all;
    fields          (U);
    Ubar            ({u} 0 0);
}}
""")

    open(os.path.join(dst, "system", "controlDict"), "w").write(
        f"""{head('dictionary', 'controlDict')}application     simpleFoam;
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         3000;
deltaT          1;
writeControl    runTime;
writeInterval   3000;
purgeWrite      1;
writeFormat     ascii;
writePrecision  10;
writeCompression off;
timeFormat      general;
timePrecision   8;
runTimeModifiable false;
""")
    open(os.path.join(dst, "system", "fvSchemes"), "w").write(
        f"""{head('dictionary', 'fvSchemes')}ddtSchemes      {{ default steadyState; }}
gradSchemes     {{ default Gauss linear; }}
divSchemes
{{
    default         none;
    div(phi,U)      bounded Gauss linearUpwind grad(U);
    div(phi,k)      bounded Gauss limitedLinear 1;
    div(phi,omega)  bounded Gauss limitedLinear 1;
    div((nuEff*dev2(T(grad(U))))) Gauss linear;
}}
laplacianSchemes {{ default Gauss linear corrected; }}
interpolationSchemes {{ default linear; }}
snGradSchemes   {{ default corrected; }}
wallDist        {{ method meshWave; }}
""")
    open(os.path.join(dst, "system", "fvSolution"), "w").write(
        f"""{head('dictionary', 'fvSolution')}solvers
{{
    p
    {{
        solver          GAMG;
        tolerance       1e-10;
        relTol          0.01;
        smoother        GaussSeidel;
    }}
    "(U|k|omega)"
    {{
        solver          smoothSolver;
        smoother        symGaussSeidel;
        tolerance       1e-11;
        relTol          0.01;
    }}
}}

SIMPLE
{{
    nNonOrthogonalCorrectors 0;
    consistent      yes;
    pRefCell        0;
    pRefValue       0;
    residualControl
    {{
        p           1e-7;
        U           1e-8;
        "(k|omega)" 1e-8;
    }}
}}

relaxationFactors
{{
    equations
    {{
        U           0.9;
        "(k|omega)" 0.7;
    }}
}}
""")

    allrun = f"""#!/bin/bash
cd "${{0%/*}}" || exit 1
. ${{WM_PROJECT_DIR:?}}/bin/tools/RunFunctions

# Rebuilt Paakkonen anchor (track M0): inlet-profile precursor {name}
#   channel height {height*1e3:.1f} mm, top boundary {top}
#   bulk velocity {u} m/s, inlet k {k:.6e}, omega {om:.6f}
#   Re on the test section's Dh = 30 mm: {u*DH_RIG/NU:.0f}

./Allclean > /dev/null 2>&1
runApplication blockMesh
runApplication simpleFoam
runApplication -s cellCentres postProcess -func writeCellCentres -latestTime
"""
    p = os.path.join(dst, "Allrun")
    open(p, "w").write(allrun)
    os.chmod(p, 0o755)
    p = os.path.join(dst, "Allclean")
    open(p, "w").write("""#!/bin/bash
cd "${0%/*}" || exit 1
. ${WM_PROJECT_DIR:?}/bin/tools/CleanFunctions
cleanCase
rm -f log.*
""")
    os.chmod(p, 0o755)
    return name, sum(s[1] for s in segs), k, om


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", nargs="*", default=None)
    args = ap.parse_args()
    want = set(args.only) if args.only else None
    print(f"{'case':20s} {'Ny':>4s} {'U [m/s]':>9s} {'k':>13s} {'omega':>9s} "
          f"{'Re(Dh 30mm)':>12s}")
    for config in CONFIGS:
        for u in VELOCITIES:
            name = f"{config}_v{int(round(u*1000)):03d}"
            if want is not None and name not in want:
                continue
            name, ny, k, om = write_case(config, u)
            print(f"{name:20s} {ny:4d} {u:9.2f} {k:13.6e} {om:9.3f} "
                  f"{u*DH_RIG/NU:12.0f}")


if __name__ == "__main__":
    main()
