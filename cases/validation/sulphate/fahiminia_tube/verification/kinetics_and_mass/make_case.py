#!/usr/bin/env python3
"""Write the dictionaries of the gypsum kinetic-precipitation and
mass-conservation check (F-18 verification 2 and 3).

A closed, stagnant, isothermal conjugate box.  The water is Fahiminia's
3400 ppm calcium sulphate solution held at 80 degC, where gypsum is
supersaturated at Omega = 1.54.  Nothing enters and nothing leaves, the
velocity is zero and the flow is frozen from the first step, so the only thing
that changes is the chemistry and the deposit it puts on the one reacting wall.

Three things are then checkable exactly:
  1  the deposition rate is positive wherever Omega > 1 and the reaction extent
     increases monotonically;
  2  calcium and sulphur are each conserved between the solution and the
     deposit to round-off;
  3  the excess hydrogen and oxygen close on the two waters per mole that
     gypsum removes from solution, which calcite cannot exercise.
"""
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))

LX = 0.010          # m, box length
HY = 0.002          # m, water height
TS = 0.001          # m, solid thickness
LZ = 0.0005         # m, one cell, empty direction
NX = 20
NY = 20
NYS = 4
GRADE_Y = 20.0      # coarsest to finest, finest at the reacting wall

_q = GRADE_Y**(1.0/(NY - 1))
DY1 = HY*(_q - 1.0)/(_q**NY - 1.0)
A_V = 1.0/DY1

T_BOX = 353.15      # K, 80 degC
P_ABS = 653.0e3

CB_PPM = 3400.0
CA = CB_PPM/136.14                 # mmol/kgw
NA = 2.0*CA

# The same law and constants as the tube case, with the prefactor scaled so
# that the box precipitates a measurable amount in a short run.
E_A = 112500.0
N_ORD = 2
A_R = 3.368e12

V_M = 74.7e-6
M_GYPSUM = 0.17217
POROSITY = 0.345
KAPPA_WATER = 0.66
KAPPA_SOLID = (1.34 - POROSITY*KAPPA_WATER)/(1.0 - POROSITY)

HEAD = """FoamFile
{{
    version     2.0;
    format      ascii;
    class       {cls};
    object      {obj};
}}

"""


def head(cls, obj):
    return HEAD.format(cls=cls, obj=obj)


def w(rel, text):
    path = os.path.join(HERE, rel)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    open(path, "w").write(text)


w("system/blockMeshDict", head("dictionary", "blockMeshDict") + f"""
// F-18 verification 2 and 3: a closed, stagnant, isothermal conjugate box.
//   water: y = 0 .. {HY} m, graded so the finest cell, {DY1*1e6:.3f} um, is at
//          the reacting wall at y = {HY}
//   solid: y = {HY} .. {HY+TS} m
// Every boundary is a wall; nothing enters and nothing leaves.

scale   1;

vertices
(
    (0   0     0)
    ({LX} 0     0)
    ({LX} {HY}  0)
    (0   {HY}  0)
    (0   0     {LZ})
    ({LX} 0     {LZ})
    ({LX} {HY}  {LZ})
    (0   {HY}  {LZ})
    ({LX} {HY+TS} 0)
    (0   {HY+TS} 0)
    ({LX} {HY+TS} {LZ})
    (0   {HY+TS} {LZ})
);

blocks
(
    hex (0 1 2 3 4 5 6 7) ({NX} {NY} 1) simpleGrading (1 {1.0/GRADE_Y:.9f} 1)
    hex (3 2 8 9 7 6 10 11) ({NX} {NYS} 1) simpleGrading (1 1 1)
);

edges
(
);

boundary
(
    left      {{ type wall; faces ( (0 4 7 3) (3 7 11 9) ); }}
    right     {{ type wall; faces ( (1 2 6 5) (2 8 10 6) ); }}
    bottom    {{ type wall; faces ( (0 1 5 4) ); }}
    top       {{ type wall; faces ( (9 11 10 8) ); }}
    frontAndBack
    {{
        type empty;
        faces ( (0 3 2 1) (4 5 6 7) (3 9 8 2) (7 6 10 11) );
    }}
);

mergePatchPairs
(
);
""")

w("system/topoSetDict", head("dictionary", "topoSetDict") + f"""
actions
(
    {{
        name fluid; type cellSet; action new;
        source boxToCell; box (-1 -1 -1) (1 {HY*0.999:.9f} 1);
    }}
    {{ name fluid; type cellZoneSet; action new; source setToCellZone; set fluid; }}
    {{
        name solid; type cellSet; action new;
        source boxToCell; box (-1 {HY*1.001:.9f} -1) (1 1 1);
    }}
    {{ name solid; type cellZoneSet; action new; source setToCellZone; set solid; }}
);
""")

SPECIES = [("C_Ca", "Ca", 7.9e-10), ("C_S", "S", 1.07e-9),
           ("C_Na", "Na", 1.33e-9), ("C_Cl", "Cl", 2.03e-9),
           ("C_Hex", "H", 2.3e-9), ("C_Oex", "O", 2.3e-9)]

INIT = {"C_Ca": CA, "C_S": CA, "C_Na": NA, "C_Cl": NA,
        "C_Hex": 0.0, "C_Oex": 0.0}

w("0.orig/U", head("volVectorField", "U") + """
dimensions      [0 1 -1 0 0 0 0];
internalField   uniform (0 0 0);
boundaryField
{
    ".*"            { type noSlip; }
    "(fluid_to_solid|solid_to_fluid)" { type noSlip; }
    frontAndBack    { type empty; }
}
""")
w("0.orig/T", head("volScalarField", "T") + f"""
dimensions      [0 0 0 1 0 0 0];
internalField   uniform {T_BOX};
boundaryField
{{
    ".*"            {{ type zeroGradient; }}
    "(fluid_to_solid|solid_to_fluid)" {{ type zeroGradient; }}
    frontAndBack    {{ type empty; }}
}}
""")
w("0.orig/p_rgh", head("volScalarField", "p_rgh") + f"""
dimensions      [1 -1 -2 0 0 0 0];
internalField   uniform {P_ABS};
boundaryField
{{
    ".*"            {{ type fixedFluxPressure; value uniform {P_ABS}; }}
    "(fluid_to_solid|solid_to_fluid)" {{ type fixedFluxPressure; value uniform {P_ABS}; }}
    frontAndBack    {{ type empty; }}
}}
""")
w("0.orig/p", head("volScalarField", "p") + f"""
dimensions      [1 -1 -2 0 0 0 0];
internalField   uniform {P_ABS};
boundaryField
{{
    ".*"            {{ type calculated; value uniform {P_ABS}; }}
    frontAndBack    {{ type empty; }}
}}
""")
for n, _, _ in SPECIES:
    w(f"0.orig/{n}", head("volScalarField", n) + f"""
dimensions      [0 -3 0 0 1 0 0];
internalField   uniform {INIT[n]};
boundaryField
{{
    ".*"            {{ type zeroGradient; }}
    "(fluid_to_solid|solid_to_fluid)" {{ type zeroGradient; }}
    frontAndBack    {{ type empty; }}
}}
""")

sp_cd = "".join(f"""
{n}
{{
    boundaryField
    {{
        ".*"        {{ type zeroGradient; }}
        "fluid_to_solid" {{ type zeroGradient; }}
        frontAndBack {{ type empty; }}
    }}
}}
""" for n, _, _ in SPECIES)

w("system/fluid/changeDictionaryDict",
  head("dictionary", "changeDictionaryDict") + f"""
T
{{
    boundaryField
    {{
        ".*"        {{ type zeroGradient; }}
        "fluid_to_solid"
        {{
            type            scaleResistanceCoupledMixed;
            Tnbr            T;
            kappaScale      {KAPPA_SOLID:.6f};
            kappaMethod     fluidThermo;
            value           uniform {T_BOX};
        }}
        frontAndBack {{ type empty; }}
    }}
}}
{sp_cd}""")

w("system/solid/changeDictionaryDict",
  head("dictionary", "changeDictionaryDict") + f"""
T
{{
    boundaryField
    {{
        ".*"        {{ type zeroGradient; }}
        "solid_to_fluid"
        {{
            type            scaleResistanceCoupledMixed;
            Tnbr            T;
            kappaScale      {KAPPA_SOLID:.6f};
            kappaMethod     solidThermo;
            value           uniform {T_BOX};
        }}
        frontAndBack {{ type empty; }}
    }}
}}
""")

w("constant/regionProperties", head("dictionary", "regionProperties") + """
regions ( fluid (fluid) solid (solid) );
""")
w("constant/g", head("uniformDimensionedVectorField", "g") + """
dimensions      [0 1 -2 0 0 0 0];
value           (0 0 0);
""")
w("constant.orig/fluid/thermophysicalProperties",
  head("dictionary", "thermophysicalProperties") + """
thermoType
{
    type            heRhoThermo;
    mixture         pureMixture;
    transport       const;
    thermo          hConst;
    equationOfState rhoConst;
    specie          specie;
    energy          sensibleEnthalpy;
}
mixture
{
    specie          { molWeight 18.015; }
    thermodynamics  { Cp 4189; Hf 0; }
    transport       { mu 4.145e-4; Pr 2.623; }
    equationOfState { rho 978.5; }
}
""")
w("constant.orig/fluid/turbulenceProperties",
  head("dictionary", "turbulenceProperties") + "\nsimulationType laminar;\n")
w("constant.orig/solid/thermophysicalProperties",
  head("dictionary", "thermophysicalProperties") + """
thermoType
{
    type            heSolidThermo;
    mixture         pureMixture;
    transport       constIso;
    thermo          hConst;
    equationOfState rhoConst;
    specie          specie;
    energy          sensibleEnthalpy;
}
mixture
{
    specie          { molWeight 55.845; }
    thermodynamics  { Cp 500; Hf 0; }
    transport       { kappa 16.2; }
    equationOfState { rho 7900; }
}
""")

sp_props = "\n".join(f"{n} {{ D D [0 2 -1 0 0 0 0] {d}; phreeqcName {p}; }}"
                     for n, p, d in SPECIES)
w("constant.orig/fluid/speciesProperties",
  head("dictionary", "speciesProperties") + f"""
species             (C_Ca C_S C_Na C_Cl C_Hex C_Oex);

phreeqcDatabase     "pitzer.dat";
phreeqcInputFile    "box_gypsum.pqi";
phreeqcThreads      1;
phreeqcInitialSolution  1;
phreeqcInitialKinetics  1;
phreeqcRebalanceFraction 0;

phreeqcMineral      Gypsum;

kineticsWallOnly    true;
chemistryDepth      {HY:.6e};   // the whole water height is speciated
chemistryTemperature    wall;

depositPorosity     {POROSITY};
kappaScale          {KAPPA_SOLID:.6f};
kappaWater          {KAPPA_WATER};
molarVolume         {V_M:.6e};
molarMass           {M_GYPSUM};

temperatureDependentD   true;
Sct                 0.7;

{sp_props}
""")

w("box_gypsum.pqi", f"""# F-18 verification 2 and 3: the gypsum rate law in a closed isothermal box.

RATES
Gypsum
    -start
10 moles = 0
20 IF SI("Gypsum") <= 0 THEN GOTO 200
30 omega = SR("Gypsum")
40 IF omega <= 1.0 THEN GOTO 200
50 k_eff = PARM(1) * EXP(-PARM(2) / (8.314 * TK))
60 rate_wall = k_eff * (omega - 1)^PARM(3)
90 moles = -rate_wall * PARM(4) / 1000 * TIME
200 SAVE moles
    -end
END

SOLUTION 1    Fahiminia 3400 ppm calcium sulphate at 80 degC
    temp      {T_BOX-273.15}
    pressure  6.45
    pH        7.0  charge
    units     mmol/kgw
    Ca        {CA:.4f}
    S(6)      {CA:.4f}
    Na        {NA:.4f}
    Cl        {NA:.4f}
END

KINETICS 1
    Gypsum
        -tol    1e-8
        -m0     0.01
        -m      0.01
        -parms  {A_R}  {E_A}  {N_ORD}  {A_V:.1f}
END

SELECTED_OUTPUT 1
    -reset              false
    -si                 Gypsum
    -totals             Ca  S(6)
    -kinetic_reactants  Gypsum
END

USER_PUNCH 1
    -headings   Omega  pH_out  KIN_Gypsum
    10  PUNCH 10^(SI("Gypsum"))
    20  PUNCH -LA("H+")
    30  PUNCH KIN("Gypsum")
END
""")

w("system/controlDict", head("dictionary", "controlDict") + """
application     scaleFoam;
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         50;
deltaT          0.5;
writeControl    adjustableRunTime;
writeInterval   5;
purgeWrite      0;
writeFormat     ascii;
writePrecision  12;
writeCompression off;
timeFormat      general;
timePrecision   8;
runTimeModifiable true;
adjustTimeStep  no;
chemistryInterval 1;
splittingMethod Strang;
""")

FVS = head("dictionary", "fvSchemes") + """
ddtSchemes      { default Euler; }
gradSchemes     { default Gauss linear; }
divSchemes
{
    default         none;
    div(phi,U)      Gauss linear;
    div(phi,h)      Gauss limitedLinear 1;
    div(phi,K)      Gauss linear;
    div(phiV,C_Ca)  Gauss limitedLinear 1;
    div(phiV,C_S)   Gauss limitedLinear 1;
    div(phiV,C_Na)  Gauss limitedLinear 1;
    div(phiV,C_Cl)  Gauss limitedLinear 1;
    div(phiV,C_Hex) Gauss limitedLinear 1;
    div(phiV,C_Oex) Gauss limitedLinear 1;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes     { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes        { default corrected; }
"""
w("system/fluid/fvSchemes", FVS)
w("system/fluid/fvSolution", head("dictionary", "fvSolution") + """
solvers
{
    rho { solver PCG; preconditioner DIC; tolerance 1e-9; relTol 0; }
    rhoFinal { $rho; }
    p_rgh { solver PCG; preconditioner DIC; tolerance 1e-8; relTol 0.01; }
    p_rghFinal { $p_rgh; relTol 0; tolerance 1e-9; }
    "(h|U|C_Ca|C_S|C_Na|C_Cl|C_Hex|C_Oex)"
    { solver PBiCGStab; preconditioner DILU; tolerance 1e-12; relTol 0; }
    "(h|U|C_Ca|C_S|C_Na|C_Cl|C_Hex|C_Oex)Final" { $U; }
}
PIMPLE
{
    nCorrectors 2;
    nNonOrthogonalCorrectors 0;
    momentumPredictor yes;
    frozenFlow true;
    pRefCell 0;
    pRefValue 653000;
}
relaxationFactors { equations { "h.*" 1; "U.*" 1; } }
""")
w("system/solid/fvSchemes", head("dictionary", "fvSchemes") + """
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
""")
w("system/solid/fvSolution", head("dictionary", "fvSolution") + """
solvers { "h.*" { solver PCG; preconditioner DIC; tolerance 1e-9; relTol 0.001; } }
PIMPLE { nNonOrthogonalCorrectors 1; }
""")
w("system/fvSchemes", head("dictionary", "fvSchemes") + """
ddtSchemes {}
gradSchemes {}
divSchemes {}
laplacianSchemes {}
interpolationSchemes {}
snGradSchemes {}
""")
w("system/fvSolution", head("dictionary", "fvSolution") + """
PIMPLE { nOuterCorrectors 1; }
""")

print(f"  box {LX*1e3:.0f} x {HY*1e3:.1f} mm water + {TS*1e3:.1f} mm solid, "
      f"{NX}x{NY} + {NX}x{NYS} cells")
print(f"  wall cell {DY1*1e6:.3f} um, a_v {A_V:.1f} 1/m, T {T_BOX-273.15:.1f} C")
print(f"  water Ca = S(6) = {CA:.4f}, Na = Cl = {NA:.4f} mmol/kgw")
