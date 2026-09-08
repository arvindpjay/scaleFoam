#!/usr/bin/env python3
"""Generate the annular Run 4 sub-cases.

Programme row A-16.  Specification: the research repository in
the research repository.  One template, five sub-cases:

    clean_graetz  verification half: gravity off, constant density, A_r = 0,
                  run to steady state and compared against the laminar annulus
                  closed forms (energy balance, Nu_fd = 5.385, dTb/ds).
    al            production, aluminium sleeve   (kappa_s = 170   W/(m K))
    steel         production, stainless 316L     (kappa_s =  16.3 W/(m K))
    incoloy       production, Incoloy 800        (kappa_s =  11.5 W/(m K))
    steel_nogate  the same as `steel` with the induction gate off: the control
                  that isolates axial redistribution from nucleation onset.

Front-migration part C adds three sub-cases (FRONT-MIGRATION-DEMO-SPEC-C.md):

    al_porous     aluminium, 18 h, deposit porosity 0.93 with the parallel
                  conductivity law, and `fixedFluxPressure` on the inlet p_rgh
                  so that the buoyancy term is not lost from the inlet flux.
    steel_porous  the same on a stainless 316L sleeve.
    al_freeflow   aluminium on the same basis with the flow solved through the
                  fouling phase and the macro-step off: the confirmatory test
                  of whether the unstably stratified column overturns.

The four A-16 sub-cases keep `zeroGradient` on the inlet p_rgh and a dense
deposit basis, so regenerating them reproduces the committed results exactly.

Geometry, water and the inlet temperature are derived in the specification and
recomputed here so the case is self-contained.  Nothing is fitted to the
annular record.
"""

import math
import os
import shutil

HERE = os.path.dirname(os.path.abspath(__file__))

# ---------------------------------------------------------------- geometry --
R_I = 0.030                 # sleeve outer radius (the wetted heated surface)
T_S = 0.0039                # sleeve wall thickness (2 in sch-40 pipe wall)
R_S = R_I - T_S             # sleeve inner radius
L = 0.460                   # heated length = the whole domain
HALF_ANGLE = 2.5            # wedge half-angle, degrees

Q_GPM = 0.2
Q = Q_GPM * 3.785411784e-3 / 60.0        # m3/s, 1.2618e-5
U_BULK = 0.033                            # m/s, recorded
A_C = Q / U_BULK                          # m2
R_O = math.sqrt(A_C / math.pi + R_I**2)   # 0.0319642 m
GAP = R_O - R_I                           # 1.9642 mm
D_H = 2.0 * GAP                           # 3.9284 mm

P_TOTAL = 2750.0                          # W, Run 4
WEDGE_FRACTION = 2.0 * HALF_ANGLE / 360.0
P_WEDGE = P_TOTAL * WEDGE_FRACTION
A_HEAT = 2.0 * math.pi * R_I * L
Q_PP = P_TOTAL / A_HEAT                   # 31716 W/m2

# ------------------------------------------------------------------- mesh --
N_AX = 184                  # axial cells, 2.5 mm
N_R = 32                    # radial cells in the gap, graded to the hot wall
N_RS = 6                    # radial cells in the sleeve
GRADE_R = 10.0              # last/first cell ratio across the gap

_r = GRADE_R ** (1.0 / (N_R - 1))
DY1 = GAP * (_r - 1.0) / (_r**N_R - 1.0)  # 15.50 um
A_V = 1.0 / DY1                            # 64517 1/m
CHEM_DEPTH = 3.0 * DY1

# ------------------------------------------------------------------ fluid --
# Constant properties at the mean bulk temperature, 44 C (spec Sec 5).
RHO0 = 990.5
T0 = 317.15
BETA = 4.6e-4
MU = 6.096e-4
CP = 4180.0
PR = 4.01
K_F = MU * CP / PR          # 0.6355 W/(m K)

T_IN = 291.15               # 18.0 C, derived in spec Sec 2.1
P_OUT = 342000.0            # 35 psi gauge + 101.3 kPa

# --------------------------------------------------------------- chemistry --
# Run 4 water rebuilt from 700 ppm hardness, 300 ppm alkalinity (both as
# CaCO3) and 1450 ppm TDS, charge balanced, balance of solids as NaCl.
CA = 6.9939                 # mmol/kgw == mol/m3
C4 = 5.9948
NA = 8.9068
CL = 16.8998

A_R = 1.366                 # mol/(m2 s), the anchor value; provisional (ADR-073)

# --- the deposit basis (B-02, POROSITY-BASIS-SPEC.md) ----------------------
# eps = 0 is the dense-crystal basis the A-16 sub-cases were run on.  The
# front-migration variants declare the calibration experiment's measured
# porosity, which is a stand-in for the annular deposit and never a
# measurement of it (FRONT-MIGRATION-DEMO-SPEC-C.md Sec 5.1).
KAPPA_SOLID = 2.19          # W/(m K), lambda_s.  Unsourced in the corpus;
                            # carried unchanged so the two campaigns compare.
KAPPA_WATER = 0.66          # W/(m K), pore fluid


EPS_C = 0.93                # the declared porosity of the part-C variants
PROD_C_END = 300.0 + 18.0*3600.0   # 65100 s = 300 s development + 18 h clock
FREEFLOW_END = 300.0 + 4.0*3600.0  # provisional; Allrun overrides it


def kappa_eff(eps):
    """Parallel mixing law: eps*k_w + (1-eps)*k_s.  Exactly k_s at eps = 0."""
    return eps * KAPPA_WATER + (1.0 - eps) * KAPPA_SOLID

# Uniform initial and inlet composition.  PhreeqcRM reports mol/L and the
# solver scales by 1000, so a hand-written mol/kgw value would leave a step of
# about the water-mass-per-litre factor at the edge of the chemistry zone, and
# C_Hex and C_Oex have no hand-written value at all.  Allrun therefore runs one
# seed pass with a zero rate coefficient and chemistry over the whole domain,
# and writes what PhreeqcRM itself produces into seed.json; generate.py reads
# it if it is there.  Without it the four transported ions fall back on the
# reconstructed composition and the two excess species on zero, which is only
# valid for the seed pass itself.
SEED_FILE = os.path.join(HERE, "seed.json")


def species_values():
    base = [("C_Ca", CA), ("C_C4", C4), ("C_Na", NA), ("C_Cl", CL),
            ("C_Hex", 0.0), ("C_Oex", 0.0)]
    if os.path.exists(SEED_FILE):
        import json
        seed = json.load(open(SEED_FILE))
        return [(n, seed.get(n, v)) for n, v in base]
    return base
E_A = 48000.0
N_ORD = 2

# ---------------------------------------------------------------- sleeves --
MATERIALS = {
    "al":      dict(kappa=170.0,  rho=2700.0, cp=900.0, mw=26.98, name="Aluminium 6061"),
    "steel":   dict(kappa=16.3,   rho=8000.0, cp=500.0, mw=55.845, name="Stainless 316L"),
    "incoloy": dict(kappa=11.5,   rho=7940.0, cp=460.0, mw=57.0,  name="Incoloy 800"),
}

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


def w(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        f.write(text)


# ------------------------------------------------------------- blockMeshDict
def block_mesh_dict():
    c = math.cos(math.radians(HALF_ANGLE))
    s = math.sin(math.radians(HALF_ANGLE))
    xs, zs = R_S * c, R_S * s
    xi, zi = R_I * c, R_I * s
    xo, zo = R_O * c, R_O * s
    v = []
    #  0..3 fluid back (z<0):  (r_i,0) (r_i,L) (r_o,L) (r_o,0)
    v += [(xi, 0.0, -zi), (xi, L, -zi), (xo, L, -zo), (xo, 0.0, -zo)]
    #  4..7 fluid front (z>0)
    v += [(xi, 0.0, zi), (xi, L, zi), (xo, L, zo), (xo, 0.0, zo)]
    #  8,9  sleeve inner back;  10,11 sleeve inner front
    v += [(xs, 0.0, -zs), (xs, L, -zs), (xs, 0.0, zs), (xs, L, zs)]
    vtx = "\n".join(f"    ({p[0]:.9f} {p[1]:.9f} {p[2]:.9f})   // {i}"
                    for i, p in enumerate(v))
    return head("dictionary", "blockMeshDict") + f"""
// A-16: annular Run 4, axisymmetric wedge (half-angle {HALF_ANGLE} deg).
//   Sleeve (solid):  r = {R_S:.6f} .. {R_I:.6f} m   ({T_S*1e3:.1f} mm wall)
//   Annulus (fluid): r = {R_I:.6f} .. {R_O:.6f} m   (gap {GAP*1e3:.4f} mm,
//                    D_h = {D_H*1e3:.4f} mm), derived in ANNULAR-CASE-SPEC Sec 2.1
//   Axial: y = 0 (outlet, bottom) .. {L} m (inlet, top).  Flow is DOWNWARD.
//   Block direction 1 = axial, direction 2 = radial, direction 3 = wedge,
//   so a cell is indexed i_axial + N_AX * i_radial (post.py relies on this).
//   Radial grading {GRADE_R} (last/first) puts the first fluid cell at
//   {DY1*1e6:.2f} um against the heated wall.

scale   1;

vertices
(
{vtx}
);

blocks
(
    // sleeve: axial x radial, uniform
    hex (10 11 5 4 8 9 1 0) ({N_AX} {N_RS} 1) simpleGrading (1 1 1)

    // annulus: axial x radial, graded to the heated (inner) wall
    hex (4 5 6 7 0 1 2 3) ({N_AX} {N_R} 1) simpleGrading (1 {GRADE_R} 1)
);

edges
(
);

boundary
(
    inlet
    {{
        type patch;
        faces ( (1 5 6 2) );
    }}
    outlet
    {{
        type patch;
        faces ( (0 3 7 4) );
    }}
    outerTube
    {{
        type wall;
        faces ( (3 2 6 7) );
    }}
    sleeveInner
    {{
        type wall;
        faces ( (8 10 11 9) );
    }}
    solidInlet
    {{
        type wall;
        faces ( (9 11 5 1) );
    }}
    solidOutlet
    {{
        type wall;
        faces ( (8 0 4 10) );
    }}
    front
    {{
        type wedge;
        faces ( (4 7 6 5) (10 4 5 11) );
    }}
    back
    {{
        type wedge;
        faces ( (0 1 2 3) (8 9 1 0) );
    }}
);

mergePatchPairs
(
);
"""


def topo_set_dict():
    # The interface sits at x = R_I*cos(halfAngle); the outermost solid cell
    # centre is at x ~ 0.029647 and the first fluid cell centre at ~ 0.029979,
    # so a split plane at x = 0.02990 separates them with margin.
    xsplit = 0.02990
    return head("dictionary", "topoSetDict") + f"""
actions
(
    {{
        name    solid;
        type    cellSet;
        action  new;
        source  boxToCell;
        box     (0 -0.01 -0.01) ({xsplit} 1 0.01);
    }}
    {{
        name    solid;
        type    cellZoneSet;
        action  new;
        source  setToCellZone;
        set     solid;
    }}
    {{
        name    fluid;
        type    cellSet;
        action  new;
        source  boxToCell;
        box     ({xsplit} -0.01 -0.01) (1 1 0.01);
    }}
    {{
        name    fluid;
        type    cellZoneSet;
        action  new;
        source  setToCellZone;
        set     fluid;
    }}
);
"""


# ----------------------------------------------------------------- 0.orig --
def zero_field(obj, dims, internal, extra=""):
    return head("volScalarField" if obj != "U" else "volVectorField", obj) + f"""
dimensions      {dims};

internalField   uniform {internal};

boundaryField
{{
{extra}
}}
"""


def zero_dir(d, inlet_prgh):
    generic = """    ".*"
    {{
        type            {t};
    }}
    "(front|back)"
    {{
        type            wedge;
    }}
"""
    w(f"{d}/0.orig/U", head("volVectorField", "U") + f"""
dimensions      [0 1 -1 0 0 0 0];
internalField   uniform (0 0 0);
boundaryField
{{
    inlet       {{ type fixedValue; value uniform (0 {-U_BULK} 0); }}
    outlet      {{ type zeroGradient; }}
    outerTube   {{ type noSlip; }}
    "(sleeveInner|solidInlet|solidOutlet)" {{ type noSlip; }}
    "(fluid_to_solid|solid_to_fluid)" {{ type noSlip; }}
    "(front|back)" {{ type wedge; }}
}}
""")
    w(f"{d}/0.orig/T", head("volScalarField", "T") + f"""
dimensions      [0 0 0 1 0 0 0];
internalField   uniform {T_IN};
boundaryField
{{
    inlet       {{ type fixedValue; value uniform {T_IN}; }}
    outlet      {{ type zeroGradient; }}
    outerTube   {{ type zeroGradient; }}
    sleeveInner {{ type zeroGradient; }}
    solidInlet  {{ type zeroGradient; }}
    solidOutlet {{ type zeroGradient; }}
    "(fluid_to_solid|solid_to_fluid)" {{ type zeroGradient; }}
    "(front|back)" {{ type wedge; }}
}}
""")
    w(f"{d}/0.orig/p_rgh", head("volScalarField", "p_rgh") + f"""
dimensions      [1 -1 -2 0 0 0 0];
internalField   uniform {P_OUT};
boundaryField
{{
    inlet       {{ {inlet_prgh} }}
    outlet      {{ type fixedValue; value uniform {P_OUT}; }}
    outerTube   {{ type fixedFluxPressure; value uniform {P_OUT}; }}
    "(sleeveInner|solidInlet|solidOutlet)" {{ type fixedFluxPressure; value uniform {P_OUT}; }}
    "(fluid_to_solid|solid_to_fluid)" {{ type fixedFluxPressure; value uniform {P_OUT}; }}
    "(front|back)" {{ type wedge; }}
}}
""")
    w(f"{d}/0.orig/p", head("volScalarField", "p") + f"""
dimensions      [1 -1 -2 0 0 0 0];
internalField   uniform {P_OUT};
boundaryField
{{
    ".*"        {{ type calculated; value uniform {P_OUT}; }}
    "(front|back)" {{ type wedge; }}
}}
""")
    for name, val in species_values():
        w(f"{d}/0.orig/{name}", head("volScalarField", name) + f"""
dimensions      [0 -3 0 0 1 0 0];
internalField   uniform {val};
boundaryField
{{
    inlet       {{ type fixedValue; value uniform {val}; }}
    outlet      {{ type zeroGradient; }}
    outerTube   {{ type zeroGradient; }}
    "(sleeveInner|solidInlet|solidOutlet)" {{ type zeroGradient; }}
    "(fluid_to_solid|solid_to_fluid)" {{ type zeroGradient; }}
    "(front|back)" {{ type wedge; }}
}}
""")


# ------------------------------------------------------- changeDictionary --
def change_dict_fluid(inlet_prgh, keff):
    sp = ""
    for name, val in species_values():
        sp += f"""
{name}
{{
    boundaryField
    {{
        inlet       {{ type fixedValue; value uniform {val}; }}
        outlet      {{ type zeroGradient; }}
        outerTube   {{ type zeroGradient; }}
        "fluid_to_solid" {{ type zeroGradient; }}
        "(front|back)" {{ type wedge; }}
    }}
}}
"""
    return head("dictionary", "changeDictionaryDict") + f"""
U
{{
    boundaryField
    {{
        inlet       {{ type fixedValue; value uniform (0 {-U_BULK} 0); }}
        outlet      {{ type zeroGradient; }}
        outerTube   {{ type noSlip; }}
        "fluid_to_solid" {{ type noSlip; }}
        "(front|back)" {{ type wedge; }}
    }}
}}

T
{{
    boundaryField
    {{
        inlet       {{ type fixedValue; value uniform {T_IN}; }}
        outlet      {{ type zeroGradient; }}
        outerTube   {{ type zeroGradient; }}
        "fluid_to_solid"
        {{
            type            scaleResistanceCoupledMixed;
            Tnbr            T;
            kappaScale      {keff:.6f};
            kappaMethod     fluidThermo;
            value           uniform {T_IN};
        }}
        "(front|back)" {{ type wedge; }}
    }}
}}

p_rgh
{{
    boundaryField
    {{
        inlet       {{ {inlet_prgh} }}
        outlet      {{ type fixedValue; value uniform {P_OUT}; }}
        outerTube   {{ type fixedFluxPressure; value uniform {P_OUT}; }}
        "fluid_to_solid" {{ type fixedFluxPressure; value uniform {P_OUT}; }}
        "(front|back)" {{ type wedge; }}
    }}
}}

p
{{
    boundaryField
    {{
        ".*"        {{ type calculated; value uniform {P_OUT}; }}
        "(front|back)" {{ type wedge; }}
    }}
}}
{sp}"""


def change_dict_solid(keff):
    return head("dictionary", "changeDictionaryDict") + f"""
// The power arrives volumetrically through constant/solid/fvOptions
// (FIXED-POWER-SOURCE-SPEC.md, ADR-077), so every solid face is adiabatic
// except the coupled interface.

T
{{
    boundaryField
    {{
        sleeveInner {{ type zeroGradient; }}
        solidInlet  {{ type zeroGradient; }}
        solidOutlet {{ type zeroGradient; }}
        "solid_to_fluid"
        {{
            type            scaleResistanceCoupledMixed;
            Tnbr            T;
            kappaScale      {keff:.6f};
            kappaMethod     solidThermo;
            value           uniform {T_IN};
        }}
        "(front|back)" {{ type wedge; }}
    }}
}}
"""


# ------------------------------------------------------------- constant/ --
def thermo_fluid(boussinesq):
    if boussinesq:
        eos = f"""    equationOfState
    {{
        rho0        {RHO0};
        T0          {T0};
        beta        {BETA};
    }}"""
        eos_type = "Boussinesq"
    else:
        eos = f"""    equationOfState
    {{
        rho         {RHO0};
    }}"""
        eos_type = "rhoConst"
    return head("dictionary", "thermophysicalProperties") + f"""
// Water, constant properties at the mean bulk temperature of 44 C
// (ANNULAR-CASE-SPEC Sec 5).  k_f = mu*Cp/Pr = {K_F:.4f} W/(m K).

thermoType
{{
    type            heRhoThermo;
    mixture         pureMixture;
    transport       const;
    thermo          hConst;
    equationOfState {eos_type};
    specie          specie;
    energy          sensibleEnthalpy;
}}

mixture
{{
    specie
    {{
        molWeight   18.015;
    }}
    thermodynamics
    {{
        Cp          {CP};
        Hf          0;
    }}
    transport
    {{
        mu          {MU};
        Pr          {PR};
    }}
{eos}
}}
"""


def thermo_solid(m):
    return head("dictionary", "thermophysicalProperties") + f"""
// {m['name']} sleeve.  The sleeve material of Run 4 is gap G-3: Chapter 1
// says Incoloy, the design deck's parametric table an aluminium pipe with an
// Incoloy element.  This case is built in three variants for that reason.

thermoType
{{
    type            heSolidThermo;
    mixture         pureMixture;
    transport       constIso;
    thermo          hConst;
    equationOfState rhoConst;
    specie          specie;
    energy          sensibleEnthalpy;
}}

mixture
{{
    specie          {{ molWeight {m['mw']}; }}
    thermodynamics  {{ Cp {m['cp']}; Hf 0; }}
    transport       {{ kappa {m['kappa']}; }}
    equationOfState {{ rho {m['rho']}; }}
}}
"""


def fv_options():
    return head("dictionary", "fvOptions") + f"""
// A-16 / FIXED-POWER-SOURCE-SPEC.md Sec 2.2: fixed TOTAL electrical power as
// a volumetric source in the sleeve.  `volumeMode absolute` divides the entry
// by the selected cell volume, and the wedge meshes {2*HALF_ANGLE:.0f}/360 of the annulus,
// so the entry is the wedge's share of the test section's 2750 W:
//     P_wedge = 2750 * {2*HALF_ANGLE:.0f}/360 = {P_WEDGE:.4f} W
// Full-annulus volumetric rate: S = 2750 / V_solid = {P_TOTAL/(math.pi*(R_I**2-R_S**2)*L):.4e} W/m3.

fixedPower
{{
    type            scalarSemiImplicitSource;
    active          true;

    selectionMode   all;
    volumeMode      absolute;

    sources
    {{
        h           ( {P_WEDGE:.6f} 0 );
    }}
}}
"""


def species_properties(gate, ar, eps):
    keff = kappa_eff(eps)
    mult = 1.0/(1.0 - eps)
    ks = KAPPA_SOLID
    kw = KAPPA_WATER
    return head("dictionary", "speciesProperties") + f"""
// B-06 transported excess: C_Hex and C_Oex map to PhreeqcRM's own H and O
// components, so the ADR-018 water-inventory reset is not consulted at all.
// At this case's Reynolds number of 120 the flow is slow and the chemistry
// step short, and V-18 Q2/Q3 measured that the reset then removes a fixed
// fraction of each cell's totals per chemistry call, which at the anchor left
// the wall row 76 % depleted in calcium.  Configuration c of
// cases/verification/v12_surface_reaction_90C is the reference construction.
species             (C_Ca C_C4 C_Na C_Cl C_Hex C_Oex);

phreeqcDatabase     "phreeqc.dat";
phreeqcInputFile    "annular_run4.pqi";
phreeqcThreads      4;
phreeqcInitialSolution  1;
phreeqcInitialKinetics  1;

// Only the wall-adjacent row reacts; the layers within chemistryDepth are
// speciated so the near-wall gradient the rate law reads is resolved.
kineticsWallOnly    true;
chemistryDepth      {CHEM_DEPTH:.6e};   // 3 * dy1, dy1 = {DY1*1e6:.2f} um (ADR-056)

// Frozen PhreeqcRM partition (ADR-078) so the run is reproducible at 4 threads.
phreeqcRebalanceFraction 0;

// Not set, and not consulted: with C_Hex and C_Oex in the species list the
// solver transports the excess H and O instead of resetting them (B-06).

// wall: the conserving interface (ADR-071) already puts the deposit-surface
// temperature in the wall cell, so `surface` would double count.  D2.1 Test 2
// predates ADR-071 and its `surface` recommendation is superseded here.
chemistryTemperature    wall;

// --- The declared deposit basis (B-02) ------------------------------------
// kappaScale is the SOLID-phase conductivity; the layer's effective value is
// the parallel law eps*kappaWater + (1-eps)*kappaScale, formed once by the
// solver and used by the thickness update, the macro-step, the pseudo-CFL
// criterion and the interface condition.  eps = 0 reproduces the dense basis
// bit for bit.  eps = {eps} gives lambda_eff = {keff:.6f} W/(m K) and a
// thickness multiplier of {mult:.4f}.
depositPorosity         {eps};
kappaScale              {ks};
kappaWater              {kw};

// --- Per-face induction gate (B-03, ADR-074), shipped provisional law ------
inductionGate           {"true" if gate else "false"};
inductionA              1.053188;
inductionB              5.729808e8;
inductionOmegaMin       1.0;

Sct                 0.7;    // laminar: nut = 0, so this never acts

C_Ca {{ D D [0 2 -1 0 0 0 0] 7.9e-10;  phreeqcName Ca; }}
C_C4 {{ D D [0 2 -1 0 0 0 0] 1.19e-9;  phreeqcName C;  }}
C_Na {{ D D [0 2 -1 0 0 0 0] 1.33e-9;  phreeqcName Na; }}
C_Cl {{ D D [0 2 -1 0 0 0 0] 2.03e-9;  phreeqcName Cl; }}
C_Hex {{ D D [0 2 -1 0 0 0 0] 2.3e-9;  phreeqcName H;  }}
C_Oex {{ D D [0 2 -1 0 0 0 0] 2.3e-9;  phreeqcName O;  }}
"""


def pqi(ar):
    return f"""# A-16: annular Run 4 water and the production rate law.
#
#   R_wall = A_r * exp(-Ea/(R*TK)) * (Omega - 1)^n   [mol/(m2 s)]
#
# PARM(1) = A_r [mol/(m2 s)]  PARM(2) = Ea [J/mol]
# PARM(3) = n [-]             PARM(4) = a_v = 1/dy1 [1/m]
#
# Run 4 water (Chapter 1 Table 1.2): TDS 1450 ppm, hardness 700 ppm as CaCO3,
# alkalinity 300 ppm as CaCO3.  Rebuilt in ANNULAR-CASE-SPEC Sec 5.1:
#   Ca   = 700/100.087            = {CA:.4f} mmol/kgw
#   C(4) = 300/50.043             = {C4:.4f} mmol/kgw (all HCO3 at pH ~8)
#   Na, Cl: the remaining 803.9 mg/L of TDS as NaCl, charge balanced by Cl
#   (the calcium was added as calcium chloride), giving an exact balance at
#   22.895 meq/kgw each side and an ionic strength of 0.0299 mol/kgw.
# The pH of Run 4 was not recorded and is left to the charge balance.
#
# A_r = {ar} mol/(m2 s).  ADR-073 records that the anchor value 1.366 was fitted
# on the superseded three-term solubility line and does not carry over to the
# four-term line now in the database, so every rate magnitude here is
# provisional.  The case's claims are about position and ordering.

RATES
Calcite
    -start
1  REM Production fouling rate law (ADR-016), unchanged
10 moles = 0
20 IF SI("Calcite") <= 0 THEN GOTO 200
30 omega = SR("Calcite")
40 IF omega <= 1.0 THEN GOTO 200
50 k_eff = PARM(1) * EXP(-PARM(2) / (8.314 * TK))
60 rate_wall = k_eff * (omega - 1)^PARM(3)
90 moles = -rate_wall * PARM(4) / 1000 * TIME
200 SAVE moles
    -end
END

SOLUTION 0    Run 4 inlet
    temp      18.0
    pH        8.0  charge
    units     mmol/kgw
    Ca        {CA:.4f}
    C(4)      {C4:.4f} as HCO3
    Na        {NA:.4f}
    Cl        {CL:.4f}
END

SOLUTION 1    Run 4 domain initial condition
    temp      18.0
    pH        8.0  charge
    units     mmol/kgw
    Ca        {CA:.4f}
    C(4)      {C4:.4f} as HCO3
    Na        {NA:.4f}
    Cl        {CL:.4f}
END

KINETICS 1
    Calcite
        -tol    1e-8
        -m0     0.01
        -m      0.01
        -parms  {ar}  {E_A}  {N_ORD}  {A_V:.1f}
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


def control_dict(end_time, dt, chem_interval, accel, write_interval, keff):
    a = ""
    if accel:
        a = f"""
foulingAcceleration
{{
    enabled         true;
    startTime       {accel['startTime']};
    maxDeltaT       {accel['maxDeltaT']};
    maxDeltaScale   5e-06;
    deltaRef        1e-06;
    equilibrationSteps {accel['equilibrationSteps']};
    equilibrationTime  {accel['equilibrationTime']};
    writeInterval   {accel['writeInterval']};
    reportInterval  1;
    kappaScale      {keff:.6f};
}}
"""
    return head("dictionary", "controlDict") + f"""
application     scaleFoam;

startFrom       latestTime;
startTime       0;
stopAt          endTime;
endTime         {end_time};
deltaT          {dt};

writeControl    adjustableRunTime;
writeInterval   {write_interval};
purgeWrite      0;
writeFormat     ascii;
writePrecision  8;
writeCompression off;
timeFormat      general;
timePrecision   8;
runTimeModifiable true;
adjustTimeStep  no;

chemistryInterval {chem_interval};
splittingMethod   SNIA;
{a}"""


FV_SCHEMES_FLUID = head("dictionary", "fvSchemes") + """
ddtSchemes      { default Euler; }
gradSchemes     { default Gauss linear; }

divSchemes
{
    default         none;
    div(phi,U)      Gauss linear;
    div(phi,h)      Gauss limitedLinear 1;
    div(phi,K)      Gauss linear;
    // TVD on every species: `Gauss linearUpwind` is not TVD at this cell
    // Peclet number and produces a zebra pattern.
    div(phiV,C_Ca)  Gauss limitedLinear 1;
    div(phiV,C_C4)  Gauss limitedLinear 1;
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

FV_SOLUTION_FLUID = head("dictionary", "fvSolution") + """
solvers
{
    rho             { solver PCG; preconditioner DIC; tolerance 1e-9; relTol 0; }
    rhoFinal        { $rho; }

    // The mesh is strongly anisotropic (2.5 mm axial against a 15.5 um
    // first radial cell, aspect ratio 161).  GAMG stalls on it; DIC-PCG
    // converges in a few tens of iterations.
    p_rgh
    {
        solver          PCG;
        preconditioner  DIC;
        tolerance       1e-8;
        relTol          0.01;
    }
    p_rghFinal      { $p_rgh; relTol 0; tolerance 1e-9; }

    "(h|U|C_Ca|C_C4|C_Na|C_Cl|C_Hex|C_Oex)"
    {
        solver          PBiCGStab;
        preconditioner  DILU;
        tolerance       1e-10;
        relTol          0;
    }
    "(h|U|C_Ca|C_C4|C_Na|C_Cl|C_Hex|C_Oex)Final" { $U; }
}

PIMPLE
{
    nCorrectors              2;
    nNonOrthogonalCorrectors 0;
    momentumPredictor        yes;
    frozenFlow               false;
    pRefCell                 0;
    pRefValue                342000;
}

relaxationFactors
{
    equations { "h.*" 1; "U.*" 1; }
}
"""

FV_SCHEMES_SOLID = head("dictionary", "fvSchemes") + """
ddtSchemes      { default Euler; }
gradSchemes     { default Gauss linear; }
divSchemes      { default none; }
laplacianSchemes     { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes        { default corrected; }
"""

FV_SOLUTION_SOLID = head("dictionary", "fvSolution") + """
solvers
{
    "h.*"
    {
        solver          PCG;
        preconditioner  DIC;
        tolerance       1e-9;
        relTol          0.001;
    }
}

PIMPLE { nNonOrthogonalCorrectors 1; }
"""

FV_SCHEMES_TOP = head("dictionary", "fvSchemes") + """
ddtSchemes {}
gradSchemes {}
divSchemes {}
laplacianSchemes {}
interpolationSchemes {}
snGradSchemes {}
"""

FV_SOLUTION_TOP = head("dictionary", "fvSolution") + """
PIMPLE { nOuterCorrectors 1; }
"""

REGION_PROPERTIES = head("dictionary", "regionProperties") + """
regions
(
    fluid       (fluid)
    solid       (solid)
);
"""


def g_file(on):
    v = "(0 -9.81 0)" if on else "(0 0 0)"
    return head("uniformDimensionedVectorField", "g") + f"""
dimensions      [0 1 -2 0 0 0 0];
value           {v};
"""


def build(name, material, gate, gravity, boussinesq, ar,
          end_time, dt, chem_interval, accel, write_interval,
          eps=0.0, inlet_fixed_flux=False):
    """Write one sub-case.

    eps               declared deposit porosity (0 = the dense-crystal basis
                      the A-16 sub-cases were run on).
    inlet_fixed_flux  `fixedFluxPressure` instead of `zeroGradient` on the
                      inlet p_rgh.  With gravity on the zero-gradient pair
                      loses the buoyancy term from the boundary flux and the
                      case runs at 70 to 87 per cent of its nominal mass flow
                      (FRONT-MIGRATION-DEMO-SPEC-C.md Sec 2.1).  Left False
                      for the A-16 sub-cases so they stay reproducible.
    """
    d = os.path.join(HERE, name)
    # Overwrite the dictionaries in place.  Never remove the directory: it
    # holds the time directories, the logs and the acceleration record of a
    # completed run, and Allrun calls this generator once per sub-case.
    m = MATERIALS[material]
    keff = kappa_eff(eps)
    prgh = (f"type fixedFluxPressure; value uniform {P_OUT};"
            if inlet_fixed_flux else "type zeroGradient;")
    w(f"{d}/system/blockMeshDict", block_mesh_dict())
    w(f"{d}/system/topoSetDict", topo_set_dict())
    w(f"{d}/system/controlDict",
      control_dict(end_time, dt, chem_interval, accel, write_interval, keff))
    w(f"{d}/system/fvSchemes", FV_SCHEMES_TOP)
    w(f"{d}/system/fvSolution", FV_SOLUTION_TOP)
    w(f"{d}/system/fluid/fvSchemes", FV_SCHEMES_FLUID)
    w(f"{d}/system/fluid/fvSolution", FV_SOLUTION_FLUID)
    w(f"{d}/system/fluid/changeDictionaryDict", change_dict_fluid(prgh, keff))
    w(f"{d}/system/solid/fvSchemes", FV_SCHEMES_SOLID)
    w(f"{d}/system/solid/fvSolution", FV_SOLUTION_SOLID)
    w(f"{d}/system/solid/changeDictionaryDict", change_dict_solid(keff))
    w(f"{d}/constant/regionProperties", REGION_PROPERTIES)
    w(f"{d}/constant/g", g_file(gravity))
    w(f"{d}/constant.orig/fluid/thermophysicalProperties", thermo_fluid(boussinesq))
    w(f"{d}/constant.orig/fluid/turbulenceProperties",
      head("dictionary", "turbulenceProperties") + "\nsimulationType laminar;\n")
    w(f"{d}/constant.orig/fluid/speciesProperties", species_properties(gate, ar, eps))
    w(f"{d}/constant.orig/solid/thermophysicalProperties", thermo_solid(m))
    w(f"{d}/constant.orig/solid/fvOptions", fv_options())
    w(f"{d}/annular_run4.pqi", pqi(ar))
    zero_dir(d, prgh)
    print(f"  {name:14s} kappa_s={m['kappa']:6.1f}  gate={gate}  g={'on' if gravity else 'off'}"
          f"  A_r={ar}  eps={eps}  k_eff={keff:.4f}"
          f"  inlet={'fixedFluxPressure' if inlet_fixed_flux else 'zeroGradient'}"
          f"  endTime={end_time}")


def main(only=None):
    print("A-16 annular Run 4: derived inputs")
    print(f"  gap        {GAP*1e3:.4f} mm     D_h {D_H*1e3:.4f} mm   r_o {R_O*1e3:.4f} mm")
    print(f"  A_c        {A_C:.6e} m2   u {U_BULK} m/s   Q {Q:.6e} m3/s")
    print(f"  q''        {Q_PP:.1f} W/m2  P_wedge {P_WEDGE:.4f} W")
    print(f"  dy1        {DY1*1e6:.2f} um   a_v {A_V:.1f} 1/m   chemistryDepth {CHEM_DEPTH:.3e} m")
    print(f"  T_in       {T_IN} K ({T_IN-273.15:.1f} C)")
    print(f"  water      Ca {CA} C4 {C4} Na {NA} Cl {CL} mmol/kgw")
    print("sub-cases:")

    def wanted(n):
        return only is None or n in only

    # Verification half: forced convection, constant density, inert chemistry.
    if wanted("clean_graetz"):
        build("clean_graetz", "steel", gate=False, gravity=False, boussinesq=False,
              ar=0.0, end_time=900.0, dt=0.5, chem_interval=20, accel=None,
              write_interval=300.0, eps=0.0, inlet_fixed_flux=False)

    # C-V2: the same verification half with `fixedFluxPressure` on the inlet
    # p_rgh.  Without buoyancy the fix must be a null change, which is what
    # makes it safe to apply to the production variants.
    if wanted("clean_graetz_ffp"):
        build("clean_graetz_ffp", "steel", gate=False, gravity=False,
              boussinesq=False, ar=0.0, end_time=900.0, dt=0.5,
              chem_interval=20, accel=None, write_interval=300.0,
              eps=0.0, inlet_fixed_flux=True)

    accel = dict(startTime=300, maxDeltaT=1800, equilibrationSteps=150,
                 equilibrationTime=15, writeInterval=3600)
    for name, mat, gate in (("al", "al", True),
                            ("steel", "steel", True),
                            ("incoloy", "incoloy", True),
                            ("steel_nogate", "steel", False)):
        if not wanted(name):
            continue
        build(name, mat, gate=gate, gravity=True, boussinesq=True, ar=A_R,
              end_time=21900.0, dt=0.1, chem_interval=4, accel=accel,
              write_interval=3600.0, eps=0.0, inlet_fixed_flux=False)

    # ---- front migration, part C -----------------------------------------
    # Both defects fixed, the declared porous basis, and the test section's full 18 h.
    # Written every 1800 s, which is the macro-step ceiling, so there is one
    # frame per macro-step of the profiles the row asks for.
    accel_c = dict(startTime=300, maxDeltaT=1800, equilibrationSteps=150,
                   equilibrationTime=15, writeInterval=1800)
    for name, mat in (("al_porous", "al"), ("steel_porous", "steel")):
        if not wanted(name):
            continue
        build(name, mat, gate=True, gravity=True, boussinesq=True, ar=A_R,
              end_time=PROD_C_END, dt=0.1, chem_interval=4, accel=accel_c,
              write_interval=1800.0, eps=EPS_C, inlet_fixed_flux=True)

    # The confirmatory free-flow test: the flow solved through the fouling
    # phase, the macro-step off, so the clock is real time.  Its end time is
    # set by Allrun from the wall-clock budget, not here.
    if wanted("al_freeflow"):
        build("al_freeflow", "al", gate=True, gravity=True, boussinesq=True,
              ar=A_R, end_time=FREEFLOW_END, dt=0.1, chem_interval=4,
              accel=None, write_interval=300.0, eps=EPS_C,
              inlet_fixed_flux=True)


if __name__ == "__main__":
    import sys
    main(sys.argv[1:] or None)
