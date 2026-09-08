#!/usr/bin/env python3
"""Generate the Fahiminia tube sub-cases (F-18).

    python3 generate.py                 # every sub-case
    python3 generate.py routeGypsum/base

Specification: the research repository in the research
repository.  Geometry, water, heat flux and the station positions are
Fahiminia, Watkinson and Epstein (2007), Can. J. Chem. Eng. 85(5) 679-691,
and are recomputed here so that the case is self-contained.

Sub-cases
    routeGypsum/base      the calcium sulphate system in PhreeqcRM, gypsum
                          precipitating by A_r exp(-Ea/RT) (Omega-1)^n
    routeGypsum/clean     the same with A_r = 0: the clean thermal-hydraulic
                          state, which is what the measured clean wall
                          temperatures are compared against
    routeThermal/base     depositionModel thermal, the same activation energy
                          and the same rate at the outlet station, onset below
                          every surface temperature reached
    routeThermal/onset78  the same with the onset inside the temperature range
"""

import argparse
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))

# ---------------------------------------------------------------- geometry --
# Fahiminia 2007 Sec. Apparatus: drawn T304 stainless tube, 1.83 m long, inside
# diameter 9.017 mm, wall thickness 0.254 mm; the middle 0.771 m is heated
# internally by alternating current at a constant and uniform heat flux.
D_I = 0.009017              # m, inside diameter
R_I = D_I/2.0               # 4.5085 mm, the wetted heated surface
T_W = 0.000254              # m, tube wall thickness
R_O = R_I + T_W             # 4.7625 mm
L = 0.771                   # m, heated length (the whole domain)
HALF_ANGLE = 2.5            # wedge half-angle, degrees
WEDGE_FRACTION = 2.0*HALF_ANGLE/360.0

# Thermocouple stations, Fahiminia Table 3, measured from the start of the
# heated section.  T1 at 48 mm, T10 at 716 mm.
STATIONS_MM = [48, 125, 203, 286, 361, 443, 521, 600, 668, 716]

# ---------------------------------------------------------------- operating --
# The four delay-time runs of Fahiminia Table 4.2.1.1 share a velocity and a
# tube and differ in concentration and in the flux, which the author adjusted
# run by run and did not tabulate.  Two are built here: run 706, the monotone
# 3400 ppm run, and run 708, the fastest one at 3600 ppm, which is the
# concentration-sensitivity test.  T1 and T10 are the clean inside wall
# temperatures of that run at x = 48 and 716 mm.
RUNS = {
    "706": dict(Cb_ppm=3400.0, Twc_T1=72.4, Twc_T10=82.2, tau_D_T10_h=0.72,
                tau_D_T1_h=4.71, end_time=17500.0),
    "708": dict(Cb_ppm=3600.0, Twc_T1=73.2, Twc_T10=81.7, tau_D_T10_h=0.36,
                tau_D_T1_h=1.28, end_time=5200.0),
}
RUN = "706"                 # the run generate.py is currently configured for

V_BULK = 1.2                # m/s, the velocity of runs 703, 706, 707, 708, 809
T_IN_C = 50.0               # Fahiminia: bulk inlet temperatures typically 50 C
T_IN = T_IN_C + 273.15
P_ABS = 653.0e3             # Pa, the loop was pressurised to 653 kPa

# Water, constant properties at 68 C, the mean film temperature of run 706
# ((T_b + T_w)/2 averaged over the ten stations).  Constant properties are an
# approximation; the Reynolds number they give is compared with the paper's own
# in the README.
RHO = 978.5                 # kg/m3
CP = 4189.0                 # J/(kg K)
MU = 4.145e-4               # Pa s
K_F = 0.6620                # W/(m K)
PR = MU*CP/K_F              # 2.623
NU = MU/RHO                 # 4.236e-7 m2/s
RE = V_BULK*D_I/NU          # 25 544

# Heat flux.  Fahiminia states the flux is constant and uniform and that it was
# adjusted run by run, and does not tabulate it.  It is recovered here from the
# measured axial slope of the clean inside wall temperature of run 706, which
# under a uniform flux equals the bulk slope:
#     dT/dx = (82.2 - 72.4) K / (0.716 - 0.048) m = 14.671 K/m
#     q'' = mdot cp (dT/dx) / (pi d)
DTDX = (RUNS[RUN]["Twc_T10"] - RUNS[RUN]["Twc_T1"])/(0.716 - 0.048)
A_C = math.pi*R_I**2                       # 6.3862e-5 m2
MDOT = RHO*V_BULK*A_C                      # 0.07497 kg/s
Q_PP = MDOT*CP*DTDX/(math.pi*D_I)          # 162.7 kW/m2
A_HEAT = math.pi*D_I*L                     # 0.021840 m2
P_TOTAL = Q_PP*A_HEAT                      # W over the full tube
P_WEDGE = P_TOTAL*WEDGE_FRACTION

# --------------------------------------------------------------------- mesh --
N_AX = 193                  # axial cells, 4 mm
N_R = 50                    # radial cells in the water, graded to the wall
N_RS = 4                    # radial cells in the tube wall
GRADE_R = 32.0              # coarsest/finest cell ratio across the radius

_q = GRADE_R**(1.0/(N_R - 1))
DY1 = R_I*(_q - 1.0)/(_q**N_R - 1.0)       # first cell at the wall, m
A_V = 1.0/DY1                               # 1/m, wall face area over cell volume
CHEM_DEPTH = 2.0*DY1                        # ADR-056 admissible range [dy1, 3 dy1]

# ---------------------------------------------------------------- chemistry --
# Fahiminia prepared his solutions from calcium nitrate tetrahydrate and sodium
# sulphate in deionised water, leaving 3875 to 4500 ppm of sodium nitrate as the
# background electrolyte.  Neither database carries nitrate, so the background
# is sodium chloride at the same molality (specification assumption A-4).
CB_PPM = RUNS[RUN]["Cb_ppm"]
M_CASO4 = 136.14                            # g/mol
CA = CB_PPM/M_CASO4                         # 24.975 mmol/kgw
S6 = CA
NA = 2.0*CA                                 # one NaNO3 per half CaSO4 formed
CL = NA

# The deposit.  Fahiminia measured the dried deposit density as 1520 kg/m3
# against 2320 kg/m3 for pure gypsum, a porosity of 34.5 %, and the deposit's
# effective thermal conductivity as 1.34 +- 0.15 W/(m K).  The solver's basis is
# the SOLID-phase conductivity combined with the pore water by the parallel law,
# so kappaScale is set to the solid value that returns the measured effective
# conductivity at the measured porosity.
V_M = 74.7e-6               # m3/mol, gypsum molar volume
M_GYPSUM = 0.17217          # kg/mol
POROSITY = 0.345
KAPPA_WATER = 0.66          # W/(m K)
KAPPA_EFF_MEAS = 1.34       # W/(m K), Fahiminia's measured deposit value
KAPPA_SOLID = (KAPPA_EFF_MEAS - POROSITY*KAPPA_WATER)/(1.0 - POROSITY)

# Kinetics.  E_a is taken from the calcium sulphate fouling literature and is
# not fitted here; A_r is the single calibration constant.
E_A = 112500.0              # J/mol, Najibi, Muller-Steinhagen and Jamialahmadi
                            # (1997), Chem. Eng. Sci. 52(8) 1265, Table 3
N_ORD = 2                   # Konak (1974): the number of ions in the reaction
A_R = 3.368e12              # mol/(m2 s), provisional; Allrun rescales it

# The thermal law is set to give the SAME areal rate as the gypsum path at the
# outlet station, so the two differ only by the axial variation of (Omega-1)^n.
THERMAL_EA = E_A
THERMAL_A = 1.0495e12       # mol/(m2 s), provisional; Allrun rescales it
T_ON_OFF = 340.0            # K, below every surface temperature reached
T_ON_IN = 351.15            # K, 78 C, inside the range

# Tube material: T304 stainless steel
SOLID = dict(kappa=16.2, rho=7900.0, cp=500.0, mw=55.845, name="T304 stainless")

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


SPECIES = [("C_Ca", CA, "Ca", 7.9e-10),
           ("C_S", S6, "S", 1.07e-9),
           ("C_Na", NA, "Na", 1.33e-9),
           ("C_Cl", CL, "Cl", 2.03e-9),
           ("C_Hex", 0.0, "H", 2.3e-9),
           ("C_Oex", 0.0, "O", 2.3e-9)]


def species_values():
    """Initial and inlet values, from seed.json when Allrun's seed pass has
    written it, otherwise the reconstructed composition with zero excess."""
    base = [(n, v) for n, v, _, _ in SPECIES]
    seed = os.path.join(HERE, "seed.json")
    if os.path.exists(seed):
        import json
        s = json.load(open(seed))
        return [(n, s.get(n, v)) for n, v in base]
    return base


# ------------------------------------------------------------- blockMeshDict
def block_mesh_dict():
    c = math.cos(math.radians(HALF_ANGLE))
    s = math.sin(math.radians(HALF_ANGLE))
    xi, zi = R_I*c, R_I*s
    xo, zo = R_O*c, R_O*s
    v = []
    #  0,1  axis, back and front are the same point (the wedge collapses)
    v += [(0.0, 0.0, 0.0), (0.0, L, 0.0)]
    #  2..5 inner wall, back then front
    v += [(xi, 0.0, -zi), (xi, L, -zi), (xi, 0.0, zi), (xi, L, zi)]
    #  6..9 outer wall, back then front
    v += [(xo, 0.0, -zo), (xo, L, -zo), (xo, 0.0, zo), (xo, L, zo)]
    vtx = "\n".join(f"    ({p[0]:.9f} {p[1]:.9f} {p[2]:.9f})   // {i}"
                    for i, p in enumerate(v))
    return head("dictionary", "blockMeshDict") + f"""
// F-18: Fahiminia's tube, axisymmetric wedge (half-angle {HALF_ANGLE} deg).
//   Water (fluid):  r = 0 .. {R_I:.6f} m   (d_i = {D_I*1e3:.3f} mm)
//   Tube  (solid):  r = {R_I:.6f} .. {R_O:.6f} m   ({T_W*1e3:.3f} mm wall)
//   Axial: y = 0 (inlet, bottom) .. {L} m (outlet, top).  Flow is UPWARD, as
//   in the experiment, where T1 is the bottom thermocouple and T10 the top.
//   The wedge collapses onto the axis, so the fluid block is a prism with its
//   two axis vertices repeated.
//   Block direction 1 = axial, direction 2 = radial, direction 3 = wedge, so a
//   cell is indexed i_axial + N_AX*i_radial and post.py relies on that.
//   Radial grading {GRADE_R:.0f} (coarsest to finest, counted from the axis outward,
//   so the FINEST cell is at the wall) puts the wall cell at {DY1*1e6:.3f} um.

scale   1;

vertices
(
{vtx}
);

blocks
(
    // water: axial x radial, graded so the finest cell is at the wall
    hex (0 1 5 4 0 1 3 2) ({N_AX} {N_R} 1) simpleGrading (1 {1.0/GRADE_R:.9f} 1)

    // tube wall: axial x radial, uniform
    hex (4 5 9 8 2 3 7 6) ({N_AX} {N_RS} 1) simpleGrading (1 1 1)
);

edges
(
);

boundary
(
    inlet
    {{
        type patch;
        faces ( (0 2 4 0) );
    }}
    outlet
    {{
        type patch;
        faces ( (1 5 3 1) );
    }}
    outerTube
    {{
        type wall;
        faces ( (6 7 9 8) );
    }}
    solidInlet
    {{
        type wall;
        faces ( (2 6 8 4) );
    }}
    solidOutlet
    {{
        type wall;
        faces ( (3 5 9 7) );
    }}
    front
    {{
        type wedge;
        faces ( (0 4 5 1) (4 8 9 5) );
    }}
    back
    {{
        type wedge;
        faces ( (0 2 3 1) (2 6 7 3) );
    }}
);

mergePatchPairs
(
);
"""


def topo_set_dict():
    # The interface sits at x = R_I*cos(halfAngle) = {xsplit}.  The outermost
    # water cell centre is half a first cell inside it and the innermost solid
    # cell centre a quarter of the wall outside it, so a plane a third of the
    # way into the wall separates them with a wide margin.
    xsplit = R_I*math.cos(math.radians(HALF_ANGLE)) + T_W/(4.0*N_RS)
    return head("dictionary", "topoSetDict") + f"""
actions
(
    {{
        name    fluid;
        type    cellSet;
        action  new;
        source  boxToCell;
        box     (-0.01 -0.01 -0.01) ({xsplit:.9f} 1 0.01);
    }}
    {{
        name    fluid;
        type    cellZoneSet;
        action  new;
        source  setToCellZone;
        set     fluid;
    }}
    {{
        name    solid;
        type    cellSet;
        action  new;
        source  boxToCell;
        box     ({xsplit:.9f} -0.01 -0.01) (1 1 0.01);
    }}
    {{
        name    solid;
        type    cellZoneSet;
        action  new;
        source  setToCellZone;
        set     solid;
    }}
);
"""


# ----------------------------------------------------------------- 0.orig --
K_IN = 1.5*(0.05*V_BULK)**2                      # 5 % turbulence intensity
OMEGA_IN = math.sqrt(K_IN)/(0.09**0.25*0.07*D_I)


def zero_dir(d):
    w(f"{d}/0.orig/U", head("volVectorField", "U") + f"""
dimensions      [0 1 -1 0 0 0 0];
internalField   uniform (0 {V_BULK} 0);
boundaryField
{{
    inlet       {{ type fixedValue; value uniform (0 {V_BULK} 0); }}
    outlet      {{ type zeroGradient; }}
    "(outerTube|solidInlet|solidOutlet)" {{ type noSlip; }}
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
    "(outerTube|solidInlet|solidOutlet)" {{ type zeroGradient; }}
    "(fluid_to_solid|solid_to_fluid)" {{ type zeroGradient; }}
    "(front|back)" {{ type wedge; }}
}}
""")
    w(f"{d}/0.orig/p_rgh", head("volScalarField", "p_rgh") + f"""
dimensions      [1 -1 -2 0 0 0 0];
internalField   uniform {P_ABS};
boundaryField
{{
    inlet       {{ type fixedFluxPressure; value uniform {P_ABS}; }}
    outlet      {{ type fixedValue; value uniform {P_ABS}; }}
    "(outerTube|solidInlet|solidOutlet)" {{ type fixedFluxPressure; value uniform {P_ABS}; }}
    "(fluid_to_solid|solid_to_fluid)" {{ type fixedFluxPressure; value uniform {P_ABS}; }}
    "(front|back)" {{ type wedge; }}
}}
""")
    w(f"{d}/0.orig/p", head("volScalarField", "p") + f"""
dimensions      [1 -1 -2 0 0 0 0];
internalField   uniform {P_ABS};
boundaryField
{{
    ".*"        {{ type calculated; value uniform {P_ABS}; }}
    "(front|back)" {{ type wedge; }}
}}
""")
    w(f"{d}/0.orig/k", head("volScalarField", "k") + f"""
dimensions      [0 2 -2 0 0 0 0];
internalField   uniform {K_IN:.6e};
boundaryField
{{
    inlet       {{ type fixedValue; value uniform {K_IN:.6e}; }}
    outlet      {{ type zeroGradient; }}
    "(outerTube|solidInlet|solidOutlet)" {{ type kLowReWallFunction; value uniform 1e-12; }}
    "(fluid_to_solid|solid_to_fluid)" {{ type kLowReWallFunction; value uniform 1e-12; }}
    "(front|back)" {{ type wedge; }}
}}
""")
    w(f"{d}/0.orig/omega", head("volScalarField", "omega") + f"""
dimensions      [0 0 -1 0 0 0 0];
internalField   uniform {OMEGA_IN:.6e};
boundaryField
{{
    inlet       {{ type fixedValue; value uniform {OMEGA_IN:.6e}; }}
    outlet      {{ type zeroGradient; }}
    "(outerTube|solidInlet|solidOutlet)" {{ type omegaWallFunction; value uniform {OMEGA_IN:.6e}; }}
    "(fluid_to_solid|solid_to_fluid)" {{ type omegaWallFunction; value uniform {OMEGA_IN:.6e}; }}
    "(front|back)" {{ type wedge; }}
}}
""")
    w(f"{d}/0.orig/nut", head("volScalarField", "nut") + f"""
dimensions      [0 2 -1 0 0 0 0];
internalField   uniform 0;
boundaryField
{{
    inlet       {{ type calculated; value uniform 0; }}
    outlet      {{ type calculated; value uniform 0; }}
    "(outerTube|solidInlet|solidOutlet)" {{ type nutLowReWallFunction; value uniform 0; }}
    "(fluid_to_solid|solid_to_fluid)" {{ type nutLowReWallFunction; value uniform 0; }}
    "(front|back)" {{ type wedge; }}
}}
""")
    w(f"{d}/0.orig/alphat", head("volScalarField", "alphat") + f"""
dimensions      [1 -1 -1 0 0 0 0];
internalField   uniform 0;
boundaryField
{{
    inlet       {{ type calculated; value uniform 0; }}
    outlet      {{ type calculated; value uniform 0; }}
    "(outerTube|solidInlet|solidOutlet)" {{ type compressible::alphatWallFunction; Prt 0.85; value uniform 0; }}
    "(fluid_to_solid|solid_to_fluid)" {{ type compressible::alphatWallFunction; Prt 0.85; value uniform 0; }}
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
    "(outerTube|solidInlet|solidOutlet)" {{ type zeroGradient; }}
    "(fluid_to_solid|solid_to_fluid)" {{ type zeroGradient; }}
    "(front|back)" {{ type wedge; }}
}}
""")


# ------------------------------------------------------- changeDictionary --
def change_dict_fluid():
    sp = ""
    for name, val in species_values():
        sp += f"""
{name}
{{
    boundaryField
    {{
        inlet       {{ type fixedValue; value uniform {val}; }}
        outlet      {{ type zeroGradient; }}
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
        inlet       {{ type fixedValue; value uniform (0 {V_BULK} 0); }}
        outlet      {{ type zeroGradient; }}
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
        "fluid_to_solid"
        {{
            type            scaleResistanceCoupledMixed;
            Tnbr            T;
            kappaScale      {KAPPA_SOLID:.6f};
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
        inlet       {{ type fixedFluxPressure; value uniform {P_ABS}; }}
        outlet      {{ type fixedValue; value uniform {P_ABS}; }}
        "fluid_to_solid" {{ type fixedFluxPressure; value uniform {P_ABS}; }}
        "(front|back)" {{ type wedge; }}
    }}
}}

p
{{
    boundaryField
    {{
        ".*"        {{ type calculated; value uniform {P_ABS}; }}
        "(front|back)" {{ type wedge; }}
    }}
}}

k
{{
    boundaryField
    {{
        inlet       {{ type fixedValue; value uniform {K_IN:.6e}; }}
        outlet      {{ type zeroGradient; }}
        "fluid_to_solid" {{ type kLowReWallFunction; value uniform 1e-12; }}
        "(front|back)" {{ type wedge; }}
    }}
}}

omega
{{
    boundaryField
    {{
        inlet       {{ type fixedValue; value uniform {OMEGA_IN:.6e}; }}
        outlet      {{ type zeroGradient; }}
        "fluid_to_solid" {{ type omegaWallFunction; value uniform {OMEGA_IN:.6e}; }}
        "(front|back)" {{ type wedge; }}
    }}
}}

nut
{{
    boundaryField
    {{
        inlet       {{ type calculated; value uniform 0; }}
        outlet      {{ type calculated; value uniform 0; }}
        "fluid_to_solid" {{ type nutLowReWallFunction; value uniform 0; }}
        "(front|back)" {{ type wedge; }}
    }}
}}

alphat
{{
    boundaryField
    {{
        inlet       {{ type calculated; value uniform 0; }}
        outlet      {{ type calculated; value uniform 0; }}
        "fluid_to_solid" {{ type compressible::alphatWallFunction; Prt 0.85; value uniform 0; }}
        "(front|back)" {{ type wedge; }}
    }}
}}
{sp}"""


def change_dict_solid():
    return head("dictionary", "changeDictionaryDict") + f"""
// The tube is its own resistance element: the alternating current runs through
// the tube wall, so the volumetric generation is uniform and fixed and arrives
// through constant/solid/fvOptions.  Every other solid face is adiabatic; the
// experiment insulated the test section with ceramic fibre tape.

T
{{
    boundaryField
    {{
        outerTube   {{ type zeroGradient; }}
        solidInlet  {{ type zeroGradient; }}
        solidOutlet {{ type zeroGradient; }}
        "solid_to_fluid"
        {{
            type            scaleResistanceCoupledMixed;
            Tnbr            T;
            kappaScale      {KAPPA_SOLID:.6f};
            kappaMethod     solidThermo;
            value           uniform {T_IN};
        }}
        "(front|back)" {{ type wedge; }}
    }}
}}
"""


# ------------------------------------------------------------- constant/ --
def thermo_fluid():
    return head("dictionary", "thermophysicalProperties") + f"""
// Water, constant properties at 68 C, the mean film temperature of run 706.
// Pr = mu Cp / k = {PR:.4f}; nu = {NU:.4e} m2/s; Re = V d / nu = {RE:.0f},
// against the {25100} the paper reports for the same run at its own
// film-average temperature.

thermoType
{{
    type            heRhoThermo;
    mixture         pureMixture;
    transport       const;
    thermo          hConst;
    equationOfState rhoConst;
    specie          specie;
    energy          sensibleEnthalpy;
}}

mixture
{{
    specie          {{ molWeight 18.015; }}
    thermodynamics  {{ Cp {CP}; Hf 0; }}
    transport       {{ mu {MU}; Pr {PR:.6f}; }}
    equationOfState {{ rho {RHO}; }}
}}
"""


def thermo_solid():
    m = SOLID
    return head("dictionary", "thermophysicalProperties") + f"""
// {m['name']}, the tube material (ASTM A269-80A T304).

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
    v_solid = math.pi*(R_O**2 - R_I**2)*L
    return head("dictionary", "fvOptions") + f"""
// The tube wall carries the alternating current, so the ohmic generation per
// unit length is fixed by the wall's own resistance and is uniform.  That is a
// genuinely fixed, uniform volumetric source: nothing outside the wall can
// redistribute it.  `volumeMode absolute` divides the entry by the selected
// cell volume, and the wedge meshes {2*HALF_ANGLE:.0f}/360 of the tube, so the entry is the
// wedge's share of the total:
//     P_total = q'' * pi d L = {Q_PP:.0f} * {A_HEAT:.6f} = {P_TOTAL:.2f} W
//     P_wedge = P_total * {2*HALF_ANGLE:.0f}/360 = {P_WEDGE:.4f} W
// Full-tube volumetric rate: S = {P_TOTAL:.2f} / {v_solid:.6e} = {P_TOTAL/v_solid:.4e} W/m3.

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


def species_properties(thermal, ar, thermal_a, t_on, database, pqi_name):
    sp = "\n".join(
        f"{n} {{ D D [0 2 -1 0 0 0 0] {d}; phreeqcName {p}; }}"
        for n, _, p, d in SPECIES)
    if thermal:
        model = f"""
// The composition-independent law of Track B, given the same activation energy
// as the gypsum path and the prefactor that makes the two rates equal at the
// outlet station.  PhreeqcRM is not stepped, so the two paths then differ only
// by the axial variation of (Omega - 1)^n.
depositionModel     thermal;
thermalA            {thermal_a:.6e};   // mol/(m2 s)
thermalEa           {THERMAL_EA};      // J/mol
thermalOnsetT       {t_on};            // K
thermalSurfaceT     wallCell;          // the node chemistryTemperature wall uses
"""
    else:
        model = """
depositionModel     chemistry;
chemistryTemperature    wall;
"""
    kin = "" if thermal else "phreeqcInitialKinetics  1;\n"
    return head("dictionary", "speciesProperties") + f"""
// F-18: the calcium sulphate system.  Ca, S(6), Na and Cl are transported, and
// the excess hydrogen and oxygen with them, so PhreeqcRM computes the pH and
// the water inventory of every cell instead of having them imposed.  Gypsum
// takes two waters per mole out of solution, which the excess species carry.
species             (C_Ca C_S C_Na C_Cl C_Hex C_Oex);

phreeqcDatabase     "{database}";
phreeqcInputFile    "{pqi_name}";
phreeqcThreads      4;
phreeqcInitialSolution  1;
{kin}phreeqcRebalanceFraction 0;

// The mineral the selected-output headings carry.
phreeqcMineral      Gypsum;

kineticsWallOnly    true;
chemistryDepth      {CHEM_DEPTH:.6e};   // 2 * dy1, dy1 = {DY1*1e6:.3f} um (ADR-056)
{model}
// The deposit basis.  Fahiminia measured the dried deposit density as
// 1520 kg/m3 against 2320 kg/m3 for pure gypsum, a porosity of 34.5 %, and the
// deposit's effective conductivity as 1.34 +- 0.15 W/(m K).  kappaScale is the
// SOLID-phase value that returns that effective conductivity under the
// parallel law at that porosity.
depositPorosity     {POROSITY};
kappaScale          {KAPPA_SOLID:.6f};
kappaWater          {KAPPA_WATER};
molarVolume         {V_M:.6e};    // m3/mol, gypsum
molarMass           {M_GYPSUM};   // kg/mol, CaSO4:2H2O

temperatureDependentD   true;
Sct                 0.7;

{sp}
"""


def pqi_gypsum(ar):
    return f"""# F-18: Fahiminia's water and the gypsum surface rate law.
#
#   R_wall = A_r * exp(-Ea/(R*TK)) * (Omega - 1)^n   [mol/(m2 s)]
#
# PARM(1) = A_r [mol/(m2 s)]  PARM(2) = Ea [J/mol]
# PARM(3) = n [-]             PARM(4) = a_v = 1/dy1 [1/m]
#
# Ea = {E_A} J/mol: Najibi, Muller-Steinhagen and Jamialahmadi (1997),
#   Chem. Eng. Sci. 52(8) 1265-1284, Table 3, fitted by nonlinear regression to
#   calcium sulphate fouling in a vertical annulus, 0.6 to 1.8 m/s, bulk 80 to
#   90 C, surface 105 to 123 C, 1.6 to 3.0 g/L.  Not fitted here.
# n = 2: Konak (1974), Chem. Eng. Sci. 29(7) 1537, the number of ion types
#   taking part in the reaction.  A stated assumption, not fitted.
# A_r = {ar} mol/(m2 s): the ONE calibration constant, set so that the deposit at
#   the outlet station T10 crosses Fahiminia's own delay-time criterion at his
#   own measured delay time there.  The nine other stations are predictions.
#
# Water, run 706: 3400 ppm CaSO4 = {CA:.4f} mmol/kgw, prepared from calcium
# nitrate and sodium sulphate, leaving sodium nitrate as the background
# electrolyte.  Neither database carries nitrate, so the background is modelled
# as sodium chloride at the same molality (specification assumption A-4).
# The loop was pressurised to 653 kPa to keep the wall out of boiling.

RATES
Gypsum
    -start
1  REM Gypsum surface rate for heated surfaces, the calcite law's form
10 moles = 0
20 IF SI("Gypsum") <= 0 THEN GOTO 200
30 omega = SR("Gypsum")
40 IF omega <= 1.0 THEN GOTO 200
50 k_eff = PARM(1) * EXP(-PARM(2) / (8.314 * TK))
60 rate_wall = k_eff * (omega - 1)^PARM(3)
70 REM Convert surface rate [mol/(m2 s)] to moles per litre per TIME
80 REM moles = -rate_wall [mol/(m2 s)] * a_v [1/m] / 1000 [m3/L] * TIME [s]
90 moles = -rate_wall * PARM(4) / 1000 * TIME
200 SAVE moles
    -end
END

SOLUTION 0    Fahiminia run 706 inlet
    temp      {T_IN_C}
    pressure  6.45
    pH        7.0  charge
    units     mmol/kgw
    Ca        {CA:.4f}
    S(6)      {S6:.4f}
    Na        {NA:.4f}
    Cl        {CL:.4f}
END

SOLUTION 1    Fahiminia run 706 domain initial condition
    temp      {T_IN_C}
    pressure  6.45
    pH        7.0  charge
    units     mmol/kgw
    Ca        {CA:.4f}
    S(6)      {S6:.4f}
    Na        {NA:.4f}
    Cl        {CL:.4f}
END

KINETICS 1
    Gypsum
        -tol    1e-8
        -m0     0.01
        -m      0.01
        -parms  {ar}  {E_A}  {N_ORD}  {A_V:.1f}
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
"""


def pqi_thermal():
    return f"""# F-18: Fahiminia's water with no KINETICS block.
#
# depositionModel thermal computes the deposition rate itself and never steps
# PhreeqcRM, and the start-up guards refuse a KINETICS block in that case
# because it would declare a rate the engine is never asked for.  The solutions
# and the selected output are kept so that the speciation the case starts from,
# and the saturation the run reports, are the same ones the gypsum path uses.

SOLUTION 0    Fahiminia run 706 inlet
    temp      {T_IN_C}
    pressure  6.45
    pH        7.0  charge
    units     mmol/kgw
    Ca        {CA:.4f}
    S(6)      {S6:.4f}
    Na        {NA:.4f}
    Cl        {CL:.4f}
END

SOLUTION 1    Fahiminia run 706 domain initial condition
    temp      {T_IN_C}
    pressure  6.45
    pH        7.0  charge
    units     mmol/kgw
    Ca        {CA:.4f}
    S(6)      {S6:.4f}
    Na        {NA:.4f}
    Cl        {CL:.4f}
END

SELECTED_OUTPUT 1
    -reset              false
    -si                 Gypsum
    -totals             Ca  S(6)
END

USER_PUNCH 1
    -headings   Omega  pH_out
    10  PUNCH 10^(SI("Gypsum"))
    20  PUNCH -LA("H+")
END
"""


def control_dict(end_time, dt, chem_interval, accel, write_interval):
    a = ""
    if accel:
        a = f"""
foulingAcceleration
{{
    enabled         true;
    startTime       {accel['startTime']};
    maxDeltaT       {accel['maxDeltaT']};
    maxDeltaScale   {accel['maxDeltaScale']};
    deltaRef        1e-07;
    equilibrationSteps {accel['equilibrationSteps']};
    equilibrationTime  {accel['equilibrationTime']};
    writeInterval   {accel['writeInterval']};
    reportInterval  1;
    kappaScale      {KAPPA_SOLID:.6f};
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
splittingMethod   Strang;
{a}"""


FV_SCHEMES_FLUID = head("dictionary", "fvSchemes") + """
ddtSchemes      { default Euler; }
gradSchemes     { default Gauss linear; }

divSchemes
{
    default         none;
    div(phi,U)      Gauss linearUpwind grad(U);
    div(phi,h)      Gauss limitedLinear 1;
    div(phi,K)      Gauss linear;
    div(phi,k)      Gauss limitedLinear 1;
    div(phi,omega)  Gauss limitedLinear 1;
    // TVD on every species: `Gauss linearUpwind` is not TVD at this cell
    // Peclet number and produces a zebra pattern.
    div(phiV,C_Ca)  Gauss limitedLinear 1;
    div(phiV,C_S)  Gauss limitedLinear 1;
    div(phiV,C_Na)  Gauss limitedLinear 1;
    div(phiV,C_Cl)  Gauss limitedLinear 1;
    div(phiV,C_Hex) Gauss limitedLinear 1;
    div(phiV,C_Oex) Gauss limitedLinear 1;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}

laplacianSchemes     { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes        { default corrected; }
wallDist             { method meshWave; }
"""

FV_SOLUTION_FLUID = head("dictionary", "fvSolution") + f"""
solvers
{{
    rho             {{ solver PCG; preconditioner DIC; tolerance 1e-9; relTol 0; }}
    rhoFinal        {{ $rho; }}

    // The mesh is strongly anisotropic (2 mm axial against a 4 um first radial
    // cell).  GAMG stalls on it; DIC-PCG converges.
    p_rgh
    {{
        solver          PCG;
        preconditioner  DIC;
        tolerance       1e-8;
        relTol          0.01;
    }}
    p_rghFinal      {{ $p_rgh; relTol 0; tolerance 1e-9; }}

    "(h|U|k|omega|C_Ca|C_S|C_Na|C_Cl|C_Hex|C_Oex)"
    {{
        solver          PBiCGStab;
        preconditioner  DILU;
        tolerance       1e-10;
        relTol          0;
    }}
    "(h|U|k|omega|C_Ca|C_S|C_Na|C_Cl|C_Hex|C_Oex)Final" {{ $U; }}
}}

PIMPLE
{{
    nCorrectors              2;
    nNonOrthogonalCorrectors 0;
    momentumPredictor        yes;
    frozenFlow               false;
    pRefCell                 0;
    pRefValue                {P_ABS};
}}

relaxationFactors
{{
    equations {{ "h.*" 1; "U.*" 1; "k.*" 1; "omega.*" 1; }}
}}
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

G_FILE = head("uniformDimensionedVectorField", "g") + """
// Gravity off.  At this Reynolds number the buoyancy parameter
// Gr/Re^2 = 6.6e-4, so free convection cannot act on the axial temperature
// field, and switching it off removes the frozen-flow stratification question
// with it.
dimensions      [0 1 -2 0 0 0 0];
value           (0 0 0);
"""

TURBULENCE = head("dictionary", "turbulenceProperties") + """
// k-omega SST, resolved to the wall.  The first cell centre sits at
// y+ of about 0.3 at this Reynolds number, so the low-Reynolds wall treatment
// applies and nut at the wall is zero.
simulationType  RAS;

RAS
{
    RASModel        kOmegaSST;
    turbulence      on;
    printCoeffs     on;
}
"""


def build(name, thermal, ar, thermal_a, t_on, database, end_time, dt,
          chem_interval, accel, write_interval):
    d = os.path.join(HERE, name)
    pqi_name = "fahiminia_thermal.pqi" if thermal else "fahiminia_gypsum.pqi"
    w(f"{d}/system/blockMeshDict", block_mesh_dict())
    w(f"{d}/system/topoSetDict", topo_set_dict())
    w(f"{d}/system/controlDict",
      control_dict(end_time, dt, chem_interval, accel, write_interval))
    w(f"{d}/system/fvSchemes", FV_SCHEMES_TOP)
    w(f"{d}/system/fvSolution", FV_SOLUTION_TOP)
    w(f"{d}/system/fluid/fvSchemes", FV_SCHEMES_FLUID)
    w(f"{d}/system/fluid/fvSolution", FV_SOLUTION_FLUID)
    w(f"{d}/system/fluid/changeDictionaryDict", change_dict_fluid())
    w(f"{d}/system/solid/fvSchemes", FV_SCHEMES_SOLID)
    w(f"{d}/system/solid/fvSolution", FV_SOLUTION_SOLID)
    w(f"{d}/system/solid/changeDictionaryDict", change_dict_solid())
    w(f"{d}/constant/regionProperties", REGION_PROPERTIES)
    w(f"{d}/constant/g", G_FILE)
    w(f"{d}/constant.orig/fluid/thermophysicalProperties", thermo_fluid())
    w(f"{d}/constant.orig/fluid/turbulenceProperties", TURBULENCE)
    w(f"{d}/constant.orig/fluid/speciesProperties",
      species_properties(thermal, ar, thermal_a, t_on, database, pqi_name))
    w(f"{d}/constant.orig/solid/thermophysicalProperties", thermo_solid())
    w(f"{d}/constant.orig/solid/fvOptions", fv_options())
    w(f"{d}/{pqi_name}", pqi_thermal() if thermal else pqi_gypsum(ar))
    zero_dir(d)
    print(f"  {name:22s} run={RUN} Cb={CB_PPM:.0f} ppm "
          f"q''={Q_PP/1e3:.1f} kW/m2 thermal={str(thermal):5s} "
          f"A_r={ar:.4e} A_th={thermal_a:.4e} T_on={t_on} end={end_time}")


ACCEL = dict(startTime=10.0, maxDeltaT=600.0, maxDeltaScale=1.0e-6,
             equilibrationSteps=40, equilibrationTime=2.0,
             writeInterval=600.0)


def set_run(run):
    """Switch the module's derived quantities to another of Fahiminia's runs."""
    global RUN, DTDX, Q_PP, P_TOTAL, P_WEDGE, CB_PPM, CA, S6, NA, CL
    RUN = run
    r = RUNS[run]
    DTDX = (r["Twc_T10"] - r["Twc_T1"])/(0.716 - 0.048)
    Q_PP = MDOT*CP*DTDX/(math.pi*D_I)
    P_TOTAL = Q_PP*A_HEAT
    P_WEDGE = P_TOTAL*WEDGE_FRACTION
    CB_PPM = r["Cb_ppm"]
    CA = CB_PPM/M_CASO4
    S6 = CA
    NA = 2.0*CA
    CL = NA
    SPECIES[0] = ("C_Ca", CA, "Ca", 7.9e-10)
    SPECIES[1] = ("C_S", S6, "S", 1.07e-9)
    SPECIES[2] = ("C_Na", NA, "Na", 1.33e-9)
    SPECIES[3] = ("C_Cl", CL, "Cl", 2.03e-9)


def main(only=None):
    print("F-18 Fahiminia tube: derived inputs")
    print(f"  d_i {D_I*1e3:.3f} mm   wall {T_W*1e3:.3f} mm   L {L} m")
    print(f"  V {V_BULK} m/s   Re {RE:.0f} (paper 25100)   Pr {PR:.3f}")
    print(f"  dT/dx {DTDX:.4f} K/m   q'' {Q_PP/1e3:.2f} kW/m2   "
          f"P_total {P_TOTAL:.1f} W   P_wedge {P_WEDGE:.4f} W")
    print(f"  bulk rise over the heated length {DTDX*L:.2f} K "
          f"({T_IN_C:.0f} to {T_IN_C+DTDX*L:.1f} C)")
    print(f"  dy1 {DY1*1e6:.3f} um   a_v {A_V:.1f} 1/m   "
          f"chemistryDepth {CHEM_DEPTH:.3e} m")
    print(f"  water Ca {CA:.4f}  S(6) {S6:.4f}  Na {NA:.4f}  "
          f"Cl {CL:.4f} mmol/kgw")
    print(f"  deposit: eps {POROSITY}, kappa_solid {KAPPA_SOLID:.4f}, "
          f"kappa_eff {KAPPA_EFF_MEAS} W/(m K), V_m {V_M*1e6:.1f} cm3/mol")
    print("sub-cases:")

    def wanted(n):
        return not only or n in only

    db = "pitzer.dat"
    set_run("706")
    if wanted("routeGypsum/clean"):
        build("routeGypsum/clean", False, 0.0, 0.0, 0.0, db,
              end_time=20.0, dt=0.001, chem_interval=200, accel=None,
              write_interval=5.0)
    if wanted("routeGypsum/base"):
        build("routeGypsum/base", False, A_R, 0.0, 0.0, db,
              end_time=RUNS["706"]["end_time"], dt=0.001, chem_interval=1,
              accel=ACCEL, write_interval=600.0)
    if wanted("routeThermal/base"):
        build("routeThermal/base", True, 0.0, THERMAL_A, T_ON_OFF, db,
              end_time=RUNS["706"]["end_time"], dt=0.001, chem_interval=1,
              accel=ACCEL, write_interval=600.0)
    if wanted("routeThermal/onset78"):
        build("routeThermal/onset78", True, 0.0, THERMAL_A, T_ON_IN, db,
              end_time=RUNS["706"]["end_time"], dt=0.001, chem_interval=1,
              accel=ACCEL, write_interval=600.0)
    set_run("708")
    if wanted("routeGypsum/run708"):
        build("routeGypsum/run708", False, A_R, 0.0, 0.0, db,
              end_time=RUNS["708"]["end_time"], dt=0.001, chem_interval=1,
              accel=ACCEL, write_interval=300.0)
    set_run("706")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("only", nargs="*")
    a = ap.parse_args()
    main(a.only)
