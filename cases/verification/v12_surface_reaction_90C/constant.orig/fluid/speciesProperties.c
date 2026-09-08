/*--------------------------------*- C++ -*----------------------------------*/
FoamFile
{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      speciesProperties;
}
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
// Configuration c (B-06): transported excess H and O in place of the
// ADR-018 reset.  See the research repository
// C_Hex/C_Oex map to PhreeqcRM's own "H"/"O" components; the solver detects
// this (createPhreeqcRM.H) and skips the reset entirely for this region.

species             (C_Ca C_C4 C_Na C_Cl C_Hex C_Oex);

phreeqcDatabase     "phreeqc.dat";
phreeqcInputFile    "v12_surface_reaction_90C.pqi";
phreeqcThreads      1;  // reduced from V-12's own 4: shared workstation under
                        // heavy concurrent load during this run (B-06)
phreeqcInitialSolution  1;
phreeqcInitialKinetics  1;

// One cell row.  chemistryDepth is 0.9*dy, which sits between the first cell
// centre at 0.5*dy and the second at 1.5*dy on every mesh in the family, so
// the reactive zone is exactly the row the surface flux is meant to represent
// and a_v = 1/dy makes the volumetric sink equal that flux.
chemistryDepth      CDEPTH_VALUE;

// kineticsWallOnly still selects the KINETICS zone (the wall row); it no
// longer controls SetComponentH2O or the reset once C_Hex/C_Oex are present
// (architecture review F-11; createPhreeqcRM.H derives transportedExcessHO
// from this species list instead).
kineticsWallOnly    KINWALL_VALUE;

// Isothermal at 363.15 K (90 degC), matching configurations a/b of this case.
temperatureDependentD   true;

Sct                 0.7;    // laminar: nut = 0, so this never acts

C_Ca  { D D [0 2 -1 0 0 0 0] 7.9e-10;  phreeqcName Ca; }
C_C4  { D D [0 2 -1 0 0 0 0] 1.19e-9;  phreeqcName C;  }
C_Na  { D D [0 2 -1 0 0 0 0] 1.33e-9;  phreeqcName Na; }
C_Cl  { D D [0 2 -1 0 0 0 0] 2.03e-9;  phreeqcName Cl; }

// Excess H and O: no measured diffusivity exists for this bookkeeping
// quantity (spec A1); water's own self-diffusion coefficient at 298.15 K is
// used, provisionally, scaled by the same DratioT as every other species.
C_Hex { D D [0 2 -1 0 0 0 0] 2.3e-9;   phreeqcName H;  }
C_Oex { D D [0 2 -1 0 0 0 0] 2.3e-9;   phreeqcName O;  }

// ************************************************************************* //
