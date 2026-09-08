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

species             (C_Ca C_C4 C_Na C_Cl C_Hex C_Oex);

phreeqcDatabase     "phreeqc.dat";
phreeqcInputFile    "v11_damkohler.pqi";
phreeqcThreads      4;
phreeqcInitialSolution  1;
phreeqcInitialKinetics  1;

// One cell row.  chemistryDepth is 0.9*dy, which sits between the first cell
// centre at 0.5*dy and the second at 1.5*dy on every mesh in the family, so
// the reactive zone is exactly the row the surface flux is meant to represent
// and a_v = 1/dy makes the volumetric sink equal that flux.
chemistryDepth      CDEPTH_VALUE;

// kineticsWallOnly still selects the KINETICS zone; SetComponentH2O and the
// reset are controlled by the presence of C_Hex/C_Oex instead (F-11).
kineticsWallOnly    KINWALL_VALUE;

// Isothermal at 298.15 K, where the Stokes-Einstein ratio is exactly one.
temperatureDependentD   false;

Sct                 0.7;    // laminar: nut = 0, so this never acts

C_Ca  { D D [0 2 -1 0 0 0 0] 7.9e-10;  phreeqcName Ca; }
C_C4  { D D [0 2 -1 0 0 0 0] 1.19e-9;  phreeqcName C;  }
C_Na  { D D [0 2 -1 0 0 0 0] 1.33e-9;  phreeqcName Na; }
C_Cl  { D D [0 2 -1 0 0 0 0] 2.03e-9;  phreeqcName Cl; }
C_Hex { D D [0 2 -1 0 0 0 0] 2.3e-9;   phreeqcName H;  }
C_Oex { D D [0 2 -1 0 0 0 0] 2.3e-9;   phreeqcName O;  }

// ************************************************************************* //
