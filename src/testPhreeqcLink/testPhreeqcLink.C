/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | scaleFoam: coupled CFD-geochemical fouling solver
   \\    /   O peration     | Built on OpenFOAM (www.openfoam.com)
    \\  /    A nd           |
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2026 Arvind Prakash Jay
-------------------------------------------------------------------------------
License
    This file is part of scaleFoam.

    scaleFoam is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.  scaleFoam is compiled and linked
    against OpenFOAM, which is licensed under the same terms.

    scaleFoam is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with scaleFoam.  If not, see <http://www.gnu.org/licenses/>.

Description
    Standalone utility verifying that PhreeqcRM is correctly linked and that
    the thermodynamic database loads.
\*---------------------------------------------------------------------------*/

// ==========================================================================
// testPhreeqcLink: Skeleton OpenFOAM solver linking PhreeqcRM
// ==========================================================================
//
// STAGE-0.6: Build-system verification. Confirms that C++ code can:
//   - Include both OpenFOAM and PhreeqcRM headers
//   - Link both sets of libraries
//   - Initialize an OpenFOAM case (read mesh, create fields)
//   - Create a PhreeqcRM instance and load phreeqc.dat
//   - Run without linker errors at runtime
//
// This is NOT scaleFoam. It is a toolchain test.
//
// Usage: testPhreeqcLink (run in an OpenFOAM case directory with mesh)
// ==========================================================================

#include "fvCFD.H"
#include "PhreeqcRM.h"

int main(int argc, char *argv[])
{
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    Info << "\n=== testPhreeqcLink: OpenFOAM + PhreeqcRM Toolchain Test ===" << endl;

    // ---- OpenFOAM side ----
    Info << "\n--- OpenFOAM ---" << endl;
    Info << "  Mesh cells:  " << mesh.nCells() << endl;
    Info << "  Mesh points: " << mesh.nPoints() << endl;

    // Create a dummy scalar field to verify field creation works
    volScalarField T
    (
        IOobject
        (
            "T",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("T", dimTemperature, 300.0)
    );
    Info << "  Created field T, avg = " << gAverage(T) << " K" << endl;

    // ---- PhreeqcRM side ----
    Info << "\n--- PhreeqcRM ---" << endl;

    int nxyz = mesh.nCells();
    int nthreads = 1;

    PhreeqcRM phreeqc_rm(nxyz, nthreads);
    IRM_RESULT status;

    status = phreeqc_rm.SetErrorHandlerMode(1);
    Info << "  PhreeqcRM instance created (" << nxyz << " cells, "
         << nthreads << " thread)" << endl;

    // Load database — path relative to case directory
    std::string db_path = "phreeqc.dat";
    status = phreeqc_rm.LoadDatabase(db_path);
    if (status != IRM_OK)
    {
        FatalErrorInFunction
            << "Failed to load PHREEQC database: " << db_path
            << exit(FatalError);
    }
    Info << "  Database loaded: " << db_path << endl;

    // Define a minimal solution to exercise FindComponents
    std::string input =
        "SOLUTION 1\n"
        "    units mmol/kgw\n"
        "    temp 25.0\n"
        "    pH 8.0\n"
        "    Ca 3.5\n"
        "    C(4) 5.88\n"
        "    Na 0.0 charge\n"
        "    Cl 7.0\n"
        "END\n";

    status = phreeqc_rm.RunString(false, true, false, input.c_str());
    if (status != IRM_OK)
    {
        FatalErrorInFunction
            << "RunString failed on InitialPhreeqc"
            << exit(FatalError);
    }

    int ncomps = phreeqc_rm.FindComponents();
    Info << "  Components found: " << ncomps << endl;

    const std::vector<std::string>& comps = phreeqc_rm.GetComponents();
    for (int i = 0; i < ncomps; i++)
    {
        Info << "    [" << i << "] " << comps[i].c_str() << endl;
    }

    // ---- Summary ----
    Info << "\n=== RESULT: OpenFOAM + PhreeqcRM linking successful ===" << endl;
    Info << "  OpenFOAM mesh:    " << mesh.nCells() << " cells" << endl;
    Info << "  PhreeqcRM:        " << ncomps << " components" << endl;
    Info << "  Toolchain:        OK" << endl;
    Info << endl;

    return 0;
}
