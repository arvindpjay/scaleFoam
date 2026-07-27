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
    Wall deposit thickness accumulation from the kinetic precipitation rate.
\*---------------------------------------------------------------------------*/

// Scale thickness accumulation at wall-adjacent cells
// Converts volumetric precipitation rate (mol/m3/s) to thickness growth (m)
// at the fluid-solid interface.
//
// delta_scale += precipRate * V_cell * dt * V_m / A_face
//
// where V_m = 36.93e-6 m3/mol (molar volume of calcite, from phreeqc.dat Vm)
{
    volScalarField& scaleThick = scaleThicknessFluid[i];
    const volScalarField& precipRate = precipitationRateFluid[i];
    // chemDt = chemistryInterval * deltaT (set in scaleFoam.C)
    const scalar dt = chemDt;

    // Molar volume of calcite: 36.93 cm3/mol = 36.93e-6 m3/mol
    const scalar Vm_calcite = 36.93e-6;

    // Look for fluid-solid interface patches
    const fvBoundaryMesh& bMesh = regionMesh.boundary();

    forAll(bMesh, patchI)
    {
        const fvPatch& patch = bMesh[patchI];

        // Only process mapped (coupled) patches — these are the fluid-solid interface
        if (isA<mappedPatchBase>(patch.patch()))
        {
            const labelUList& wallCells = patch.faceCells();
            const scalarField& magSf = patch.magSf();

            forAll(wallCells, faceI)
            {
                const label cellI = wallCells[faceI];
                const scalar V_cell = regionMesh.V()[cellI];
                const scalar A_face = magSf[faceI];

                // Moles precipitated in this cell this timestep
                // precipRate is mol/m3/s, positive means precipitation
                const scalar moles_precip = precipRate[cellI] * V_cell * dt;

                // Thickness increment: moles * Vm / face area (m)
                if (moles_precip > 0 && A_face > SMALL)
                {
                    scaleThick[cellI] += moles_precip * Vm_calcite / A_face;
                }
            }

            Info<< "  scaleThickness on " << patch.name()
                << ": [" << min(scaleThick).value() << ", "
                << max(scaleThick).value() << "] m" << endl;
        }
    }

    scaleThick.correctBoundaryConditions();
}
