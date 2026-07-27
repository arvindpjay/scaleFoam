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
    Adaptive fouling macro-step control. Exploits timescale separation
    between fast fields (U, T, c) and slow deposit growth.
\*---------------------------------------------------------------------------*/

// Compute adaptive fouling macro-step from CFL-like criteria.
// Minimizes dtFoul across all wall faces and all fluid regions.
//
// Criterion 1 (absolute):   dtFoul <= maxDeltaScale / deltaDot
// Criterion 2 (fractional): dtFoul <= 0.2 * max(delta, deltaRef) / deltaDot
//
// where deltaDot = precipRate * V_cell * Vm_calcite / A_face  [m/s]
//
// Inputs:  precipitationRateFluid, scaleThicknessFluid, fluidRegions
// Outputs: dtFoul [s]
{
    dtFoul = foulingMaxDeltaT;

    forAll(fluidRegions, i)
    {
        const fvMesh& regionMesh = fluidRegions[i];
        const volScalarField& precipRate = precipitationRateFluid[i];
        const volScalarField& scaleThick = scaleThicknessFluid[i];
        const fvBoundaryMesh& bMesh = regionMesh.boundary();

        forAll(bMesh, patchI)
        {
            const fvPatch& patch = bMesh[patchI];
            if (!isA<mappedPatchBase>(patch.patch())) continue;

            const labelUList& wallCells = patch.faceCells();
            const scalarField& magSf = patch.magSf();

            forAll(wallCells, faceI)
            {
                const label cellI = wallCells[faceI];
                const scalar V = regionMesh.V()[cellI];
                const scalar A = magSf[faceI];
                const scalar R = precipRate[cellI];  // mol/m3/s

                if (R < SMALL || A < SMALL) continue;

                // Local deposit growth rate [m/s]
                const scalar deltaDot = R * V * Vm_calcite / A;

                const scalar delta =
                    max(scaleThick[cellI], foulingDeltaRef);

                // Criterion 1: absolute thickness increment
                dtFoul = min(dtFoul, foulingMaxDeltaScale / (deltaDot + VSMALL));

                // Criterion 2: fractional thickness change (20%)
                dtFoul = min(dtFoul, 0.2 * delta / (deltaDot + VSMALL));
            }
        }
    }

    // Parallel reduction (MPI-safe)
    reduce(dtFoul, minOp<scalar>());

    // Floor: minimum meaningful step (one micro-timestep)
    dtFoul = max(dtFoul, runTime.deltaT().value());

    // Cap at maximum
    dtFoul = min(dtFoul, foulingMaxDeltaT);
}
