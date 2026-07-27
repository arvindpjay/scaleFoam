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
    Per-species mass conservation diagnostics written to
    conservationCheck_<region>.dat.
\*---------------------------------------------------------------------------*/

// Conservation check: sum species mass in fluid domain, log to file
{
    const fvMesh& regionMesh = fluidRegions[i];
    const PtrList<volScalarField>& species = speciesFluid[i];
    const wordList& speciesNames = speciesNamesFluid[i];
    OFstream& log = conservationLogFluid[i];

    log << runTime.value();

    forAll(speciesNames, j)
    {
        const volScalarField& Cj = species[j];

        // Total moles = sum(C_j * V_cell) where C_j is mol/m3
        scalar totalMoles = 0.0;
        forAll(Cj, cellI)
        {
            totalMoles += Cj[cellI] * regionMesh.V()[cellI];
        }
        reduce(totalMoles, sumOp<scalar>());

        log << "\t" << totalMoles;
    }

    log << endl;
}
