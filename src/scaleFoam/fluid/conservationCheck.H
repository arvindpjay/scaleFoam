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

    The domain inventory sum(C_j V_cell) is written for every case.  It
    integrates no boundary flux, so on an open channel it changes with inflow
    and outflow and is interpretable only on a closed domain.

    When the reservoir balance is enabled (B-07), three further columns per
    species carry the reservoir inventory N_res, the amount chemistry has
    removed from solution N_deposit, and the residual of the circuit ledger

        N_res + N_fluid + N_deposit - N_makeup + N_bleed - N_tot(0),

    which is zero to round-off.  Those three are the difference between a
    domain inventory and a balance.  With reservoirVolume absent the file keeps
    exactly the columns it had.
\*---------------------------------------------------------------------------*/

// Conservation check: sum species mass in fluid domain, log to file
{
    const fvMesh& regionMesh = fluidRegions[i];
    const PtrList<volScalarField>& species = speciesFluid[i];
    const wordList& speciesNames = speciesNamesFluid[i];
    OFstream& log = conservationLogFluid[i];

    const bool resOn = (reservoirVolumeFluid[i] > 0);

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

        if (resOn)
        {
            const scalar Vres = reservoirVolumeFluid[i];
            const scalar Nres = Vres*reservoirCresFluid[i][j];
            const scalar Ndep = reservoirNdepFluid[i][j];
            const scalar resid =
                Nres + totalMoles + Ndep
              - reservoirNmkFluid[i][j] + reservoirNblFluid[i][j]
              - reservoirNtot0Fluid[i][j];

            log << "\t" << Nres << "\t" << Ndep << "\t" << resid;
        }
    }

    log << endl;
}
