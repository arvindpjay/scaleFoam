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
    The deposit ledger under macro-stepping, printed at the end of a run and
    written to foulingLedger.dat.

    Per fluid region the moles this run has laid on the wall,

        N_wall = sum_faces  (x_f - x_f(t_start)) A / (V_m/(1-eps)),

    have to equal the moles booked on the FLOW clock by fluid/scaleAccumulation.H
    plus the moles booked on the FOULING clock by the macro-step in scaleFoam.C.
    Both counters are kept independently of the field, so the residual below is
    a check and not an identity.

    A per-face residual is reported as well, because a global sum can hide two
    faces that are wrong in opposite directions.

    Spec: the deposit macro-step specification section 3.
\*---------------------------------------------------------------------------*/

{
    autoPtr<OFstream> ledgerPtr
    (
        new OFstream(runTime.path()/"foulingLedger.dat")
    );
    ledgerPtr()
        << "# region\tN_wall[mol]\tN_flow[mol]\tN_macro[mol]\t"
        << "residual[mol]\trelative[-]\tmaxFaceRelative[-]" << endl;

    forAll(fluidRegions, i)
    {
        const volScalarField& scaleThick = scaleThicknessFluid[i];
        const fvBoundaryMesh& bMesh = fluidRegions[i].boundary();

        scalar nWall = 0.0;
        scalar maxFaceRel = 0.0;
        forAll(bMesh, patchI)
        {
            const fvPatch& patch = bMesh[patchI];
            if (!isA<mappedPatchBase>(patch.patch())) continue;

            const labelUList& wc = patch.faceCells();
            const scalarField& magSf = patch.magSf();

            forAll(wc, faceI)
            {
                const label cellI = wc[faceI];
                const scalar Vm = VmEffCellFluid[i][cellI];
                if (Vm <= SMALL) continue;

                const scalar nFace =
                    scaleThick[cellI]*magSf[faceI]/Vm
                  - depositMoles0Cell[i][cellI];
                nWall += nFace;

                const scalar nBooked =
                    depositMolesFlowCell[i][cellI]
                  + foulingMacroMolesCell[i][cellI];

                if (nFace > SMALL)
                {
                    maxFaceRel = max
                    (
                        maxFaceRel,
                        mag(nFace - nBooked)/nFace
                    );
                }
            }
        }
        reduce(nWall, sumOp<scalar>());
        reduce(maxFaceRel, maxOp<scalar>());

        scalar nFlow = depositMolesFlow[i];
        scalar nMacro = foulingMacroMoles[i];
        reduce(nFlow, sumOp<scalar>());
        reduce(nMacro, sumOp<scalar>());

        const scalar resid = nWall - nFlow - nMacro;
        const scalar rel =
            (mag(nWall) > SMALL) ? mag(resid)/mag(nWall) : 0.0;

        Info<< "  Deposit ledger, region " << fluidRegions[i].name() << ":"
            << nl
            << "    laid down by this run  " << nWall << " mol" << nl
            << "    booked on the flow clock   " << nFlow << " mol" << nl
            << "    booked by the macro-steps  " << nMacro << " mol" << nl
            << "    residual               " << resid << " mol ("
            << rel*100.0 << " % of the wall)" << nl
            << "    worst face residual    " << maxFaceRel*100.0
            << " % of that face" << endl;

        ledgerPtr()
            << fluidRegions[i].name() << "\t"
            << nWall << "\t" << nFlow << "\t" << nMacro << "\t"
            << resid << "\t" << rel << "\t" << maxFaceRel << endl;
    }
    Info<< endl;
}


// ************************************************************************* //
