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
    This file is part of scaleFoam.  See fluid/createDutyCycle.H for the
    licence text; scaleFoam is GPL-3 or later.

Description
    The state of the chamber, as the duty-phase report reads it.  Assigns the
    five running quantities declared in fluid/createDutyCycle.H and changes
    nothing.

      dutyNinNow     the dissolved inventory of the named species, in moles,
                     summed over every fluid region
      dutyNdepNow    the deposit, in moles of reaction extent, on the same
                     basis fluid/foulingDepositLedger.H uses
      dutyTwallNow   the area-weighted plate-mean wall temperature on the
                     coupled patches, fluid side, in kelvin
      dutyOmegaNow   the area-weighted plate-mean saturation ratio of the
                     wall row
      dutyFloorNow   the fraction of kinetic wall faces sitting at the shear
                     floor on the last chemistry step

    Spec: the duty-cycle specification section 3.6.
\*---------------------------------------------------------------------------*/

{
    dutyNinNow = 0.0;
    dutyNdepNow = 0.0;
    dutyFloorNow = 0.0;

    scalar dutyTaSumCs = 0.0;
    scalar dutyOmAsumCs = 0.0;
    scalar dutyAreaCs = 0.0;

    forAll(fluidRegions, i)
    {
        const fvMesh& meshCs = fluidRegions[i];

        const label jInvCs = dutyInventoryIndexFluid[i];
        if (jInvCs >= 0)
        {
            dutyNinNow += gSum
            (
                speciesFluid[i][jInvCs].primitiveField()*meshCs.V()
            );
        }

        dutyFloorNow = max(dutyFloorNow, wallShearFloorFractionFluid[i]);

        const volScalarField& thickCs = scaleThicknessFluid[i];
        const volScalarField& TCs = thermoFluid[i].T();
        const volScalarField& OmCs = OmegaFluid[i];

        scalar nDepCs = 0.0;
        const fvBoundaryMesh& bMeshCs = meshCs.boundary();
        forAll(bMeshCs, patchI)
        {
            const fvPatch& patchCs = bMeshCs[patchI];
            if (!isA<mappedPatchBase>(patchCs.patch())) continue;

            const labelUList& wcCs = patchCs.faceCells();
            const scalarField& magSfCs = patchCs.magSf();
            const fvPatchScalarField& TpCs = TCs.boundaryField()[patchI];

            forAll(wcCs, faceI)
            {
                const label cellI = wcCs[faceI];
                const scalar VmCs = VmEffCellFluid[i][cellI];
                if (VmCs > SMALL)
                {
                    nDepCs += thickCs[cellI]*magSfCs[faceI]/VmCs;
                }
                dutyTaSumCs += TpCs[faceI]*magSfCs[faceI];
                dutyOmAsumCs += OmCs[cellI]*magSfCs[faceI];
                dutyAreaCs += magSfCs[faceI];
            }
        }
        reduce(nDepCs, sumOp<scalar>());
        dutyNdepNow += nDepCs;
    }

    reduce(dutyTaSumCs, sumOp<scalar>());
    reduce(dutyOmAsumCs, sumOp<scalar>());
    reduce(dutyAreaCs, sumOp<scalar>());
    reduce(dutyFloorNow, maxOp<scalar>());

    dutyTwallNow = (dutyAreaCs > SMALL) ? dutyTaSumCs/dutyAreaCs : 0.0;
    dutyOmegaNow = (dutyAreaCs > SMALL) ? dutyOmAsumCs/dutyAreaCs : 0.0;
}


// ************************************************************************* //
