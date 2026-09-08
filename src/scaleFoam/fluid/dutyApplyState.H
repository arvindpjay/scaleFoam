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
    Put one fluid region's inlet and outlet into the duty cycle's OFF state, or
    restore the conditions the case declared.

    Included with the region index i set and the boolean dutyApplyOff saying
    which way.  Nothing here changes a field VALUE: only the boundary
    conditions are replaced, and the originals were cloned at start-up so what
    is restored is exactly what the case asked for.

    THE OFF STATE, patch by patch:

      inlet   U   fixedValue (0 0 0)      the draw has stopped
              T   zeroGradient            no heat and no fresh water enter
              he  zeroGradient            the energy equation solves he, whose
                                          boundary types were fixed at start-up
                                          from T's, so T alone is not enough
              C_j zeroGradient            no fresh calcium enters: this is what
                                          makes the chamber a closed parcel
              k, omega  zeroGradient      no turbulence is fed in at a face
                                          with no flow through it

      outlet  U      fixedValue (0 0 0)   with closeOutlet true
              p_rgh  fixedFluxPressure    flux-consistent, so the zero velocity
                                          is what the pressure equation sees

    The face fluxes on both patches are zeroed at the moment of the swap, so
    the species and energy equations see the closed chamber on the first step
    of the phase rather than one step later.

    Spec: the duty-cycle specification section 3.3.
\*---------------------------------------------------------------------------*/

{
    fvMesh& meshDs = fluidRegions[i];
    volVectorField& Uds = UFluid[i];
    volScalarField& pRghDs = p_rghFluid[i];
    volScalarField& Tds = thermoFluid[i].T();
    volScalarField& heDs = thermoFluid[i].he();
    surfaceScalarField& phiDs = phiFluid[i];

    const labelList& inIDs = dutyInletIDsFluid[i];
    const labelList& outIDs = dutyOutletIDsFluid[i];

    // --- the inlet patches ------------------------------------------------
    forAll(inIDs, k)
    {
        const label pid = inIDs[k];
        const fvPatch& patchDs = meshDs.boundary()[pid];

        if (dutyApplyOff)
        {
            fixedValueFvPatchVectorField* UzeroDs =
                new fixedValueFvPatchVectorField
                (
                    patchDs, Uds.internalField()
                );
            *UzeroDs == vector::zero;
            Uds.boundaryFieldRef().set(pid, UzeroDs);

            Tds.boundaryFieldRef().set
            (
                pid,
                new zeroGradientFvPatchScalarField
                (
                    patchDs, Tds.internalField()
                )
            );
            heDs.boundaryFieldRef().set
            (
                pid,
                new zeroGradientFvPatchScalarField
                (
                    patchDs, heDs.internalField()
                )
            );

            forAll(speciesFluid[i], j)
            {
                volScalarField& Cj = speciesFluid[i][j];
                Cj.boundaryFieldRef().set
                (
                    pid,
                    new zeroGradientFvPatchScalarField
                    (
                        patchDs, Cj.internalField()
                    )
                );
            }

            if (dutyHasKFluid[i])
            {
                volScalarField& kDs =
                    meshDs.lookupObjectRef<volScalarField>("k");
                kDs.boundaryFieldRef().set
                (
                    pid,
                    new zeroGradientFvPatchScalarField
                    (
                        patchDs, kDs.internalField()
                    )
                );
            }
            if (dutyHasOmegaFluid[i])
            {
                volScalarField& omDs =
                    meshDs.lookupObjectRef<volScalarField>("omega");
                omDs.boundaryFieldRef().set
                (
                    pid,
                    new zeroGradientFvPatchScalarField
                    (
                        patchDs, omDs.internalField()
                    )
                );
            }
        }
        else
        {
            Uds.boundaryFieldRef().set(pid, dutyUStore[i][k].clone().ptr());
            Tds.boundaryFieldRef().set(pid, dutyTStore[i][k].clone().ptr());
            heDs.boundaryFieldRef().set(pid, dutyHeStore[i][k].clone().ptr());

            forAll(speciesFluid[i], j)
            {
                speciesFluid[i][j].boundaryFieldRef().set
                (
                    pid, dutySpStore[i][j][k].clone().ptr()
                );
            }

            if (dutyHasKFluid[i])
            {
                meshDs.lookupObjectRef<volScalarField>("k")
                    .boundaryFieldRef().set
                    (
                        pid, dutyKStore[i][k].clone().ptr()
                    );
            }
            if (dutyHasOmegaFluid[i])
            {
                meshDs.lookupObjectRef<volScalarField>("omega")
                    .boundaryFieldRef().set
                    (
                        pid, dutyOmStore[i][k].clone().ptr()
                    );
            }
        }

        // Every condition just placed here is evaluated at once.  A patch
        // field constructed from a patch and an internal field starts at zero,
        // and a zero enthalpy on the inlet face is a zero temperature: the
        // thermo's Newton solve is then handed a starting temperature of zero
        // and aborts.  Evaluating a zeroGradient sets it to the cell behind
        // it, which is the value the closed end should carry.
        Uds.boundaryFieldRef()[pid].evaluate();
        Tds.boundaryFieldRef()[pid].evaluate();
        heDs.boundaryFieldRef()[pid].evaluate();
        forAll(speciesFluid[i], j)
        {
            speciesFluid[i][j].boundaryFieldRef()[pid].evaluate();
        }
        if (dutyHasKFluid[i])
        {
            meshDs.lookupObjectRef<volScalarField>("k")
                .boundaryFieldRef()[pid].evaluate();
        }
        if (dutyHasOmegaFluid[i])
        {
            meshDs.lookupObjectRef<volScalarField>("omega")
                .boundaryFieldRef()[pid].evaluate();
        }

        phiDs.boundaryFieldRef()[pid] == 0.0;
    }

    // --- the outlet patches ------------------------------------------------
    if (dutyCloseOutlet)
    {
        forAll(outIDs, k)
        {
            const label pid = outIDs[k];
            const fvPatch& patchDs = meshDs.boundary()[pid];

            if (dutyApplyOff)
            {
                fixedValueFvPatchVectorField* UzeroOutDs =
                    new fixedValueFvPatchVectorField
                    (
                        patchDs, Uds.internalField()
                    );
                *UzeroOutDs == vector::zero;
                Uds.boundaryFieldRef().set(pid, UzeroOutDs);

                // A fresh fixedFluxPressure refuses to evaluate until its
                // surface-normal gradient has been set once, because the
                // condition exists to carry the flux the pressure equation
                // hands it and a value it invented would be a silent lie.
                // Zero is the right first value on a patch that has just been
                // closed, and pEqn's constrainPressure resets it from
                // phiHbyA on the very next step.
                fixedFluxPressureFvPatchScalarField* pClosedDs =
                    new fixedFluxPressureFvPatchScalarField
                    (
                        patchDs, pRghDs.internalField()
                    );
                pClosedDs->updateSnGrad(scalarField(patchDs.size(), 0.0));
                // And evaluated at once, which is what clears the condition's
                // "already updated" flag.  Left set, it makes
                // constrainPressure's own updateSnGrad return early on the
                // next time step without refreshing the time index the
                // condition guards itself with, and the second
                // non-orthogonal corrector then aborts on a gradient it
                // believes was never set.
                pClosedDs->evaluate();
                pRghDs.boundaryFieldRef().set(pid, pClosedDs);
            }
            else
            {
                Uds.boundaryFieldRef().set
                (
                    pid, dutyUOutStore[i][k].clone().ptr()
                );
                pRghDs.boundaryFieldRef().set
                (
                    pid, dutyPOutStore[i][k].clone().ptr()
                );
            }

            Uds.boundaryFieldRef()[pid].evaluate();
            phiDs.boundaryFieldRef()[pid] == 0.0;
        }
    }

    // p_rgh is deliberately NOT evaluated here.  Every fixedFluxPressure
    // condition on this region -- the walls' as well as the one just placed on
    // the outlet -- refuses to evaluate until pEqn's constrainPressure has
    // handed it a surface-normal gradient for the current time index, and in a
    // case that freezes the flow pEqn has not run for a long time.  The
    // pressure equation runs on the very next step, because the duty cycle
    // suspends frozenFlow for the whole off-phase, and it sets every one of
    // them before it is asked for a value.
}


// ************************************************************************* //
