/*---------------------------------------------------------------------------*\
    The closed-parcel accounting, taken on every chemistry step.
    scaleFoam, GPL-3 or later; Copyright (C) 2026 Arvind Prakash Jay.

    TWO NUMBERS ARE MEASURED HERE AND NOTHING IS CHANGED.

      rho_j, the moles of species j the SOLUTION loses per mole of reaction
      extent.  It is measured on the solution side, as the change in
      sum(C_j V_cell) across the PhreeqcRM call divided by the extent the same
      call booked, for the reason the reservoir balance measures its sink the
      same way: with a scaled KINETICS -formula coefficient a mole of extent
      draws only a fraction of a mole of calcium, and a ratio taken from the
      extent alone would remove calcium the solution never lost.

      D_j, what the equilibration window has already drawn on the flow clock.
      Inside a window fluid/scaleAccumulation.H is skipped, so the chemistry
      draws from solution and books no deposit; the debit at the end of the
      window completes the cycle rather than repeating it.  D_j accumulates
      ONLY while the solver is equilibrating, because in every other phase the
      draw already has its deposit.

    Spec: the duty-cycle specification section 4.2.
\*---------------------------------------------------------------------------*/

{
    const bool equilNowPa =
        (foulingPhase == FoulingPhase::EQUILIBRATING);

    // The extent this call booked, formed exactly as the macro-step forms its
    // own: the positive precipitation rate over the wall cells of the coupled
    // patches, integrated over the chemistry step.
    scalar extentPa = 0.0;
    {
        const volScalarField& precipPa = precipitationRateFluid[i];
        const fvBoundaryMesh& bMeshPa = regionMesh.boundary();
        forAll(bMeshPa, patchI)
        {
            const fvPatch& patchPa = bMeshPa[patchI];
            if (!isA<mappedPatchBase>(patchPa.patch())) continue;

            const labelUList& wcPa = patchPa.faceCells();
            forAll(wcPa, faceI)
            {
                const label cellI = wcPa[faceI];
                const scalar mPa =
                    max(precipPa[cellI], 0.0)*regionMesh.V()[cellI]*chemDt;
                extentPa += mPa;
            }
        }
        reduce(extentPa, sumOp<scalar>());
    }
    dutyExtentChemFluid[i] = extentPa;

    scalarList& rhoPa = dutyRhoFluid[i];
    scalarList& drawPa = dutyDrawWinFluid[i];
    const scalarList& nprePa = dutyNpreFluid[i];

    forAll(speciesFluid[i], j)
    {
        const scalar nNowPa =
            gSum(speciesFluid[i][j].primitiveField()*regionMesh.V());
        const scalar dNPa = nprePa[j] - nNowPa;   // + when the solution loses

        if (extentPa > VSMALL)
        {
            rhoPa[j] = dNPa/extentPa;
        }
        // Only in an off-phase: the accumulator exists to be handed to the
        // debit at the end of the window, and no debit is taken while the
        // draw is running.  Left accumulating through an on-phase it would
        // arrive at the first off-phase macro-step carrying the whole
        // on-phase's windows and would make that debit negative.
        if (equilNowPa && !dutyStateOn)
        {
            drawPa[j] += dNPa;
        }
    }

    // A chemistry step OUTSIDE an equilibration window books its own deposit
    // through fluid/scaleAccumulation.H, so the draw it made is already
    // matched and belongs in the phase's expectation on the same footing as a
    // macro-step's debit.
    if (!equilNowPa && !dutyStateOn && dutyInventoryIndexFluid[i] >= 0)
    {
        dutyPhaseExpectedDraw +=
            rhoPa[dutyInventoryIndexFluid[i]]*extentPa;
    }
}


// ************************************************************************* //
