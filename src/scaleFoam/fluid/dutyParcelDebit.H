/*---------------------------------------------------------------------------*\
    The closed-parcel debit, applied at the end of the equilibration window
    that follows a macro-step.
    scaleFoam, GPL-3 or later; Copyright (C) 2026 Arvind Prakash Jay.

    WHY IT EXISTS.  Under acceleration the deposit and the solution are booked
    on different clocks.  Inside an equilibration window scaleAccumulation.H is
    skipped, so the chemistry draws calcium out of solution on the flow clock
    and books no deposit; the macro-step then books n_dot dt_foul of deposit and
    draws nothing.  In an open channel the inlet makes up the difference and
    the error never shows.  In a chamber with both ends shut nothing does, and
    the deposit would grow out of a solution that never loses anything: the
    finiteness of the trapped calcium, which is the whole mechanism the cycled
    test asks about, would be absent from the prediction.

    THE DEBIT.  Over one macro-step and the window that follows it the solution
    must lose exactly what the deposit gained:

        dN_j = rho_j * E_macro - D_j

    with rho_j measured on the solution side (fluid/dutyParcelAccount.H) and
    D_j the window's own draw, which is then reset.  Summed over a phase the
    two telescope and the solution's total loss is rho_j E_phase exactly.

    WHERE IT IS PLACED.  Uniformly over the chamber, as a fraction:

        C_j,c <- C_j,c ( 1 - dN_j / N_j )    in every cell c.

    The total removed is dN_j to round-off and no cell can be driven negative.
    The alternative, placing the debit in the shape of the wall-row depletion
    the window produces, drives the wall row negative inside a single step: the
    row holds far less calcium than one macro-step removes.  The uniform
    fractional debit keeps the parcel's total exact and leaves the SHAPE of the
    near-wall profile to the window that follows, which rebuilds it on the flow
    clock from the new bulk level.  That is limit 4 of the specification.

    Spec: the duty-cycle specification section 4.2.
\*---------------------------------------------------------------------------*/

{
    const fvMesh& meshDb = fluidRegions[i];
    const scalar extentDb = dutyPendingExtentFluid[i];

    scalarList& rhoDb = dutyRhoFluid[i];
    scalarList& drawDb = dutyDrawWinFluid[i];

    scalar debitInvDb = 0.0;

    forAll(speciesFluid[i], j)
    {
        volScalarField& CjDb = speciesFluid[i][j];

        const scalar nNowDb = gSum(CjDb.primitiveField()*meshDb.V());
        const scalar dNDb = rhoDb[j]*extentDb - drawDb[j];

        drawDb[j] = 0.0;

        if (mag(dNDb) < VSMALL || nNowDb <= VSMALL) continue;

        if (dNDb >= nNowDb)
        {
            WarningInFunction
                << "the closed-parcel debit for " << speciesNamesFluid[i][j]
                << " in region " << meshDb.name() << " is " << dNDb
                << " mol against a chamber inventory of " << nNowDb
                << " mol." << nl
                << "    The macro-step has asked the parcel for more than it"
                << " holds, which means the step is far longer than the time"
                << " the chamber takes to run out.  The debit is capped at"
                << " the inventory and the parcel ledger will not close."
                << " Lower foulingAcceleration.maxDeltaT." << endl;
        }

        const scalar fracDb = min(dNDb/nNowDb, 1.0);
        CjDb.primitiveFieldRef() *= (1.0 - fracDb);
        CjDb.correctBoundaryConditions();

        if (j == dutyInventoryIndexFluid[i])
        {
            debitInvDb = fracDb*nNowDb;
        }
    }

    // What this macro-step's deposit says the solution should have lost.
    if (dutyInventoryIndexFluid[i] >= 0)
    {
        dutyPhaseExpectedDraw +=
            rhoDb[dutyInventoryIndexFluid[i]]*extentDb;
    }

    dutyPhaseDebit += debitInvDb;
    dutyPendingExtentFluid[i] = 0.0;

    Info<< "  Closed parcel: debited " << debitInvDb << " mol of "
        << dutyInventorySpecies << " from the chamber for the macro-step's "
        << extentDb << " mol of extent" << endl;
}


// ************************************************************************* //
