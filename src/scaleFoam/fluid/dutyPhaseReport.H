/*---------------------------------------------------------------------------*\
    Close a duty phase and report it, to the log and to dutyCycle.dat.
    scaleFoam, GPL-3 or later; Copyright (C) 2026 Arvind Prakash Jay.

    The parcel closure of an off-phase is

        R = (N_entry - N_exit) - rho * (N_dep,exit - N_dep,entry),

    with rho the moles of the named species the solution loses per mole of
    reaction extent, measured on the solution side every chemistry step.  It is
    zero to round-off by construction when the closed-parcel debit is on, and
    it is PRINTED rather than asserted, in the same spirit as the deposit
    ledger.  In an on-phase the chamber is not closed and the column is blank.

    Spec: the duty-cycle specification sections 3.6 and 4.3.
\*---------------------------------------------------------------------------*/

{
    #include "dutyChamberState.H"

    const scalar dutyDurRp = dutyPhaseEndRp - dutyPhaseStart;
    const scalar dutyFlowRp = foulingFlowTime - dutyPhaseFlowStart;
    const scalar dutyDNinRp = dutyPhaseNinEntry - dutyNinNow;
    const scalar dutyDNdepRp = dutyNdepNow - dutyPhaseNdepEntry;

    scalar dutyRhoRp = 0.0;
    forAll(fluidRegions, i)
    {
        const label jInvRp = dutyInventoryIndexFluid[i];
        if (jInvRp >= 0)
        {
            dutyRhoRp = max(dutyRhoRp, dutyRhoFluid[i][jInvRp]);
        }
    }

    // The closure: what the chamber's own field sum says the solution lost,
    // against what the deposit says it should have lost.  The stoichiometric
    // ratio is re-measured every chemistry step, so the expectation carries
    // each step's own ratio rather than one taken at the end.
    const scalar dutyResidRp = dutyDNinRp - dutyPhaseExpectedDraw;
    const scalar dutyResidRelRp =
        (mag(dutyDNinRp) > VSMALL) ? dutyResidRp/dutyDNinRp : 0.0;

    Info<< nl
        << "--- Duty phase " << dutyPhaseCount << " complete: '"
        << (dutyStateOn ? "on" : "off") << "' from " << dutyPhaseStart
        << " to " << dutyPhaseEndRp << " s ---" << nl
        << "    duration on the duty clock  " << dutyDurRp << " s" << nl
        << "    flow clock spent            " << dutyFlowRp << " s";
    if (dutyFlowRp > SMALL)
    {
        Info<< "  (speed-up " << dutyDurRp/dutyFlowRp << ")";
    }
    Info<< nl
        << "    " << dutyInventorySpecies << " in the chamber   "
        << dutyPhaseNinEntry << " -> " << dutyNinNow << " mol  (lost "
        << dutyDNinRp << ")" << nl
        << "    deposit                     " << dutyPhaseNdepEntry << " -> "
        << dutyNdepNow << " mol  (gained " << dutyDNdepRp << ")" << nl
        << "    faces at the shear floor    " << 100.0*dutyFloorNow << " %"
        << nl
        << "    plate-mean wall temperature " << dutyTwallNow << " K" << nl
        << "    plate-mean saturation ratio " << dutyOmegaNow << nl;
    if (!dutyStateOn && dutyClosedParcel)
    {
        Info<< "    parcel debit applied        " << dutyPhaseDebit
            << " mol" << nl
            << "    the deposit's own expectation " << dutyPhaseExpectedDraw
            << " mol  (last measured rho " << dutyRhoRp << ")" << nl
            << "    parcel closure              " << dutyResidRp
            << " mol (" << dutyResidRelRp
            << " of what the solution lost)" << nl;
    }
    Info<< endl;

    if (dutyLogPtr.valid())
    {
        dutyLogPtr()
            << dutyPhaseCount << "\t"
            << (dutyStateOn ? "on" : "off") << "\t"
            << dutyPhaseStart << "\t" << dutyPhaseEndRp << "\t"
            << dutyDurRp << "\t" << dutyFlowRp << "\t"
            << dutyPhaseNinEntry << "\t" << dutyNinNow << "\t"
            << dutyDNdepRp << "\t" << dutyFloorNow << "\t"
            << dutyTwallNow << "\t" << dutyOmegaNow << "\t"
            << ((!dutyStateOn && dutyClosedParcel) ? dutyResidRelRp : 0.0)
            << endl;
    }
}


// ************************************************************************* //
