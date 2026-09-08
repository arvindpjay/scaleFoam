/*---------------------------------------------------------------------------*\
    Open a duty phase: remember what the chamber held when it started.
    scaleFoam, GPL-3 or later; Copyright (C) 2026 Arvind Prakash Jay.
    Spec: the duty-cycle specification section 3.6.
\*---------------------------------------------------------------------------*/

{
    #include "dutyChamberState.H"

    dutyPhaseNinEntry = dutyNinNow;
    dutyPhaseNdepEntry = dutyNdepNow;
    dutyPhaseDebit = 0.0;
    dutyPhaseExpectedDraw = 0.0;
    dutyPhaseCount++;

    Info<< nl
        << "--- Duty phase " << dutyPhaseCount << ": '"
        << (dutyStateOn ? "on" : "off") << "' from " << dutyPhaseStart
        << " s ---" << nl
        << "    " << dutyInventorySpecies << " in the chamber at entry  "
        << dutyPhaseNinEntry << " mol" << nl
        << "    deposit at entry                 " << dutyPhaseNdepEntry
        << " mol" << nl << endl;
}


// ************************************************************************* //
