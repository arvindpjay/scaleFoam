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
    The intermittent-duty schedule: its state, its dictionary, its checks and
    the conditions it holds so it can put them back.

    THE PROBLEM.  A small instantaneous heater spends most of its life with the
    draw shut, and when the draw ends the chamber holds hot water against the
    sheath at zero shear, which the regime map makes the transport-limited
    corner with the shortest induction.  Predicting a cycled test needs a run
    that can stop and restart the draw, hold the chamber closed while it is
    stopped, and settle the flow again when it restarts.

    THE DICTIONARY.  A dutyCycle sub-dictionary of system/controlDict.  Absent,
    or enabled false, and nothing here happens: every existing case is
    byte-identical on this build.

        dutyCycle
        {
            enabled             true;       // default false
            schedule
            (
                (0      on)
                (600    off)
                (4200   on)
            );
            inletPatches        (inlet);    // default (inlet)
            outletPatches       (outlet);   // default (outlet)
            closeOutlet         true;       // default true
            settleOnResume      true;       // default true
            settleUTolerance    1e-4;       // default 1e-4
            closedParcel        true;       // default false
            parcelStepFraction  0.005;      // default 0.005
            inventorySpecies    C_Ca;       // default C_Ca
        }

    Spec: the duty-cycle specification
\*---------------------------------------------------------------------------*/

// --- The schedule and the switches ------------------------------------------
bool   dutyEnabled = false;
bool   dutyCloseOutlet = true;
bool   dutySettleOnResume = true;
scalar dutySettleUTol = 1e-4;
bool   dutyClosedParcel = false;
scalar dutyParcelStepFraction = 0.005;
word   dutyInventorySpecies("C_Ca");

List<Tuple2<scalar, word>> dutySchedule;
label  dutyIndex = 0;             // the entry of the schedule now in force
bool   dutyStateOn = true;        // false in an off-phase
scalar dutyNextTransition = GREAT;

// The resume settle: the same phase the substrate settle runs, entered again
// when the draw restarts, with a velocity test added to its flux-drift test.
bool   dutyResumeSettling = false;
scalar dutyUResidual = 0.0;
bool   dutyUResidualValid = false;

// The phase accounting of the report.
scalar dutyPhaseStart = 0.0;
scalar dutyPhaseFlowStart = 0.0;
label  dutyPhaseCount = 0;
scalar dutyPhaseNinEntry = 0.0;   // dissolved inventory of the named species
scalar dutyPhaseNdepEntry = 0.0;  // deposit moles
scalar dutyPhaseDebit = 0.0;      // moles the parcel debit removed this phase
// What the DEPOSIT says the solution should have lost over this phase:
// rho_j times the reaction extent, accumulated step by step and macro-step by
// macro-step.  The phase report puts it beside what the chamber's own field
// sum says the solution DID lose.  The two agreeing is the closed parcel's
// ledger; they disagree if a macro-step books deposit without its debit, if a
// debit is the wrong size, or if anything crosses the closed ends.
scalar dutyPhaseExpectedDraw = 0.0;
autoPtr<OFstream> dutyLogPtr;

// Per fluid region: the patches, and clones of the conditions the case
// declared on them, so that what is restored is exactly what it asked for.
List<labelList> dutyInletIDsFluid(fluidRegions.size());
List<labelList> dutyOutletIDsFluid(fluidRegions.size());
List<bool> dutyHasKFluid(fluidRegions.size(), false);
List<bool> dutyHasOmegaFluid(fluidRegions.size(), false);
List<label> dutyInventoryIndexFluid(fluidRegions.size(), -1);

PtrList<PtrList<fvPatchVectorField>> dutyUStore(fluidRegions.size());
PtrList<PtrList<fvPatchScalarField>> dutyTStore(fluidRegions.size());
PtrList<PtrList<fvPatchScalarField>> dutyHeStore(fluidRegions.size());
PtrList<PtrList<fvPatchScalarField>> dutyKStore(fluidRegions.size());
PtrList<PtrList<fvPatchScalarField>> dutyOmStore(fluidRegions.size());
PtrList<PtrList<PtrList<fvPatchScalarField>>> dutySpStore(fluidRegions.size());
PtrList<PtrList<fvPatchVectorField>> dutyUOutStore(fluidRegions.size());
PtrList<PtrList<fvPatchScalarField>> dutyPOutStore(fluidRegions.size());

// --- The closed-parcel accounting (feature 3) --------------------------------
// rho_j is the moles of species j the solution loses per mole of reaction
// extent, measured on the solution side every chemistry step so that a scaled
// KINETICS -formula coefficient cannot make it wrong.  D_j is what the
// equilibration window has already drawn on the flow clock, which the
// macro-step's debit then completes rather than repeats.
PtrList<scalarList> dutyRhoFluid(fluidRegions.size());
PtrList<scalarList> dutyDrawWinFluid(fluidRegions.size());
PtrList<scalarList> dutyNpreFluid(fluidRegions.size());
List<scalar> dutyExtentChemFluid(fluidRegions.size(), 0.0);
// The extent a macro-step booked, waiting for the debit at the end of the
// window that follows it, and the flag that says one is waiting.
List<scalar> dutyPendingExtentFluid(fluidRegions.size(), 0.0);
bool dutyDebitPending = false;

// The running chamber state, assigned by fluid/dutyChamberState.H and read by
// the phase report.  Declared once here because the report is taken in more
// than one place.
scalar dutyNinNow = 0.0;
scalar dutyNdepNow = 0.0;
scalar dutyTwallNow = 0.0;
scalar dutyOmegaNow = 0.0;
scalar dutyFloorNow = 0.0;

if (runTime.controlDict().found("dutyCycle"))
{
    const dictionary& dcd = runTime.controlDict().subDict("dutyCycle");

    dutyEnabled = dcd.getOrDefault<bool>("enabled", false);
    dutyCloseOutlet = dcd.getOrDefault<bool>("closeOutlet", true);
    dutySettleOnResume = dcd.getOrDefault<bool>("settleOnResume", true);
    dutySettleUTol = dcd.getOrDefault<scalar>("settleUTolerance", 1e-4);
    dutyClosedParcel = dcd.getOrDefault<bool>("closedParcel", false);
    dutyParcelStepFraction =
        dcd.getOrDefault<scalar>("parcelStepFraction", 0.005);
    dutyInventorySpecies =
        dcd.getOrDefault<word>("inventorySpecies", word("C_Ca"));

    if (dutyEnabled)
    {
        dcd.readEntry("schedule", dutySchedule);

        if (dutySchedule.empty())
        {
            FatalErrorInFunction
                << "dutyCycle.schedule is empty.  It is the list of (time,"
                << " state) pairs the run follows and needs at least one"
                << " entry, whose state is the state the run starts in."
                << exit(FatalError);
        }

        forAll(dutySchedule, n)
        {
            const word& st = dutySchedule[n].second();
            if (st != "on" && st != "off")
            {
                FatalErrorInFunction
                    << "dutyCycle.schedule entry " << n << " names the state '"
                    << st << "'.  The only states are 'on' (the draw is"
                    << " running and the case's own inlet conditions apply)"
                    << " and 'off' (the draw has stopped and the chamber is"
                    << " closed)." << exit(FatalError);
            }
            if (n > 0)
            {
                if (dutySchedule[n].first() <= dutySchedule[n-1].first())
                {
                    FatalErrorInFunction
                        << "dutyCycle.schedule times must increase; entry "
                        << n << " is at " << dutySchedule[n].first()
                        << " s and entry " << n-1 << " at "
                        << dutySchedule[n-1].first() << " s."
                        << exit(FatalError);
                }
                if (st == dutySchedule[n-1].second())
                {
                    FatalErrorInFunction
                        << "dutyCycle.schedule entries " << n-1 << " and "
                        << n << " both name the state '" << st
                        << "'.  A schedule entry is a TRANSITION, so two"
                        << " consecutive entries cannot hold the same state:"
                        << " the second would be a landing that changes"
                        << " nothing." << exit(FatalError);
                }
            }
        }

        if (dutySchedule[0].first() > runTime.value() + SMALL)
        {
            FatalErrorInFunction
                << "dutyCycle.schedule starts at "
                << dutySchedule[0].first() << " s and the run starts at "
                << runTime.value() << " s, so the state the run begins in is"
                << " undefined.  Give the schedule a first entry at or before"
                << " the start time." << exit(FatalError);
        }

        if (dutyParcelStepFraction <= 0 || dutyParcelStepFraction >= 1)
        {
            FatalErrorInFunction
                << "dutyCycle.parcelStepFraction = "
                << dutyParcelStepFraction << "; it is the largest share of"
                << " the chamber's remaining inventory one macro-step is"
                << " allowed to remove and has to lie strictly between zero"
                << " and one.  Leave it unset for the default of 0.005,"
                << " which the unit case calibrated: at 0.05 the off-phase"
                << " deposit overshoots the closed-parcel maximum by 20 %,"
                << " and at 0.005 it lands at 0.91 of it."
                << exit(FatalError);
        }

        if (dutySettleUTol <= 0)
        {
            FatalErrorInFunction
                << "dutyCycle.settleUTolerance = " << dutySettleUTol
                << "; it is the momentum equation's initial residual the"
                << " resume settle waits for, so a value of zero or less is"
                << " never reached and the settle would always end on its"
                << " cap." << exit(FatalError);
        }
    }
}

if (dutyEnabled)
{
    // The state the run starts in, and the transition that ends it.
    dutyIndex = 0;
    forAll(dutySchedule, n)
    {
        if (dutySchedule[n].first() <= runTime.value() + SMALL)
        {
            dutyIndex = n;
        }
    }
    dutyStateOn = (dutySchedule[dutyIndex].second() == "on");
    dutyNextTransition =
        (dutyIndex + 1 < dutySchedule.size())
      ? dutySchedule[dutyIndex + 1].first()
      : GREAT;

    forAll(fluidRegions, i)
    {
        fvMesh& meshD = fluidRegions[i];

        const wordList inNames =
            runTime.controlDict().subDict("dutyCycle")
                .getOrDefault<wordList>("inletPatches", wordList(1, word("inlet")));
        const wordList outNames =
            runTime.controlDict().subDict("dutyCycle")
                .getOrDefault<wordList>("outletPatches", wordList(1, word("outlet")));

        labelList inIDs(inNames.size(), -1);
        forAll(inNames, k)
        {
            inIDs[k] = meshD.boundaryMesh().findPatchID(inNames[k]);
            if (inIDs[k] < 0)
            {
                FatalErrorInFunction
                    << "dutyCycle.inletPatches names patch '" << inNames[k]
                    << "', which region " << meshD.name() << " does not have."
                    << exit(FatalError);
            }
        }
        labelList outIDs(outNames.size(), -1);
        forAll(outNames, k)
        {
            outIDs[k] = meshD.boundaryMesh().findPatchID(outNames[k]);
            if (outIDs[k] < 0)
            {
                FatalErrorInFunction
                    << "dutyCycle.outletPatches names patch '" << outNames[k]
                    << "', which region " << meshD.name() << " does not have."
                    << exit(FatalError);
            }
        }
        dutyInletIDsFluid[i] = inIDs;
        dutyOutletIDsFluid[i] = outIDs;

        dutyHasKFluid[i] = meshD.foundObject<volScalarField>("k");
        dutyHasOmegaFluid[i] = meshD.foundObject<volScalarField>("omega");

        // The species whose inventory the phase report carries.
        forAll(speciesNamesFluid[i], j)
        {
            if (speciesNamesFluid[i][j] == dutyInventorySpecies)
            {
                dutyInventoryIndexFluid[i] = j;
            }
        }
        if (dutyInventoryIndexFluid[i] < 0)
        {
            FatalErrorInFunction
                << "dutyCycle.inventorySpecies is '" << dutyInventorySpecies
                << "' and region " << meshD.name() << " transports "
                << speciesNamesFluid[i] << "." << nl
                << "    It is the species whose dissolved inventory the"
                << " phase report puts beside the deposit, so it has to be"
                << " one the case transports." << exit(FatalError);
        }

        // Clone what the case declared, once.
        volVectorField& Ud = UFluid[i];
        volScalarField& pRghD = p_rghFluid[i];
        volScalarField& Td = thermoFluid[i].T();
        volScalarField& heD = thermoFluid[i].he();

        dutyUStore.set(i, new PtrList<fvPatchVectorField>(inIDs.size()));
        dutyTStore.set(i, new PtrList<fvPatchScalarField>(inIDs.size()));
        dutyHeStore.set(i, new PtrList<fvPatchScalarField>(inIDs.size()));
        dutyKStore.set(i, new PtrList<fvPatchScalarField>(inIDs.size()));
        dutyOmStore.set(i, new PtrList<fvPatchScalarField>(inIDs.size()));
        dutySpStore.set
        (
            i, new PtrList<PtrList<fvPatchScalarField>>(speciesFluid[i].size())
        );
        forAll(speciesFluid[i], j)
        {
            dutySpStore[i].set
            (
                j, new PtrList<fvPatchScalarField>(inIDs.size())
            );
        }
        dutyUOutStore.set(i, new PtrList<fvPatchVectorField>(outIDs.size()));
        dutyPOutStore.set(i, new PtrList<fvPatchScalarField>(outIDs.size()));

        forAll(inIDs, k)
        {
            dutyUStore[i].set(k, Ud.boundaryField()[inIDs[k]].clone().ptr());
            dutyTStore[i].set(k, Td.boundaryField()[inIDs[k]].clone().ptr());
            dutyHeStore[i].set(k, heD.boundaryField()[inIDs[k]].clone().ptr());
            forAll(speciesFluid[i], j)
            {
                dutySpStore[i][j].set
                (
                    k,
                    speciesFluid[i][j].boundaryField()[inIDs[k]].clone().ptr()
                );
            }
            if (dutyHasKFluid[i])
            {
                dutyKStore[i].set
                (
                    k,
                    meshD.lookupObject<volScalarField>("k")
                        .boundaryField()[inIDs[k]].clone().ptr()
                );
            }
            if (dutyHasOmegaFluid[i])
            {
                dutyOmStore[i].set
                (
                    k,
                    meshD.lookupObject<volScalarField>("omega")
                        .boundaryField()[inIDs[k]].clone().ptr()
                );
            }
        }
        forAll(outIDs, k)
        {
            dutyUOutStore[i].set
            (
                k, Ud.boundaryField()[outIDs[k]].clone().ptr()
            );
            dutyPOutStore[i].set
            (
                k, pRghD.boundaryField()[outIDs[k]].clone().ptr()
            );
        }

        // The pressure reference.  Closing the outlet removes the only
        // fixed-value pressure condition the case has, so the pressure
        // equation needs a reference cell in the off-phase.  It is set here,
        // unconditionally, because a reference read at start-up and never
        // used costs nothing and a reference missing at the first off-phase
        // is a singular matrix a long way into a run.
        if (dutyCloseOutlet)
        {
            const dictionary& pimpleDictD =
                meshD.solutionDict().subDict("PIMPLE");

            if
            (
                !pimpleDictD.found("pRefCell")
             && !pimpleDictD.found("pRefPoint")
            )
            {
                FatalErrorInFunction
                    << "dutyCycle closes the outlet of region "
                    << meshD.name() << " in every off-phase, which leaves the"
                    << " pressure equation with no fixed value anywhere and"
                    << " therefore singular." << nl
                    << "    Give the region's PIMPLE dictionary a pRefCell (or"
                    << " pRefPoint) and a pRefValue, or set"
                    << " dutyCycle.closeOutlet false and accept that the"
                    << " chamber is closed to species and heat but not to"
                    << " flow." << exit(FatalError);
            }

            setRefCell
            (
                thermoFluid[i].p(),
                p_rghFluid[i],
                pimpleDictD,
                pRefCellFluid[i],
                pRefValueFluid[i],
                true                    // force: the off-phase will need it
            );
        }

        // The parcel accounting.
        const label nsD = speciesFluid[i].size();
        dutyRhoFluid.set(i, new scalarList(nsD, 0.0));
        dutyDrawWinFluid.set(i, new scalarList(nsD, 0.0));
        dutyNpreFluid.set(i, new scalarList(nsD, 0.0));
    }

    dutyLogPtr.reset(new OFstream(runTime.path()/"dutyCycle.dat"));
    dutyLogPtr()
        << "# phase\tstate\ttStart[s]\ttEnd[s]\tduration[s]\tflowTime[s]\t"
        << "N_" << dutyInventorySpecies << "_entry[mol]\t"
        << "N_" << dutyInventorySpecies << "_exit[mol]\t"
        << "Ndeposit[mol]\tfloorFraction[-]\tTwallMean[K]\tOmegaMean[-]\t"
        << "parcelResidual[-]" << endl;

    Info<< nl
        << "=== Duty cycle ENABLED ===" << nl
        << "  schedule:" << nl;
    forAll(dutySchedule, n)
    {
        Info<< "    " << dutySchedule[n].first() << " s  "
            << dutySchedule[n].second() << nl;
    }
    Info<< "  starts in the '" << (dutyStateOn ? "on" : "off")
        << "' state; next transition at " << dutyNextTransition << " s" << nl
        << "  closeOutlet:       " << Switch(dutyCloseOutlet) << nl
        << "  settleOnResume:    " << Switch(dutySettleOnResume)
        << "  (settleUTolerance " << dutySettleUTol << ")" << nl
        << "  closedParcel:      " << Switch(dutyClosedParcel)
        << "  (parcelStepFraction " << dutyParcelStepFraction << ")" << nl
        << "  inventorySpecies:  " << dutyInventorySpecies << nl
        << "  In an off-phase the inlet velocity is zero, the inlet species"
        << " and temperature are" << nl
        << "  zero-gradient, the outlet is closed, and the case's frozenFlow"
        << " is suspended so" << nl
        << "  the momentum, pressure, energy, turbulence and species equations"
        << " all run." << nl
        << "  Spec: the duty-cycle specification" << nl
        << "===============================================" << nl << endl;

    // If the run starts in the off state, close the chamber before the first
    // step rather than one step into it.
    if (!dutyStateOn)
    {
        const bool dutyApplyOff = true;
        forAll(fluidRegions, i)
        {
            #include "dutyApplyState.H"
            dutySolveFlowFluid[i] = true;
        }
        Info<< "  Duty cycle: the run starts closed; the chamber is shut at "
            << runTime.value() << " s" << nl << endl;
    }

    dutyPhaseStart = runTime.value();
    dutyPhaseFlowStart = 0.0;
    #include "dutyPhaseOpen.H"
}


// ************************************************************************* //
