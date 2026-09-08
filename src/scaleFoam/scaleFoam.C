/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2017-2019,2022 OpenCFD Ltd.
    Copyright (C) 2026 Arvind Prakash Jay (modifications for scaleFoam)
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

Application
    scaleFoam

Group
    grpHeatTransferSolvers

Description
    Transient solver for buoyant fluid flow with conjugate heat transfer
    and passive species transport. Based on chtMultiRegionFoam with
    combustion, radiation, and MRF removed.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "turbulentFluidThermoModel.H"
#include "rhoThermo.H"
#include "fixedGradientFvPatchFields.H"
#include "zeroGradientFvPatchFields.H"
#include "inletOutletFvPatchFields.H"
#include "emptyFvPatch.H"
#include "regionProperties.H"
#include "compressibleCourantNo.H"
#include "solidRegionDiffNo.H"
#include "solidThermo.H"
#include "fvOptions.H"
#include "coordinateSystem.H"
#include "loopControl.H"
#include "PhreeqcRM.h"
#include "mappedPatchBase.H"
#include "uniformDimensionedFields.H"
#include "IFstream.H"
#include "Tuple2.H"
#include "findRefCell.H"
#include "fixedFluxPressureFvPatchScalarField.H"
#include "fluid/computeHexcess.H"
#include "fluid/stochasticOnset.H"
#include "scaleResistanceCoupledMixedFvPatchScalarField.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Transient solver for buoyant fluid flow with conjugate heat transfer"
        " and passive species transport."
    );

    #define NO_CONTROL
    #define CREATE_MESH createMeshesPostProcess.H
    #include "postProcess.H"

    #include "addCheckCaseOptions.H"
    #include "setRootCaseLists.H"
    #include "createTime.H"
    #include "createMeshes.H"
    #include "createFields.H"
    #include "initContinuityErrs.H"
    #include "createTimeControls.H"
    #include "readSolidTimeControls.H"
    #include "compressibleMultiRegionCourantNo.H"
    #include "solidRegionDiffusionNo.H"
    #include "setInitialMultiRegionDeltaT.H"

    #include "createCoupledRegions.H"

    // Chemistry interval: run PhreeqcRM every N flow timesteps
    label chemCounter = 0;

    // --- Fouling acceleration: adaptive macro-stepping (ADR-033) ---
    enum class FoulingPhase { NORMAL, MACRO_READY, EQUILIBRATING };
    FoulingPhase foulingPhase = FoulingPhase::NORMAL;

    bool foulingEnabled = false;
    scalar foulingTime = 0;
    scalar dtFoul = 0;
    scalar foulingEndTime = runTime.endTime().value();
    scalar nextFoulingWrite = 0;
    label  foulingMacroStepCount = 0;
    label  microStepsDone = 0;
    scalar microTimeAccum = 0;

    // The FLOW clock: the physical time the fast fields have actually been
    // integrated for.  It advances only inside equilibration windows and only
    // by the flow time step, while foulingTime advances only by macro-steps.
    // The two are reported side by side and never added; their ratio is the
    // speed-up.  Spec: the deposit macro-step specification section 2.
    scalar foulingFlowTime = 0;

    // The deposit ledger of the specification's section 3, per fluid region:
    // the moles laid on the wall by chemistry steps taken on the flow clock,
    // and the moles laid by macro-steps taken on the fouling clock.  Their sum
    // has to equal the moles the thickness field carries, and the check is
    // printed rather than asserted.  Both counters run whether acceleration is
    // enabled or not; with it disabled the macro counter stays at zero and
    // nothing else changes.
    scalarList foulingMacroMoles(fluidRegions.size(), scalar(0));
    scalarList depositMolesFlow(fluidRegions.size(), scalar(0));

    // The same two counters per cell, so that the ledger can be closed face by
    // face.  A global sum can hide two faces wrong in opposite directions.
    PtrList<scalarField> foulingMacroMolesCell(fluidRegions.size());
    PtrList<scalarField> depositMolesFlowCell(fluidRegions.size());
    // What the wall already carried when this run started.  A run restarted
    // from an earlier history begins with a deposit the counters above did not
    // book, so the ledger is closed on the CHANGE over this run.
    PtrList<scalarField> depositMoles0Cell(fluidRegions.size());
    forAll(fluidRegions, i)
    {
        foulingMacroMolesCell.set
        (
            i, new scalarField(fluidRegions[i].nCells(), 0.0)
        );
        depositMolesFlowCell.set
        (
            i, new scalarField(fluidRegions[i].nCells(), 0.0)
        );
        depositMoles0Cell.set
        (
            i, new scalarField(fluidRegions[i].nCells(), 0.0)
        );

        const volScalarField& scaleThick0 = scaleThicknessFluid[i];
        const fvBoundaryMesh& bMesh0 = fluidRegions[i].boundary();
        forAll(bMesh0, patchI)
        {
            const fvPatch& patch = bMesh0[patchI];
            if (!isA<mappedPatchBase>(patch.patch())) continue;

            const labelUList& wc = patch.faceCells();
            const scalarField& magSf = patch.magSf();
            forAll(wc, faceI)
            {
                const label cellI = wc[faceI];
                const scalar Vm = VmEffCellFluid[i][cellI];
                if (Vm > SMALL)
                {
                    depositMoles0Cell[i][cellI] +=
                        scaleThick0[cellI]*magSf[faceI]/Vm;
                }
            }
        }
    }

    // Convergence test that ends an equilibration window.  The window closes
    // when the plate-integrated deposition rate has stopped moving; the step
    // and time settings above become caps on it.
    scalar foulingEquilibrationTol = 0.0;   // 0 disables the test
    label  foulingEquilibrationCheck = 10;  // steps between comparisons
    label  foulingEquilibrationMinSteps = 0;
    scalar equilRatePrev = 0.0;
    scalar equilRateDrift = 0.0;
    bool   equilConverged = false;

    // A macro-step's report and its field write are taken at the END of the
    // equilibration window that follows it.  The deposit does not move inside
    // a window, so deferring costs nothing, and it makes every landing a state
    // in which the deposit and the fields it drives belong to one fouling time.
    bool foulingWritePending = false;
    bool foulingLogPending = false;

    // Offset of the macro-step write grid, so that landings can be placed on
    // the same times an unaccelerated run writes on and the comparison is
    // exact rather than interpolated.
    scalar foulingWriteOffset = 0.0;

    // CFL parameters
    scalar foulingMaxDeltaT = 3600.0;
    scalar foulingMaxDeltaScale = 5e-6;
    scalar foulingDeltaRef = 1e-6;
    scalar foulingStartTime = 200.0;
    scalar foulingEquilibrationTime = 20.0;
    label  foulingEquilibrationSteps = 200;
    scalar foulingWriteInterval = 21600.0;
    label  foulingReportInterval = 1;
    // The deposit conductivity and the molar volume are NOT owned here.  They
    // are read once, per fluid region, with the rest of the deposit basis in
    // fluid/createSpeciesFields.H (B-02).  foulingAcceleration/kappaScale is
    // kept as an accepted key so existing controlDicts parse, but it is only
    // checked against the one source and reported; the macro-step below uses
    // VmEffFluid[i] and nothing else.
    scalar foulingKappaScale = -1.0;      // -1 means "not set in controlDict"

    // --- Substrate settle: a phase before the first macro-step ----------
    // The macro-step advances the DEPOSIT clock; the substrate's own thermal
    // transient runs on the flow clock, which barely moves once acceleration
    // has begun.  A block that enters acceleration part-way through its
    // warm-up therefore never reaches steady state inside the run, and every
    // flux read from it is a warming block wearing the signature of a
    // deposit.  The settle phase integrates the energy equations of fluid and
    // solid on the flow clock with the geochemistry OFF until the
    // plate-integrated interface heat flux has stopped drifting.
    //
    // The species keep transporting while it runs: only the chemical source
    // term is absent, so the concentration boundary layer develops with the
    // thermal one.  Neither the deposit clock nor the induction clock moves,
    // because both are advanced inside fluid/phreeqcStep.H and that is what
    // is skipped.
    //
    // Spec: the substrate-settle specification
    bool   settleSubstrate = false;   // default false: every existing case
                                      // is byte-identical on this build
    scalar settleTolerance = 1e-4;
    label  settleCheckSteps = 50;
    scalar settleMaxTime = 3600.0;

    bool   foulingSettling = false;   // the settle phase is running now
    scalar settleElapsed = 0.0;       // flow seconds spent settling
    label  settleSteps = 0;           // flow steps spent settling
    scalar settleFluxQ = 0.0;         // set by solid/interfaceHeatFlux.H
    scalar settleFluxArea = 0.0;
    scalar settleFluxMean = 0.0;
    scalar settleFluxEntry = 0.0;     // the flux the phase started from
    scalar settleFluxPrev = 0.0;      // the previous drift sample
    scalar settleFluxLast = 0.0;      // the sample before the current one,
                                      // kept so a refusal can print the pair
    scalar settleFluxDrift = 0.0;
    label  settleSampleCount = 0;
    label  settleSampleSteps = 0;
    bool   settleDriftValid = false;
    bool   settleGuardPending = false;  // deferred to the first window
    bool   settleGuardDone = false;
    bool   settleHasInterface = false;
    autoPtr<OFstream> settleLogPtr;

    // Read foulingAcceleration dict if present
    if (runTime.controlDict().found("foulingAcceleration"))
    {
        const dictionary& fd =
            runTime.controlDict().subDict("foulingAcceleration");

        foulingEnabled = fd.getOrDefault<bool>("enabled", false);
        foulingMaxDeltaT = fd.getOrDefault<scalar>("maxDeltaT", 3600.0);
        foulingMaxDeltaScale = fd.getOrDefault<scalar>("maxDeltaScale", 5e-6);
        foulingDeltaRef = fd.getOrDefault<scalar>("deltaRef", 1e-6);
        foulingStartTime = fd.getOrDefault<scalar>("startTime", 200.0);
        foulingEquilibrationTime =
            fd.getOrDefault<scalar>("equilibrationTime", 20.0);
        foulingEquilibrationSteps =
            fd.getOrDefault<label>("equilibrationSteps", 200);
        foulingWriteInterval =
            fd.getOrDefault<scalar>("writeInterval", 21600.0);
        foulingReportInterval =
            fd.getOrDefault<label>("reportInterval", 1);
        foulingKappaScale = fd.getOrDefault<scalar>("kappaScale", -1.0);
        foulingWriteOffset = fd.getOrDefault<scalar>("writeOffset", 0.0);
        foulingEquilibrationTol =
            fd.getOrDefault<scalar>("equilibrationTolerance", 0.0);
        foulingEquilibrationCheck =
            fd.getOrDefault<label>("equilibrationCheckSteps", 10);
        foulingEquilibrationMinSteps =
            fd.getOrDefault<label>("equilibrationMinSteps", 0);

        // The settle phase is read whether acceleration is enabled or not: a
        // thick block warms on the flow clock in an unaccelerated run too.
        settleSubstrate = fd.getOrDefault<bool>("settleSubstrate", false);
        settleTolerance = fd.getOrDefault<scalar>("settleTolerance", 1e-4);
        settleCheckSteps = fd.getOrDefault<label>("settleCheckSteps", 50);
        settleMaxTime = fd.getOrDefault<scalar>("settleMaxTime", 3600.0);
    }

    // --- Substrate settle: start-up validation and the interface it reads --
    // The settle test is the plate-integrated flux on the SOLID side of the
    // coupled patches, so a case with no solid region on a coupled patch has
    // no substrate to settle and nothing to measure.
    forAll(solidRegions, i)
    {
        const fvBoundaryMesh& bMeshS = solidRegions[i].boundary();
        forAll(bMeshS, patchI)
        {
            if (isA<mappedPatchBase>(bMeshS[patchI].patch()))
            {
                settleHasInterface = true;
            }
        }
    }
    reduce(settleHasInterface, orOp<bool>());

    if (settleSubstrate)
    {
        if (!settleHasInterface)
        {
            FatalErrorInFunction
                << "foulingAcceleration.settleSubstrate is true, but no solid"
                << " region carries a coupled (mapped) patch." << nl
                << "    The settle phase measures the plate-integrated heat"
                << " flux on the solid side of the interface, so there is"
                << " nothing here to settle and nothing to measure." << nl
                << "    Set settleSubstrate false, or give the case a solid"
                << " region." << exit(FatalError);
        }
        if (settleCheckSteps < 1)
        {
            FatalErrorInFunction
                << "foulingAcceleration.settleCheckSteps = "
                << settleCheckSteps << "; it is a count of flow time steps"
                << " between drift samples and has to be at least 1."
                << exit(FatalError);
        }
        if (settleTolerance <= 0)
        {
            FatalErrorInFunction
                << "foulingAcceleration.settleTolerance = "
                << settleTolerance << "; the settle phase ends when the"
                << " relative drift of the interface flux falls BELOW this"
                << " value, so a value of zero or less never ends and the"
                << " phase would run to settleMaxTime every time." << nl
                << "    Leave it unset for the default of 1e-4."
                << exit(FatalError);
        }
        if (settleMaxTime <= 0)
        {
            FatalErrorInFunction
                << "foulingAcceleration.settleMaxTime = " << settleMaxTime
                << " s; it is the cap on the settle phase in seconds of flow"
                << " clock and has to be positive." << exit(FatalError);
        }

        foulingSettling = true;

        // The flux the phase starts from, measured before the first step, so
        // that the report can put entry beside exit.
        #include "interfaceHeatFlux.H"
        settleFluxEntry = settleFluxMean;

        settleLogPtr.reset
        (
            new OFstream(runTime.path()/"substrateSettle.dat")
        );
        settleLogPtr()
            << "# sample\tflowTime[s]\tsteps\tqInterface[W/m2]\t"
            << "Qinterface[W]\tdrift[-]" << endl;

        Info<< nl
            << "=== Substrate settle ENABLED ===" << nl
            << "  the energy equations of fluid and solid are integrated on"
            << " the flow clock" << nl
            << "  with the geochemistry off until the plate-integrated"
            << " interface heat flux" << nl
            << "  has stopped drifting." << nl
            << "  settleTolerance:   " << settleTolerance << nl
            << "  settleCheckSteps:  " << settleCheckSteps << nl
            << "  settleMaxTime:     " << settleMaxTime << " s" << nl
            << "  interface area:    " << settleFluxArea << " m2" << nl
            << "  interface flux at entry: " << settleFluxEntry
            << " W/m2" << nl
            << "================================" << nl << endl;
    }

    // --- A-29 guard 1 (SOW review F-6) ---
    // The fouling macro-step just below (MACRO_READY phase) advances
    // scaleThickness directly, bypassing fluid/scaleAccumulation.H and its
    // Kern-Seaton removal term entirely, and it never increments
    // scaleDeposited.  Under acceleration the removal closure is silently
    // off and the deposit-balance invariant
    // (thickness = deposited - removed, checked by U-7) is broken from the
    // first macro-step.  No case has ever run both; refuse to run rather
    // than emit a result that invariant would falsify.
    if (foulingEnabled)
    {
        forAll(fluidRegions, i)
        {
            if (kernSeatonKrFluid[i] > 0)
            {
                FatalErrorInFunction
                    << "foulingAcceleration.enabled is true and "
                    << "speciesProperties.kernSeatonKr = "
                    << kernSeatonKrFluid[i] << " > 0 in region "
                    << fluidRegions[i].name() << "." << nl
                    << "    The fouling macro-step advances scaleThickness "
                    << "directly and bypasses the Kern-Seaton removal term "
                    << "in fluid/scaleAccumulation.H, so the deposit "
                    << "balance (thickness = deposited - removed) is "
                    << "broken under acceleration.  The two features do "
                    << "not compose." << nl
                    << "    Set foulingAcceleration.enabled false, or "
                    << "kernSeatonKr 0, or run without acceleration."
                    << exit(FatalError);
            }
        }
    }

    // --- Guard: acceleration and the suspended phase do not compose --------
    // The macro-step advances the deposit on the fouling clock while the
    // suspended solid is advected on the real one, so the mass the wall hands
    // to the flow under acceleration is a factor dtFoul/deltaT away from the
    // mass the transport equation carries, and the species balance the closure
    // prints would not close.  No case runs both, and the run is refused here
    // so that a wrong balance never reaches a log.
    if (foulingEnabled)
    {
        forAll(fluidRegions, i)
        {
            if (suspendedActiveFluid[i]
             && (attachmentProbabilityFluid[i] < 1.0
              || attachmentSigmaFluid[i] > 0))
            {
                FatalErrorInFunction
                    << "foulingAcceleration.enabled is true together with a"
                    << " sticking fraction below one in region "
                    << fluidRegions[i].name() << " (attachmentProbability "
                    << attachmentProbabilityFluid[i] << ", attachmentSigma "
                    << attachmentSigmaFluid[i] << ")." << nl
                    << "    The macro-step advances the deposit on the fouling"
                    << " clock while the suspended solid is advected on the"
                    << " real one, so the species balance would not close."
                    << nl
                    << "    Set foulingAcceleration.enabled false, or"
                    << " attachmentProbability 1 with attachmentSigma 0."
                    << exit(FatalError);
            }
        }
    }

    // --- A-29 guard 2 (SOW review F-7, F-31) ---
    // kappaScale defaults to 2.19 W/(m.K) in three places that are never
    // reconciled: the scaleResistanceCoupledMixed boundary condition (acts
    // on interface heat), speciesProperties.kappaScale (acts on the
    // 'surface' chemistry-temperature correction), and
    // foulingAcceleration.kappaScale (acts on nothing but the Info banner
    // above).  This does not force them equal -- the BC and the chemistry
    // correction act on different physical quantities and unifying them is
    // a physics decision, not a diagnostic -- it only warns, naming every
    // value, so a disagreement is on the record rather than discovered
    // later.  speciesProperties.kappaScale is declared the value that
    // governs the chemistry, because it is upstream of every calibrated
    // rate.
    {
        const scalar kappaScaleTol = 1e-9;
        forAll(fluidRegions, i)
        {
            const volScalarField& T = thermoFluid[i].T();
            const scalar kappaSpecies = kappaScaleEffFluid[i];

            forAll(T.boundaryField(), patchI)
            {
                if
                (
                    isA<scaleResistanceCoupledMixedFvPatchScalarField>
                    (
                        T.boundaryField()[patchI]
                    )
                )
                {
                    const auto& scaleBC =
                        refCast
                        <
                            const scaleResistanceCoupledMixedFvPatchScalarField
                        >
                        (
                            T.boundaryField()[patchI]
                        );

                    const scalar kappaBC = scaleBC.kappaScale();

                    if (mag(kappaBC - kappaSpecies) > kappaScaleTol)
                    {
                        WarningInFunction
                            << "kappaScale disagreement on patch "
                            << T.boundaryField()[patchI].patch().name()
                            << " of region " << fluidRegions[i].name()
                            << ": boundary condition kappaScale = "
                            << kappaBC << " W/(m.K), "
                            << "speciesProperties.kappaScale = "
                            << kappaSpecies << " W/(m.K).  These act on "
                            << "different physics (interface heat flux vs. "
                            << "the 'surface' chemistry-temperature "
                            << "correction) and are never reconciled; "
                            << "speciesProperties.kappaScale is taken as "
                            << "the value that governs the chemistry."
                            << endl;
                    }

                    if
                    (
                        foulingEnabled
                     && mag(foulingKappaScale - kappaBC) > kappaScaleTol
                    )
                    {
                        WarningInFunction
                            << "kappaScale disagreement on patch "
                            << T.boundaryField()[patchI].patch().name()
                            << " of region " << fluidRegions[i].name()
                            << ": foulingAcceleration.kappaScale = "
                            << foulingKappaScale << " W/(m.K) (used only "
                            << "in the banner above; it acts on nothing), "
                            << "boundary condition kappaScale = " << kappaBC
                            << " W/(m.K)." << endl;
                    }
                }
            }
        }
    }

    // --- Intermittent duty: the schedule, the closed chamber and the
    // resume settle.  Read after the fouling and settle state above, because
    // the transition machinery reads both.  Absent, or disabled, and nothing
    // below is ever entered.  Spec: the duty-cycle specification
    #include "fluid/createDutyCycle.H"

    nextFoulingWrite = foulingWriteInterval;

    autoPtr<OFstream> foulingLogPtr;
    if (foulingEnabled)
    {
        foulingLogPtr.reset
        (
            new OFstream(runTime.path()/"foulingAcceleration.dat")
        );
        foulingLogPtr()
            << "# step\tfoulingTime[s]\tflowTime[s]\tdtFoul[s]\t"
            << "maxDelta[m]\tmeanDelta[m]\tmaxPrecipRate[mol/m3/s]\t"
            << "meanTfluidInterface[K]\tmeanTsolidInterface[K]\t"
            << "meanWallRowCa[mol/m3]\tequilSteps\tequilDrift[-]"
            << endl;

        Info<< nl
            << "=== Fouling Acceleration ENABLED (ADR-033) ===" << nl
            << "  startTime:          " << foulingStartTime << " s" << nl
            << "  maxDeltaT:          " << foulingMaxDeltaT << " s" << nl
            << "  maxDeltaScale:      " << foulingMaxDeltaScale << " m" << nl
            << "  deltaRef:           " << foulingDeltaRef << " m" << nl
            << "  equilibrationSteps: " << foulingEquilibrationSteps
            << "  (cap)" << nl
            << "  equilibrationTime:  " << foulingEquilibrationTime
            << " s  (cap)" << nl
            << "  equilibrationTolerance: " << foulingEquilibrationTol
            << (foulingEquilibrationTol > 0
                  ? "  (window closes on the settled rate)"
                  : "  (0: window runs to its cap)") << nl
            << "  equilibrationCheckSteps: " << foulingEquilibrationCheck << nl
            << "  equilibrationMinSteps:   "
            << foulingEquilibrationMinSteps << nl
            << "  writeInterval:      " << foulingWriteInterval << " s" << nl
            << "  writeOffset:        " << foulingWriteOffset << " s" << nl
            << "================================================" << nl
            << endl;

        // One source of truth for the deposit conductivity.  A controlDict
        // copy that disagrees with constant/<region>/speciesProperties is a
        // silent inconsistency, so it is named rather than used.  The basis
        // itself is printed by createSpeciesFields.H.
        if
        (
            foulingKappaScale > 0
         && mag(foulingKappaScale - kappaSolidFluid[0]) > 1e-10
        )
        {
            WarningInFunction
                << "controlDict foulingAcceleration/kappaScale = "
                << foulingKappaScale << " W/(m.K) disagrees with"
                << " constant/" << fluidRegions[0].name()
                << "/speciesProperties kappaScale = " << kappaSolidFluid[0]
                << " W/(m.K).  The speciesProperties entry is the one source"
                << " of truth and is the value used; the controlDict entry is"
                << " reported only.  Remove it or make the two agree." << endl;
        }
        Info<< endl;
    }

    while (runTime.run())
    {
        // === Fouling acceleration state machine (ADR-033) ===
        if (foulingEnabled)
        {
            // NORMAL → MACRO_READY: start macro-stepping
            if (foulingPhase == FoulingPhase::NORMAL
                && !foulingSettling
                && runTime.value() >= foulingStartTime)
            {
                // A substrate that is still warming is refused here, because
                // the macro-step advances the deposit clock and leaves the
                // block on the flow clock.  Spec:
                // the substrate-settle specification section 2.
                #include "substrateSettleGuard.H"

                foulingPhase = FoulingPhase::MACRO_READY;
                foulingTime = runTime.value();
                foulingEndTime =
                    runTime.controlDict().getOrDefault<scalar>
                    (
                        "endTime",
                        runTime.endTime().value()
                    );
                // Snap to the next point of the write grid.  The grid is
                // writeOffset + n*writeInterval, so a run restarted from an
                // unaccelerated history can land on exactly the times that
                // history was written at.  writeOffset defaults to zero, which
                // is the multiples-of-writeInterval grid used before.
                {
                    label n = label
                    (
                        (foulingTime - foulingWriteOffset)
                       / foulingWriteInterval
                    ) + 1;
                    nextFoulingWrite =
                        foulingWriteOffset + n * foulingWriteInterval;
                }
                runTime.setEndTime(GREAT);

                Info<< nl
                    << "*** Entering fouling macro-stepping at t = "
                    << foulingTime << " s ***" << nl
                    << "    Target foulingEndTime = "
                    << foulingEndTime << " s" << nl << endl;
            }

            // EQUILIBRATING → MACRO_READY: equilibration done
            if (foulingPhase == FoulingPhase::EQUILIBRATING)
            {
                microStepsDone++;
                microTimeAccum += runTime.deltaT().value();

                // The window closes when the deposition rate has settled.
                // The measure is the plate integral of the precipitation rate
                // over the wall cells, which is the quantity the macro-step
                // then integrates; its relative change over the last
                // equilibrationCheckSteps steps is the drift.  With the
                // tolerance at zero the test never fires and the window runs
                // to the step or time cap, which is the behaviour before this
                // key existed.
                equilConverged = false;
                if
                (
                    foulingEquilibrationTol > 0
                 && microStepsDone >= foulingEquilibrationMinSteps
                 && (microStepsDone % foulingEquilibrationCheck) == 0
                )
                {
                    scalar rateNow = 0.0;
                    forAll(fluidRegions, i)
                    {
                        const volScalarField& pr =
                            precipitationRateFluid[i];
                        const scalarField& Vc = fluidRegions[i].V();
                        forAll(pr, cellI)
                        {
                            rateNow += max(pr[cellI], 0.0)*Vc[cellI];
                        }
                    }
                    reduce(rateNow, sumOp<scalar>());

                    if (equilRatePrev > VSMALL)
                    {
                        equilRateDrift =
                            mag(rateNow - equilRatePrev)/equilRatePrev;
                        equilConverged =
                            (equilRateDrift < foulingEquilibrationTol);
                    }
                    equilRatePrev = rateNow;
                }

                if (microStepsDone >= foulingEquilibrationSteps
                    || microTimeAccum >= foulingEquilibrationTime
                    || equilConverged)
                {
                    foulingPhase = FoulingPhase::MACRO_READY;

                    // The deferred half of the substrate guard: a run that
                    // restarts at exactly its own startTime reaches the entry
                    // to MACRO_READY before it has taken a flow step, so the
                    // drift is formed here instead, on this window's steps.
                    if (settleGuardPending)
                    {
                        #include "substrateSettleGuard.H"

                        if (settleGuardPending && !settleGuardDone)
                        {
                            WarningInFunction
                                << "the substrate settle guard could not be"
                                << " formed: fewer than two interface-flux"
                                << " samples have been taken, because the"
                                << " first equilibration window is shorter"
                                << " than 2 x foulingAcceleration."
                                << "settleCheckSteps (" << settleCheckSteps
                                << " steps)." << nl
                                << "    Whether this run's substrate is"
                                << " settled has not been checked.  Set"
                                << " foulingAcceleration.settleSubstrate true,"
                                << " or lower settleCheckSteps." << endl;
                            settleGuardPending = false;
                            settleGuardDone = true;
                        }
                    }

                    Info<< "  Equilibration done: "
                        << microStepsDone << " steps, "
                        << microTimeAccum << " s, rate drift "
                        << equilRateDrift
                        << (equilConverged
                              ? "  (settled)"
                              : "  (cap reached)")
                        << nl << endl;

                    equilRatePrev = 0.0;

                    // The closed-parcel debit of the macro-step that opened
                    // this window.  Taken here, at the END of the window, so
                    // that the window's own draw on the flow clock is
                    // subtracted from it: over a phase the two telescope and
                    // the solution's total loss is exactly the deposit's
                    // total gain.  Spec:
                    // the duty-cycle specification section 4.2.
                    if (dutyDebitPending && dutyClosedParcel && !dutyStateOn)
                    {
                        forAll(fluidRegions, i)
                        {
                            #include "fluid/dutyParcelDebit.H"
                        }
                    }
                    dutyDebitPending = false;

                    // The macro-step that opened this window is reported and
                    // written now, with the fields it drives settled.
                    if (foulingLogPending && foulingLogPtr.valid())
                    {
                        #include "fluid/foulingMacroReport.H"
                    }
                    foulingLogPending = false;

                    if (foulingWritePending)
                    {
                        runTime.setTime(foulingTime, runTime.timeIndex());
                        runTime.writeNow();
                        Info<< "  *** Wrote fields at foulingTime = "
                            << foulingTime << " s ***" << endl;
                        // A landing forced by a duty transition is not on the
                        // write grid, so the grid only moves when the write
                        // was due on it.  Without the duty cycle this reads
                        // exactly as it did.
                        if (foulingTime >= nextFoulingWrite - SMALL)
                        {
                            nextFoulingWrite += foulingWriteInterval;
                        }
                        foulingWritePending = false;
                    }
                }
            }

        }
        // === End of the phase transitions taken before the duty step ===

        // The duty cycle's own transition.  Taken here, between the window
        // that has just closed and the macro-step that would open the next
        // one, so a transition never falls inside a window and the landing
        // written by the window above is the state at the transition.
        #include "fluid/dutyCycleStep.H"

        if (foulingEnabled)
        {
            // MACRO_READY: compute CFL, apply macro-step, write, equilibrate
            if (foulingPhase == FoulingPhase::MACRO_READY && !foulingSettling)
            {
                // Check termination
                if (foulingTime >= foulingEndTime - SMALL)
                {
                    // Final write at fouling end time
                    runTime.setTime(foulingTime, runTime.timeIndex());
                    runTime.writeNow();
                    Info<< nl
                        << "*** Fouling macro-stepping complete at "
                        << foulingTime << " s ("
                        << foulingMacroStepCount << " macro-steps) ***"
                        << nl
                        << "    fouling clock " << foulingTime
                        << " s, flow clock " << foulingFlowTime
                        << " s, ratio "
                        << (foulingFlowTime > SMALL
                              ? foulingTime/foulingFlowTime
                              : 0.0)
                        << nl << endl;
                    break;
                }

                // The reservoir balance and the macro-step compose only in
                // an off-phase, where the closed-parcel debit gives the
                // macro-step the draw it would otherwise not make.  In an
                // on-phase the inlet is open, the debit has no meaning, and
                // the start-up refusal that the duty cycle lifted applies
                // here instead.  Spec: section 4.4.
                if (dutyEnabled && dutyStateOn)
                {
                    forAll(fluidRegions, i)
                    {
                        if (reservoirVolumeFluid[i] > 0)
                        {
                            FatalErrorInFunction
                                << "reservoirVolume and foulingAcceleration "
                                << "cannot be used together.  The macro-step "
                                << "advances the deposit by a multiplier "
                                << "without drawing the matching calcium out "
                                << "of solution, so the circuit inventory "
                                << "would not close." << nl
                                << "    The duty cycle admits the pair in the "
                                << "'off' state only, where the chamber is a "
                                << "closed parcel and the debit supplies that "
                                << "draw.  This macro-step is in the 'on' "
                                << "state at " << foulingTime << " s, in "
                                << "region " << fluidRegions[i].name() << "."
                                << exit(FatalError);
                        }
                    }
                }

                // Compute adaptive macro-step
                #include "foulingPseudoCFL.H"

                // Cap to not overshoot end time or next write
                dtFoul = min(dtFoul, foulingEndTime - foulingTime);

                // A macro-step never crosses a duty transition: it steps
                // within a state and lands on the boundary.  Spec: 3.5.
                if (dutyEnabled && dutyNextTransition < GREAT)
                {
                    dtFoul = min
                    (
                        dtFoul,
                        max(dutyNextTransition - foulingTime, SMALL)
                    );
                }

                if (foulingTime + dtFoul > nextFoulingWrite - SMALL)
                {
                    dtFoul = nextFoulingWrite - foulingTime;
                    dtFoul = max(dtFoul, SMALL);
                }

                Info<< nl
                    << "--- Fouling macro-step "
                    << foulingMacroStepCount + 1
                    << ": dtFoul = " << dtFoul << " s"
                    << ", foulingTime " << foulingTime
                    << " -> " << foulingTime + dtFoul
                    << " s ---" << endl;

                // Apply macro-step to scale thickness (inline)
                forAll(fluidRegions, i)
                {
                    volScalarField& scaleThick =
                        scaleThicknessFluid[i];
                    volScalarField& scaleDep =
                        scaleDepositedFluid[i];
                    const volScalarField& precipRate =
                        precipitationRateFluid[i];
                    const fvBoundaryMesh& bMesh =
                        fluidRegions[i].boundary();

                    // What the deposit gains on this macro-step, in moles,
                    // for the species balance the closure prints.  Only the
                    // deterministic setting reaches here: a sticking fraction
                    // below one and acceleration are refused together at
                    // start-up, because the two clocks do not compose.
                    scalar macroReacted = 0.0;

                    forAll(bMesh, patchI)
                    {
                        const fvPatch& patch = bMesh[patchI];
                        if (!isA<mappedPatchBase>(patch.patch()))
                            continue;

                        const labelUList& wallCells =
                            patch.faceCells();
                        const scalarField& magSf = patch.magSf();

                        forAll(wallCells, faceI)
                        {
                            const label cellI = wallCells[faceI];
                            const scalar V =
                                fluidRegions[i].V()[cellI];
                            const scalar A = magSf[faceI];
                            const scalar m =
                                precipRate[cellI] * V * dtFoul;

                            if (m > 0 && A > SMALL)
                            {
                                // Same deposit basis as scaleAccumulation.H
                                const scalar dx =
                                    m * VmEffCellFluid[i][cellI] / A;
                                scaleThick[cellI] += dx;
                                // Gross deposition is booked as well, so the
                                // invariant U-7 checks
                                // (thickness = deposited - removed) holds
                                // across a macro-step.  Removal is refused
                                // together with acceleration at start-up, so
                                // scaleRemoved does not move here.
                                scaleDep[cellI] += dx;
                                macroReacted += m;
                                foulingMacroMoles[i] += m;
                                foulingMacroMolesCell[i][cellI] +=
                                    dx * A / VmEffCellFluid[i][cellI];
                            }

                            // Advance the induction clock across the
                            // macro-step.  foulingPseudoCFL.H limits dtFoul so
                            // that no face crosses Psi_f = 1 inside one
                            // macro-step, so the fraction added here is always
                            // less than the remainder.  Without this the front
                            // would freeze whenever acceleration is on.
                            if (inductionGateFluid[i])
                            {
                                scalar& psi =
                                    inductionProgressFluid[i][cellI];
                                const scalar tInd =
                                    inductionTimeFluid[i][cellI];
                                const bool socOn = stochasticOnsetFluid[i];
                                const scalar thresh = socOn
                                    ? onsetThresholdFluid[i][cellI]
                                    : 1.0;

                                if (psi < thresh && tInd > SMALL)
                                {
                                    // The clock is advanced in the FOULING
                                    // clock, which is the only time that
                                    // moves during a macro-step, and the
                                    // nucleation time is placed inside the
                                    // macro-step by the same crossing
                                    // fraction the chemistry step uses.  The
                                    // pseudo-CFL criterion bounds dtFoul by
                                    // the remaining progress, so the crossing
                                    // lands inside this step.
                                    const scalar dPsi = dtFoul/tInd;
                                    psi += dPsi;

                                    if (socOn && psi >= thresh)
                                    {
                                        const scalar openFrac =
                                            min((psi - thresh)/dPsi, 1.0);
                                        nucleationTimeFluid[i][cellI] =
                                            foulingTime
                                          + (1.0 - openFrac)*dtFoul;
                                    }
                                }

                                if (socOn)
                                {
                                    // The coverage is algebraic in the
                                    // nucleation time, so it advances across
                                    // a macro-step without any state of its
                                    // own.  The deposit increment above still
                                    // carries the coverage of the last
                                    // chemistry step, which is why no case
                                    // runs acceleration and this closure
                                    // together.
                                    coverageFluid[i][cellI] = socCoverage
                                    (
                                        foulingTime + dtFoul,
                                        nucleationTimeFluid[i][cellI],
                                        coverageTimeFluid[i],
                                        coverageExponentFluid[i]
                                    );
                                }
                            }
                        }
                    }
                    scaleThick.correctBoundaryConditions();
                    scaleDep.correctBoundaryConditions();

                    // The extent this macro-step booked, kept for the
                    // closed-parcel debit at the end of the window that
                    // follows.  Reduced here so both branches below read one
                    // number whether or not the suspended closure is on.
                    reduce(macroReacted, sumOp<scalar>());
                    if (dutyClosedParcel && !dutyStateOn)
                    {
                        dutyPendingExtentFluid[i] = macroReacted;
                        dutyDebitPending = true;
                    }

                    if (suspendedActiveFluid[i])
                    {
                        suspendedReactedFluid[i] += macroReacted;
                    }
                    if (inductionGateFluid[i])
                    {
                        inductionProgressFluid[i].correctBoundaryConditions();
                    }
                    if (stochasticOnsetFluid[i])
                    {
                        nucleationTimeFluid[i].correctBoundaryConditions();
                        coverageFluid[i].correctBoundaryConditions();
                    }

                    Info<< "  scaleThickness (macro-step): max="
                        << max(scaleThick).value() << " m" << endl;
                }

                // Advance fouling time
                foulingTime += dtFoul;
                foulingMacroStepCount++;

                // The report and the write of this macro-step are DEFERRED
                // to the end of the equilibration window below, so that the
                // fields they carry belong to this fouling time.  Written
                // here, the temperature field would still be the one that
                // belongs to the previous thickness and the fouling
                // resistance read from it would lag by one macro-step.
                // A landing is forced at every duty transition, so the state
                // at the transition is written before the state changes.
                const bool dutyLandingNow =
                    dutyEnabled
                 && (dutyNextTransition < GREAT)
                 && (foulingTime >= dutyNextTransition - SMALL);

                foulingLogPending =
                    (foulingMacroStepCount % foulingReportInterval == 0)
                 || dutyLandingNow;
                foulingWritePending =
                    (foulingTime >= nextFoulingWrite - SMALL)
                 || dutyLandingNow;


                // Transition to EQUILIBRATING
                foulingPhase = FoulingPhase::EQUILIBRATING;
                microStepsDone = 0;
                microTimeAccum = 0;
                chemCounter = 0;

                // Set runTime so micro-steps advance from foulingTime
                runTime.setTime
                (
                    foulingTime,
                    runTime.timeIndex() + 1
                );
            }
        }
        // === End fouling state machine ===

        #include "readTimeControls.H"
        #include "readSolidTimeControls.H"
        #include "readPIMPLEControls.H"

        #include "compressibleMultiRegionCourantNo.H"
        #include "solidRegionDiffusionNo.H"
        #include "setMultiRegionDeltaT.H"

        ++runTime;

        // Every iteration of this loop integrates the fast fields by one flow
        // time step, in whichever fouling phase.  That is the flow clock.
        if (foulingEnabled || dutyEnabled)
        {
            foulingFlowTime += runTime.deltaT().value();
        }

        // The settle phase is charged to the flow clock and to nothing else.
        if (foulingSettling)
        {
            settleSteps++;
            settleElapsed += runTime.deltaT().value();
        }

        Info<< "Time = " << runTime.timeName() << nl << endl;

        // --- Acceleration controls (re-read every timestep) ---
        const label chemistryInterval =
            runTime.controlDict().getOrDefault<label>
            (
                "chemistryInterval",
                1
            );

        const word splittingMethod =
            runTime.controlDict().getOrDefault<word>
            (
                "splittingMethod",
                "SNIA"
            );

        const bool strangSplitting = (splittingMethod == "Strang");

        // Determine if chemistry runs this timestep
        // (counter incremented here so solveFluid.H can see isChemStep)
        chemCounter++;

        // While the substrate settles, the geochemistry is off: no PhreeqcRM
        // call, no deposition sink, no advance of the deposit or the induction
        // clocks, all of which live inside fluid/phreeqcStep.H.  The species
        // keep transporting, because skipSpeciesInPIMPLE below is then false
        // and fluid/cEqn.H runs in the PIMPLE loop, so the concentration
        // boundary layer develops with the thermal one.
        // Spec: the substrate-settle specification section 2.
        if (foulingSettling)
        {
            chemCounter = 0;
        }
        const bool isChemStep =
            (!foulingSettling) && (chemCounter >= chemistryInterval);

        // Skip species transport in PIMPLE when Strang will handle it
        const bool skipSpeciesInPIMPLE = (strangSplitting && isChemStep);

        if (nOuterCorr != 1)
        {
            forAll(fluidRegions, i)
            {
                #include "storeOldFluidFields.H"
            }
        }

        // --- PIMPLE loop
        for (int oCorr=0; oCorr<nOuterCorr; ++oCorr)
        {
            const bool finalIter = (oCorr == nOuterCorr-1);

            forAll(fluidRegions, i)
            {
                fvMesh& mesh = fluidRegions[i];

                #include "readFluidMultiRegionPIMPLEControls.H"
                #include "setRegionFluidFields.H"
                #include "solveFluid.H"
            }

            forAll(solidRegions, i)
            {
                fvMesh& mesh = solidRegions[i];

                #include "readSolidMultiRegionPIMPLEControls.H"
                #include "setRegionSolidFields.H"
                #include "solveSolid.H"
            }

            if (coupled)
            {
                Info<< "\nSolving energy coupled regions " << endl;
                fvMatrixAssemblyPtr->solve();
                #include "correctThermos.H"

                forAll(fluidRegions, i)
                {
                    fvMesh& mesh = fluidRegions[i];

                    #include "readFluidMultiRegionPIMPLEControls.H"
                    #include "setRegionFluidFields.H"
                    if (!frozenFlow)
                    {
                        Info<< "\nSolving for fluid region "
                            << fluidRegions[i].name() << endl;
                        // --- PISO loop
                        for (int corr=0; corr<nCorr; corr++)
                        {
                            #include "pEqn.H"
                        }
                        turbulence.correct();
                    }

                    rho = thermo.rho();
                    Info<< "Min/max T:" << min(thermo.T()).value() << ' '
                        << max(thermo.T()).value() << endl;
                }

                fvMatrixAssemblyPtr->clear();
            }

            // Additional loops for energy solution only
            if (!oCorr && nOuterCorr > 1)
            {
                loopControl looping(runTime, pimple, "energyCoupling");

                while (looping.loop())
                {
                    Info<< nl << looping << nl;

                    forAll(fluidRegions, i)
                    {
                        fvMesh& mesh = fluidRegions[i];

                        Info<< "\nSolving for fluid region "
                            << fluidRegions[i].name() << endl;
                        #include "readFluidMultiRegionPIMPLEControls.H"
                        #include "setRegionFluidFields.H"
                        frozenFlow = true;
                        #include "solveFluid.H"
                    }

                    forAll(solidRegions, i)
                    {
                        fvMesh& mesh = solidRegions[i];

                        Info<< "\nSolving for solid region "
                            << solidRegions[i].name() << endl;
                        #include "readSolidMultiRegionPIMPLEControls.H"
                        #include "setRegionSolidFields.H"
                        #include "solveSolid.H"
                    }

                    if (coupled)
                    {
                        Info<< "\nSolving energy coupled regions " << endl;
                        fvMatrixAssemblyPtr->solve();
                        #include "correctThermos.H"

                        forAll(fluidRegions, i)
                        {
                            #include "setRegionFluidFields.H"
                            rho = thermo.rho();
                        }

                        fvMatrixAssemblyPtr->clear();
                    }
                }
            }
        }

        // --- Chemistry step (after all PIMPLE iterations) ---
        if (isChemStep)
        {
            // Accumulated time since last chemistry call
            const scalar chemDt =
                chemCounter * runTime.deltaT().value();

            // The splitting scheme is the case's choice and is the same in
            // every fouling phase.  This branch used to be disabled while the
            // solver was equilibrating, which forced SNIA there.  That was the
            // cause of the 3 September collapse: skipSpeciesInPIMPLE above is
            // formed from strangSplitting alone, so with Strang at
            // chemistryInterval 1 the PIMPLE loop left the species to a branch
            // that was not taken, and fluid/cEqn.H ran nowhere at all.  Every
            // equilibration window then applied the geochemical sink to a wall
            // row that received no advective or diffusive resupply, the wall
            // row bled down from window to window, and the rate fell with
            // (Omega - 1)^n.  The reset of ADR-018 had hidden it by
            // re-supplying the row after each chemistry call; on the
            // transported basis of ADR-086 the depletion persists.
            // Diagnosis and evidence:
            // the deposit macro-step specification section 4.
            if (strangSplitting)
            {
                Info<< "Strang splitting: T(dt/2) -> C(dt) -> T(dt/2)"
                    << endl;

                // Save full deltaT
                const scalar dtFull = runTime.deltaT().value();

                // --- First half transport step (species only) ---
                const_cast<Time&>(runTime).setDeltaT(0.5 * dtFull);

                forAll(fluidRegions, i)
                {
                    fvMesh& mesh = fluidRegions[i];
                    #include "setRegionFluidFields.H"
                    const bool finalIter = true;
                    #include "cEqn.H"

                    // Update oldTime so second half-step advances
                    // from post-transport state, not start of timestep
                    forAll(speciesFluid[i], j)
                    {
                        speciesFluid[i][j].oldTime() = speciesFluid[i][j];
                    }
                    if (suspendedActiveFluid[i])
                    {
                        suspendedSolidFluid[i].oldTime() =
                            suspendedSolidFluid[i];
                    }
                }

                // --- Full chemistry step ---
                // A region on the thermal deposition model takes the same
                // slot: the deposit is advanced from a closed expression in
                // the deposit-surface temperature and PhreeqcRM is not
                // called.  No species field changes there, so the two
                // half transport steps around it are a full transport step.
                // Spec: the front-migration specification
                forAll(fluidRegions, i)
                {
                    if (depositionThermalFluid[i])
                    {
                        #include "thermalDeposition.H"
                    }
                    else
                    {
                        #include "phreeqcStep.H"
                    }
                    #include "omegaSurrogate.H"
                    #include "conservationCheck.H"

                    // Update oldTime after chemistry modification
                    forAll(speciesFluid[i], j)
                    {
                        speciesFluid[i][j].oldTime() = speciesFluid[i][j];
                    }
                    if (suspendedActiveFluid[i])
                    {
                        suspendedSolidFluid[i].oldTime() =
                            suspendedSolidFluid[i];
                    }
                }

                // --- Second half transport step (species only) ---
                forAll(fluidRegions, i)
                {
                    fvMesh& mesh = fluidRegions[i];
                    #include "setRegionFluidFields.H"
                    const bool finalIter = true;
                    #include "cEqn.H"
                }

                // Restore full deltaT
                const_cast<Time&>(runTime).setDeltaT(dtFull);
            }
            else
            {
                // SNIA: transport already done in PIMPLE, just chemistry
                forAll(fluidRegions, i)
                {
                    if (depositionThermalFluid[i])
                    {
                        #include "thermalDeposition.H"
                    }
                    else
                    {
                        #include "phreeqcStep.H"
                    }
                    #include "omegaSurrogate.H"
                    #include "conservationCheck.H"
                }
            }

            chemCounter = 0;
        }

        // --- Substrate settle: sample the interface flux and test it ------
        // Sampled while the settle phase runs, and while acceleration is on so
        // that the guard at the entry to MACRO_READY has a drift to judge.  It
        // reads the solid side of the coupled patches and changes no field.
        if ((foulingSettling || foulingEnabled) && settleHasInterface)
        {
            settleSampleSteps++;

            if ((settleSampleSteps % settleCheckSteps) == 0)
            {
                #include "interfaceHeatFlux.H"

                if (settleSampleCount >= 1)
                {
                    settleFluxDrift =
                        mag(settleFluxMean - settleFluxPrev)
                       /max(mag(settleFluxPrev), VSMALL);
                    settleFluxLast = settleFluxPrev;
                    settleDriftValid = true;
                }
                settleFluxPrev = settleFluxMean;
                settleSampleCount++;

                if (foulingSettling && settleLogPtr.valid())
                {
                    settleLogPtr()
                        << settleSampleCount << "\t"
                        << settleElapsed << "\t"
                        << settleSteps << "\t"
                        << settleFluxMean << "\t"
                        << settleFluxQ << "\t"
                        << (settleDriftValid ? settleFluxDrift : -1.0)
                        << endl;
                }
            }
        }

        // --- The velocity test the resume settle adds --------------------
        // A flow that has decayed to rest has to be rebuilt, and the
        // interface flux can settle before the velocity field has, so the
        // resume settle waits for the momentum equation's initial residual as
        // well.  Sampled every step, and not believed until the window has run
        // at least one check interval, so a residual that happens to be small
        // on the first step cannot end the window.
        if (dutyResumeSettling)
        {
            dutyUResidual = 0.0;
            forAll(fluidRegions, i)
            {
                dutyUResidual = max(dutyUResidual, UResidualFluid[i]);
            }
            reduce(dutyUResidual, maxOp<scalar>());
            dutyUResidualValid = (settleSteps >= settleCheckSteps);
        }

        if (foulingSettling)
        {
            // With no solid region on a coupled patch there is no interface
            // flux to judge, which only happens on a resume settle: the
            // substrate settle refuses that case at start-up.
            const bool fluxSettledNow =
                (!settleHasInterface)
             || (settleDriftValid && settleFluxDrift < settleTolerance);
            const bool uSettledNow =
                (!dutyResumeSettling)
             || (dutyUResidualValid && dutyUResidual < dutySettleUTol);
            const bool settledNow = fluxSettledNow && uSettledNow;
            const bool cappedNow = (settleElapsed >= settleMaxTime - SMALL);

            if (settledNow || cappedNow)
            {
                // Take the flux at this instant, so that the exit value the
                // report carries is the state the production phase inherits
                // rather than the last periodic sample.
                #include "interfaceHeatFlux.H"

                foulingSettling = false;
                chemCounter = 0;

                if (dutyResumeSettling)
                {
                    // The case's own frozenFlow returns with the chemistry.
                    forAll(fluidRegions, i)
                    {
                        dutySolveFlowFluid[i] = false;
                    }
                }

                Info<< nl
                    << (dutyResumeSettling
                          ? "*** Duty-cycle resume settle complete at t = "
                          : "*** Substrate settle complete at t = ")
                    << runTime.value() << " s ***" << nl
                    << "    duration              " << settleElapsed
                    << " s of flow clock, " << settleSteps << " steps" << nl
                    << "    interface flux entry  " << settleFluxEntry
                    << " W/m2" << nl
                    << "    interface flux exit   " << settleFluxMean
                    << " W/m2  (" << settleFluxQ << " W over "
                    << settleFluxArea << " m2)" << nl
                    << "    drift at exit         " << settleFluxDrift
                    << "  (tolerance " << settleTolerance << " over "
                    << settleCheckSteps << " steps)" << nl
                    << "    ended on              "
                    << (settledNow
                          ? "the settled flux"
                          : "the settleMaxTime cap")
                    << nl << endl;

                if (settleLogPtr.valid())
                {
                    settleLogPtr()
                        << "# settle complete at flowTime " << settleElapsed
                        << " s, " << settleSteps << " steps; flux "
                        << settleFluxEntry << " -> " << settleFluxMean
                        << " W/m2; drift " << settleFluxDrift
                        << "; ended on "
                        << (settledNow ? "the settled flux" : "the cap")
                        << endl;
                }

                if (cappedNow && !settledNow)
                {
                    WarningInFunction
                        << "the "
                        << (dutyResumeSettling
                              ? "duty-cycle resume settle"
                              : "substrate settle")
                        << " phase ended on its settleMaxTime cap of "
                        << settleMaxTime
                        << " s with the interface-flux drift still at "
                        << settleFluxDrift << " against a tolerance of "
                        << settleTolerance
                        << (dutyResumeSettling
                              ? ", and the momentum residual at "
                              : ".")
                        << nl;
                    if (dutyResumeSettling)
                    {
                        WarningInFunction
                            << "    momentum initial residual "
                            << dutyUResidual << " against a tolerance of "
                            << dutySettleUTol << "; the one that failed is"
                            << " the one still above its tolerance." << nl;
                    }
                    WarningInFunction
                        << "    Every flux read from what follows carries an"
                        << " unsettled field.  Raise settleMaxTime." << endl;
                }

                if (dutyResumeSettling)
                {
                    Info<< "    momentum initial residual "
                        << dutyUResidual << "  (tolerance "
                        << dutySettleUTol << ")" << nl << endl;
                    dutyResumeSettling = false;
                }
            }
        }

        // Write control: suppress during equilibration (macro-step handles writes)
        if (foulingPhase != FoulingPhase::EQUILIBRATING)
        {
            runTime.write();
        }

        runTime.printExecutionTime(Info);
    }

    if (foulingSettling)
    {
        WarningInFunction
            << "the run reached its endTime while the substrate settle phase"
            << " was still running: " << settleElapsed << " s of flow clock,"
            << " interface-flux drift " << settleFluxDrift
            << " against a tolerance of " << settleTolerance << "." << nl
            << "    No chemistry was run at all, so this run carries no"
            << " deposit.  Give the run a longer endTime." << endl;
    }

    // The last duty phase, closed on whatever clock the run stopped at.
    if (dutyEnabled)
    {
        const scalar dutyPhaseEndRp =
            (foulingEnabled && foulingPhase != FoulingPhase::NORMAL)
          ? foulingTime
          : runTime.value();

        #include "fluid/dutyPhaseReport.H"
    }

    // The deposit ledger.  Written only when acceleration is enabled, so that
    // an unaccelerated run's output is untouched.
    if (foulingEnabled)
    {
        #include "fluid/foulingDepositLedger.H"
    }

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
