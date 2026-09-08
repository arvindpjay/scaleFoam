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
    This file is part of scaleFoam.  scaleFoam is free software under the GNU
    General Public License, version 3 or later; see fluid/createDutyCycle.H.

Description
    The duty-cycle transition: read the clock, and if the schedule says the
    state changes here, close the phase, swap the boundary conditions, and open
    the next one.

    WHICH CLOCK.  With the macro-step running, the FOULING clock, because that
    is the physical time the deposit is being advanced through.  Otherwise the
    run time.  The settle and equilibration windows spend flow clock and no
    duty clock, exactly as they spend no fouling clock.

    WHEN A TRANSITION IS ALLOWED.  Only between windows, at a MACRO_READY
    point, and never while a settle is running.  The macro-step is capped so
    that it lands exactly on the transition (scaleFoam.C), and the landing's
    report and field write are flushed by the equilibration window that follows
    it, before this file is reached.  So the state at the transition is on disk
    before the state changes.

    WHAT HAPPENS ON EACH KIND OF TRANSITION.

      on -> off   the chamber is shut (fluid/dutyApplyState.H), the case's
                  frozenFlow is suspended so the velocity field can decay, and
                  one equilibration window is forced before the next macro-step
                  so that the first step of the off-phase is never taken on
                  fast fields that still carry the draw.

      off -> on   the case's own inlet and outlet conditions are restored and a
                  SETTLE WINDOW runs on the flow clock with the chemistry off,
                  reusing the substrate settle phase unchanged and adding a
                  velocity test to its interface-flux drift test, because a
                  flow that has decayed to rest has to be rebuilt and the flux
                  can settle before the velocity field has.

    Spec: the duty-cycle specification sections 3.2, 3.4 and 3.5.
\*---------------------------------------------------------------------------*/

if
(
    dutyEnabled
 && !foulingSettling
 && (dutyIndex + 1 < dutySchedule.size())
 && (!foulingEnabled || foulingPhase != FoulingPhase::EQUILIBRATING)
)
{
    const scalar dutyNowSt =
        (foulingEnabled && foulingPhase != FoulingPhase::NORMAL)
      ? foulingTime
      : runTime.value();

    if (dutyNowSt >= dutyNextTransition - SMALL)
    {
        const scalar dutyPhaseEndRp = dutyNextTransition;

        #include "dutyPhaseReport.H"

        dutyIndex++;
        dutyStateOn = (dutySchedule[dutyIndex].second() == "on");
        dutyNextTransition =
            (dutyIndex + 1 < dutySchedule.size())
          ? dutySchedule[dutyIndex + 1].first()
          : GREAT;

        Info<< "*** Duty cycle: the draw goes "
            << (dutyStateOn ? "ON" : "OFF") << " at " << dutyPhaseEndRp
            << " s of the duty clock ***" << nl << endl;

        {
            const bool dutyApplyOff = !dutyStateOn;
            forAll(fluidRegions, i)
            {
                #include "dutyApplyState.H"
                dutySolveFlowFluid[i] = !dutyStateOn;
            }
        }

        if (!dutyStateOn)
        {
            // Going off.  The parcel's accumulators start clean: nothing the
            // on-phase drew belongs to the closed chamber's books.
            forAll(fluidRegions, i)
            {
                dutyPendingExtentFluid[i] = 0.0;
                forAll(dutyDrawWinFluid[i], j)
                {
                    dutyDrawWinFluid[i][j] = 0.0;
                }
            }
            dutyDebitPending = false;

            // Force one equilibration window before the next
            // macro-step, so the deposit is never advanced from a rate the
            // draw was still setting.
            if (foulingEnabled && foulingPhase == FoulingPhase::MACRO_READY)
            {
                foulingPhase = FoulingPhase::EQUILIBRATING;
                microStepsDone = 0;
                microTimeAccum = 0;
                chemCounter = 0;
                equilRatePrev = 0.0;
            }
        }
        else if (dutySettleOnResume)
        {
            // Coming back on.  Rebuild the flow before the chemistry resumes.
            foulingSettling = true;
            dutyResumeSettling = true;
            settleElapsed = 0.0;
            settleSteps = 0;
            settleSampleCount = 0;
            settleSampleSteps = 0;
            settleDriftValid = false;
            settleFluxDrift = GREAT;
            dutyUResidualValid = false;
            dutyUResidual = GREAT;
            chemCounter = 0;

            forAll(fluidRegions, i)
            {
                dutySolveFlowFluid[i] = true;
            }

            if (settleHasInterface)
            {
                #include "interfaceHeatFlux.H"
                settleFluxEntry = settleFluxMean;
            }

            if (!settleLogPtr.valid())
            {
                settleLogPtr.reset
                (
                    new OFstream(runTime.path()/"substrateSettle.dat")
                );
                settleLogPtr()
                    << "# sample\tflowTime[s]\tsteps\tqInterface[W/m2]\t"
                    << "Qinterface[W]\tdrift[-]" << endl;
            }

            Info<< "  Duty cycle: settling the flow before the chemistry"
                << " resumes." << nl
                << "    interface flux at entry " << settleFluxEntry
                << " W/m2" << nl
                << "    the window ends when the flux drift is below "
                << settleTolerance << " AND the momentum equation's initial"
                << " residual is below " << dutySettleUTol << nl
                << "    cap " << settleMaxTime << " s of flow clock"
                << nl << endl;
        }

        dutyPhaseStart = dutyPhaseEndRp;
        dutyPhaseFlowStart = foulingFlowTime;

        #include "dutyPhaseOpen.H"
    }
}


// ************************************************************************* //
