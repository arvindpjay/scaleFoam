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
#include "regionProperties.H"
#include "compressibleCourantNo.H"
#include "solidRegionDiffNo.H"
#include "solidThermo.H"
#include "fvOptions.H"
#include "coordinateSystem.H"
#include "loopControl.H"
#include "PhreeqcRM.h"
#include "mappedPatchBase.H"
#include "fluid/computeHexcess.H"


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

    // CFL parameters
    scalar foulingMaxDeltaT = 3600.0;
    scalar foulingMaxDeltaScale = 5e-6;
    scalar foulingDeltaRef = 1e-6;
    scalar foulingStartTime = 200.0;
    scalar foulingEquilibrationTime = 20.0;
    label  foulingEquilibrationSteps = 200;
    scalar foulingWriteInterval = 21600.0;
    label  foulingReportInterval = 1;
    scalar foulingKappaScale = 2.19;
    const scalar Vm_calcite = 36.93e-6;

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
        foulingKappaScale = fd.getOrDefault<scalar>("kappaScale", 2.19);
    }

    nextFoulingWrite = foulingWriteInterval;

    autoPtr<OFstream> foulingLogPtr;
    if (foulingEnabled)
    {
        foulingLogPtr.reset
        (
            new OFstream(runTime.path()/"foulingAcceleration.dat")
        );
        foulingLogPtr()
            << "# step\tfoulingTime[s]\tdtFoul[s]\t"
            << "maxDelta[m]\tmaxPrecipRate[mol/m3/s]"
            << endl;

        Info<< nl
            << "=== Fouling Acceleration ENABLED (ADR-033) ===" << nl
            << "  startTime:          " << foulingStartTime << " s" << nl
            << "  maxDeltaT:          " << foulingMaxDeltaT << " s" << nl
            << "  maxDeltaScale:      " << foulingMaxDeltaScale << " m" << nl
            << "  deltaRef:           " << foulingDeltaRef << " m" << nl
            << "  equilibrationSteps: " << foulingEquilibrationSteps << nl
            << "  equilibrationTime:  " << foulingEquilibrationTime << " s" << nl
            << "  writeInterval:      " << foulingWriteInterval << " s" << nl
            << "  kappaScale:         " << foulingKappaScale << " W/(m.K)" << nl
            << "================================================" << nl
            << endl;
    }

    while (runTime.run())
    {
        // === Fouling acceleration state machine (ADR-033) ===
        if (foulingEnabled)
        {
            // NORMAL → MACRO_READY: start macro-stepping
            if (foulingPhase == FoulingPhase::NORMAL
                && runTime.value() >= foulingStartTime)
            {
                foulingPhase = FoulingPhase::MACRO_READY;
                foulingTime = runTime.value();
                foulingEndTime =
                    runTime.controlDict().getOrDefault<scalar>
                    (
                        "endTime",
                        runTime.endTime().value()
                    );
                // Snap to next multiple of writeInterval from t=0
                {
                    label n = label(foulingTime / foulingWriteInterval) + 1;
                    nextFoulingWrite = n * foulingWriteInterval;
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

                if (microStepsDone >= foulingEquilibrationSteps
                    || microTimeAccum >= foulingEquilibrationTime)
                {
                    foulingPhase = FoulingPhase::MACRO_READY;

                    Info<< "  Equilibration done: "
                        << microStepsDone << " steps, "
                        << microTimeAccum << " s" << nl << endl;
                }
            }

            // MACRO_READY: compute CFL, apply macro-step, write, equilibrate
            if (foulingPhase == FoulingPhase::MACRO_READY)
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
                        << nl << endl;
                    break;
                }

                // Compute adaptive macro-step
                #include "foulingPseudoCFL.H"

                // Cap to not overshoot end time or next write
                dtFoul = min(dtFoul, foulingEndTime - foulingTime);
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
                    const volScalarField& precipRate =
                        precipitationRateFluid[i];
                    const fvBoundaryMesh& bMesh =
                        fluidRegions[i].boundary();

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
                                scaleThick[cellI] +=
                                    m * Vm_calcite / A;
                            }
                        }
                    }
                    scaleThick.correctBoundaryConditions();

                    Info<< "  scaleThickness (macro-step): max="
                        << max(scaleThick).value() << " m" << endl;
                }

                // Advance fouling time
                foulingTime += dtFoul;
                foulingMacroStepCount++;

                // Log to file
                if (foulingLogPtr.valid()
                    && (foulingMacroStepCount % foulingReportInterval
                        == 0))
                {
                    scalar maxDelta = 0;
                    scalar maxRate = 0;
                    forAll(fluidRegions, i)
                    {
                        maxDelta = max
                        (
                            maxDelta,
                            max(scaleThicknessFluid[i]).value()
                        );
                        maxRate = max
                        (
                            maxRate,
                            max(precipitationRateFluid[i]).value()
                        );
                    }
                    foulingLogPtr()
                        << foulingMacroStepCount << "\t"
                        << foulingTime << "\t"
                        << dtFoul << "\t"
                        << maxDelta << "\t"
                        << maxRate << endl;
                }

                // Write if fouling time crossed write boundary
                if (foulingTime >= nextFoulingWrite - SMALL)
                {
                    runTime.setTime
                    (
                        foulingTime,
                        runTime.timeIndex()
                    );
                    runTime.writeNow();
                    Info<< "  *** Wrote fields at foulingTime = "
                        << foulingTime << " s ***" << endl;

                    nextFoulingWrite += foulingWriteInterval;
                }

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
        const bool isChemStep = (chemCounter >= chemistryInterval);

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

            // Force SNIA during equilibration (ADR-033)
            if (strangSplitting
                && foulingPhase != FoulingPhase::EQUILIBRATING)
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
                }

                // --- Full chemistry step ---
                forAll(fluidRegions, i)
                {
                    #include "phreeqcStep.H"
                    #include "conservationCheck.H"

                    // Update oldTime after chemistry modification
                    forAll(speciesFluid[i], j)
                    {
                        speciesFluid[i][j].oldTime() = speciesFluid[i][j];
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
                    #include "phreeqcStep.H"
                    #include "conservationCheck.H"
                }
            }

            chemCounter = 0;
        }

        // Write control: suppress during equilibration (macro-step handles writes)
        if (foulingPhase != FoulingPhase::EQUILIBRATING)
        {
            runTime.write();
        }

        runTime.printExecutionTime(Info);
    }

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
