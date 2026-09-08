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
    SNIA pack / react / unpack cycle against PhreeqcRM, with optional
    Strang splitting.
\*---------------------------------------------------------------------------*/

// SNIA chemistry step: pack OF -> PhreeqcRM, RunCells, unpack PhreeqcRM -> OF
// Called once per timestep after all PIMPLE iterations complete
//
// When a chemistry zone is active (chemistryDepth > 0 or chemistryLayers > 0),
// only near-wall cells are processed by PhreeqcRM.
// chemCellMap maps local PhreeqcRM index -> global OF cell index.
{
    const fvMesh& regionMesh = fluidRegions[i];
    const label nxyz = regionMesh.cells().size();
    PhreeqcRM& phreeqc = phreeqcFluid[i];
    std::vector<double>& c = phreeqcConcFluid[i];
    const labelList& speciesToPhreeqc = speciesToPhreeqcFluid[i];
    PtrList<volScalarField>& species = speciesFluid[i];
    const wordList& speciesNames = speciesNamesFluid[i];

    // Chemistry zone references
    const label nChemCells = nChemCellsFluid[i];
    const labelList& chemCellMap = chemCellMapFluid[i];

    Info<< "PhreeqcRM chemistry step for region "
        << regionMesh.name()
        << " (" << nChemCells << "/" << nxyz << " cells)" << endl;

    // --- CONDITIONAL CHEMISTRY: identify active cells ---
    const scalar chemThreshold =
        regionMesh.time().controlDict().getOrDefault<scalar>
        (
            "chemThreshold",
            0.0
        );

    // --- A-29 guard 4 (SOW review F-22) ---
    // chemThreshold skips PACKING a cell whose species changed by less than
    // the threshold, but the UNPACK below writes every zone cell back
    // unconditionally, so the packing skip buys only some PhreeqcRM
    // convergence work; it does not preserve a sub-threshold transport
    // change, which is what the key's name implies it would do.  Warn
    // once per include site rather than deprecating the key outright: it
    // still does something (the pack skip), and no accepted case sets it.
    {
        static bool chemThresholdWarned = false;
        if (chemThreshold > 0 && !chemThresholdWarned)
        {
            WarningInFunction
                << "'chemThreshold' is deprecated: it skips PACKING a "
                << "zone cell whose species changed by less than "
                << chemThreshold << ", but the UNPACK after RunCells "
                << "writes the reacted value back into every zone cell "
                << "unconditionally, so a transport-only change to a "
                << "skipped cell is overwritten by PhreeqcRM's answer on "
                << "the same call it was meant to survive.  The key only "
                << "reduces work inside PhreeqcRM; it does not preserve "
                << "sub-threshold cells." << endl;
            chemThresholdWarned = true;
        }
    }

    volScalarField& chemActive = chemistryActiveFluid[i];
    label nActive = nChemCells;

    if (chemThreshold > 0)
    {
        chemActive = 0.0;

        for (label localI = 0; localI < nChemCells; localI++)
        {
            const label globalI = chemCellMap[localI];
            scalar maxRelChange = 0;

            forAll(speciesNames, j)
            {
                if (speciesToPhreeqc[j] >= 0)
                {
                    const label compIdx = speciesToPhreeqc[j];
                    // Previous value in mol/L (still in c from last call)
                    const scalar C_prev = c[compIdx * nChemCells + localI];
                    // Current value in mol/L
                    const scalar C_curr = species[j][globalI] / 1000.0;

                    maxRelChange = max
                    (
                        maxRelChange,
                        mag(C_curr - C_prev)
                      / max(mag(C_prev), SMALL)
                    );
                }
            }

            if (maxRelChange >= chemThreshold)
            {
                chemActive[globalI] = 1.0;
            }
        }

        nActive = 0;
        for (label localI = 0; localI < nChemCells; localI++)
        {
            if (chemActive[chemCellMap[localI]] > 0.5) nActive++;
        }

        Info<< "  Active chemistry cells: " << nActive << "/" << nChemCells
            << " (" << 100.0 * scalar(nActive) / scalar(nChemCells) << "%)"
            << endl;
    }

    // --- PACK: OF species fields (mol/m3) -> PhreeqcRM array (mol/L) ---
    // For inactive cells (chemThreshold > 0 && chemActive == 0),
    // keep previous c values — PhreeqcRM sees no change, converges fast
    forAll(speciesNames, j)
    {
        if (speciesToPhreeqc[j] >= 0)
        {
            const label compIdx = speciesToPhreeqc[j];
            const volScalarField& Cj = species[j];

            for (label localI = 0; localI < nChemCells; localI++)
            {
                const label globalI = chemCellMap[localI];
                if (chemThreshold <= 0 || chemActive[globalI] > 0.5)
                {
                    c[compIdx * nChemCells + localI] = Cj[globalI] / 1000.0;
                }
            }
        }
    }

    // --- RESET non-transported components (H, H2O, O, Charge) ---
    // Only active for kineticsWallOnly cases (long-duration fouling runs).
    // Prevents O-drift from CaCO3 precipitation (3 O per formula unit).
    if (hDriftFixActiveFluid[i])
    {
        const volScalarField& T = thermoFluid[i].T();
        const std::vector<double>& refConc = nonTransportedRefConc[i];

        for (label localI = 0; localI < nChemCells; localI++)
        {
            const label globalI = chemCellMap[localI];

            if (hCompIdx[i] >= 0)
            {
                scalar Ca_cell = (caCompIdx[i] >= 0)
                    ? c[caCompIdx[i]*nChemCells + localI] : 0.0;
                scalar C_cell = (cCompIdx[i] >= 0)
                    ? c[cCompIdx[i]*nChemCells + localI] : 0.0;
                scalar Na_cell = (naCompIdx[i] >= 0)
                    ? c[naCompIdx[i]*nChemCells + localI] : 0.0;
                scalar Cl_cell = (clCompIdx[i] >= 0)
                    ? c[clCompIdx[i]*nChemCells + localI] : 0.0;

                scalar H_ideal = computeIdealHexcess(
                    T[globalI], Ca_cell, C_cell, Na_cell, Cl_cell,
                    eqCoeffsFluid[i]);

                c[hCompIdx[i]*nChemCells + localI] =
                    H_ideal * hCorrectionFluid[i];
            }
            if (h2oCompIdx[i] >= 0 && waterInventoryResetFluid[i])
                c[h2oCompIdx[i]*nChemCells + localI] =
                    refConc[1*nChemCells + localI];
            if (oCompIdx[i] >= 0)
                c[oCompIdx[i]*nChemCells + localI] =
                    refConc[2*nChemCells + localI];
            if (chargeCompIdx[i] >= 0)
                c[chargeCompIdx[i]*nChemCells + localI] =
                    refConc[3*nChemCells + localI];
        }
    }

    // --- PACK: Temperature (K -> °C) and Pressure (Pa -> atm) ---
    // Surface temperature model: subtract ΔT across scale for wall cells
    // T_surface = T_wall - q'' × δ / κ_scale  (ADR-026).
    // Declared here rather than inside the block below because the induction
    // gate needs the same chemistry temperature the rate law is given, and
    // recomputing it there would duplicate the loop for no change in value.
    // On a bare face δ = 0, so this correction is zero and the gate is
    // insensitive to the chemistryTemperature switch.
    scalarField chemTCorr(regionMesh.nCells(), 0.0);
    {
        const volScalarField& T = thermoFluid[i].T();
        const volScalarField& p = thermoFluid[i].p();
        std::vector<double> temperature(nChemCells);
        std::vector<double> pressure(nChemCells);

        if (chemTempModelFluid[i] == "surface")
        {
            const volScalarField& scaleThick = scaleThicknessFluid[i];
            const fvBoundaryMesh& bMesh = regionMesh.boundary();
            const tmp<volScalarField> tkappa = thermoFluid[i].kappa();
            const volScalarField& kappa = tkappa();

            forAll(bMesh, patchI)
            {
                const fvPatch& patch = bMesh[patchI];
                if (!isA<mappedPatchBase>(patch.patch())) continue;

                const labelUList& wallCells = patch.faceCells();
                const scalarField snGradT =
                    T.boundaryField()[patchI].snGrad();
                const scalarField kappaPatch(
                    kappa.boundaryField()[patchI].patchInternalField()
                );

                forAll(wallCells, faceI)
                {
                    const label cellI = wallCells[faceI];
                    const scalar delta = scaleThick[cellI];
                    if (delta > SMALL)
                    {
                        scalar qFlux =
                            kappaPatch[faceI] * snGradT[faceI];
                        chemTCorr[cellI] =
                            qFlux * delta
                          / depositKappaEffFieldFluid[i][cellI];
                    }
                }
            }
        }

        for (label localI = 0; localI < nChemCells; localI++)
        {
            const label globalI = chemCellMap[localI];
            temperature[localI] =
                T[globalI] - chemTCorr[globalI] - 273.15;
            pressure[localI] = p[globalI] / 101325.0;
        }

        phreeqc.SetTemperature(temperature);
        phreeqc.SetPressure(pressure);

        Info<< "  T range: [" << min(T).value() - 273.15 << ", "
            << max(T).value() - 273.15 << "] degC" << endl;
    }

    // --- INDUCTION GATE: snapshot the packed state -------------------------
    // The gate (B-03) suppresses the reaction on a wall face that is still
    // bare by restoring the packed totals after RunCells.  PhreeqcRM has no
    // per-cell kinetic-parameter setter, so the RATES block cannot be gated
    // from here; suppressing at unpack is exact because the ADR-018 drift
    // reset above rebuilds every non-transported component from the restored
    // Ca and C each step (which is why the gate demands kineticsWallOnly).
    // Spec: the induction-gate specification
    const bool gateOn = inductionGateFluid[i];
    // The wall-shear residence-time factor (M4) scales the reaction extent at
    // the same place and by the same machinery, so the two share the snapshot
    // and the factor field below.  Spec:
    // the shear-factor specification
    const bool shearOn = shearFactorFluid[i];
    // The wall-shear term on the induction time (M3) reads the same tau_w and
    // acts on t_ind inside the gate, so it needs the shared field but adds no
    // factor of its own to gateFactor.  Spec:
    // the onset-shear specification
    const bool indShearOn = gateOn && inductionShearOnFluid[i];
    const bool wallShearNeeded = shearOn || indShearOn;
    // A-30: the per-cell area-to-volume correction rides the same kept-fraction
    // path as the gate and the shear factor, so it turns that path on.
    const bool avPerCellOn = avPerCellOnFluid[i];
    const bool extentScaleOn = gateOn || shearOn || avPerCellOn;
    std::vector<double> cPreChem;
    // Fraction of this chemistry step's reaction that is kept in each zone
    // cell.  Unity everywhere unless the gate or the shear factor is on;
    // cells without KINETICS stay 1.
    scalarField gateFactor(extentScaleOn ? nChemCells : 0, 1.0);
    if (extentScaleOn)
    {
        cPreChem = c;
    }

    // --- RESERVOIR BALANCE: snapshot the dissolved inventory ---------------
    // The reservoir sink is measured on the SOLUTION side, as the change in
    // sum(C_j V_cell) across the PhreeqcRM call, so that a scaled KINETICS
    // -formula coefficient cannot make it wrong.  This is the "before" half.
    // Spec: the reservoir-balance specification
    const bool reservoirOn = (reservoirVolumeFluid[i] > 0);
    if (reservoirOn)
    {
        scalarList& NfluidPreChem = reservoirNfluidPreChemFluid[i];
        forAll(speciesNames, j)
        {
            NfluidPreChem[j] =
                gSum(speciesFluid[i][j].primitiveField()*regionMesh.V());
        }
    }

    // --- CLOSED PARCEL: the same snapshot, for the duty cycle's debit ------
    // Measured on the solution side for the same reason, and taken here so
    // that the two are formed from one state.  Spec:
    // the duty-cycle specification section 4.2.
    if (dutyClosedParcel)
    {
        scalarList& NpreDuty = dutyNpreFluid[i];
        forAll(speciesNames, j)
        {
            NpreDuty[j] =
                gSum(speciesFluid[i][j].primitiveField()*regionMesh.V());
        }
    }

    // --- SET state for chemistry calculation ---
    // chemDt is set in scaleFoam.C: accumulated dt over chemistryInterval steps
    phreeqc.SetConcentrations(c);
    phreeqc.SetTimeStep(chemDt);
    phreeqc.SetTime(runTime.value());

    // --- RUN: Chemistry (equilibrium or kinetic) ---
    IRM_RESULT status = phreeqc.RunCells();
    if (status < 0)
    {
        FatalErrorInFunction
            << "PhreeqcRM: RunCells failed at time "
            << runTime.timeName()
            << exit(FatalError);
    }

    // --- RETRIEVE the reacted concentrations (written to the fields below,
    // after the gate factor is known) ---
    status = phreeqc.GetConcentrations(c);

    // --- SELECTED OUTPUT: Extract SI, Omega, pH, and the kinetic reaction
    // extent of the modelled mineral (F-18: the phase name is the key
    // phreeqcMineral, default Calcite, so the headings below are built
    // rather than written out) ---
    {
        const word& mineral = phreeqcMineralFluid[i];
        const std::string siHeading = "si_" + mineral;
        const std::string kHeading = "k_" + mineral;
        const std::string kinHeading = "KIN_" + mineral;

        phreeqc.SetCurrentSelectedOutputUserNumber(1);

        const int ncol = phreeqc.GetSelectedOutputColumnCount();
        const int nrow = phreeqc.GetSelectedOutputRowCount();

        if (ncol > 0 && nrow > 0)
        {
            std::vector<double> so;
            phreeqc.GetSelectedOutput(so);

            // Identify column indices from headings
            int colSI = -1;
            int colOmega = -1;
            int colpH = -1;
            int colKCalcite = -1;

            for (int col = 0; col < ncol; col++)
            {
                std::string heading;
                phreeqc.GetSelectedOutputHeading(col, heading);

                if (heading == siHeading) colSI = col;
                else if (heading == "Omega") colOmega = col;
                else if (heading == "pH_out") colpH = col;
                else if (heading == kHeading) colKCalcite = col;
                // Also check USER_PUNCH heading
                else if (heading == kinHeading && colKCalcite < 0)
                {
                    colKCalcite = col;
                }
            }

            volScalarField& SI = SIcalciteFluid[i];
            volScalarField& Omega = OmegaFluid[i];
            volScalarField& pH = pHFluid[i];
            volScalarField& precipRate = precipitationRateFluid[i];
            volScalarField& calcMoles = calciteMolesFluid[i];
            scalarField& calcMolesPrev = calciteMolesPrevFluid[i];
            scalarField& inductionDiscarded = inductionDiscardedFluid[i];

            for (label localI = 0; localI < nChemCells; localI++)
            {
                const label globalI = chemCellMap[localI];

                if (colSI >= 0)
                {
                    SI[globalI] = so[colSI * nrow + localI];
                }
                if (colOmega >= 0)
                {
                    Omega[globalI] = so[colOmega * nrow + localI];
                }
                if (colpH >= 0)
                {
                    pH[globalI] = so[colpH * nrow + localI];
                }
            }

            // The sticking fraction and the suspended source it feeds.  Both
            // are inert when the closure is off, and the source is rebuilt
            // from zero each chemistry step so that a face that has stopped
            // reacting stops feeding the flow.
            const bool suspOn = suspendedActiveFluid[i];
            const volScalarField& etaField = attachmentEfficiencyFluid[i];
            scalar reactedStep = 0.0;
            scalar producedStep = 0.0;
            if (suspOn)
            {
                suspendedSourceFluid[i] ==
                    dimensionedScalar("z", dimMoles/dimVolume/dimTime, 0.0);
            }
            scalarField& suspSrc =
                suspOn
              ? suspendedSourceFluid[i].primitiveFieldRef()
              : precipRate.primitiveFieldRef();
            scalarField& cpField =
                suspOn
              ? suspendedSolidFluid[i].primitiveFieldRef()
              : precipRate.primitiveFieldRef();

            // --- WALL SHEAR: one field, read by every closure that needs it
            // Formed before the gate, because the gate's shear term on the
            // induction time reads it, and shared with the growth-rate factor
            // below so it is built once per chemistry step.
            if (wallShearNeeded)
            {
                #include "wallShearField.H"
            }

            // --- INDUCTION GATE: advance the clock, form the gate factor ---
            // gateFactor is the fraction of this chemistry step during which
            // the face was open: 0 while bare, 1 once open, and the exact
            // fraction after the crossing on the step where it opens.
            if (gateOn)
            {
                #include "inductionGate.H"
            }

            // --- WALL-SHEAR FACTOR: multiply into the same factor ---------
            // Placed after the gate so the two compose multiplicatively, and
            // before the calcite loop so one number scales the moles booked
            // and the increment the unpack applies to the transported totals.
            if (shearOn)
            {
                #include "shearFactor.H"
            }

            // --- A-30: PER-CELL AREA-TO-VOLUME RATIO ----------------------
            // PARM(4) in the rate law is one constant for the whole domain,
            // so PhreeqcRM has just reacted every cell as though its wall
            // cell had the reference height.  Multiply the kept fraction by
            // a_v_local/a_v_ref to put each cell back on its own geometry.
            // Placed last so it composes with the gate and the shear factor,
            // and applied to the SAME factor the unpack uses, so the deposit
            // and the aqueous depletion are corrected together and species
            // mass balance is preserved by construction.
            //
            // This is a post-scaling of an increment PhreeqcRM integrated at
            // the reference a_v.  It is exact to first order in the fraction
            // of the driving force consumed within one chemistry step; the
            // check below reports that error so a step that is too long
            // cannot pass unnoticed.
            if (avPerCellOn)
            {
                const scalarField& avScale = avScaleFluid[i];
                forAll(avScale, localI)
                {
                    gateFactor[localI] *= avScale[localI];
                }
            }

            for (label localI = 0; localI < nChemCells; localI++)
            {
                const label globalI = chemCellMap[localI];

                // Extract kinetic calcite moles and compute precipitation rate
                if (colKCalcite >= 0)
                {
                    const scalar M_new = so[colKCalcite * nrow + localI];
                    const scalar M_old = calcMolesPrev[localI];
                    const scalar dM = M_new - M_old;

                    if (extentScaleOn)
                    {
                        // Two fractions, and they mean different things.
                        //
                        // fg is the fraction of the step's reaction the face
                        // KEEPS: the induction gate's open fraction, the
                        // onset closure's coverage and the shear factor,
                        // multiplied together.  The rest never happened, so
                        // it is discarded and remembered and the unpack
                        // restores the transported totals in proportion to
                        // it.  A value above one is the shear factor, or the
                        // surface-area polynomial, asking for more reaction
                        // than the step returned, and the same proportion
                        // extrapolates it on both sides.
                        //
                        // fa is the fraction of what DID react that anchors to
                        // the wall.  The ions have left solution either way;
                        // what does not anchor becomes suspended solid in this
                        // cell.  With no sticking fraction asked for, fa is
                        // exactly one and every expression below is the one
                        // the solver had before.
                        const scalar fg = gateFactor[localI];
                        const scalar fa = suspOn ? etaField[globalI] : 1.0;
                        scalar& discarded = inductionDiscarded[localI];
                        discarded += (1.0 - fg*fa) * dM;
                        calcMoles[globalI] = (M_new - discarded) * 1000.0;
                        if (chemDt > SMALL)
                        {
                            precipRate[globalI] =
                                fg * fa * dM * 1000.0 / chemDt;
                            if (suspOn)
                            {
                                // The reaction happened; the ions have left
                                // solution.  What did not anchor is put into
                                // the suspended field HERE, as an increment on
                                // the operator-split step, exactly as
                                // PhreeqcRM's own update enters the aqueous
                                // fields.  A source term on the transport
                                // equation would instead be injected over the
                                // following steps and would leave the balance
                                // lagging by a step.
                                const scalar dMkeep = max(fg*dM, 0.0);
                                const scalar cSusp = (1.0 - fa)*dMkeep*1000.0;
                                suspSrc[globalI] = cSusp/chemDt;
                                cpField[globalI] += cSusp;
                                reactedStep +=
                                    dMkeep*1000.0*regionMesh.V()[globalI];
                                producedStep +=
                                    cSusp*regionMesh.V()[globalI];
                            }
                        }
                    }
                    else
                    {
                        // Calcite moles in mol/L (PhreeqcRM units)
                        // Convert to mol/m3 for OpenFOAM field
                        calcMoles[globalI] = M_new * 1000.0;

                        // Precipitation rate (mol/m3/s)
                        // chemDt = chemistryInterval * deltaT (set in scaleFoam.C)
                        // M_new > M_old means precipitation occurred
                        if (chemDt > SMALL)
                        {
                            precipRate[globalI] = dM * 1000.0 / chemDt;
                        }
                    }

                    // Store for next timestep (local indexing)
                    calcMolesPrev[localI] = M_new;
                }
            }

            if (suspOn)
            {
                suspendedSourceFluid[i].correctBoundaryConditions();
                suspendedSolidFluid[i].correctBoundaryConditions();
                reduce(reactedStep, sumOp<scalar>());
                reduce(producedStep, sumOp<scalar>());

                // The balance is counted where the deposit is actually laid
                // down.  During a macro-step equilibration the deposit is not
                // advanced here at all, so neither is the ledger; the
                // macro-step in scaleFoam.C counts its own.
                if (foulingPhase != FoulingPhase::EQUILIBRATING)
                {
                    suspendedReactedFluid[i] += reactedStep;
                    suspendedProducedFluid[i] += producedStep;
                }
            }

            SI.correctBoundaryConditions();
            Omega.correctBoundaryConditions();
            pH.correctBoundaryConditions();
            precipRate.correctBoundaryConditions();
            calcMoles.correctBoundaryConditions();

            // The labels below are the OpenFOAM field names, which do not
            // change with phreeqcMineral; the mineral those fields carry is
            // named once in the start-up banner.
            Info<< "  SI_calcite: [" << min(SI).value() << ", "
                << max(SI).value() << "]" << endl;
            Info<< "  pH: [" << min(pH).value() << ", "
                << max(pH).value() << "]" << endl;

            if (colKCalcite >= 0)
            {
                Info<< "  precipitationRate: [" << min(precipRate).value()
                    << ", " << max(precipRate).value() << "] mol/m3/s"
                    << endl;
                Info<< "  calciteMoles: [" << min(calcMoles).value()
                    << ", " << max(calcMoles).value() << "] mol/m3"
                    << endl;
            }
        }
    }

    // --- UNPACK: PhreeqcRM array (mol/L) -> OF species fields (mol/m3) ---
    // Only chemistry-zone cells are updated; non-zone cells retain transport
    // values.  Placed after the selected output because the induction gate
    // needs Omega before it can decide how much of the step to keep.
    //
    // A gated cell (gateFactor 0) is SKIPPED entirely instead of being
    // written back from the snapshot: skipping is bit-for-bit, whereas a round
    // trip through the divide and multiply by 1000 is not.  That is what makes
    // the suppression exactly invisible in the transported fields.  A factor
    // above one, which the wall-shear closure produces on a face below its
    // reference shear, takes the same blend and extrapolates it.
    forAll(speciesNames, j)
    {
        if (speciesToPhreeqc[j] >= 0)
        {
            const label compIdx = speciesToPhreeqc[j];
            volScalarField& Cj = species[j];

            for (label localI = 0; localI < nChemCells; localI++)
            {
                const label globalI = chemCellMap[localI];
                const label ci = compIdx * nChemCells + localI;

                if (!extentScaleOn || gateFactor[localI] == 1.0)
                {
                    Cj[globalI] = c[ci] * 1000.0;
                }
                else if (gateFactor[localI] != 0.0)
                {
                    // Opens part-way through the step, or reacts on part of
                    // its area: keep that fraction of the increment,
                    // consistent with scaling precipRate by the same factor.
                    // A factor above one is the surface-area polynomial
                    // asking for more reaction than a flat face would give,
                    // and the same blend extrapolates it, so the species
                    // field and precipRate stay in step.
                    const scalar cPre = cPreChem[ci];
                    Cj[globalI] =
                        (cPre + gateFactor[localI] * (c[ci] - cPre)) * 1000.0;
                }
                // gateFactor == 0: face still bare, field left untouched
            }
            Cj.correctBoundaryConditions();
        }
    }

    // --- CLOSED PARCEL: measure the stoichiometric ratio and the window's
    // own draw.  Placed after the unpack, so the species fields carry the
    // gated, shear-scaled answer the deposit was booked from, and before the
    // deposit accumulation, which changes no species field.
    if (dutyClosedParcel)
    {
        #include "dutyParcelAccount.H"
    }

    // --- SCALE THICKNESS: Accumulate at wall-adjacent cells ---
    // Skip during macro-stepping equilibration (scale advanced by macro-step)
    if (foulingPhase != FoulingPhase::EQUILIBRATING)
    {
        #include "scaleAccumulation.H"
    }

    // --- RESERVOIR BALANCE: advance the reservoir, drive the inlet ----------
    // Placed at the end of the chemistry step so that it is evaluated at the
    // same point of every cycle under SNIA and under Strang alike, and the
    // import it measures therefore spans exactly one cycle.
    if (reservoirOn)
    {
        #include "reservoirBalance.H"
    }
}
