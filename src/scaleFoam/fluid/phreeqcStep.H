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
            if (h2oCompIdx[i] >= 0)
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
    {
        const volScalarField& T = thermoFluid[i].T();
        const volScalarField& p = thermoFluid[i].p();
        std::vector<double> temperature(nChemCells);
        std::vector<double> pressure(nChemCells);

        // Surface temperature model: subtract ΔT across scale for wall cells
        // T_surface = T_wall - q'' × δ / κ_scale  (ADR-026)
        scalarField chemTCorr(regionMesh.nCells(), 0.0);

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
                            qFlux * delta / kappaScaleFluid[i];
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

    // --- UNPACK: PhreeqcRM array (mol/L) -> OF species fields (mol/m3) ---
    // Only chemistry-zone cells are updated; non-zone cells retain transport values
    status = phreeqc.GetConcentrations(c);

    forAll(speciesNames, j)
    {
        if (speciesToPhreeqc[j] >= 0)
        {
            const label compIdx = speciesToPhreeqc[j];
            volScalarField& Cj = species[j];

            for (label localI = 0; localI < nChemCells; localI++)
            {
                const label globalI = chemCellMap[localI];
                Cj[globalI] = c[compIdx * nChemCells + localI] * 1000.0;
            }
            Cj.correctBoundaryConditions();
        }
    }

    // --- SELECTED OUTPUT: Extract SI, Omega, pH, and kinetic calcite moles ---
    {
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

                if (heading == "si_Calcite") colSI = col;
                else if (heading == "Omega") colOmega = col;
                else if (heading == "pH_out") colpH = col;
                else if (heading == "k_Calcite") colKCalcite = col;
                // Also check USER_PUNCH heading
                else if (heading == "KIN_Calcite" && colKCalcite < 0)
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

                // Extract kinetic calcite moles and compute precipitation rate
                if (colKCalcite >= 0)
                {
                    const scalar M_new = so[colKCalcite * nrow + localI];
                    const scalar M_old = calcMolesPrev[localI];

                    // Calcite moles in mol/L (PhreeqcRM units)
                    // Convert to mol/m3 for OpenFOAM field
                    calcMoles[globalI] = M_new * 1000.0;

                    // Precipitation rate (mol/m3/s)
                    // chemDt = chemistryInterval * deltaT (set in scaleFoam.C)
                    // M_new > M_old means precipitation occurred
                    if (chemDt > SMALL)
                    {
                        precipRate[globalI] =
                            (M_new - M_old) * 1000.0 / chemDt;
                    }

                    // Store for next timestep (local indexing)
                    calcMolesPrev[localI] = M_new;
                }
            }

            SI.correctBoundaryConditions();
            Omega.correctBoundaryConditions();
            pH.correctBoundaryConditions();
            precipRate.correctBoundaryConditions();
            calcMoles.correctBoundaryConditions();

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

    // --- SCALE THICKNESS: Accumulate at wall-adjacent cells ---
    // Skip during macro-stepping equilibration (scale advanced by macro-step)
    if (foulingPhase != FoulingPhase::EQUILIBRATING)
    {
        #include "scaleAccumulation.H"
    }
}
