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
    Composition-independent thermal deposition law, used in place of the
    PhreeqcRM chemistry step when depositionModel is 'thermal'.

    On every face of a scale-carrying (mapped) patch,

        n_dot_s = m A exp(-E/(R T_s)) H(T_s - T_on)          [mol/(m2 s)]

    with T_s the deposit-surface temperature.  Since the interface was
    corrected (A-12) the FLUID-side face of a coupled patch carries exactly
    that temperature and the solid-side face carries the metal-surface
    temperature, so no correction is applied to it.  The alternative node,
    thermalSurfaceT wallCell, is the wall-adjacent cell centre, which is what
    chemistryTemperature wall hands the PhreeqcRM path; it exists so that the
    two paths can be handed the same number on one identical case.

    WHY THE LAW IS WRITTEN INTO precipitationRate.  Everything downstream of a
    deposition rate is shared with the chemistry path and must stay shared, or
    the two paths cannot be compared and the macro-step would need its own
    copy of this law.  Writing

        n_dot_v = n_dot_s * A_face / V_cell                  [mol/(m3 s)]

    makes scaleAccumulation.H return phi_d = V_m/(1-eps) * n_dot_s exactly,
    and makes the fouling macro-step in scaleFoam.C advance the deposit by
    V_m/(1-eps) * n_dot_s * dtFoul exactly, and makes foulingPseudoCFL.H
    bound the macro-step on the thickness this law actually produces.  One
    expression feeds all three, so they cannot drift apart, and not one line
    of any of them changes.

    calciteMoles is integrated from the same rate purely so that a
    post-processing script written for the chemistry path reads a thermal run
    without modification.  Omega, SIcalcite and pH are NOT written: they keep
    their initial values and must not be plotted for a thermal run.

    NOTHING HERE TOUCHES A SPECIES FIELD.  The deposit draws nothing from
    solution, which is the point of the model: it removes the depletion
    mechanism that competes with the thermal one.  The species equations still
    run, so the case remains a running transport problem.

    Spec: the front-migration specification
\*---------------------------------------------------------------------------*/

{
    const fvMesh& regionMesh = fluidRegions[i];
    const volScalarField& T = thermoFluid[i].T();

    volScalarField& precipRateT = precipitationRateFluid[i];
    volScalarField& calcMoles = calciteMolesFluid[i];

    // CODATA molar gas constant.  Stated here rather than taken from a
    // dictionary so that the law is the same in every case; a PHREEQC rate
    // block written to reproduce this law must use the same value.
    const scalar Rgas = 8.31446261815324;

    const scalar Ath = thermalAFluid[i];
    const scalar Eth = thermalEaFluid[i];
    const scalar Ton = thermalOnsetTFluid[i];
    const scalar mth = thermalMultiplierFluid[i];
    const bool useFace = (thermalSurfaceTFluid[i] == "patchFace");

    const fvBoundaryMesh& bMesh = regionMesh.boundary();

    scalar TsMin = GREAT;
    scalar TsMax = -GREAT;
    scalar rateMax = 0.0;
    label nOpen = 0;
    label nFace = 0;

    forAll(bMesh, patchI)
    {
        const fvPatch& patch = bMesh[patchI];

        // The same test the deposit itself uses: the fluid-solid interface.
        if (!isA<mappedPatchBase>(patch.patch())) continue;

        const labelUList& wallCells = patch.faceCells();
        const scalarField& magSf = patch.magSf();
        const fvPatchScalarField& Tp = T.boundaryField()[patchI];

        forAll(wallCells, faceI)
        {
            const label cellI = wallCells[faceI];
            const scalar A_face = magSf[faceI];
            const scalar V_cell = regionMesh.V()[cellI];

            if (A_face <= SMALL || V_cell <= SMALL) continue;

            const scalar Ts = useFace ? Tp[faceI] : T[cellI];

            nFace++;
            TsMin = min(TsMin, Ts);
            TsMax = max(TsMax, Ts);

            // The gate is a hard step, not a scaling: an open gate must be
            // EXACTLY the ungated law, so the rate is not multiplied by a
            // factor here, it is either evaluated or it is zero.
            scalar nDotS = 0.0;
            if (Ts > Ton && Ts > SMALL)
            {
                nDotS = mth*Ath*Foam::exp(-Eth/(Rgas*Ts));
                nOpen++;
            }

            rateMax = max(rateMax, nDotS);

            precipRateT[cellI] = nDotS*A_face/V_cell;
        }
    }

    reduce(TsMin, minOp<scalar>());
    reduce(TsMax, maxOp<scalar>());
    reduce(rateMax, maxOp<scalar>());
    reduce(nOpen, sumOp<label>());
    reduce(nFace, sumOp<label>());

    precipRateT.correctBoundaryConditions();

    Info<< "Thermal deposition step for region " << regionMesh.name()
        << " (" << nOpen << "/" << nFace << " faces above T_on)" << endl;
    Info<< "  T_s range: [" << TsMin - 273.15 << ", " << TsMax - 273.15
        << "] degC, max areal rate = " << rateMax << " mol/m2/s" << endl;

    // --- SCALE THICKNESS: the shared integrator, unchanged -------------------
    // Skipped during macro-stepping equilibration exactly as the chemistry
    // path skips it, because the macro-step has already advanced the deposit
    // over that interval.  calciteMoles is integrated on the same condition
    // and for the same reason.
    if (foulingPhase != FoulingPhase::EQUILIBRATING)
    {
        forAll(calcMoles, cellI)
        {
            calcMoles[cellI] += precipRateT[cellI]*chemDt;
        }
        calcMoles.correctBoundaryConditions();

        // The accumulation step adds the removed mass to the suspended source,
        // and this path does not go through the chemistry step that rebuilds
        // that source from zero, so it is cleared here for the same reason.
        if (suspendedActiveFluid[i])
        {
            suspendedSourceFluid[i] ==
                dimensionedScalar("z", dimMoles/dimVolume/dimTime, 0.0);
        }

        #include "scaleAccumulation.H"
    }
}
