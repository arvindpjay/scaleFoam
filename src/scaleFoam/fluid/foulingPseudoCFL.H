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
    Adaptive fouling macro-step control. Exploits timescale separation
    between fast fields (U, T, c) and slow deposit growth.
\*---------------------------------------------------------------------------*/

// Compute adaptive fouling macro-step from CFL-like criteria.
// Minimizes dtFoul across all wall faces and all fluid regions.
//
// Criterion 1 (absolute):   dtFoul <= maxDeltaScale / deltaDot
// Criterion 2 (fractional): dtFoul <= 0.2 * max(delta, deltaRef) / deltaDot
// Criterion 3 (induction):  dtFoul <= (xi_f - Psi_f) * t_ind over BARE wall
//                           cells, only when the induction gate is on.  xi_f
//                           is the face's own onset threshold, which is one
//                           unless the stochastic closure is on
//
// Criterion 3 exists because a bare face has deltaDot = 0 and is therefore
// invisible to criteria 1 and 2: without it a macro-step would step straight
// over an onset and the front would appear to jump.  Spec:
// the induction-gate specification section 8.4
//
// where deltaDot = precipRate * V_cell * V_m/(1-eps) / A_face  [m/s], the same
// deposit basis scaleAccumulation.H uses, so the step criterion is measured on
// the thickness the solver actually stores (B-02).
//
// Inputs:  precipitationRateFluid, scaleThicknessFluid, fluidRegions
// Outputs: dtFoul [s]
{
    dtFoul = foulingMaxDeltaT;

    forAll(fluidRegions, i)
    {
        const fvMesh& regionMesh = fluidRegions[i];
        const volScalarField& precipRate = precipitationRateFluid[i];
        const volScalarField& scaleThick = scaleThicknessFluid[i];
        const fvBoundaryMesh& bMesh = regionMesh.boundary();

        forAll(bMesh, patchI)
        {
            const fvPatch& patch = bMesh[patchI];
            if (!isA<mappedPatchBase>(patch.patch())) continue;

            const labelUList& wallCells = patch.faceCells();
            const scalarField& magSf = patch.magSf();

            forAll(wallCells, faceI)
            {
                const label cellI = wallCells[faceI];
                const scalar V = regionMesh.V()[cellI];
                const scalar A = magSf[faceI];
                const scalar R = precipRate[cellI];  // mol/m3/s

                // Criterion 3: do not step over an onset.  Checked before
                // the deltaDot criteria because a bare face has R = 0 and
                // would otherwise be skipped by the guard below.
                if (inductionGateFluid[i])
                {
                    // With the stochastic closure on, the face nucleates at
                    // its OWN threshold, so the remaining progress is measured
                    // against that rather than against one.
                    const scalar thresh = stochasticOnsetFluid[i]
                        ? onsetThresholdFluid[i][cellI]
                        : 1.0;
                    const scalar psi = inductionProgressFluid[i][cellI];
                    if (psi < thresh)
                    {
                        const scalar tInd = inductionTimeFluid[i][cellI];
                        if (tInd > SMALL)
                        {
                            dtFoul = min(dtFoul, (thresh - psi)*tInd);
                        }
                    }
                }

                if (R < SMALL || A < SMALL) continue;

                // Local deposit growth rate [m/s]
                const scalar deltaDot =
                    R * V * VmEffCellFluid[i][cellI] / A;

                const scalar delta =
                    max(scaleThick[cellI], foulingDeltaRef);

                // Criterion 1: absolute thickness increment
                dtFoul = min(dtFoul, foulingMaxDeltaScale / (deltaDot + VSMALL));

                // Criterion 2: fractional thickness change (20%)
                dtFoul = min(dtFoul, 0.2 * delta / (deltaDot + VSMALL));
            }
        }
    }

    // Criterion 4 (closed parcel): no macro-step may remove more than
    // parcelStepFraction of the chamber's remaining dissolved inventory.
    //
    // WHY IT EXISTS.  In an off-phase the chamber is closed and its calcium is
    // finite.  The rate law is convex in the supersaturation, (Omega - 1)^n, so
    // extrapolating the rate at the head of a macro-step over the whole step
    // removes more than the true integral does; without a bound on that the
    // parcel can be driven past its own equilibrium and the deposit ends the
    // phase ABOVE the calcite a closed parcel of that water can give.  The
    // unit case measured exactly that before this criterion existed: the
    // off-phase laid 1.20 times the closed-parcel maximum, and the single step
    // that did most of it removed a fifth of the chamber in one go.
    //
    // The bound is on the SOLUTION side, through the measured stoichiometric
    // ratio, for the same reason the debit itself is.  It is inert in an
    // on-phase, where the inlet resupplies, and inert without the closed
    // parcel.  Spec: the duty-cycle specification section 4.2.
    if (dutyClosedParcel && !dutyStateOn)
    {
        forAll(fluidRegions, i)
        {
            const label jInvPc = dutyInventoryIndexFluid[i];
            if (jInvPc < 0) continue;

            const scalar rhoPc = dutyRhoFluid[i][jInvPc];
            if (rhoPc <= VSMALL) continue;

            const fvMesh& meshPc = fluidRegions[i];
            const volScalarField& precipPc = precipitationRateFluid[i];

            scalar ratePc = 0.0;
            const fvBoundaryMesh& bMeshPc = meshPc.boundary();
            forAll(bMeshPc, patchI)
            {
                const fvPatch& patchPc = bMeshPc[patchI];
                if (!isA<mappedPatchBase>(patchPc.patch())) continue;

                const labelUList& wcPc = patchPc.faceCells();
                forAll(wcPc, faceI)
                {
                    ratePc +=
                        max(precipPc[wcPc[faceI]], 0.0)
                       *meshPc.V()[wcPc[faceI]];
                }
            }
            reduce(ratePc, sumOp<scalar>());

            const scalar nPc =
                gSum(speciesFluid[i][jInvPc].primitiveField()*meshPc.V());

            if (ratePc*rhoPc > VSMALL && nPc > VSMALL)
            {
                dtFoul = min
                (
                    dtFoul,
                    dutyParcelStepFraction*nPc/(ratePc*rhoPc)
                );
            }
        }
    }

    // Parallel reduction (MPI-safe)
    reduce(dtFoul, minOp<scalar>());

    // Floor: minimum meaningful step (one micro-timestep)
    dtFoul = max(dtFoul, runTime.deltaT().value());

    // Cap at maximum
    dtFoul = min(dtFoul, foulingMaxDeltaT);
}
