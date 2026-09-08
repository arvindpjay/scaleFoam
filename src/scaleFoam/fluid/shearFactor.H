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
    Wall-shear residence-time factor on the deposition rate.  Pääkkönen match
    programme, track M4.  Specification:
    the shear-factor specification

    WHAT THIS CHANGES ABOUT WHAT THE MODEL PREDICTS.  The rate law
    A_r exp(-Ea/(R T_s)) (Omega - 1)^n sees the flow only through the surface
    temperature and the near-wall speciation, so at a held wall temperature and
    a held composition the model returns the same areal rate at every velocity.
    The calibration anchor's own law carries a shear dependence that ours does
    not: Pääkkönen 2015 Eq. (14) and 2016 Eq. (14) multiply the
    surface-integration rate by a residence time

        t_sf = mu_l / (rho_l V^2) = mu_l / tau_w        [s]

    with V the friction velocity, so their deposition rate falls as 1/tau_w at
    a fixed surface temperature and concentration.  Wang 2024 Eq. (9) carries
    the same factor.  With this option on, a face under high shear deposits
    more slowly at the same temperature and supersaturation.

    THE FACTOR.

        f = clip( (tau_ref/tau_w)^m , f_min , f_max )

    tau_w comes from fluid/wallShearField.H, which forms it on the coupled
    patch face as tau_w = |(-n) . devRhoReff| from the turbulence model's
    effective stress tensor and shares it with the onset term.  It is the
    same quantity the
    Kern-Seaton removal term reads and the same one OpenFOAM's wallShearStress
    function object reports, so no correlation enters.  A wall cell carrying
    more than one coupled face takes the area-weighted mean of its faces.

    tau_ref is a DECLARED reference and fixes the condition at which f = 1, so
    a prefactor calibrated at that condition keeps its value, its units and its
    meaning there.  m is a fitted closure parameter and is counted as one.  At
    m = 1 the factor is exactly Pääkkönen's residence time made dimensionless
    by that reference.

    WHERE IT ACTS.  Into gateFactor, immediately after inductionGate.H, so the
    reaction extent booked as calcite and the increment applied to the
    transported totals are scaled by ONE number.  The fraction of the reaction
    the factor removes is treated as never having happened, so its calcium is
    still in solution and nothing is returned after the fact; this is the
    induction gate's own mechanism and it conserves for the same reason.  The
    three closures (gate, onset coverage, shear) compose multiplicatively.

    THE EXTRAPOLATION LIMITER.  A face below the reference shear asks for
    f > 1, and the unpack's blend then extrapolates: more calcium leaves
    solution than PhreeqcRM computed for the step and proportionally more
    calcite is booked.  The proportion is identical on both sides, so the
    balance still closes.  The factor is limited per cell so that no mapped
    species is driven negative by that extrapolation, and the limited value is
    used for the species blend and the calcite booking alike, so conservation
    is unaffected.  On the anchor the per-step extent is about 1e-9 of the
    wall-cell calcium and the limiter never binds; it is reported when it does.

    THE LIMITS.  shearFactor false leaves every branch below unvisited and the
    solver bit for bit what it was.  The factor carries no removal: Kern-Seaton
    reads the same tau_w with the opposite effect on the deposit, so a case
    that fits both m and K_r is fitting two shear-driven terms to one shear
    response and the pair is not identifiable.  Wherever transport limits the
    rate the delivered change is smaller than f, by the same elasticity that
    damps A_r.
\*---------------------------------------------------------------------------*/

{
    const scalar tauRefSf = shearFactorTauRefFluid[i];
    const scalar mExpSf = shearFactorExponentFluid[i];
    const scalar fMinSf = shearFactorMinFluid[i];
    const scalar fMaxSf = shearFactorMaxFluid[i];

    volScalarField& fFieldSf = shearFactorFieldFluid[i];
    const volScalarField& tauFieldSf = wallShearTauFluid[i];
    const labelList& sIndexSf = shearKIndexFluid[i];

    // The wall shear itself is formed in fluid/wallShearField.H, which runs
    // before the gate and is shared with the onset term, and it honours
    // shearFactorSource there: under 'frozen' the field is captured once and
    // held, so the factor formed from it below is the same number on every
    // chemistry step.
    {
        scalar tauMinSf = GREAT;
        scalar tauMaxSf = -GREAT;
        scalar fLowSf = GREAT;
        scalar fHighSf = -GREAT;
        label nClipSf = 0;

        forAll(sIndexSf, cellI)
        {
            if (sIndexSf[cellI] < 0) continue;

            const scalar twSf = tauFieldSf[cellI];
            if (twSf <= 0) continue;

            tauMinSf = min(tauMinSf, twSf);
            tauMaxSf = max(tauMaxSf, twSf);

            scalar fSf;
            if (twSf <= SMALL)
            {
                // A face with no shear has an unbounded residence time, so
                // the clip is the answer the closure gives there.  Written
                // out rather than left to pow(), which would overflow.
                fSf = (mExpSf > 0) ? fMaxSf : ((mExpSf < 0) ? fMinSf : 1.0);
            }
            else
            {
                fSf = Foam::pow(tauRefSf/twSf, mExpSf);
            }

            if (fSf < fMinSf || fSf > fMaxSf) nClipSf++;
            fSf = min(max(fSf, fMinSf), fMaxSf);

            fLowSf = min(fLowSf, fSf);
            fHighSf = max(fHighSf, fSf);
            fFieldSf[cellI] = fSf;
        }

        fFieldSf.correctBoundaryConditions();

        reduce(tauMinSf, minOp<scalar>());
        reduce(tauMaxSf, maxOp<scalar>());
        reduce(fLowSf, minOp<scalar>());
        reduce(fHighSf, maxOp<scalar>());
        reduce(nClipSf, sumOp<label>());

        Info<< "  Wall-shear factor: tau_w = [" << tauMinSf << ", "
            << tauMaxSf << "] Pa, f = [" << fLowSf << ", " << fHighSf
            << "]";
        if (nClipSf > 0)
        {
            Info<< ", CLIPPED on " << nClipSf << " faces";
        }
        Info<< endl;
    }

    // --- Apply, with the extrapolation limiter --------------------------
    label nLimitSf = 0;
    scalar fLimitMinSf = GREAT;

    forAll(sIndexSf, cellI)
    {
        const label localI = sIndexSf[cellI];
        if (localI < 0) continue;

        scalar fSf = fFieldSf[cellI];

        if (fSf > 1.0)
        {
            // Keep the extrapolated blend of the unpack non-negative in every
            // mapped species.  The bound binds only where the reaction
            // consumed the species, and the same limited factor then scales
            // the calcite booking, so the balance is untouched.
            forAll(speciesNames, j)
            {
                if (speciesToPhreeqc[j] < 0) continue;

                const label ci = speciesToPhreeqc[j]*nChemCells + localI;
                const scalar cPreSf = cPreChem[ci];
                const scalar cPostSf = c[ci];

                if (cPostSf < cPreSf)
                {
                    const scalar fCapSf = cPreSf/(cPreSf - cPostSf);
                    if (fCapSf < fSf)
                    {
                        fSf = max(fCapSf, 1.0);
                    }
                }
            }

            if (fSf < fFieldSf[cellI])
            {
                nLimitSf++;
                fLimitMinSf = min(fLimitMinSf, fSf);
            }
        }

        gateFactor[localI] *= fSf;
    }

    reduce(nLimitSf, sumOp<label>());
    if (nLimitSf > 0)
    {
        reduce(fLimitMinSf, minOp<scalar>());
        Info<< "  Wall-shear factor: extrapolation limiter bound on "
            << nLimitSf << " cells, smallest limited f = " << fLimitMinSf
            << ".  The step's reaction extent is a large fraction of a "
            << "transported species there." << endl;
    }
}
