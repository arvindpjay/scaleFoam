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
    Per-face induction gate: heterogeneous nucleation delay before a wall face
    begins to scale.  Upgrade-programme row B-03, D5 formulation 1 level 1.
    Specification: the induction-gate specification

    With the stochastic onset and coverage closure on (stochasticOnset), the
    same clock carries a random threshold and a coverage fraction; that
    extension is levels 2 and 3 of the same formulation and its specification
    is the stochastic-onset specification.  Everything below the first
    horizontal rule describes the deterministic gate, which is what the file
    reduces to bit for bit when the closure is off.

    WHAT THIS CHANGES ABOUT WHAT THE MODEL PREDICTS.  Without it the rate law
    fires at t = 0 on every wall face where Omega > 1, so the model has no
    onset time, its first deposit appears everywhere at once, it has no front,
    and it predicts identical scaling on copper, Incoloy and any coating.  With
    it the model produces an onset front that sweeps from the hottest end of a
    heated surface toward the cooler end -- the direction the corpus has
    observed three times (Hasson and Zahavi 1970 and Banchero and Gorden 1960
    via Fahiminia 2007; Mwaba 2006) and the direction of the annular
    observation.  It changes NOTHING about the long-time deposit mass, because
    the post-onset rate does not depend on the substrate (Amjad and Demadis
    2015), which is what protects the existing A_r calibration.

    THE LAW.  Classical steady-state nucleation with the heterogeneous
    correction lumped into two constants:

        log10(t_ind) = A + B / (T_s^3 (ln Omega)^2)      t_ind [s], T_s [K]

    A = 1.053188, B = 5.729808e8 K^3 by default, a PROVISIONAL fit to Turner
    and Smith (1998) Tables 1, 2 and 3 subject to their five Omega < 7 lower
    bounds.  Residual band 2.18x on three points; B moves 34 % with the
    critical deposit mass the fit needs.  The front DIRECTION is robust, its
    SPEED is uncertain by about a factor of two.

    THE WALL-SHEAR TERM ON t_ind (track M3, off by default).  Nucleation on a
    heated wall needs a hot surface and a quiet one, and the law above reads
    only the first.  An embryo must survive long enough to reach the critical
    size, and the near-wall flow carries the ions that would feed it away in a
    residence time mu_l/tau_w -- the same residence time Paakkonen 2015
    Eq. (14) and 2016 Eq. (14) put on the growth rate, and the mechanism the
    thesis states in words on p. 75.  With inductionShearExponent p non-zero,

        t_ind <- t_ind * (tau_w / tau_ref)^p

    applied to the law's t_ind, or to a prescribed inductionTimeUniform,
    before the clock advances and before the site-quality and
    neighbour-seeding divisions, and re-clipped at inductionTimeMax.  tau_w is
    the shared field of fluid/wallShearField.H, the same quantity the
    growth-rate factor reads, so one field serves both.  tau_ref is a declared
    reference and fixes the condition at which the term is one; p is a fitted
    closure parameter.  Exponent zero is the option off and the multiplier is
    then never formed, so the gate's arithmetic is exactly what it was.
    Spec: the onset-shear specification

    THE CLOCK.  T_s and Omega are not constant at a bare face in a running
    case, so an elapsed time cannot be compared against a moving target.  The
    gate accumulates dimensionless progress by the Scheil additivity rule

        Psi_f = integral of dt / t_ind(T_s, Omega),   face opens at Psi_f = 1

    which reduces exactly to t_bare = t_ind at constant conditions.  The gate
    is one-way: once open, never closed.

    WHICH T_s.  The chemistry temperature of the wall cell, the same quantity
    the rate law already uses.  On a BARE face the deposit thickness is zero,
    so the chemistryTemperature surface correction q'' delta / kappa_scale
    vanishes and the two modes give the same T_s.  The gate is insensitive to
    that switch by construction, because it only ever runs while there is no
    deposit.

    WHICH Omega.  The value the selected output reports for the cell at this
    chemistry step, which is the speciation AFTER the reaction this gate then
    discards.  A bare face's Omega is therefore low by the reaction extent of
    one chemistry step.  That bias does NOT accumulate: the transported totals
    are restored every step, so it stays a fixed one-step offset for the whole
    run.

    ---------------------------------------------------------------------

    THE STOCHASTIC ONSET AND COVERAGE CLOSURE (stochasticOnset true).

    WHAT IT CHANGES ABOUT WHAT THE MODEL PREDICTS.  The deterministic gate
    opens every face at exactly its own t_ind, so faces at similar conditions
    open together and the rate steps from zero to full at one instant.  With
    the closure the onset time is a distribution whose mean is that same
    t_ind, so a front carries bare surface ahead of it and advances as the
    tail of the distribution opens, the first deposit appears at scattered
    sites biased towards the hottest and most supersaturated faces, and the
    profile is smooth at the cell scale because the reacting fraction of a
    face rises over a coverage time.  An ensemble over seeds gives a band,
    which is the observable an experiment scatters around.

    THE LAW OF THE THRESHOLD.  Heterogeneous nucleation is a Poisson process,
    so at constant supersaturation the induction time of a sample is
    exponentially distributed about the deterministic mean.  Each wall cell
    carries its own threshold on the clock,

        xi_f = lambda_k (-ln u_f)^(1/k),   lambda_k = 1/Gamma(1 + 1/k),

    Weibull of UNIT MEAN, so the mean onset time is the deterministic t_ind
    exactly and the calibration behind A and B is untouched.  u_f is a hash of
    the run seed and the cell's index in the undecomposed mesh, so the field
    is reproducible by seed and independent of the decomposition.  k = 1 is
    the Poisson case; onsetSpread 0 sets every threshold to one and returns
    the deterministic gate.

    THE CLOCK, EXTENDED.  Two optional terms bias the clock's rate.  The
    site-quality factor s_f, log-normal of unit mean with spread
    siteQualitySigma, is the surface's own variation in nucleation activity
    and multiplies 1/t_ind.  Neighbour seeding advances a bare face at
    (1 + beta theta_nb)/t_ind, with theta_nb the mean coverage of its
    edge-neighbours on the wall patch, which turns scattered openings into
    patches that spread from the first sites.  Both default to zero.

    THE COVERAGE.  A face that nucleated at t_n covers over a time tau_c by
    the Avrami form theta = 1 - exp(-((t - t_n)/tau_c)^m), and the fraction of
    the chemistry step kept on the face is the STEP AVERAGE of theta times the
    area polynomial a(delta).  The step average has a closed form for m = 2
    (stochasticOnset.H), so the factor is right whatever the step length and a
    fouling macro-step cannot skip the rise.  theta is algebraic in t_n, so
    the nucleation time is the only new persistent state.

    WHAT THIS FILE DOES NOT DO.  The factor formed here is the fraction of the
    step on which the face REACTED, and the unpack restores the transported
    totals in proportion to it, so ions that would have precipitated on a bare
    or partly covered face never leave solution.  The sticking fraction eta_f
    of the face is a different quantity and is applied later, in
    phreeqcStep.H: on a covered face the reaction has happened and the ions
    have gone, and eta_f only decides how much of the product anchors.  Mixing
    the two here would restore to solution material that had already
    precipitated.

    THE LIMITS.  onsetSpread 0, coverageTime 0, siteQualitySigma 0,
    neighbourSeeding 0 and an empty areaPolynomial reproduce the deterministic
    gate bit for bit; stochasticOnset false leaves the gate untouched.
\*---------------------------------------------------------------------------*/

{
    const scalar tIndA = inductionAFluid[i];
    const scalar tIndB = inductionBFluid[i];
    const scalar tIndUniform = inductionTimeUniformFluid[i];
    const scalar omegaMin = inductionOmegaMinFluid[i];
    const scalar tIndMax = inductionTimeMaxFluid[i];
    const bool prescribed = (tIndUniform >= 0);

    // --- Wall-shear term on the induction time (M3) -----------------------
    const bool indShearOnGate = inductionShearOnFluid[i];
    const scalar indShearP = inductionShearExponentFluid[i];
    const scalar indShearTauRef = inductionShearTauRefFluid[i];
    const volScalarField& tauWallGate = wallShearTauFluid[i];
    scalar indShearFMin = GREAT;
    scalar indShearFMax = -GREAT;
    scalar indShearTauMin = GREAT;
    scalar indShearTauMax = -GREAT;

    // --- Stochastic onset and coverage closure -----------------------------
    const bool socOn = stochasticOnsetFluid[i];
    const scalar tauC = socOn ? coverageTimeFluid[i] : 0.0;
    const scalar mCov = coverageExponentFluid[i];
    const scalar beta = socOn ? neighbourSeedingFluid[i] : 0.0;
    const bool siteOn = socOn && (siteQualitySigmaFluid[i] > 0);
    const bool coverOn = socOn && (tauC > 0);
    const bool areaOn = socOn && !areaPolynomialFluid[i].empty();

    // The chemistry step spans [tStepStart, tStepEnd] on the fouling clock.
    // runTime has already been advanced when the chemistry runs, so its value
    // is the END of the step; the nucleation time is placed inside the step by
    // the same crossing fraction that forms the open fraction.
    const scalar tStepEnd = runTime.value();
    const scalar tStepStart = tStepEnd - chemDt;

    const volScalarField& Tfield = thermoFluid[i].T();
    volScalarField& psi = inductionProgressFluid[i];
    volScalarField& tIndField = inductionTimeFluid[i];
    const labelList& kinCells = kineticLocalCellsFluid[i];

    const volScalarField& xi = onsetThresholdFluid[i];
    volScalarField& tNucField = nucleationTimeFluid[i];
    volScalarField& thetaField = coverageFluid[i];
    const scalarField& sQual = siteQualityFluid[i];
    const labelListList& nbr = onsetNeighboursFluid[i];
    const volScalarField& scaleThickGate = scaleThicknessFluid[i];

    // Chemistry temperature of the wall cell.  Reuse chemTCorr, which is zero
    // in wall mode and zero on a bare face in surface mode; recomputing it
    // here would duplicate the block above for no change in value.
    label nBare = 0;
    label nOpenedThisStep = 0;
    scalar tIndMinBare = GREAT;
    scalar psiMaxBare = 0.0;
    scalar thetaSum = 0.0;
    label nOpen = 0;

    forAll(kinCells, k)
    {
        const label localI = kinCells[k];
        const label globalI = chemCellMap[localI];
        const scalar thresh = socOn ? xi[globalI] : 1.0;

        if (psi[globalI] >= thresh)
        {
            // Already nucleated, and it stays nucleated.  The factor is the
            // coverage averaged over this step, which is exactly one once the
            // face is fully covered and while coverage is off.
            scalar fg = coverOn
                ? socStepAverageCoverage
                  (
                      tStepStart, tStepEnd, tNucField[globalI], tauC, mCov
                  )
                : 1.0;

            if (areaOn)
            {
                fg *= socAreaFactor
                (
                    areaPolynomialFluid[i],
                    scaleThickGate[globalI],
                    areaThicknessRefFluid[i]
                );
            }
            gateFactor[localI] = fg;

            if (socOn)
            {
                thetaField[globalI] =
                    socCoverage(tStepEnd, tNucField[globalI], tauC, mCov);
                thetaSum += thetaField[globalI];
                nOpen++;
            }
            continue;
        }

        // --- t_ind for this face at its current conditions ---
        scalar tInd;
        if (prescribed)
        {
            tInd = tIndUniform;
        }
        else
        {
            const scalar om = Omega[globalI];
            if (om <= omegaMin)
            {
                // Not supersaturated enough to nucleate at all: the clock does
                // not advance.  With the default omegaMin = 1 this is the same
                // condition the rate law itself applies (.pqi line 40).
                tInd = tIndMax;
            }
            else
            {
                const scalar Ts = Tfield[globalI] - chemTCorr[globalI];
                const scalar lnOm = Foam::log(om);
                const scalar denom = Ts*Ts*Ts * lnOm*lnOm;
                const scalar log10t = tIndA + tIndB / denom;
                // Guard the exponential: log10t above ~300 overflows a double,
                // and any such face is inert on every timescale of interest.
                tInd = (log10t > 300.0)
                     ? tIndMax
                     : min(Foam::pow(10.0, log10t), tIndMax);
            }
        }

        // The wall-shear term lengthens the induction time of a face under
        // shear, because the residence time of an embryo's feed falls as
        // 1/tau_w.  It multiplies t_ind, so it acts on the law's value and on
        // a prescribed inductionTimeUniform alike, and the clip that bounds
        // t_ind is re-applied after it.  A face whose wall shear is zero has
        // an unbounded residence time and is left unlengthened.
        if (indShearOnGate)
        {
            const scalar twGate = tauWallGate[globalI];
            if (twGate > 0)
            {
                const scalar fInd =
                    Foam::pow(twGate/indShearTauRef, indShearP);
                tInd = min(tInd*fInd, tIndMax);

                indShearFMin = min(indShearFMin, fInd);
                indShearFMax = max(indShearFMax, fInd);
                indShearTauMin = min(indShearTauMin, twGate);
                indShearTauMax = max(indShearTauMax, twGate);
            }
        }

        // The surface's own nucleation activity and the pull of a covered
        // neighbour both act on the RATE of the clock, so they divide the
        // induction time this face sees.  Both are off by default, and the
        // division is then skipped altogether to keep the arithmetic exact.
        if (siteOn)
        {
            tInd /= sQual[localI];
        }
        if (beta > 0 && !nbr[k].empty())
        {
            scalar thetaNb = 0.0;
            forAll(nbr[k], n)
            {
                thetaNb += thetaField[chemCellMap[kinCells[nbr[k][n]]]];
            }
            thetaNb /= nbr[k].size();
            tInd /= (1.0 + beta*thetaNb);
        }

        tIndField[globalI] = tInd;

        // --- advance the clock ---
        // t_ind = 0 is the documented zero-parameter limit and must open the
        // face for the WHOLE step, exactly: (GREAT - 1)/GREAT is not 1 in
        // floating point, and anything short of 1 sends the unpack down the
        // blending branch instead of the untouched one, which would forfeit
        // the bit-for-bit claim.
        const scalar psiOld = psi[globalI];
        if (tInd <= SMALL)
        {
            gateFactor[localI] = 1.0;
            psi[globalI] = thresh;
            if (socOn)
            {
                tNucField[globalI] = tStepStart;
                thetaField[globalI] = coverOn ? 0.0 : 1.0;
                // A zero induction time means the face was never bare, so the
                // coverage clock starts at the head of this step and the
                // factor is the step average from there.
                if (coverOn)
                {
                    gateFactor[localI] = socStepAverageCoverage
                    (
                        tStepStart, tStepEnd, tStepStart, tauC, mCov
                    );
                    thetaField[globalI] =
                        socCoverage(tStepEnd, tStepStart, tauC, mCov);
                }
                if (areaOn)
                {
                    gateFactor[localI] *= socAreaFactor
                    (
                        areaPolynomialFluid[i],
                        scaleThickGate[globalI],
                        areaThicknessRefFluid[i]
                    );
                }
                thetaSum += thetaField[globalI];
                nOpen++;
            }
            nOpenedThisStep++;
            continue;
        }

        const scalar dPsi = chemDt/tInd;
        const scalar psiNew = psiOld + dPsi;

        if (psiNew < thresh)
        {
            gateFactor[localI] = 0.0;      // bare for the whole step
            nBare++;
            tIndMinBare = min(tIndMinBare, tInd);
            psiMaxBare = max(psiMaxBare, psiNew/thresh);
        }
        else
        {
            // Nucleates part-way through this step.  The crossing fraction is
            // exact under the same constant-rate-within-a-step assumption the
            // SNIA splitting already makes.
            const scalar openFrac = min((psiNew - thresh)/dPsi, 1.0);

            if (socOn)
            {
                const scalar tNuc = tStepEnd - openFrac*chemDt;
                tNucField[globalI] = tNuc;
                thetaField[globalI] =
                    socCoverage(tStepEnd, tNuc, tauC, mCov);
                thetaSum += thetaField[globalI];
                nOpen++;

                gateFactor[localI] = coverOn
                    ? socStepAverageCoverage
                      (
                          tStepStart, tStepEnd, tNuc, tauC, mCov
                      )
                    : openFrac;
            }
            else
            {
                gateFactor[localI] = openFrac;
            }

            if (areaOn)
            {
                gateFactor[localI] *= socAreaFactor
                (
                    areaPolynomialFluid[i],
                    scaleThickGate[globalI],
                    areaThicknessRefFluid[i]
                );
            }
            nOpenedThisStep++;
        }

        psi[globalI] = psiNew;
    }

    psi.correctBoundaryConditions();
    tIndField.correctBoundaryConditions();
    if (socOn)
    {
        tNucField.correctBoundaryConditions();
        thetaField.correctBoundaryConditions();
    }

    reduce(nBare, sumOp<label>());
    reduce(nOpenedThisStep, sumOp<label>());
    reduce(tIndMinBare, minOp<scalar>());
    reduce(psiMaxBare, maxOp<scalar>());

    if (indShearOnGate)
    {
        reduce(indShearTauMin, minOp<scalar>());
        reduce(indShearTauMax, maxOp<scalar>());
        reduce(indShearFMin, minOp<scalar>());
        reduce(indShearFMax, maxOp<scalar>());
        if (indShearFMax > -GREAT)
        {
            Info<< "  Induction shear term: tau_w = [" << indShearTauMin
                << ", " << indShearTauMax << "] Pa, t_ind factor = ["
                << indShearFMin << ", " << indShearFMax << "]" << endl;
        }

        // The line above reports the term where it ACTS, on the faces still
        // bare, so it falls silent once the whole plate has opened.  The line
        // below reports the same term over the whole kinetic wall row,
        // whatever each face's state, so that the shear the term reads --
        // and, with the duty cycle's floor on, the floor it reads -- stays
        // visible for the rest of the run.  It changes no field.
        scalar indShearTauAll = GREAT;
        scalar indShearTauAllMax = -GREAT;
        forAll(kinCells, k)
        {
            const scalar twAll = tauWallGate[chemCellMap[kinCells[k]]];
            indShearTauAll = min(indShearTauAll, twAll);
            indShearTauAllMax = max(indShearTauAllMax, twAll);
        }
        reduce(indShearTauAll, minOp<scalar>());
        reduce(indShearTauAllMax, maxOp<scalar>());

        if (indShearTauAllMax > -GREAT)
        {
            const scalar fAllMin = (indShearTauAll > 0)
                ? Foam::pow(indShearTauAll/indShearTauRef, indShearP)
                : 1.0;
            const scalar fAllMax = (indShearTauAllMax > 0)
                ? Foam::pow(indShearTauAllMax/indShearTauRef, indShearP)
                : 1.0;

            Info<< "  Induction shear term, whole wall row: tau_w = ["
                << indShearTauAll << ", " << indShearTauAllMax
                << "] Pa, t_ind factor = [" << fAllMin << ", " << fAllMax
                << "], applied to " << nBare << " bare faces" << endl;
        }
    }

    Info<< "  Induction gate: " << nBare << " faces bare";
    if (nBare > 0)
    {
        Info<< " (max progress " << psiMaxBare
            << ", shortest t_ind " << tIndMinBare << " s)";
    }
    if (nOpenedThisStep > 0)
    {
        Info<< ", " << nOpenedThisStep << " opened this step";
    }
    Info<< endl;

    if (socOn)
    {
        reduce(thetaSum, sumOp<scalar>());
        reduce(nOpen, sumOp<label>());
        label nAll = kinCells.size();
        reduce(nAll, sumOp<label>());
        Info<< "  Onset closure: " << nOpen << " of " << nAll
            << " wall cells nucleated";
        if (nOpen > 0)
        {
            Info<< ", mean coverage " << thetaSum/nOpen;
        }
        Info<< endl;
    }
}
