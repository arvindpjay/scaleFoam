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
    Arithmetic of the stochastic onset and coverage closure (SOC): the hash
    that draws the per-face random field, the Avrami coverage fraction, its
    exact step average, and the surface-area polynomial.
    Specification: the stochastic-onset specification

    WHY A HASH RATHER THAN A GENERATOR.  Every random number a face is given
    is a pure function of the run seed and the face's index in the undecomposed
    mesh.  No state is carried between faces, so the field a face receives does
    not depend on how many faces were visited before it, and a run on any
    number of processors draws the same field as a serial run.  A sequential
    generator would tie the draw to the visiting order and make an ensemble
    unreproducible across decompositions.

    THE COVERAGE, AND WHY THE STEP AVERAGE IS CLOSED FORM.  After a face
    nucleates at t_n, point nuclei spread laterally at constant speed and the
    covered fraction follows the Avrami form

        theta(t) = 1 - exp(-((t - t_n)/tau_c)^m),   m = 2 in two dimensions.

    The rate factor is the average of theta over the chemistry step, taken in
    place of its value at the end, so the factor is correct whatever the step
    length and a long macro-step cannot skip the rise.  For m = 2 the integral of theta is

        F(s) = s - (sqrt(pi)/2) tau_c erf(s/tau_c),

    which costs one erf per face.  For any other m the same integral is
    evaluated by fixed Gauss-Legendre quadrature on the step, whose error is
    far below the tolerance of the coverage verification.

    THE LIMITS.  tau_c = 0 returns the step from bare to fully active, and the
    step average then reduces exactly to the open fraction of the step the
    deterministic gate already forms.  An empty area polynomial gives a factor
    of exactly one at full coverage, which is what preserves the anchored A_r.

\*---------------------------------------------------------------------------*/

#ifndef stochasticOnset_H
#define stochasticOnset_H

#include "scalar.H"
#include "scalarList.H"
#include "mathematicalConstants.H"
#include <cstdint>
#include <cmath>

namespace Foam
{

// splitmix64.  A finalising mix with good avalanche behaviour; used here as a
// hash of an index, never advanced as a generator state.
inline uint64_t socHash(uint64_t x)
{
    x += 0x9E3779B97F4A7C15ull;
    uint64_t z = x;
    z = (z ^ (z >> 30))*0xBF58476D1CE4E5B9ull;
    z = (z ^ (z >> 27))*0x94D049BB133111EBull;
    return z ^ (z >> 31);
}


// A double strictly inside (0,1) from the top 53 bits, so that -log(u) is
// always finite and the Weibull draw never returns an infinity.
inline scalar socUniform(uint64_t h)
{
    return (scalar((h >> 11) & 0x1FFFFFFFFFFFFFull) + 0.5)
          *(1.0/9007199254740992.0);
}


// Covered fraction of a face at time t, given its nucleation time.
// A face that has not nucleated has theta = 0; tau_c = 0 is the step.
inline scalar socCoverage
(
    const scalar t,
    const scalar tNuc,
    const scalar tauC,
    const scalar m
)
{
    if (tNuc < 0 || t < tNuc)
    {
        return 0.0;
    }
    if (tauC <= 0)
    {
        return 1.0;
    }
    const scalar s = (t - tNuc)/tauC;
    const scalar w = Foam::pow(s, m);
    return (w > 700.0) ? 1.0 : (1.0 - Foam::exp(-w));
}


// Integral of the coverage from the nucleation time to a time s later,
//     G(s) = integral from 0 to s of (1 - exp(-(u/tau_c)^m)) du,
// in closed form for m = 2 and by quadrature otherwise.  G(0) = 0.
inline scalar socCoverageIntegral
(
    const scalar s,
    const scalar tauC,
    const scalar m
)
{
    if (s <= 0)
    {
        return 0.0;
    }
    if (tauC <= 0)
    {
        return s;
    }

    if (Foam::mag(m - 2.0) < SMALL)
    {
        const scalar r = s/tauC;
        return s
             - 0.5*Foam::sqrt(constant::mathematical::pi)*tauC*std::erf(r);
    }

    // Panelled twelve-point Gauss-Legendre.  For m above two the integrand
    // rises almost as a step near u = tau_c, which a single panel over a long
    // interval resolves poorly, so the interval is cut into panels a quarter
    // of a coverage time wide.  Beyond u_cut the exponential is below the
    // double-precision floor relative to one, so that stretch is added
    // analytically instead of sampled.
    static const scalar gx[6] =
    {
        0.1252334085114689, 0.3678314989981802, 0.5873179542866175,
        0.7699026741943047, 0.9041172563704749, 0.9815606342467192
    };
    static const scalar gw[6] =
    {
        0.2491470458134028, 0.2334925365383548, 0.2031674267230659,
        0.1600783285433462, 0.1069393259953184, 0.0471753363865118
    };

    const scalar uCut = tauC*Foam::pow(40.0, 1.0/m);
    const scalar sQuad = min(s, uCut);
    const scalar tail = s - sQuad;

    label nPanel = label(std::ceil(sQuad/(0.25*tauC)));
    nPanel = max(label(1), min(nPanel, label(256)));
    const scalar hPanel = sQuad/nPanel;
    const scalar half = 0.5*hPanel;

    scalar sum = 0.0;
    for (label pIdx = 0; pIdx < nPanel; pIdx++)
    {
        const scalar mid = (pIdx + 0.5)*hPanel;
        for (int q = 0; q < 6; q++)
        {
            for (int sgn = -1; sgn <= 1; sgn += 2)
            {
                const scalar u = mid + sgn*half*gx[q];
                const scalar w = Foam::pow(u/tauC, m);
                sum += gw[q]*((w > 700.0) ? 1.0 : (1.0 - Foam::exp(-w)));
            }
        }
    }
    return tail + half*sum;
}


// Average of the coverage over the chemistry step [t0, t1].  With tau_c = 0
// this is exactly the fraction of the step that followed nucleation, which is
// the open fraction the deterministic gate forms, so the deterministic limit
// is bit for bit.
inline scalar socStepAverageCoverage
(
    const scalar t0,
    const scalar t1,
    const scalar tNuc,
    const scalar tauC,
    const scalar m
)
{
    const scalar dt = t1 - t0;
    if (dt <= 0 || tNuc < 0 || tNuc >= t1)
    {
        return 0.0;
    }
    if (tauC <= 0 && tNuc <= t0)
    {
        // Fully covered for the whole step.  Returned as an exact one rather
        // than as a ratio of differences, because the unpack branches on the
        // factor being exactly one to take its untouched path.
        return 1.0;
    }
    const scalar s1 = max(t0 - tNuc, 0.0);
    const scalar s2 = t1 - tNuc;
    return (socCoverageIntegral(s2, tauC, m)
          - socCoverageIntegral(s1, tauC, m))/dt;
}


// Surface-area amplification a(delta) = 1 + sum c_i (delta/delta_ref)^i.
// An empty coefficient list returns exactly one, which is the shipped state
// and the reason the anchored A_r survives the closure.
inline scalar socAreaFactor
(
    const scalarList& c,
    const scalar delta,
    const scalar deltaRef
)
{
    if (c.empty())
    {
        return 1.0;
    }
    const scalar x = delta/deltaRef;
    scalar xp = 1.0;
    scalar a = 1.0;
    forAll(c, n)
    {
        xp *= x;
        a += c[n]*xp;
    }
    return a;
}

} // End namespace Foam

#endif

// ************************************************************************* //
