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
    Aqueous species transport equation. Molecular diffusion with optional
    Stokes-Einstein temperature scaling, plus turbulent diffusion via Sc_t.
\*---------------------------------------------------------------------------*/

// Solve species transport equations (advection-diffusion with turbulent Schmidt)
{
    // Volumetric flux: phiV = phi / rho_f  [m^3/s]
    // phi is the mass flux from the compressible solver [kg/s]
    surfaceScalarField phiV
    (
        "phiV",
        phi / fvc::interpolate(rho)
    );

    const wordList& speciesNames = speciesNamesFluid[i];
    PtrList<volScalarField>& species = speciesFluid[i];
    const PtrList<dimensionedScalar>& D = DFluid[i];

    // Effective diffusivity: D_eff = D_mol + nu_t / Sc_t
    const volScalarField Deff
    (
        "Deff",
        turbulence.nut() / Sct
    );

    // Stokes-Einstein scaling: D(T) = D_ref * (T/T_ref) * (mu_ref/mu(T))
    // T_ref = 298.15 K (25 C), mu_ref = 8.9e-4 Pa.s (water at 25 C)
    volScalarField DratioT
    (
        IOobject
        (
            "DratioT",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("one", dimless, 1.0)
    );

    if (tempDepD)
    {
        // Stokes-Einstein with Arrhenius water viscosity (bypasses thermo.mu()
        // which may be constant). D(T)/D_ref = (T/Tref)*exp(Emu_R*(1/Tref-1/T))
        // Emu_R = 1725.6 K fitted to mu_water(25C)/mu_water(92C) = 2.895
        const scalar Tref = 298.15;
        const scalar EmuOverR = 1725.6;
        const volScalarField& T = thermo.T();

        forAll(DratioT, cellI)
        {
            DratioT[cellI] = (T[cellI] / Tref)
                * Foam::exp(EmuOverR * (1.0/Tref - 1.0/T[cellI]));
        }

        forAll(DratioT.boundaryField(), patchI)
        {
            fvPatchScalarField& pD = DratioT.boundaryFieldRef()[patchI];
            const fvPatchScalarField& pT = T.boundaryField()[patchI];
            forAll(pD, faceI)
            {
                pD[faceI] = (pT[faceI] / Tref)
                    * Foam::exp(EmuOverR * (1.0/Tref - 1.0/pT[faceI]));
            }
        }
    }

    forAll(speciesNames, j)
    {
        volScalarField& Cj = species[j];
        const dimensionedScalar& Dj = D[j];

        fvScalarMatrix cEqn
        (
            fvm::ddt(Cj)
          + fvm::div(phiV, Cj)
          - fvm::laplacian(Dj * DratioT + Deff, Cj)
        );

        cEqn.solve(Cj.select(finalIter));
    }

    // Suspended solid rides the same flux and the same turbulent diffusivity
    // the aqueous species do, and is sourced by the part of the reaction that
    // did not anchor.  It exists only when the onset closure is on.
    if (suspendedActiveFluid[i])
    {
        #include "suspendedSolid.H"
    }
}
