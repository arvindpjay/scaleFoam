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
    Temperature-dependent charge-balance excess hydrogen (H-drift correction).
    Newton solve against database-specific Kw/K1/K2 coefficients.
\*---------------------------------------------------------------------------*/

// Compute temperature-dependent charge-balanced H_excess for carbonate solutions.
// Uses K1(T), K2(T), Kw(T) from a database-specific coefficient lookup table.

#ifndef computeHexcess_H
#define computeHexcess_H

#include "scalar.H"
#include "FixedList.H"
#include "word.H"
#include "error.H"
#include <map>
#include <string>

namespace Foam
{

// Equilibrium constant coefficients for the H-drift correction.
// Polynomial: log_K = A1 + A2*T + A3/T + A4*log10(T) + A5/T^2 + A6*T^2  [T in K]
struct EquilibriumCoeffs
{
    FixedList<scalar, 6> kw;  // Kw dissociation: H2O -> OH- + H+
    FixedList<scalar, 6> k2;  // K2 association:  CO3-2 + H+ -> HCO3-
    FixedList<scalar, 6> k1;  // K1 association:  HCO3- + H+ -> CO2 + H2O
};

// Lookup table of equilibrium coefficients for supported PHREEQC databases.
// To add a new database: add an entry here with the 3 sets of coefficients.
// Coefficients are from the -analytic lines in each database's SOLUTION_SPECIES block,
// normalized to the convention: Kw = dissociation, K2/K1 = association direction.
inline EquilibriumCoeffs lookupEquilibriumCoeffs(const word& dbName)
{
    // phreeqc.dat: CO3-2 is master species
    //   Kw:  H2O = OH- + H+                (dissociation, use directly)
    //   K2:  CO3-2 + H+ = HCO3-            (association, use directly)
    //   K1:  derived from combined (CO3-2 + 2H+ = CO2 + H2O) minus K2
    static const FixedList<scalar, 6> phreeqc_kw
        ({293.29227, 0.1360833, -10576.913, -123.73158, 0.0, -6.996455e-5});
    static const FixedList<scalar, 6> phreeqc_k2
        ({107.8871, 0.03252849, -5151.79, -38.92561, 563713.9, 0.0});
    // K1 = combined(464.1965,...) - K2(107.8871,...), coefficient-wise
    static const FixedList<scalar, 6> phreeqc_k1
        ({356.3094, 0.06091964, -21834.37, -126.8339, 1684915.0, 0.0});

    // llnl.dat: HCO3- is master species
    //   Kw:  H2O = OH- + H+                (dissociation, use directly)
    //   K2:  HCO3- = CO3-2 + H+            (dissociation, NEGATE for association)
    //   K1:  HCO3- + H+ = CO2 + H2O        (association, use directly)
    static const FixedList<scalar, 6> llnl_kw
        ({-6.7506e+1, -3.0619e-2, -1.9901e+3, 2.8004e+1, -3.1033e+1, 0.0});
    static const FixedList<scalar, 6> llnl_k2  // negated from dissociation
        ({6.9958e+1, 3.3526e-2, 7.0846e+1, -2.8224e+1, 1.0849e+0, 0.0});
    static const FixedList<scalar, 6> llnl_k1
        ({-1.0534e+1, 2.1746e-2, 2.5216e+3, 7.9125e-1, 3.9351e+1, 0.0});

    // diagenesis.dat: HCO3- is master species
    //   Kw:  H2O = OH- + H+                (dissociation, use directly)
    //   K2:  HCO3- = CO3-2 + H+            (dissociation, NEGATE for association)
    //   K1:  H+ + HCO3- = CO2 + H2O        (association, use directly)
    static const FixedList<scalar, 6> diag_kw
        ({-1.126291e+03, -2.887685e-01, 4.965739e+04, 4.272601e+02,
          -2.836942e+06, 7.343342e-05});
    static const FixedList<scalar, 6> diag_k2  // negated from dissociation
        ({8.886470e+02, 2.048758e-01, -4.308820e+04, -3.312907e+02,
          2.534923e+06, -4.097481e-05});
    static const FixedList<scalar, 6> diag_k1
        ({1.139551e+03, 3.030226e-01, -5.331586e+04, -4.331996e+02,
          3.047462e+06, -7.973633e-05});

    // geothermal.dat: HCO3- is master species
    //   Kw:  H2O = OH- + H+                (dissociation, use directly)
    //   K2:  HCO3- = CO3-2 + H+            (dissociation, NEGATE for association)
    //   K1:  H+ + HCO3- = CO2 + H2O        (association, use directly)
    static const FixedList<scalar, 6> geo_kw
        ({1.530875e+03, 5.198124e-01, -6.020841e+04, -6.080362e+02,
          2.139656e+06, -1.961716e-04});
    static const FixedList<scalar, 6> geo_k2  // negated from dissociation
        ({-1.472852e+03, -5.104721e-01, 5.484698e+04, 5.882186e+02,
          -1.916325e+06, 1.965511e-04});
    static const FixedList<scalar, 6> geo_k1
        ({-1.414067e+03, -4.735395e-01, 5.230934e+04, 5.616636e+02,
          -1.738803e+06, 1.790296e-04});

    // Lookup by database filename (strip path, match basename)
    std::string name(dbName);

    if (name == "phreeqc.dat")
    {
        return {phreeqc_kw, phreeqc_k2, phreeqc_k1};
    }
    else if (name == "llnl.dat")
    {
        return {llnl_kw, llnl_k2, llnl_k1};
    }
    else if (name == "diagenesis.dat")
    {
        return {diag_kw, diag_k2, diag_k1};
    }
    else if (name == "geothermal.dat")
    {
        return {geo_kw, geo_k2, geo_k1};
    }

    FatalErrorInFunction
        << "No equilibrium coefficients for database '" << dbName << "'." << nl
        << "Supported databases: phreeqc.dat, llnl.dat, diagenesis.dat, geothermal.dat" << nl
        << "To add a new database, add its Kw/K2/K1 -analytic coefficients to" << nl
        << "lookupEquilibriumCoeffs() in src/scaleFoam/fluid/computeHexcess.H"
        << exit(FatalError);

    return {};  // unreachable
};

// PHREEQC analytical log_K(T):
// log_K = A1 + A2*T + A3/T + A4*log10(T) + A5/T^2 + A6*T^2  (T in Kelvin)
inline scalar phreeqcLogK
(
    scalar T,
    scalar A1, scalar A2, scalar A3, scalar A4, scalar A5,
    scalar A6 = 0.0
)
{
    return A1 + A2*T + A3/T + A4*Foam::log10(T) + A5/(T*T) + A6*T*T;
}

// Charge-balanced H_excess for Ca-HCO3-Na-Cl solution (ideal solution).
// Solves charge balance via Newton iteration for [H+], then computes
// H_excess = 2[H2CO3] + [HCO3-] + [H+] + [OH-].
// Apply correction factor (PhreeqcRM/ideal at T_init) for real solutions.
inline scalar computeIdealHexcess
(
    scalar T_K,   // temperature [K]
    scalar Ca,    // total Ca [mol/L]
    scalar Ctot,  // total inorganic carbon [mol/L]
    scalar Na,    // total Na [mol/L]
    scalar Cl,    // total Cl [mol/L]
    const EquilibriumCoeffs& eq  // runtime-parsed coefficients
)
{
    // Evaluate log_K at current temperature using parsed coefficients
    scalar logKw = phreeqcLogK(T_K, eq.kw[0], eq.kw[1], eq.kw[2],
                               eq.kw[3], eq.kw[4], eq.kw[5]);
    scalar logK2a = phreeqcLogK(T_K, eq.k2[0], eq.k2[1], eq.k2[2],
                                eq.k2[3], eq.k2[4], eq.k2[5]);
    scalar logK1a = phreeqcLogK(T_K, eq.k1[0], eq.k1[1], eq.k1[2],
                                eq.k1[3], eq.k1[4], eq.k1[5]);

    scalar Kw = Foam::pow(10.0, logKw);       // dissociation constant
    scalar K2 = Foam::pow(10.0, -logK2a);     // Ka2 = 10^(-association)
    scalar K1 = Foam::pow(10.0, -logK1a);     // Ka1 = 10^(-association)

    // Newton iteration for [H+] from charge balance:
    // 2*Ca + Na + h - Cl - Kw/h
    //   - Ctot*(K1*h + 2*K1*K2)/(h^2 + K1*h + K1*K2) = 0
    scalar h = 1e-8;  // initial guess: pH = 8

    for (int iter = 0; iter < 50; iter++)
    {
        scalar D = h*h + K1*h + K1*K2;
        scalar N = K1*h + 2.0*K1*K2;

        scalar f = 2.0*Ca + Na + h - Cl - Kw/h - Ctot*N/D;

        // f'(h) = 1 + Kw/h^2 + Ctot*K1*(h^2 + 4*K2*h + K1*K2)/D^2
        scalar fp = 1.0 + Kw/(h*h)
                  + Ctot*K1*(h*h + 4.0*K2*h + K1*K2)/(D*D);

        scalar dh = -f/fp;
        h += dh;
        h = Foam::max(h, scalar(1e-14));

        if (Foam::mag(dh) < h*1e-10) break;
    }

    // Compute H_excess from equilibrium speciation
    scalar D = h*h + K1*h + K1*K2;
    scalar H2CO3 = Ctot * h*h / D;
    scalar HCO3  = Ctot * K1*h / D;
    scalar OH    = Kw / h;

    return 2.0*H2CO3 + HCO3 + h + OH;
}

}  // namespace Foam

#endif
