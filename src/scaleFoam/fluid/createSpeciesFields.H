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
    Species field construction from the speciesProperties dictionary.
\*---------------------------------------------------------------------------*/

// Read speciesProperties and create concentration fields for each fluid region

PtrList<PtrList<volScalarField>> speciesFluid(fluidRegions.size());
PtrList<PtrList<dimensionedScalar>> DFluid(fluidRegions.size());
PtrList<wordList> speciesNamesFluid(fluidRegions.size());
List<scalar> SctFluid(fluidRegions.size(), 0.7);
List<bool> tempDepDFluid(fluidRegions.size(), false);

forAll(fluidRegions, i)
{
    IOdictionary speciesProperties
    (
        IOobject
        (
            "speciesProperties",
            runTime.constant(),
            fluidRegions[i],
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    );

    const wordList speciesNames(speciesProperties.lookup("species"));

    SctFluid[i] = speciesProperties.getOrDefault<scalar>("Sct", 0.7);
    tempDepDFluid[i] = speciesProperties.getOrDefault<bool>("temperatureDependentD", false);

    if (tempDepDFluid[i])
    {
        Info<< "    Temperature-dependent diffusivity enabled (Stokes-Einstein)"
            << " for region " << fluidRegions[i].name() << endl;
    }

    speciesNamesFluid.set(i, new wordList(speciesNames));
    speciesFluid.set(i, new PtrList<volScalarField>(speciesNames.size()));
    DFluid.set(i, new PtrList<dimensionedScalar>(speciesNames.size()));

    forAll(speciesNames, j)
    {
        const word& speciesName = speciesNames[j];
        const dictionary& speciesDict = speciesProperties.subDict(speciesName);

        Info<< "    Reading species field " << speciesName
            << " for region " << fluidRegions[i].name() << endl;

        speciesFluid[i].set
        (
            j,
            new volScalarField
            (
                IOobject
                (
                    speciesName,
                    runTime.timeName(),
                    fluidRegions[i],
                    IOobject::MUST_READ,
                    IOobject::AUTO_WRITE
                ),
                fluidRegions[i]
            )
        );

        DFluid[i].set
        (
            j,
            new dimensionedScalar("D", dimArea/dimTime, speciesDict)
        );

        Info<< "    " << speciesName
            << ": D = " << DFluid[i][j].value() << " m^2/s" << endl;
    }

    Info<< endl;
}
