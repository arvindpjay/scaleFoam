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
    One line of foulingAcceleration.dat: everything a fouling-resistance
    history needs at a macro-step landing, taken from the solver rather than
    from function objects, which fire on runTime.write() and are suppressed
    inside an equilibration window.

    Called at the END of the equilibration window that follows a macro-step, so
    that the deposit and the temperature and concentration fields it drives all
    belong to the same fouling time.

    Spec: the deposit macro-step specification section 5.
\*---------------------------------------------------------------------------*/

{
                    // Everything a fouling-resistance history needs, at every
                    // macro-step landing, taken from the solver rather than
                    // from function objects: those fire on runTime.write(),
                    // which is suppressed inside an equilibration window.
                    // The plate means are area weighted over the coupled wall
                    // faces, the wall-row calcium over the cells behind them.
                    scalar maxDelta = 0;
                    scalar maxRate = 0;
                    scalar sumA = 0, sumAdelta = 0, sumATf = 0, sumACa = 0;

                    forAll(fluidRegions, i)
                    {
                        maxDelta = max
                        (
                            maxDelta,
                            max(scaleThicknessFluid[i]).value()
                        );
                        maxRate = max
                        (
                            maxRate,
                            max(precipitationRateFluid[i]).value()
                        );

                        const volScalarField& scaleThick =
                            scaleThicknessFluid[i];
                        const volScalarField& Tf = thermoFluid[i].T();
                        const fvBoundaryMesh& bMesh =
                            fluidRegions[i].boundary();

                        // The calcium field, when the case transports one.
                        const volScalarField* CaPtr = nullptr;
                        forAll(speciesNamesFluid[i], j)
                        {
                            const word& sn = speciesNamesFluid[i][j];
                            if (sn == "C_Ca" || sn == "Ca")
                            {
                                CaPtr = &speciesFluid[i][j];
                            }
                        }

                        forAll(bMesh, patchI)
                        {
                            const fvPatch& patch = bMesh[patchI];
                            if (!isA<mappedPatchBase>(patch.patch()))
                                continue;

                            const labelUList& wc = patch.faceCells();
                            const scalarField& magSf = patch.magSf();
                            const fvPatchScalarField& Tp =
                                Tf.boundaryField()[patchI];

                            forAll(wc, faceI)
                            {
                                const scalar A = magSf[faceI];
                                sumA += A;
                                sumAdelta += A*scaleThick[wc[faceI]];
                                sumATf += A*Tp[faceI];
                                if (CaPtr)
                                {
                                    sumACa +=
                                        A*(*CaPtr)[wc[faceI]];
                                }
                            }
                        }
                    }

                    // The metal face under the deposit, the side the test section's
                    // thermocouple sits behind.
                    scalar sumAs = 0, sumATs = 0;
                    forAll(solidRegions, i)
                    {
                        const volScalarField& Ts = thermos[i].T();
                        const fvBoundaryMesh& bMesh =
                            solidRegions[i].boundary();

                        forAll(bMesh, patchI)
                        {
                            const fvPatch& patch = bMesh[patchI];
                            if (!isA<mappedPatchBase>(patch.patch()))
                                continue;

                            const scalarField& magSf = patch.magSf();
                            const fvPatchScalarField& Tp =
                                Ts.boundaryField()[patchI];

                            forAll(magSf, faceI)
                            {
                                sumAs += magSf[faceI];
                                sumATs += magSf[faceI]*Tp[faceI];
                            }
                        }
                    }

                    reduce(sumA, sumOp<scalar>());
                    reduce(sumAdelta, sumOp<scalar>());
                    reduce(sumATf, sumOp<scalar>());
                    reduce(sumACa, sumOp<scalar>());
                    reduce(sumAs, sumOp<scalar>());
                    reduce(sumATs, sumOp<scalar>());

                    const scalar invA = (sumA > SMALL) ? 1.0/sumA : 0.0;
                    const scalar invAs = (sumAs > SMALL) ? 1.0/sumAs : 0.0;

                    foulingLogPtr()
                        << foulingMacroStepCount << "\t"
                        << foulingTime << "\t"
                        << foulingFlowTime << "\t"
                        << dtFoul << "\t"
                        << maxDelta << "\t"
                        << sumAdelta*invA << "\t"
                        << maxRate << "\t"
                        << sumATf*invA << "\t"
                        << sumATs*invAs << "\t"
                        << sumACa*invA << "\t"
                        << microStepsDone << "\t"
                        << equilRateDrift << endl;
}


// ************************************************************************* //
