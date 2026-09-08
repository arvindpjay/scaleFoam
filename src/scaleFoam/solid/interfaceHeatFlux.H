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
    The plate-integrated heat flux arriving at the fluid-solid interface, read
    on the SOLID side of every coupled patch:

        Q = sum_f A_f ( -kappa_s snGrad(T_s) )_f      [W]
        q'' = Q / sum_f A_f                           [W/m2]

    The solid side is used because a constant-power block delivers its applied
    power to the interface at steady state and nowhere else, so the settled
    value is checkable against a number the case already knows; and because the
    gradient the boundary condition carries already contains the deposit
    resistance of scaleResistanceCoupledMixed, with no turbulent conductivity
    to choose.

    Sets settleFluxQ [W], settleFluxArea [m2] and settleFluxMean [W/m2].

    Spec: the substrate-settle specification section 2.
\*---------------------------------------------------------------------------*/

{
    scalar sumA_ = 0.0;
    scalar sumQ_ = 0.0;

    forAll(solidRegions, iSolidFlux_)
    {
        const solidThermo& sTh_ = thermos[iSolidFlux_];
        const volScalarField& Ts_ = sTh_.T();

        tmp<volScalarField> tkappaS_ =
            sTh_.isotropic() ? sTh_.kappa() : mag(sTh_.Kappa());
        const volScalarField& kappaS_ = tkappaS_();

        const fvBoundaryMesh& bMeshS_ = solidRegions[iSolidFlux_].boundary();

        forAll(bMeshS_, patchI_)
        {
            const fvPatch& patch_ = bMeshS_[patchI_];
            if (!isA<mappedPatchBase>(patch_.patch())) continue;

            const scalarField& magSf_ = patch_.magSf();
            const scalarField snGrad_(Ts_.boundaryField()[patchI_].snGrad());
            const fvPatchScalarField& kp_ = kappaS_.boundaryField()[patchI_];

            forAll(magSf_, faceI_)
            {
                sumA_ += magSf_[faceI_];
                sumQ_ += magSf_[faceI_]*(-kp_[faceI_]*snGrad_[faceI_]);
            }
        }
    }

    reduce(sumA_, sumOp<scalar>());
    reduce(sumQ_, sumOp<scalar>());

    settleFluxArea = sumA_;
    settleFluxQ = sumQ_;
    settleFluxMean = (sumA_ > SMALL) ? sumQ_/sumA_ : 0.0;
}


// ************************************************************************* //
