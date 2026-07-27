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
    Conjugate heat transfer boundary condition augmented with the thermal
    resistance of the accumulating scale deposit.
\*---------------------------------------------------------------------------*/

/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           |
     \\/     M anipulation  |
-------------------------------------------------------------------------------
Description
    Mixed boundary condition for temperature at a fluid-solid interface with
    dynamic scale (fouling) thermal resistance.

    Reads a volScalarField "scaleThickness" from the mesh and computes
    per-face thermal resistance R_scale = delta_scale / kappa_scale.

    Standard coupled temperature logic (same as
    turbulentTemperatureCoupledBaffleMixed) plus dynamic scale layer.

Usage
    \verbatim
    <patchName>
    {
        type            scaleResistanceCoupledMixed;
        Tnbr            T;
        kappaScale      2.19;   // CaCO3 thermal conductivity [W/(m·K)]
        kappaMethod     fluidThermo;
        value           uniform 300;
    }
    \endverbatim

\*---------------------------------------------------------------------------*/

#ifndef scaleResistanceCoupledMixedFvPatchScalarField_H
#define scaleResistanceCoupledMixedFvPatchScalarField_H

#include "mixedFvPatchFields.H"
#include "temperatureCoupledBase.H"
#include "mappedPatchFieldBase.H"

namespace Foam
{

class scaleResistanceCoupledMixedFvPatchScalarField
:
    public mixedFvPatchScalarField,
    public temperatureCoupledBase,
    public mappedPatchFieldBase<scalar>
{
    // Private Data

        //- Name of temperature field on neighbour region
        word TnbrName_;

        //- Thermal conductivity of scale deposit [W/(m·K)]
        scalar kappaScale_;

public:

    //- Runtime type information
    TypeName("scaleResistanceCoupledMixed");


    // Constructors

        scaleResistanceCoupledMixedFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&
        );

        scaleResistanceCoupledMixedFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const dictionary&
        );

        scaleResistanceCoupledMixedFvPatchScalarField
        (
            const scaleResistanceCoupledMixedFvPatchScalarField&,
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const fvPatchFieldMapper&
        );

        scaleResistanceCoupledMixedFvPatchScalarField
        (
            const scaleResistanceCoupledMixedFvPatchScalarField&
        );

        virtual tmp<fvPatchScalarField> clone() const
        {
            return tmp<fvPatchScalarField>
            (
                new scaleResistanceCoupledMixedFvPatchScalarField(*this)
            );
        }

        scaleResistanceCoupledMixedFvPatchScalarField
        (
            const scaleResistanceCoupledMixedFvPatchScalarField&,
            const DimensionedField<scalar, volMesh>&
        );

        virtual tmp<fvPatchScalarField> clone
        (
            const DimensionedField<scalar, volMesh>& iF
        ) const
        {
            return tmp<fvPatchScalarField>
            (
                new scaleResistanceCoupledMixedFvPatchScalarField(*this, iF)
            );
        }


    // Member Functions

        // Mapping functions

            //- Map (and resize as needed) from self given a mapping object
            virtual void autoMap(const fvPatchFieldMapper&);

            //- Reverse map the given fvPatchField onto this fvPatchField
            virtual void rmap
            (
                const fvPatchField<scalar>&,
                const labelList&
            );

        //- Update the coefficients associated with the patch field
        virtual void updateCoeffs();

        //- Write
        virtual void write(Ostream& os) const;
};


} // End namespace Foam

#endif

// ************************************************************************* //
