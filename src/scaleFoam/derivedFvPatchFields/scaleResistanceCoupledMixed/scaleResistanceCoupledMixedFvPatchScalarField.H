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

    Reads a volScalarField of deposit thickness (default name
    "scaleThickness") and enters the per-face resistance
    R_scale = delta_scale / kappa_eff into the series network across the
    interface,

        T_solid --R_solid--> T_metal --R_scale--> T_deposit --R_fluid--> T_fluid

    The resistance is placed on the NEIGHBOUR conductance of each side, which
    is the construction the stock thicknessLayers/kappaLayers option of
    turbulentTemperatureCoupledBaffleMixed uses.  The own-side conductance is
    then kappa*deltaCoeffs, which is the conductance the finite-volume energy
    equation applies at the patch, so the mixed weighting and the delivered
    flux use one and the same network and the deposit is counted exactly once.
    The fluid face carries the deposit-surface temperature and the solid face
    the metal-surface temperature.

    The deposit-thickness field exists on the fluid mesh only.  A side whose
    own mesh does not carry it receives the neighbour's values through the
    same mapping that carries Tnbr.

    THE DEPOSIT CONDUCTIVITY IS NOT OWNED BY THIS CLASS (B-02).  A CaCO3
    deposit is calcite plus the water in its pores, and the conductivity the
    layer actually has is the effective one,

        kappa_eff = eps*kappa_water + (1 - eps)*kappa_solid,

    formed once per fluid region in fluid/createSpeciesFields.H from
    constant/<region>/speciesProperties and registered on the fluid mesh as
    depositKappaEff.  This condition looks it up there, and on the solid side
    it looks it up on the neighbour mesh, which is where the deposit lives.
    The patch-dictionary entry kappaScale is the SOLID-phase conductivity, the
    same quantity speciesProperties calls kappaScale; it is still read so that
    every committed dictionary parses unchanged, and it is checked against the
    one source.  If the two disagree the condition warns once, names both
    entries, and uses the one source.  If no source is registered, for example
    in a single-region harness, the patch-dictionary value is used and the
    behaviour is what it was before B-02.

    At the default porosity of zero, kappa_eff is kappa_solid exactly, so a
    case that declares no porosity is unaffected bit-for-bit.

    Spec: the porosity-basis specification

    With no deposit the construction reduces term for term to
    turbulentTemperatureCoupledBaffleMixed.

Usage
    \verbatim
    <patchName>
    {
        type            scaleResistanceCoupledMixed;
        Tnbr            T;
        kappaScale      2.19;   // CaCO3 SOLID-phase conductivity [W/(m·K)]
        kappaMethod     fluidThermo;
        scaleThicknessField scaleThickness;  // optional; this is the default
        value           uniform 300;
    }
    \endverbatim

    kappaScale must be given the same value on both sides of the interface and
    the same value as constant/<fluidRegion>/speciesProperties.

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

        //- Solid-phase thermal conductivity of the deposit [W/(m·K)].
        //  The patch-dictionary copy; the value actually used is the
        //  effective conductivity from the one source (see the file header).
        scalar kappaScale_;

        //- Name of the deposit-thickness field [m]
        word scaleThicknessName_;

        //- Whether the one-source mismatch has already been reported
        mutable bool kappaMismatchReported_;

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

        //- Deposit thermal conductivity read from this patch's own
        //  dictionary entry [W/(m.K)].  Added for the A-29 kappaScale
        //  cross-check (scaleFoam.C); changes no behaviour.
        scalar kappaScale() const
        {
            return kappaScale_;
        }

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
