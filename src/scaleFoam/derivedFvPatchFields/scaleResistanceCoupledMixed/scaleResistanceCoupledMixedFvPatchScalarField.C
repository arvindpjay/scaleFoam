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

\*---------------------------------------------------------------------------*/

#include "scaleResistanceCoupledMixedFvPatchScalarField.H"
#include "addToRunTimeSelectionTable.H"
#include "fvPatchFieldMapper.H"
#include "volFields.H"
#include "mappedPatchBase.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(scaleResistanceCoupledMixedFvPatchScalarField, 0);

    addToRunTimeSelectionTable
    (
        fvPatchScalarField,
        scaleResistanceCoupledMixedFvPatchScalarField,
        dictionary
    );
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::scaleResistanceCoupledMixedFvPatchScalarField::
scaleResistanceCoupledMixedFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    mixedFvPatchScalarField(p, iF),
    temperatureCoupledBase(patch()),
    mappedPatchFieldBase<scalar>
    (
        mappedPatchFieldBase<scalar>::mapper(p, iF),
        *this
    ),
    TnbrName_("T"),
    kappaScale_(2.19)
{
    this->refValue() = Zero;
    this->refGrad() = Zero;
    this->valueFraction() = 1.0;
}


Foam::scaleResistanceCoupledMixedFvPatchScalarField::
scaleResistanceCoupledMixedFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    mixedFvPatchScalarField(p, iF),
    temperatureCoupledBase(patch(), dict),
    mappedPatchFieldBase<scalar>
    (
        mappedPatchFieldBase<scalar>::mapper(p, iF),
        *this,
        dict
    ),
    TnbrName_(dict.getOrDefault<word>("Tnbr", "T")),
    kappaScale_(dict.getOrDefault<scalar>("kappaScale", 2.19))
{
    if (!isA<mappedPatchBase>(this->patch().patch()))
    {
        FatalErrorInFunction
            << "Patch type '" << p.patch().type()
            << "' not type '" << mappedPatchBase::typeName << "'"
            << "\n    for patch " << p.name()
            << " of field " << internalField().name()
            << " in file " << internalField().objectPath()
            << exit(FatalError);
    }

    this->readValueEntry(dict, IOobjectOption::MUST_READ);

    if (this->readMixedEntries(dict))
    {
        // Full restart
    }
    else
    {
        refValue() = *this;
        refGrad() = Zero;
        valueFraction() = 1.0;
    }
}


Foam::scaleResistanceCoupledMixedFvPatchScalarField::
scaleResistanceCoupledMixedFvPatchScalarField
(
    const scaleResistanceCoupledMixedFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    mixedFvPatchScalarField(ptf, p, iF, mapper),
    temperatureCoupledBase(patch(), ptf),
    mappedPatchFieldBase<scalar>
    (
        mappedPatchFieldBase<scalar>::mapper(p, iF),
        *this,
        ptf
    ),
    TnbrName_(ptf.TnbrName_),
    kappaScale_(ptf.kappaScale_)
{}


Foam::scaleResistanceCoupledMixedFvPatchScalarField::
scaleResistanceCoupledMixedFvPatchScalarField
(
    const scaleResistanceCoupledMixedFvPatchScalarField& wtcsf
)
:
    mixedFvPatchScalarField(wtcsf),
    temperatureCoupledBase(patch(), wtcsf),
    mappedPatchFieldBase<scalar>
    (
        mappedPatchFieldBase<scalar>::mapper(patch(), wtcsf.internalField()),
        *this,
        wtcsf
    ),
    TnbrName_(wtcsf.TnbrName_),
    kappaScale_(wtcsf.kappaScale_)
{}


Foam::scaleResistanceCoupledMixedFvPatchScalarField::
scaleResistanceCoupledMixedFvPatchScalarField
(
    const scaleResistanceCoupledMixedFvPatchScalarField& wtcsf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    mixedFvPatchScalarField(wtcsf, iF),
    temperatureCoupledBase(patch(), wtcsf),
    mappedPatchFieldBase<scalar>
    (
        mappedPatchFieldBase<scalar>::mapper(patch(), iF),
        *this,
        wtcsf
    ),
    TnbrName_(wtcsf.TnbrName_),
    kappaScale_(wtcsf.kappaScale_)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::scaleResistanceCoupledMixedFvPatchScalarField::autoMap
(
    const fvPatchFieldMapper& mapper
)
{
    mixedFvPatchScalarField::autoMap(mapper);
    temperatureCoupledBase::autoMap(mapper);
}


void Foam::scaleResistanceCoupledMixedFvPatchScalarField::rmap
(
    const fvPatchField<scalar>& ptf,
    const labelList& addr
)
{
    mixedFvPatchScalarField::rmap(ptf, addr);

    const auto& tiptf =
        refCast<const scaleResistanceCoupledMixedFvPatchScalarField>(ptf);

    temperatureCoupledBase::rmap(tiptf, addr);
}


void Foam::scaleResistanceCoupledMixedFvPatchScalarField::updateCoeffs()
{
    if (updated())
    {
        return;
    }

    const int oldTag = UPstream::incrMsgType();

    // Get the coupling information from mappedPatchBase
    const mappedPatchBase& mpp =
        mappedPatchFieldBase<scalar>::mapper
        (
            patch(),
            this->internalField()
        );

    const scalarField& Tp = *this;

    // My kappa from thermo
    const scalarField kappaTp(temperatureCoupledBase::kappa(Tp));

    // Compute myKDelta = kappa * deltaCoeffs (base, without scale)
    scalarField myKDelta(kappaTp * patch().deltaCoeffs());

    // Add dynamic scale resistance per face
    const fvMesh& mesh = patch().boundaryMesh().mesh();
    if (mesh.foundObject<volScalarField>("scaleThickness"))
    {
        const volScalarField& scaleThick =
            mesh.lookupObject<volScalarField>("scaleThickness");

        const label patchI = patch().index();
        const scalarField deltaScale
        (
            scaleThick.boundaryField()[patchI].patchInternalField()
        );

        // Harmonic mean: 1/KDelta_eff = 1/KDelta_base + delta_scale/k_scale
        forAll(myKDelta, i)
        {
            if (deltaScale[i] > SMALL)
            {
                const scalar R_base = 1.0 / myKDelta[i];
                const scalar R_scale = deltaScale[i] / kappaScale_;
                myKDelta[i] = 1.0 / (R_base + R_scale);
            }
        }

        // Report scale effect if non-zero
        const scalar maxDelta = gMax(deltaScale);
        if (maxDelta > SMALL)
        {
            Info<< "  Scale resistance on " << patch().name()
                << ": max_delta=" << maxDelta << " m"
                << ", max_R=" << maxDelta / kappaScale_ << " m2K/W"
                << endl;
        }
    }

    // Get neighbour temperature and KDelta
    scalarField nbrIntFld;
    scalarField nbrKDelta;

    if (mpp.sameWorld())
    {
        const auto& nbrMesh = refCast<const fvMesh>(mpp.sampleMesh());
        const label nbrPatchID = mpp.samplePolyPatch().index();
        const auto& nbrPatch = nbrMesh.boundary()[nbrPatchID];

        const auto& nbrField =
            refCast<const scaleResistanceCoupledMixedFvPatchScalarField>
            (
                nbrPatch.lookupPatchField<volScalarField>(TnbrName_)
            );

        nbrIntFld = nbrField.patchInternalField();
        nbrKDelta =
            nbrField.temperatureCoupledBase::kappa(nbrField)
          * nbrPatch.deltaCoeffs();
    }
    else
    {
        nbrIntFld = patchInternalField();
        nbrKDelta = myKDelta;
    }
    distribute(this->internalField().name() + "_value", nbrIntFld);
    distribute(this->internalField().name() + "_weights", nbrKDelta);

    // Mixed BC coefficients
    this->refValue() = nbrIntFld;
    this->refGrad() = Zero;
    this->valueFraction() = nbrKDelta / (nbrKDelta + myKDelta);

    mixedFvPatchScalarField::updateCoeffs();

    if (debug)
    {
        scalar Q = gSum(kappaTp * patch().magSf() * snGrad());

        Info<< mesh.name() << ':' << patch().name() << ':'
            << this->internalField().name() << " <- "
            << mpp.sampleRegion() << ':' << mpp.samplePatch() << ':'
            << this->internalField().name() << " :"
            << " heat[W]:" << Q
            << " Twall min:" << gMin(*this)
            << " max:" << gMax(*this)
            << " avg:" << gAverage(*this)
            << endl;
    }

    UPstream::msgType(oldTag);
}


void Foam::scaleResistanceCoupledMixedFvPatchScalarField::write
(
    Ostream& os
) const
{
    mixedFvPatchField<scalar>::write(os);
    os.writeEntry("Tnbr", TnbrName_);
    os.writeEntry("kappaScale", kappaScale_);
    temperatureCoupledBase::write(os);
    mappedPatchFieldBase<scalar>::write(os);
}


// ************************************************************************* //
