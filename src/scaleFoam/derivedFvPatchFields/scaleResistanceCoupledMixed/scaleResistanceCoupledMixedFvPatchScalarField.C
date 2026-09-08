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
#include "uniformDimensionedFields.H"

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
    kappaScale_(2.19),
    scaleThicknessName_("scaleThickness"),
    kappaMismatchReported_(false)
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
    kappaScale_(dict.getOrDefault<scalar>("kappaScale", 2.19)),
    scaleThicknessName_
    (
        dict.getOrDefault<word>("scaleThicknessField", "scaleThickness")
    ),
    kappaMismatchReported_(false)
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
    kappaScale_(ptf.kappaScale_),
    scaleThicknessName_(ptf.scaleThicknessName_),
    kappaMismatchReported_(ptf.kappaMismatchReported_)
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
    kappaScale_(wtcsf.kappaScale_),
    scaleThicknessName_(wtcsf.scaleThicknessName_),
    kappaMismatchReported_(wtcsf.kappaMismatchReported_)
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
    kappaScale_(wtcsf.kappaScale_),
    scaleThicknessName_(wtcsf.scaleThicknessName_),
    kappaMismatchReported_(wtcsf.kappaMismatchReported_)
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

    // The own-side conductance carries NO deposit term.  It has to be the
    // conductance the finite-volume energy equation applies at this patch,
    // kappa*deltaCoeffs, otherwise the flux the mixed weighting solves for and
    // the flux the discretisation delivers are two different fluxes and the
    // interface stops conserving energy as soon as a deposit exists (V-14).
    const scalarField myKDelta(kappaTp * patch().deltaCoeffs());

    const fvMesh& mesh = patch().boundaryMesh().mesh();

    // Deposit thickness in this patch's face order.  The field is constructed
    // on the fluid mesh only, so the solid side finds nothing here and is
    // served below by the neighbour's values through distribute().
    scalarField deltaScale(patch().size(), Zero);
    bool ownDeposit = false;

    // The deposit's conductivity, face by face.  With a porosity drawn per
    // face (the stochastic onset closure, section 2.7 of its specification)
    // the deposit mass is the conserved quantity and each face's own porosity
    // sets both its thickness and its conductivity, so one number for the
    // layer no longer describes it.  A negative entry means "the field was
    // not registered", and the scalar value found below is used instead,
    // which is what every case without that closure gets.
    scalarField deltaKappa(patch().size(), -1.0);

    if (mesh.foundObject<volScalarField>(scaleThicknessName_))
    {
        const volScalarField& scaleThick =
            mesh.lookupObject<volScalarField>(scaleThicknessName_);

        deltaScale =
            scaleThick.boundaryField()[patch().index()].patchInternalField();

        ownDeposit = true;

        if (mesh.foundObject<volScalarField>("depositKappaEffField"))
        {
            const volScalarField& kf =
                mesh.lookupObject<volScalarField>("depositKappaEffField");
            deltaKappa =
                kf.boundaryField()[patch().index()].patchInternalField();
        }
    }

    // Get neighbour temperature, KDelta and deposit thickness
    scalarField nbrIntFld;
    scalarField nbrKDelta;
    scalarField nbrDeltaScale;
    scalarField nbrDeltaKappa;

    scalar Qnbr = 0.0;
    bool haveQnbr = false;

    // Kept so the deposit basis can be looked up on the mesh that carries the
    // deposit, which on the solid side is the neighbour's.
    const fvMesh* nbrMeshPtr = nullptr;

    if (mpp.sameWorld())
    {
        const auto& nbrMesh = refCast<const fvMesh>(mpp.sampleMesh());
        nbrMeshPtr = &nbrMesh;
        const label nbrPatchID = mpp.samplePolyPatch().index();
        const auto& nbrPatch = nbrMesh.boundary()[nbrPatchID];

        const auto& nbrField =
            refCast<const scaleResistanceCoupledMixedFvPatchScalarField>
            (
                nbrPatch.lookupPatchField<volScalarField>(TnbrName_)
            );

        const scalarField nbrKappa
        (
            nbrField.temperatureCoupledBase::kappa(nbrField)
        );

        nbrIntFld = nbrField.patchInternalField();
        nbrKDelta = nbrKappa * nbrPatch.deltaCoeffs();

        if (nbrMesh.foundObject<volScalarField>(scaleThicknessName_))
        {
            const volScalarField& nbrScaleThick =
                nbrMesh.lookupObject<volScalarField>(scaleThicknessName_);

            nbrDeltaScale =
                nbrScaleThick.boundaryField()[nbrPatchID].patchInternalField();
        }
        else
        {
            nbrDeltaScale = scalarField(nbrPatch.size(), Zero);
        }

        if (nbrMesh.foundObject<volScalarField>("depositKappaEffField"))
        {
            const volScalarField& nbrKf =
                nbrMesh.lookupObject<volScalarField>("depositKappaEffField");

            nbrDeltaKappa =
                nbrKf.boundaryField()[nbrPatchID].patchInternalField();
        }
        else
        {
            nbrDeltaKappa = scalarField(nbrPatch.size(), -1.0);
        }

        if (debug)
        {
            // The rate the neighbour's own discretisation delivers, computed
            // on the neighbour's mesh.  This is the two-sided check: after the
            // correction the two rates must be equal and opposite.
            Qnbr = gSum(nbrKappa*nbrPatch.magSf()*nbrField.snGrad());
            haveQnbr = true;
        }
    }
    else
    {
        nbrIntFld = patchInternalField();
        nbrKDelta = myKDelta;
        nbrDeltaScale = deltaScale;
        nbrDeltaKappa = deltaKappa;
    }
    distribute(this->internalField().name() + "_value", nbrIntFld);
    distribute(this->internalField().name() + "_weights", nbrKDelta);
    distribute(this->internalField().name() + "_scaleThickness", nbrDeltaScale);
    distribute(this->internalField().name() + "_depositKappa", nbrDeltaKappa);

    if (!ownDeposit)
    {
        deltaScale = nbrDeltaScale;
        deltaKappa = nbrDeltaKappa;
    }

    // --- The deposit conductivity, from the one source (B-02) ------------
    // kappa_eff = eps*kappa_water + (1 - eps)*kappa_solid is formed once in
    // fluid/createSpeciesFields.H and registered on the fluid mesh.  This side
    // uses its own mesh's copy when it has one and the neighbour's otherwise,
    // which is the same rule the deposit thickness follows above.  With no
    // copy registered the patch-dictionary value is used and the behaviour is
    // what it was before B-02.
    scalar kappaDeposit = kappaScale_;
    scalar kappaSolidSrc = kappaScale_;
    word kappaSrcRegion = "the patch dictionary";
    {
        const fvMesh* srcMesh = nullptr;
        if (mesh.foundObject<uniformDimensionedScalarField>("depositKappaEff"))
        {
            srcMesh = &mesh;
        }
        else if
        (
            nbrMeshPtr
         && nbrMeshPtr->foundObject<uniformDimensionedScalarField>
            (
                "depositKappaEff"
            )
        )
        {
            srcMesh = nbrMeshPtr;
        }

        if (srcMesh)
        {
            kappaDeposit =
                srcMesh->lookupObject<uniformDimensionedScalarField>
                (
                    "depositKappaEff"
                ).value();
            kappaSolidSrc =
                srcMesh->lookupObject<uniformDimensionedScalarField>
                (
                    "depositKappaSolid"
                ).value();
            kappaSrcRegion = srcMesh->name();

            if
            (
                !kappaMismatchReported_
             && mag(kappaSolidSrc - kappaScale_) > 1e-10
            )
            {
                kappaMismatchReported_ = true;
                WarningInFunction
                    << "on " << mesh.name() << ':' << patch().name()
                    << ": the patch dictionary gives kappaScale = "
                    << kappaScale_ << " W/(m K) while constant/"
                    << kappaSrcRegion << "/speciesProperties gives "
                    << kappaSolidSrc << " W/(m K).  The speciesProperties"
                    << " entry is the one source of truth and is the value"
                    << " used.  Make the two agree." << endl;
            }
        }
    }

    // The deposit resistance goes on the NEIGHBOUR conductance of each side.
    // Both sides then use the same three resistances, R_own + R_scale + R_nbr,
    // each side's own conductance is the one its discretisation applies, and
    // the deposit is counted exactly once across the interface.  This is the
    // construction of the stock thicknessLayers option.
    scalarField nbrKDeltaEff(nbrKDelta);

    forAll(nbrKDeltaEff, i)
    {
        if (deltaScale[i] > SMALL)
        {
            const scalar kappaHere =
                (deltaKappa[i] > 0) ? deltaKappa[i] : kappaDeposit;
            const scalar R_nbr = 1.0 / nbrKDelta[i];
            const scalar R_scale = deltaScale[i] / kappaHere;
            nbrKDeltaEff[i] = 1.0 / (R_nbr + R_scale);
        }
    }

    // Report scale effect if non-zero
    const scalar maxDelta = gMax(deltaScale);
    if (maxDelta > SMALL)
    {
        Info<< "  Scale resistance on " << mesh.name() << ':' << patch().name()
            << ": max_delta=" << maxDelta << " m"
            << ", kappa_eff=" << kappaDeposit << " W/(m K)"
            << ", max_R=" << maxDelta / kappaDeposit << " m2K/W"
            << ", deposit from "
            << (ownDeposit ? "this region" : "the neighbour region")
            << endl;
    }

    // Mixed BC coefficients
    this->refValue() = nbrIntFld;
    this->refGrad() = Zero;
    this->valueFraction() = nbrKDeltaEff / (nbrKDeltaEff + myKDelta);

    mixedFvPatchScalarField::updateCoeffs();

    if (debug)
    {
        const scalar Q = gSum(kappaTp * patch().magSf() * snGrad());

        Info<< mesh.name() << ':' << patch().name() << ':'
            << this->internalField().name() << " <- "
            << mpp.sampleRegion() << ':' << mpp.samplePatch() << ':'
            << this->internalField().name() << " :"
            << " heat[W]:" << Q;

        if (haveQnbr)
        {
            Info<< " heatNbr[W]:" << Qnbr
                << " imbalance[%]:"
                << 100.0*(Q + Qnbr)/max(mag(Q), VSMALL);
        }

        Info<< " Rscale_max[m2K/W]:" << maxDelta/kappaDeposit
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
    // Written only when it is not the default, so that restart files of
    // existing cases stay byte for byte what they were.
    os.writeEntryIfDifferent<word>
    (
        "scaleThicknessField",
        "scaleThickness",
        scaleThicknessName_
    );
    temperatureCoupledBase::write(os);
    mappedPatchFieldBase<scalar>::write(os);
}


// ************************************************************************* //
