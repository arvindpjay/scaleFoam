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
    The wall shear stress on each kinetic wall cell, read once per chemistry
    step and shared by every closure that needs it.

    Two closures read it, and before this file existed the first of them
    formed it inline:

      - the growth-rate residence-time factor, fluid/shearFactor.H,
        the shear-factor specification
      - the wall-shear term on the induction time, applied in
        fluid/inductionGate.H, the onset-shear specification

    Both read the same quantity and a case may carry either or both, so the
    field is built here once per chemistry step whatever is on.

    WHAT IS FORMED.

        tau_w = |(-n) . devRhoReff|                                     [Pa]

    on each face of a coupled (mapped) patch, from the turbulence model's own
    effective stress tensor.  That is exactly the quantity OpenFOAM's
    wallShearStress function object reports and exactly the quantity the
    Kern-Seaton removal term already reads, so no correlation enters.  A wall
    cell carrying more than one coupled face takes the area-weighted mean of
    its faces.  Cells outside the kinetic wall row keep zero.

    THE SOURCE.  shearFactorSource 'wallShearStress' re-forms the field every
    chemistry step; 'frozen' evaluates it once, on the first chemistry step
    after a reading closure becomes active, and holds it for the rest of the
    run.  Every anchor-family case freezes the flow after its development
    phase, so the two return the same field there and 'frozen' saves the
    stress-tensor construction on every chemistry step.  Selecting 'frozen'
    while the flow is still being solved is warned about at the step the field
    is captured.  The key is shared by both closures for the same reason the
    field is.

    THE ARITHMETIC IS UNCHANGED.  The loop below is the one shearFactor.H
    carried before this file existed, moved without alteration: the same patch
    order, the same area weighting, the same accumulate-then-divide.  A case
    running the growth-rate factor therefore returns what it returned before,
    byte for byte.

    THE FLOOR.  wallShearFloor, in Pa, is applied here and nowhere else, so
    both closures read one number:

        tau_w <- max(tau_w, wallShearFloor)

    With the draw shut, tau_w goes to zero, the residence-time factor runs to
    its upper clip and the induction term leaves t_ind unlengthened.  Neither
    is the physics of a chamber in which natural convection still moves water
    past the sheath.  The floor is a DECLARED closure standing for that
    convection; the duty-cycle specification section 2.4 derives 0.05
    to 0.16 Pa for a heated chamber of appliance scale from a Grashof-number
    estimate at the sheath-to-water temperature difference.  The default is
    zero, at which the branch is never taken and the field is what it was.

    The floor is applied on every chemistry step, including the steps on which
    a 'frozen' field is re-used rather than re-formed, which is idempotent and
    keeps one statement of where the floor lives.  The fraction of kinetic wall
    faces sitting AT the floor is reported every step: it is the observable
    that says whether the run is in the shear-driven regime or in the floored
    one, and it is the column the duty-phase report carries.
\*---------------------------------------------------------------------------*/

{
    const bool frozenSrcWs = (shearFactorSourceFluid[i] == "frozen");

    if (!frozenSrcWs || !shearFactorCapturedFluid[i])
    {
        if (frozenSrcWs && !frozenFlowFluid[i])
        {
            WarningInFunction
                << "shearFactorSource is 'frozen' in region "
                << regionMesh.name() << " and the flow is still being solved "
                << "at t = " << runTime.timeName() << ".  The captured wall "
                << "shear is a snapshot of a developing flow and is held for "
                << "the rest of the run." << endl;
        }

        volScalarField& tauFieldWs = wallShearTauFluid[i];
        const labelList& sIndexWs = shearKIndexFluid[i];

        const tmp<volSymmTensorField> tReffWs =
            turbulenceFluid[i].devRhoReff();

        scalarField tauAWs(regionMesh.nCells(), 0.0);
        scalarField areaWs(regionMesh.nCells(), 0.0);

        const fvBoundaryMesh& bMeshWs = regionMesh.boundary();
        forAll(bMeshWs, patchI)
        {
            const fvPatch& patchWs = bMeshWs[patchI];

            // Only the coupled (mapped) patches carry a deposit, and only
            // their faces have a wall shear a closure can read.
            if (!isA<mappedPatchBase>(patchWs.patch())) continue;

            const labelUList& wallCellsWs = patchWs.faceCells();
            const scalarField& magSfWs = patchWs.magSf();
            const vectorField nHatWs(patchWs.nf());
            const symmTensorField& ReffPWs =
                tReffWs().boundaryField()[patchI];

            forAll(wallCellsWs, faceI)
            {
                const label cellI = wallCellsWs[faceI];
                if (sIndexWs[cellI] < 0) continue;

                const scalar twWs =
                    mag((-nHatWs[faceI]) & ReffPWs[faceI]);

                tauAWs[cellI] += twWs*magSfWs[faceI];
                areaWs[cellI] += magSfWs[faceI];
            }
        }

        forAll(sIndexWs, cellI)
        {
            if (sIndexWs[cellI] < 0) continue;
            if (areaWs[cellI] <= SMALL) continue;

            tauFieldWs[cellI] = tauAWs[cellI]/areaWs[cellI];
        }

        tauFieldWs.correctBoundaryConditions();

        if (frozenSrcWs)
        {
            shearFactorCapturedFluid[i] = true;
            Info<< "  Wall shear captured and held (source frozen)" << endl;
        }
    }

    // --- The floor, and the fraction of faces sitting on it ---------------
    if (wallShearFloorFluid[i] > 0)
    {
        const scalar floorWs = wallShearFloorFluid[i];
        volScalarField& tauFieldFl = wallShearTauFluid[i];
        const labelList& sIndexFl = shearKIndexFluid[i];

        label nFlooredWs = 0;
        label nWallWs = 0;
        scalar tauRawMinWs = GREAT;
        scalar tauRawMaxWs = -GREAT;

        forAll(sIndexFl, cellI)
        {
            if (sIndexFl[cellI] < 0) continue;

            nWallWs++;
            tauRawMinWs = min(tauRawMinWs, tauFieldFl[cellI]);
            tauRawMaxWs = max(tauRawMaxWs, tauFieldFl[cellI]);

            if (tauFieldFl[cellI] < floorWs)
            {
                tauFieldFl[cellI] = floorWs;
                nFlooredWs++;
            }
        }

        tauFieldFl.correctBoundaryConditions();

        reduce(nFlooredWs, sumOp<label>());
        reduce(nWallWs, sumOp<label>());
        reduce(tauRawMinWs, minOp<scalar>());
        reduce(tauRawMaxWs, maxOp<scalar>());

        wallShearFloorFractionFluid[i] =
            (nWallWs > 0) ? scalar(nFlooredWs)/scalar(nWallWs) : 0.0;

        Info<< "  Wall-shear floor: " << floorWs << " Pa on "
            << nFlooredWs << " of " << nWallWs << " wall faces ("
            << 100.0*wallShearFloorFractionFluid[i]
            << " %), tau_w before the floor = [" << tauRawMinWs << ", "
            << tauRawMaxWs << "] Pa" << endl;
    }
}
