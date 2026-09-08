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
    Suspended solid: where the mass that does not attach goes.

    WHAT THIS CHANGES ABOUT WHAT THE MODEL PREDICTS.  Until now every mole the
    chemistry was allowed to precipitate ended on the wall, and the only other
    destination in the solver was a counter: the removal term booked detached
    solid and transported it nowhere.  With a sticking fraction below one, the
    reaction still happens and the ions still leave solution, but only part of
    the product anchors.  The rest is carried by the flow as particles and
    leaves the domain, which is a measurable quantity: a flow-through test section can
    filter its outlet and weigh what comes out.  The model therefore predicts
    two things where it predicted one, and the balance between them is the
    experimental handle on the sticking fraction.

    THE DISTINCTION THAT MATTERS.  Three things in this solver reduce the wall
    rate and only one of them puts mass in the flow.

      the onset gate and the coverage     area that has NOT reacted.  The
                                          transported totals of the wall cell
                                          are restored every step, so ions
                                          that PhreeqcRM would have
                                          precipitated on a bare or partly
                                          covered face never leave solution.
                                          Nothing is produced.

      the sticking fraction eta_f         area that HAS reacted.  The ions
                                          have left solution and are never
                                          restored; returning precipitated
                                          calcite to a supersaturated bulk
                                          would dissolve solid into water that
                                          cannot hold it.  The product that
                                          does not anchor becomes suspended
                                          solid in the wall cell.

      the removal term                    mass taken off the wall by shear.
                                          It becomes suspended solid in the
                                          same way, which is what turns the
                                          old detached-solid counter into a
                                          transported quantity.

    THE FIELD.  CaCO3susp is calcite in suspension, in moles per cubic metre of
    fluid.  It is advected by the same volumetric flux the aqueous species see
    and diffuses with a particle diffusivity (default 1e-11 m2/s, a
    Stokes-Einstein value for micron particles and negligible against
    advection) plus the same turbulent diffusivity the species carry.  The
    mass enters the field on the chemistry step itself, as an increment in the
    wall cell, exactly as PhreeqcRM's own update enters the aqueous fields, so
    the equation solved here carries no source: a source term would be spread
    over the following steps and the balance below would lag by a step.  The
    diagnostic field suspendedSource reports the same mass as a rate.  It does not dissolve: the bulk is supersaturated
    everywhere in the cases this closure serves, and dissolution where Omega is
    below one is a stated exclusion.  It does not re-deposit either; the
    reserved key particleSticking is parsed and warned about and is off in
    every run of this closure.

    THE BALANCE.  Solution loss = on the wall + in suspension + left the
    domain, printed each step in moles.  The solution loss is the extent the
    gate allowed, summed over chemistry steps; the wall term is each face's own
    thickness converted back to moles through its own porosity; the outlet term
    integrates the convective and diffusive flux through every open boundary in
    time.  It is the first line in this solver that closes across solution and
    solid together, and a non-zero residual means mass was created or lost by
    something other than the terms above.

    Spec: the stochastic-onset specification section 2.9
\*---------------------------------------------------------------------------*/

{
    volScalarField& cp = suspendedSolidFluid[i];

    const dimensionedScalar Dp
    (
        "Dp",
        dimensionSet(0, 2, -1, 0, 0, 0, 0),
        suspendedDiffusivityFluid[i]
    );

    // The convection scheme is read under the name of the FIRST species of
    // the case, so the suspended solid rides the TVD scheme the species
    // already declare and no case has to add an entry for it.  Cases set
    // divSchemes default none deliberately, and a new field with no entry
    // would stop the run.
    const word cpDivScheme
    (
        "div(phiV," + speciesNamesFluid[i][0] + ")"
    );

    fvScalarMatrix cpEqn
    (
        fvm::ddt(cp)
      + fvm::div(phiV, cp, cpDivScheme)
      - fvm::laplacian(Dp + Deff, cp)
    );

    // The linear solver settings are read under the name of the first species
    // too, for the same reason: the case declares a solver for its species and
    // the suspended field is one more scalar on the same mesh with the same
    // matrix character.
    cpEqn.solve
    (
        mesh.solverDict
        (
            finalIter
          ? word(speciesNamesFluid[i][0] + "Final")
          : speciesNamesFluid[i][0]
        )
    );

    // --- What left the domain this step ------------------------------------
    // The flux is taken from the MATRIX, so what is counted here is exactly
    // what the discretised equation moved through each boundary face,
    // convection and diffusion together, with the same schemes and the same
    // non-orthogonal correction.  Re-deriving it from the patch values would
    // agree only to the discretisation, and the balance below is meant to be
    // tighter than that.  A mapped wall carries no flux and contributes
    // nothing; an inlet holds the field at zero, so only a small diffusive
    // term survives there.
    scalar outRate = 0.0;
    {
        const surfaceScalarField cpFlux(cpEqn.flux());

        forAll(mesh.boundary(), patchI)
        {
            const fvPatch& p = mesh.boundary()[patchI];
            if (p.coupled() || p.size() == 0) continue;

            const fvsPatchScalarField& fp = cpFlux.boundaryField()[patchI];
            forAll(fp, faceI)
            {
                outRate += fp[faceI];
            }
        }
    }
    // Particles have no negative branch: a small undershoot of the transport
    // scheme is clipped and booked, so the inventory reported below is the
    // inventory the field holds.  It happens AFTER the flux above is read,
    // because fvMatrix::flux() evaluates against the field as it stands, and
    // clipping first would credit the boundaries with a flux the equation
    // never moved.
    // Booked as the change in the inventory the clip causes, measured the
    // same way the inventory itself is measured below, so that the two agree
    // by construction and a clip cannot open a gap in the balance.
    const scalar inventoryPreClip = gSum(cp.primitiveField()*mesh.V());
    forAll(cp, cellI)
    {
        if (cp[cellI] < 0.0)
        {
            cp[cellI] = 0.0;
        }
    }
    cp.correctBoundaryConditions();
    scalar clipped = gSum(cp.primitiveField()*mesh.V()) - inventoryPreClip;

    reduce(outRate, sumOp<scalar>());

    const scalar dtNow = mesh.time().deltaTValue();
    suspendedOutFluid[i] += outRate*dtNow;
    suspendedClippedFluid[i] += clipped;

    // --- The balance --------------------------------------------------------
    scalar wallMoles = 0.0;
    {
        const volScalarField& scaleThick = scaleThicknessFluid[i];
        const scalarField& VmEffCell = VmEffCellFluid[i];

        forAll(mesh.boundary(), patchI)
        {
            const fvPatch& p = mesh.boundary()[patchI];
            if (!isA<mappedPatchBase>(p.patch())) continue;

            const labelUList& wallCells = p.faceCells();
            const scalarField& magSf = p.magSf();

            forAll(wallCells, faceI)
            {
                const label cellI = wallCells[faceI];
                if (VmEffCell[cellI] > SMALL)
                {
                    wallMoles +=
                        scaleThick[cellI]*magSf[faceI]/VmEffCell[cellI];
                }
            }
        }
        reduce(wallMoles, sumOp<scalar>());
    }

    const scalar suspMoles = gSum(cp.primitiveField()*mesh.V());
    const scalar outMoles = suspendedOutFluid[i];
    const scalar lostMoles = suspendedClippedFluid[i];
    const scalar producedMoles = suspendedProducedFluid[i];
    const scalar reacted = suspendedReactedFluid[i];
    const scalar resid = reacted - wallMoles - suspMoles - outMoles + lostMoles;

    Info<< "  Suspended solid in region " << mesh.name() << ": inventory = "
        << suspMoles << " mol, left the domain = " << outMoles << " mol"
        << endl;
    Info<< "  Solution balance: loss = " << reacted << " mol = wall "
        << wallMoles << " + suspended " << suspMoles << " + out " << outMoles
        << ", residual = " << resid;
    if (mag(reacted) > SMALL)
    {
        Info<< " (" << mag(resid)/mag(reacted)*100.0 << " % of the loss)";
    }
    Info<< endl;

    suspendedLogFluid[i]
        << mesh.time().value() << "\t" << reacted << "\t" << producedMoles
        << "\t" << wallMoles << "\t" << suspMoles << "\t" << outMoles
        << "\t" << lostMoles << "\t" << resid << endl;
}
