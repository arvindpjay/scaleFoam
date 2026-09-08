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
    Wall deposit thickness update: kinetic accumulation and, when enabled,
    Kern-Seaton shear-driven removal.

        dx_f/dt = phi_d - K_r * tau_w * x_f

    Both terms are integrated together by the exact solution for constant
    coefficients.  They must NOT be split -- adding phi_d*dt and then decaying
    the result gives an asymptote of phi_d*dt*exp(-a*dt)/(1-exp(-a*dt)), which
    collapses to zero for large a*dt instead of tending to phi_d/a.

    Removal is disabled unless kernSeatonKr > 0, so existing cases are
    unaffected bit-for-bit.

    WHERE THE REMOVED MASS GOES.  Kern-Seaton removal is mechanical detachment
    of solid material -- crystals, clusters and deposit fragments entrained by
    the flow (Kern and Seaton 1959; Yiantsios and Karabelas 1994; Bohnet 2016
    observed it directly by CCD).  It is NOT dissolution, and the removed
    CaCO3 must NOT be returned to the wall cell as dissolved Ca and C(4):
    the bulk here is supersaturated (Omega ~ 5-11), so putting calcite back
    into solution would run the thermodynamics backwards.

    Nothing is destroyed by omitting that return.  PhreeqcRM holds the solid
    as kinetic calcite and scaleThickness only MIRRORS it -- the deposit is
    never harvested out of PHREEQC -- so the chemical inventory
    (solution + KIN_Calcite) is conserved whether removal runs or not, and
    conservationCheck, which sums transported species only, is untouched.
    The rate law in the .pqi carries no surface-area term (M never enters),
    so the mirror diverging from the inventory has no kinetic consequence
    either.

    What WAS missing is accounting: the detached material went nowhere and the
    deposit balance could not be closed.  scaleDeposited and scaleRemoved fix
    that, maintaining the auditable invariant

        scaleThickness == scaleDeposited - scaleRemoved

    checked by U-7 in cases/tests/t03_kern_seaton_unit.

    Motivation (ADR-067).  Wall shear supplies Re dependence that an activation
    energy cannot: tau_w ~ Re^1.75 gives 3.4x between Re = 6000 and 12000,
    while reaching the measured Re trend through kinetics alone would need
    Ea ~ 233 kJ/mol, above any defensible value.

    Spec: the Kern-Seaton removal specification
\*---------------------------------------------------------------------------*/

// delta_scale: phi_d = precipRate * V_cell * V_m/(1-eps) / A_face   [m/s]
//
// V_m/(1-eps) is the DEPOSIT BASIS: the volume of porous layer that one mole
// of precipitated calcite occupies.  It is read once per fluid region in
// createSpeciesFields.H from constant/<region>/speciesProperties as
// molarVolume (default 36.93e-6 m3/mol, the calcite Vm of phreeqc.dat) and
// depositPorosity (default 0, the dense-crystal basis this file used to
// hard-code).  Nothing here reads a dictionary; the scalar arrives formed.
// Spec: the porosity-basis specification
{
    volScalarField& scaleThick = scaleThicknessFluid[i];
    volScalarField& scaleDep = scaleDepositedFluid[i];
    volScalarField& scaleRem = scaleRemovedFluid[i];
    const volScalarField& precipRate = precipitationRateFluid[i];
    // chemDt = chemistryInterval * deltaT (set in scaleFoam.C)
    const scalar dt = chemDt;

    // Deposit basis for this region: V_m/(1-eps)  [m3/mol].  At the default
    // porosity of zero this is exactly the calcite molar volume 36.93e-6.
    // With porosityRange set the basis is per face, and this array carries
    // the case's single value on every cell otherwise, so the arithmetic
    // below is unchanged.
    const scalarField& VmEffCell = VmEffCellFluid[i];

    // --- Lateral growth (SOC section 2.8) --------------------------------
    // Crystal growth is normal to the local deposit surface, so a bump grows
    // sideways as well as upward and a rough front fills in at scales below
    // its own thickness.  The MOLE increment on a face this step is therefore
    // spread over its two-ring wall-patch neighbourhood by a Gaussian kernel
    // whose width is c_s times that face's own thickness, normalised so that
    // every mole the chemistry produced is still deposited somewhere.  On a
    // bare wall the width is zero and nothing moves.  Mass is the conserved
    // quantity, which is why the redistribution is done in moles and the
    // thickness formed afterwards from each receiving face's own basis.
    const scalar cLat =
        stochasticOnsetFluid[i] ? lateralGrowthFluid[i] : 0.0;
    const bool lateralOn = (cLat > 0);
    scalarField molSmoothed;

    if (lateralOn)
    {
        const labelList& kinCells = kineticLocalCellsFluid[i];
        const labelList& chemMap = chemCellMapFluid[i];
        const labelListList& lat = lateralNeighboursFluid[i];
        const List<scalarList>& latD = lateralDistancesFluid[i];

        scalarField molIn(kinCells.size(), 0.0);
        forAll(kinCells, k)
        {
            const label cellI = chemMap[kinCells[k]];
            molIn[k] =
                max(precipRate[cellI], 0.0)*regionMesh.V()[cellI]*dt;
        }

        molSmoothed.setSize(kinCells.size(), 0.0);
        forAll(kinCells, k)
        {
            if (molIn[k] <= 0.0) continue;

            const scalar ls = cLat*scaleThick[chemMap[kinCells[k]]];
            if (ls <= SMALL || lat[k].size() < 2)
            {
                molSmoothed[k] += molIn[k];
                continue;
            }

            const scalarList& d = latD[k];
            scalar wSum = 0.0;
            forAll(d, n)
            {
                wSum += Foam::exp(-0.5*d[n]*d[n]/(ls*ls));
            }
            forAll(d, n)
            {
                molSmoothed[lat[k][n]] +=
                    molIn[k]*Foam::exp(-0.5*d[n]*d[n]/(ls*ls))/wSum;
            }
        }
    }

    const labelList& kIndexAcc = stochasticOnsetFluid[i]
        ? onsetKIndexFluid[i]
        : labelList::null();

    const scalar Kr = kernSeatonKrFluid[i];
    const bool removalOn = (Kr > 0);

    // Wall shear from the effective stress tensor -- the same quantity
    // OpenFOAM's wallShearStress functionObject reports, so no new
    // correlation enters here.  Only constructed when removal is active.
    tmp<volSymmTensorField> tReff;
    if (removalOn)
    {
        tReff = turbulenceFluid[i].devRhoReff();
    }

    // Look for fluid-solid interface patches
    const fvBoundaryMesh& bMesh = regionMesh.boundary();

    scalar tauMin = GREAT;
    scalar tauMax = -GREAT;
    scalar removedMax = 0.0;

    forAll(bMesh, patchI)
    {
        const fvPatch& patch = bMesh[patchI];

        // Only process mapped (coupled) patches -- the fluid-solid interface
        if (isA<mappedPatchBase>(patch.patch()))
        {
            const labelUList& wallCells = patch.faceCells();
            const scalarField& magSf = patch.magSf();

            forAll(wallCells, faceI)
            {
                const label cellI = wallCells[faceI];
                const scalar V_cell = regionMesh.V()[cellI];
                const scalar A_face = magSf[faceI];

                if (A_face <= SMALL) continue;

                // Deposition flux [m/s]; precipRate is mol/m3/s, positive
                // means precipitation.  Dissolution is not fed back here.
                // With lateral growth on, the moles this face receives have
                // already been redistributed, so the flux is formed from the
                // received moles instead of from the local rate.
                scalar phi_d =
                    max(precipRate[cellI], 0.0) * V_cell * VmEffCell[cellI]
                  / A_face;

                if (lateralOn && kIndexAcc[cellI] >= 0 && dt > SMALL)
                {
                    phi_d = molSmoothed[kIndexAcc[cellI]]
                          * VmEffCell[cellI] / (A_face*dt);
                }

                // The flow-clock half of the deposit ledger: the moles this
                // face actually receives on this chemistry step, counted from
                // the thickness increment through the face's own deposit
                // basis.  Spec: the deposit macro-step specification
                // section 3.  It is a counter only and changes no result.
                if (VmEffCell[cellI] > SMALL)
                {
                    const scalar dN =
                        phi_d * dt * A_face / VmEffCell[cellI];
                    depositMolesFlow[i] += dN;
                    depositMolesFlowCell[i][cellI] += dN;
                }

                if (!removalOn)
                {
                    scaleThick[cellI] += phi_d * dt;
                    scaleDep[cellI]   += phi_d * dt;
                    continue;
                }

                const vectorField nHat(patch.nf());
                const symmTensorField& ReffP =
                    tReff().boundaryField()[patchI];

                // tau_w = |(-n) . tau_eff|  [Pa]
                const scalar tauW = mag((-nHat[faceI]) & ReffP[faceI]);
                tauMin = min(tauMin, tauW);
                tauMax = max(tauMax, tauW);

                const scalar a = Kr * tauW;      // 1/s
                const scalar x0 = scaleThick[cellI];

                scalar xNew;
                if (a * dt < 1e-8)
                {
                    // Series limit; also the exact zero-removal result
                    xNew = x0 + phi_d * dt;
                }
                else
                {
                    // Exact for constant coefficients, unconditionally
                    // stable, and non-negative for any dt -- which an
                    // explicit update is not once a*dt > 1, and this solver
                    // runs dt up to 10 s under acceleration.
                    const scalar decay = Foam::exp(-a * dt);
                    xNew = x0 * decay + (phi_d / a) * (1.0 - decay);
                }

                // Deposit balance.  Gross deposition this step is phi_d*dt;
                // whatever did not survive to xNew was detached.  Clipping
                // xNew at zero would silently break the invariant, so the
                // clip is folded into the removed term rather than applied
                // to the thickness alone.
                const scalar xClipped = max(xNew, 0.0);
                const scalar removedStep = (x0 + phi_d * dt) - xClipped;

                removedMax = max(removedMax, removedStep);
                scaleThick[cellI] = xClipped;
                scaleDep[cellI]  += phi_d * dt;
                scaleRem[cellI]  += removedStep;

                // Mass taken off the wall by shear leaves as particles, which
                // is what turns the detached-solid counter into a transported
                // quantity.  The thickness removed is converted back to moles
                // through this face's own deposit basis and handed to the
                // suspended field as a source over this step.
                if (suspendedActiveFluid[i] && dt > SMALL
                 && VmEffCell[cellI] > SMALL)
                {
                    const scalar cRem =
                        removedStep*A_face/(VmEffCell[cellI]*V_cell);
                    suspendedSourceFluid[i][cellI] += cRem/dt;
                    suspendedSolidFluid[i][cellI] += cRem;
                    suspendedProducedFluid[i] += cRem*V_cell;
                }
            }

            Info<< "  scaleThickness on " << patch.name()
                << ": [" << min(scaleThick).value() << ", "
                << max(scaleThick).value() << "] m" << endl;
        }
    }

    if (removalOn)
    {
        reduce(tauMin, minOp<scalar>());
        reduce(tauMax, maxOp<scalar>());
        reduce(removedMax, maxOp<scalar>());

        Info<< "  Kern-Seaton removal: Kr = " << Kr
            << " m.s/kg, tau_w = [" << tauMin << ", " << tauMax << "] Pa"
            << ", max removed this step = " << removedMax << " m" << endl;

        // Deposit mass balance, reported so it is auditable in the log.
        // The residual is exactly zero by construction; it is printed anyway
        // because a non-zero value would mean someone has written to
        // scaleThickness outside this file.
        const scalar depTot = gSum(scaleDep.primitiveField()*regionMesh.V());
        const scalar remTot = gSum(scaleRem.primitiveField()*regionMesh.V());
        const scalar thkTot = gSum(scaleThick.primitiveField()*regionMesh.V());
        const scalar resid  = depTot - remTot - thkTot;

        Info<< "  Deposit balance: deposited = " << depTot
            << ", removed = " << remTot << ", on wall = " << thkTot
            << " m.m3, residual = " << resid;
        if (mag(depTot) > SMALL)
        {
            Info<< " (" << mag(resid)/mag(depTot)*100.0 << " % of deposited)";
        }
        Info<< endl;
        Info<< "  NOTE: removed CaCO3 leaves as detached solid and is NOT"
            << " returned to solution -- see scaleAccumulation.H header."
            << endl;
    }

    scaleThick.correctBoundaryConditions();
    scaleDep.correctBoundaryConditions();
    scaleRem.correctBoundaryConditions();
}
