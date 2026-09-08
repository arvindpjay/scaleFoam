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

Description
    Saturation ratio in the bulk, without speciating the bulk.

    WHY THIS EXISTS.  Bulk precipitation needs the calcite saturation ratio
    everywhere, and the bulk of a heated chamber really is supersaturated: the
    demonstration water leaves at about 60 C and Omega near 22.  Speciating
    every cell is out of reach.  The measured chemistry cost is about 2 ms per
    speciated cell per call, so a 1.25 million cell region would take of order
    2500 s per step against the 34.5 s that transport already costs.  Widening
    the near-wall zone does not reach the core either.

    WHAT THIS DOES INSTEAD.  PhreeqcRM keeps the near-wall zone, where the
    kinetics live and the gradients are steep.  Everywhere else this evaluates
    a surrogate for Omega alone, which is all the bulk needs, because bulk
    nucleation and growth are formed by the solver rather than by PHREEQC.

    THE FORM.  The bulk composition does not wander through a general
    composition space.  A parcel starts at the inlet water and moves along ONE
    reaction path, because calcite removes calcium and carbonate one for one.
    The state is therefore fixed by the extent of reaction and the temperature,

        xi = refCa - C_Ca ,      Omega = Omega(xi, T)

    and the surrogate is a two-dimensional table, bilinear in xi and T on
    ln Omega.  Along the path it is exact to the interpolation error: better
    than 1 % everywhere Omega exceeds one, which is everywhere precipitation
    can occur.

    AN EXPANSION WAS TRIED FIRST AND CANNOT WORK.  On the charge-balance basis,
    which is the basis the solver uses because it transports the excess
    hydrogen, dlnOmega/dlnCa is about +37.  The reason is chemistry, not
    numerics: precipitation releases protons,

        Ca2+ + HCO3-  ->  CaCO3 + H+

    so the pH falls as the reaction proceeds and the pH swing dominates the
    saturation ratio.  Omega drops from 22.7 to 4.8 over the first 10 % of
    extent, a factor of twenty along the path, which no log-linear form
    reproduces.

    THE SAME CHEMISTRY BOUNDS THE ANSWER.  Because the released protons quench
    the driving force, bulk precipitation in a closed parcel STOPS on its own
    after 15 to 25 % of the calcium, at a pH near 6.3.  That is an upper bound
    on how much bulk precipitation can take from the wall, and it holds without
    any nucleation parameter at all.

    HOW IT IS CHECKED.  The near-wall zone carries BOTH quantities: PhreeqcRM's
    Omega and this surrogate.  The overlap is therefore a running verification
    on the real geometry, not a separate test case.  The worst and mean
    disagreement over the chemistry zone are reported every write, and the
    table's fitted range is checked against the fields so that a run which
    depletes past where the table was built says so rather than extrapolating
    quietly.

\*---------------------------------------------------------------------------*/

if (omegaSurrogateOnFluid[i])
{
    const volScalarField& Tf = thermoFluid[i].T();
    volScalarField& OmegaBulk = OmegaBulkFluid[i];

    const scalarField& xg = omegaXiFluid[i];
    const scalarField& tg = omegaTFluid[i];
    const scalarField& lo = omegaLnOFluid[i];
    const label nX = xg.size();
    const label nT = tg.size();
    const scalar refCa = omegaRefCaFluid[i];
    const scalar shift = omegaShiftFluid[i];

    const volScalarField& fCa = speciesFluid[i][omegaIdxCaFluid[i]];

    // bracket a value on an increasing grid, clamping at both ends
    auto bracket = [](const scalarField& g, const scalar v, label& k, scalar& w)
    {
        const label n = g.size();
        if (v <= g[0])        { k = 0;     w = 0.0; return; }
        if (v >= g[n-1])      { k = n - 2; w = 1.0; return; }
        k = 0;
        while (k < n - 2 && g[k+1] < v) k++;
        w = (v - g[k]) / (g[k+1] - g[k]);
    };

    scalar tMin = GREAT, tMax = -GREAT, xMin = GREAT, xMax = -GREAT;

    forAll(OmegaBulk, cellI)
    {
        const scalar Tc = Tf[cellI] - 273.15;
        const scalar xi = refCa - fCa[cellI];
        tMin = min(tMin, Tc);  tMax = max(tMax, Tc);
        xMin = min(xMin, xi);  xMax = max(xMax, xi);

        label it, ix;  scalar wt, wx;
        bracket(tg, Tc, it, wt);
        bracket(xg, xi, ix, wx);

        const scalar a = lo[it*nX + ix]*(1 - wx)     + lo[it*nX + ix + 1]*wx;
        const scalar b = lo[(it+1)*nX + ix]*(1 - wx) + lo[(it+1)*nX + ix + 1]*wx;

        OmegaBulk[cellI] = Foam::exp(shift + a*(1 - wt) + b*wt);
    }
    OmegaBulk.correctBoundaryConditions();

    // --- running verification against PhreeqcRM where the two overlap -----
    // The near-wall zone carries both quantities, so the overlap is a check on
    // the real geometry rather than a separate test case.
    if (runTime.writeTime())
    {
        const volScalarField& OmegaRM = OmegaFluid[i];
        scalar worst = 0, sum = 0, sumLn = 0;
        label n = 0;
        for (label localI = 0; localI < nChemCellsFluid[i]; localI++)
        {
            const label g = chemCellMapFluid[i][localI];
            if (OmegaRM[g] <= SMALL) continue;      // never speciated
            const scalar e = (OmegaBulk[g] - OmegaRM[g]) / OmegaRM[g];
            worst = max(worst, mag(e));  sum += e;  n++;
            sumLn += Foam::log(OmegaRM[g]/max(OmegaBulk[g], SMALL));
        }
        reduce(worst, maxOp<scalar>());
        reduce(sum, sumOp<scalar>());
        reduce(sumLn, sumOp<scalar>());
        reduce(n, sumOp<label>());
        reduce(tMin, minOp<scalar>());  reduce(tMax, maxOp<scalar>());
        reduce(xMin, minOp<scalar>());  reduce(xMax, maxOp<scalar>());

        if (n > 0)
        {
            Info<< "  Omega surrogate vs PhreeqcRM over " << n
                << " speciated cells: mean " << 100*sum/n
                << " %, worst " << 100*worst << " %" << nl
                << "    implied lnOmegaShift " << shift + sumLn/n
                << " (currently " << shift << ")" << endl;
            // A mean close to the worst is a uniform offset, which is what the
            // conversion between moles per litre of solution and moles per
            // kilogram of water produces.  Setting lnOmegaShift to the implied
            // value anchors the table to the solver's own thermodynamics; the
            // scatter that remains is the table's real error.
        }
        Info<< "  Omega surrogate saw T " << tMin << " to " << tMax
            << " C, extent " << xMin << " to " << xMax << " mol/m3" << endl;

        // --- does the bulk stay on the reaction path? --------------------
        // Calcite removes calcium and carbonate one for one, so the two
        // extents must agree.  Mixing cannot break that, because the path is
        // linear in the two concentrations and two parcels mix to the mean
        // extent.  Differential diffusion can: the declared diffusivities
        // differ by half again.  If the departure stays small the table is
        // sufficient and no coarse chemistry mesh is needed.
        if (omegaIdxC4Fluid[i] >= 0)
        {
            const volScalarField& fC4 = speciesFluid[i][omegaIdxC4Fluid[i]];
            const scalar refC4 = omegaRefC4Fluid[i];
            scalar dWorst = 0, xiRef = 0;
            forAll(OmegaBulk, cellI)
            {
                const scalar xiCa = refCa - fCa[cellI];
                const scalar xiC4 = refC4 - fC4[cellI];
                dWorst = max(dWorst, mag(xiC4 - xiCa));
                xiRef  = max(xiRef, mag(xiCa));
            }
            reduce(dWorst, maxOp<scalar>());
            reduce(xiRef, maxOp<scalar>());
            Info<< "  Reaction-path departure: worst |xi_C4 - xi_Ca| = "
                << dWorst << " mol/m3, against a largest extent of "
                << xiRef << " mol/m3";
            if (xiRef > SMALL)
            {
                Info<< " (" << 100*dWorst/xiRef << " %)";
            }
            Info<< endl;
        }

        if (tMin < tg[0] - SMALL || tMax > tg[nT-1] + SMALL)
        {
            WarningInFunction
                << "temperature ran outside the table (" << tg[0] << " to "
                << tg[nT-1] << " C).  Omega is held flat beyond the ends and "
                << "will be wrong there." << endl;
        }
        if (xMax > xg[nX-1] + SMALL)
        {
            WarningInFunction
                << "extent reached " << xMax << " mol/m3, past the table's "
                << xg[nX-1] << ".  Rebuild the table over the range this case "
                << "reaches." << endl;
        }
    }
}
