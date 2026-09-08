/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | scaleFoam: coupled CFD-geochemical fouling solver
   \\    /   O peration     |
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
    Zero-dimensional depletion balance on the composition of the circuit
    outside the simulated domain -- the tank, pipework and fittings of a closed
    loop, or the vessel around an element.  Upgrade-programme row B-07,
    D5 formulation 3 level 1.

    THE EQUATION.  For each transported species j,

        V_res dc_res,j/dt = -( dN_dep,j/dt + dN_fluid,j/dt )
                            + Q ( c_mk,j - c_res,j )

    where N_dep,j is the amount chemistry has removed from solution, N_fluid,j
    is the domain's dissolved inventory sum(C_j V_cell), Q is the make-up flow
    and c_mk,j the make-up composition.  An equal bleed leaves the reservoir at
    the reservoir composition, so V_res is constant.

    WHY THAT FORM.  For a closed circuit the reservoir supplies what the domain
    draws and receives what it returns,

        V_res dc_res,j/dt = Nout,j - Nin,j + Q ( c_mk,j - c_res,j ),

    and the domain obeys dN_fluid,j/dt = Nin,j - Nout,j - dN_dep,j/dt.
    Eliminating the two boundary flows gives the equation above.  It needs no
    boundary-flux integration -- which would have to reproduce the convection
    scheme and the corrected surface-normal gradient to be conservative -- and
    it makes the circuit inventory

        N_res,j + N_fluid,j + N_dep,j - N_makeup,j + N_bleed,j

    constant to round-off by construction.  Once the domain inventory is
    stationary, dN_fluid,j/dt -> 0 and the equation reduces to the quasi-steady
    form -sum_f phi_j,f A_f + Q (c_mk,j - c_res,j) that the programme row
    states.

    WHERE THE SINK COMES FROM.  dN_dep,j is measured on the SOLUTION side, as
    the change in sum(C_j V_cell) across the PhreeqcRM call.  It is NOT taken
    from the kinetic calcite field: with a scaled KINETICS -formula coefficient
    (V-14 and V-15 both use one) a mole of reaction extent draws only a fraction
    of a mole of calcium, and a balance driven from the reaction extent would
    remove calcium the solution never lost.  Measuring on the solution side is
    exact for any formula coefficient, any stoichiometry, any number of phases,
    and with the induction gate on or off.

    TIME INTEGRATION.  Over one chemistry step the import
    I_j = dN_dep,j + dN_fluid,j is a known constant, so the reservoir equation
    is linear with constant coefficients and is integrated EXACTLY:

        x     = Q dt / V_res
        g(x)  = (1 - exp(-x)) / x                      -> 1 as x -> 0
        h(x)  = (1 - g(x)) / x                         -> 1/2 as x -> 0
        c_new = c_0 exp(-x) + (1 - exp(-x)) c_mk - g I / V_res
        dN_bleed = Q dt [ c_mk (1-g) + c_0 g - (I/V_res) h ]
        dN_makeup = Q c_mk dt

    which is unconditionally stable and non-negative for any step, and which
    reduces analytically to c_new = c_0 - I/V_res at Q = 0.  An explicit bleed
    would leave a residual of order (Q dt / V_res)^2 in the ledger.

    Spec: the reservoir-balance specification
\*---------------------------------------------------------------------------*/

{
    const scalar Vres = reservoirVolumeFluid[i];
    const scalar Qmk = makeupFlowRateFluid[i];
    const scalarList& cmk = reservoirCmkFluid[i];
    const labelList& inletIDs = reservoirInletIDsFluid[i];

    scalarList& cRes = reservoirCresFluid[i];
    scalarList& NfluidPrev = reservoirNfluidPrevFluid[i];
    const scalarList& NfluidPreChem = reservoirNfluidPreChemFluid[i];
    scalarList& Ndep = reservoirNdepFluid[i];
    scalarList& Nmk = reservoirNmkFluid[i];
    scalarList& Nbl = reservoirNblFluid[i];
    const scalarList& Ntot0 = reservoirNtot0Fluid[i];

    const scalar dt = chemDt;

    // exp(-x), and the two step functions, written so that the small-x limit
    // is taken by series rather than by cancelling 1 against exp(-x).
    const scalar x = (Vres > 0) ? Qmk*dt/Vres : 0.0;
    const scalar emx = Foam::exp(-x);
    const scalar one_emx = -::expm1(-x);              // 1 - exp(-x)
    const scalar gx =
        (x > 1e-8) ? one_emx/x : (1.0 - 0.5*x + x*x/6.0);
    const scalar hx =
        (x > 1e-4) ? (1.0 - gx)/x : (0.5 - x/6.0 + x*x/24.0);

    scalar worstRel = 0.0;

    Info<< "  Reservoir balance (V_res = " << Vres << " m3, Q = " << Qmk
        << " m3/s):" << endl;

    forAll(speciesNames, j)
    {
        const volScalarField& Cj = speciesFluid[i][j];

        // Domain dissolved inventory now, and the two increments the balance
        // needs.  Both sums use the same expression, so the chemistry sink is
        // exact to round-off.
        const scalar Nnow = gSum(Cj.primitiveField()*regionMesh.V());
        const scalar dNdep = NfluidPreChem[j] - Nnow;   // + for precipitation
        const scalar dNfluid = Nnow - NfluidPrev[j];
        const scalar I = dNdep + dNfluid;               // imported from the res.

        const scalar c0 = cRes[j];
        const scalar cNew = c0*emx + one_emx*cmk[j] - gx*I/Vres;

        const scalar dNmk = Qmk*cmk[j]*dt;
        const scalar dNbl =
            Qmk*dt*(cmk[j]*(1.0 - gx) + c0*gx - (I/Vres)*hx);

        cRes[j] = cNew;
        Ndep[j] += dNdep;
        Nmk[j] += dNmk;
        Nbl[j] += dNbl;
        NfluidPrev[j] = Nnow;

        // The circuit ledger.  Zero by construction; a non-zero value means
        // something has changed a transported field outside the transport
        // equation and the chemistry step.
        const scalar Nres = Vres*cNew;
        const scalar resid =
            Nres + Nnow + Ndep[j] - Nmk[j] + Nbl[j] - Ntot0[j];
        const scalar rel =
            (mag(Ntot0[j]) > VSMALL) ? mag(resid)/mag(Ntot0[j]) : 0.0;
        worstRel = max(worstRel, rel);

        // Drive the inlet.  The condition was checked to be a plain fixedValue
        // at construction, so writing the value here survives evaluate().
        volScalarField& CjRef = speciesFluid[i][j];
        forAll(inletIDs, k)
        {
            CjRef.boundaryFieldRef()[inletIDs[k]] == cNew;
        }

        Info<< "    " << speciesNames[j]
            << ": c_res = " << cNew << " mol/m3"
            << ", N_res = " << Nres
            << ", N_fluid = " << Nnow
            << ", N_deposit = " << Ndep[j]
            << " mol, residual = " << resid
            << " (" << rel << " rel)" << endl;
    }

    Info<< "    circuit balance closes to " << worstRel
        << " (relative, worst species)" << endl;

    // Restart state, written at the next write time by AUTO_WRITE.
    {
        IOdictionary& rs = reservoirStateFluid[i];
        rs.set("cRes", cRes);
        rs.set("Ndep", Ndep);
        rs.set("Nmakeup", Nmk);
        rs.set("Nbleed", Nbl);
        rs.set("Ntot0", Ntot0);
    }
}


// ************************************************************************* //
