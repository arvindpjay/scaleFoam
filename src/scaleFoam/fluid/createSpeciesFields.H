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
    Species field construction from the speciesProperties dictionary, and the
    ONE place the deposit basis is read.

    THE DEPOSIT BASIS (B-02).  A calcium carbonate deposit is a two-phase
    layer: calcite plus the water in its pores.  Which of the two the model
    means is a basis, and every number the model reports about a deposit --
    thickness, thermal resistance, the temperature under it -- moves with it.
    The basis is declared here, once per fluid region, and every consumer
    (scaleAccumulation.H, the macro-step in scaleFoam.C, foulingPseudoCFL.H,
    phreeqcStep.H and the scaleResistanceCoupledMixed boundary condition) uses
    the two derived scalars formed below.  Before this, the molar volume was
    hard-coded in two files and the conductivity defaulted in three, so no
    single file stated the basis and no log recorded it.

    Keys, all read from constant/<fluidRegion>/speciesProperties, all with
    defaults that reproduce the previous behaviour exactly:

        depositPorosity   eps    [-]         default 0     pore volume fraction
        kappaScale        k_s    [W/(m K)]   default 2.19  SOLID-phase kappa
        kappaWater        k_w    [W/(m K)]   default 0.66  pore-fluid kappa
        molarVolume       V_m    [m3/mol]    default 36.93e-6  calcite
        molarMass         M      [kg/mol]    default 0.1000869 calcite

    Derived:

        VmEff   = V_m / (1 - eps)                  thickness basis  [m3/mol]
        kappaEff = eps*k_w + (1 - eps)*k_s         parallel mixing  [W/(m K)]

    The parallel law is Paakkonen 2015 Eq. (31), the law every CaCO3 deposit
    conductivity in the screened literature was built with.  At eps = 0.93,
    k_w = 0.66 and k_s = 5.09, its own tabulated endpoints, it returns 0.9701
    against the 0.97 W/(m K) that paper reports, so a literature basis is
    reproducible inside the solver rather than merely quotable.

    At eps = 0 the two derived scalars are V_m and k_s exactly in IEEE double
    arithmetic, so the dense limit is bit-for-bit the previous solver.

    kappaEff and kappaScale are registered on each fluid mesh as
    depositKappaEff and depositKappaSolid so that the boundary condition, which
    also runs on the solid mesh where no speciesProperties exists, can find the
    one source through the same neighbour-mesh lookup it uses for the deposit
    thickness.

    Spec: the porosity-basis specification
\*---------------------------------------------------------------------------*/

// Read speciesProperties and create concentration fields for each fluid region

PtrList<PtrList<volScalarField>> speciesFluid(fluidRegions.size());
PtrList<PtrList<dimensionedScalar>> DFluid(fluidRegions.size());
PtrList<wordList> speciesNamesFluid(fluidRegions.size());
List<scalar> SctFluid(fluidRegions.size(), 0.7);

// Kern-Seaton removal coefficient K_r [m.s/kg, i.e. 1/(Pa.s)].
// Zero disables removal, which is the default so existing cases are
// unaffected bit-for-bit.  Spec: the Kern-Seaton removal specification
List<scalar> kernSeatonKrFluid(fluidRegions.size(), 0.0);
List<bool> tempDepDFluid(fluidRegions.size(), false);

// --- Deposition model selector (front-migration programme, Track B) ---------
//
// Where the deposition rate on a wall face comes from.
//
//   depositionModel chemistry   [default]  PhreeqcRM's reaction extent, the
//                                          path this solver has always taken.
//                                          Nothing below executes.
//   depositionModel thermal                a composition-independent surface
//                                          law in the deposit-surface
//                                          temperature, evaluated directly.
//
// Under 'thermal' the molar areal deposition rate on every face of a
// scale-carrying (mapped) patch is
//
//     n_dot_s = m * A * exp(-E/(R T_s)) * H(T_s - T_on)      [mol/(m2 s)]
//
// with T_s the deposit-surface temperature the conserving interface carries on
// the fluid face, and the thickness follows through the SAME deposit basis the
// chemistry path uses,
//
//     d(delta)/dt = V_m/(1-eps) * n_dot_s                    [m/s]
//
// A is molar, not a velocity, precisely so that this law and a PHREEQC rate
// block pass through the identical basis conversion and the two paths can be
// compared on one case.
//
// The law is written into precipitationRate as n_dot_s * A_face/V_cell, and
// NOTHING downstream is modified: scaleAccumulation.H integrates it exactly as
// it integrates chemistry's, the Kern-Seaton term still composes, and the
// fouling macro-step and its CFL control advance the thermal deposit exactly as
// they advance the chemistry's because they read that one field.
//
// PhreeqcRM is not called and no species field changes.  The species equations
// still run, so the case remains a running transport problem.  The deposit
// therefore draws nothing from solution, which is the point (it removes the
// depletion mechanism that competes with the thermal one) and is why the
// reservoir balance is refused below.
//
// Keys, all read from constant/<fluidRegion>/speciesProperties:
//
//   depositionModel      word    [chemistry]  chemistry | thermal
//   thermalA             scalar  [0]          A,   mol/(m2 s)
//   thermalEa            scalar  [0]          E,   J/mol
//   thermalOnsetT        scalar  [0]          T_on, K; 0 leaves every face open
//   thermalMultiplier    scalar  [1]          m,   dimensionless
//   thermalSurfaceT      word    [patchFace]  which node is T_s:
//                                             patchFace = the fluid-side patch
//                                             face, which IS the deposit
//                                             surface since A-12;
//                                             wallCell  = the wall-adjacent
//                                             cell centre, which is what
//                                             chemistryTemperature wall hands
//                                             the PHREEQC path, provided so
//                                             the two paths can be handed the
//                                             same number on one case.
//
// EVERY CONSTANT IS A MANUFACTURED DEMONSTRATION VALUE.  No rate this model
// produces may be compared with a measured deposition rate.
// Spec: the front-migration specification
List<bool> depositionThermalFluid(fluidRegions.size(), false);
List<scalar> thermalAFluid(fluidRegions.size(), 0.0);
List<scalar> thermalEaFluid(fluidRegions.size(), 0.0);
List<scalar> thermalOnsetTFluid(fluidRegions.size(), 0.0);
List<scalar> thermalMultiplierFluid(fluidRegions.size(), 1.0);
List<word> thermalSurfaceTFluid(fluidRegions.size(), word("patchFace"));


// --- Per-face induction gate (upgrade-programme row B-03) --------------------
//
// The rate on a wall face is held at zero until a nucleation clock local to
// that face has run out; the face is then handed to the existing rate law with
// every calibrated parameter unchanged.  Off by default, and the off path is
// bit-for-bit the solver without this feature.
//
// Nucleation progress accumulates by the Scheil additivity rule
//     Psi_f(t) = integral of dt / t_ind(T_s, Omega),   face opens at Psi_f = 1
// which reduces exactly to t_bare = t_ind at constant conditions, and is what
// lets a fouling macro-step advance the clock consistently.
//
// t_ind follows the classical steady-state nucleation form with the
// heterogeneous correction lumped into the two constants,
//     log10(t_ind) = inductionA + inductionB / (T_s^3 (ln Omega)^2)
// with t_ind in s, T_s in K and Omega = IAP/Ksp = 10^SI (NOT the nu = 2
// convention: adopting that would multiply inductionB by 4).
//
// speciesProperties keys read here:
//
//   inductionGate         bool   [false]     master switch
//   inductionA            scalar [1.053188]  log10 s;  A above
//   inductionB            scalar [5.729808e8] K^3;     B above
//   inductionTimeUniform  scalar [-1]        s; if >= 0 this value overrides
//                                            the law on every face (0 opens
//                                            every face on the first chemistry
//                                            step).  For verification.
//   inductionOmegaMin     scalar [1.0]       -; a face with Omega <= this does
//                                            not advance its clock
//   inductionTimeMax      scalar [1e30]      s; clip on t_ind, so a face at
//                                            Omega -> 1 gives a finite number
//   inductionShearExponent  scalar [0]       p; 0 is the option OFF and the
//                                            arithmetic is then skipped
//                                            altogether
//   inductionShearTauRef    scalar [-]       tau_ref [Pa]; required when the
//                                            exponent is non-zero
//
// THE WALL-SHEAR TERM ON THE INDUCTION TIME (track M3).  Nucleation on a
// heated wall needs a hot surface and a quiet one, and the law above reads
// only the first.  An embryo must survive long enough to reach the critical
// size, and the near-wall flow carries the ions that would feed it away in a
// residence time mu_l/tau_w (Paakkonen 2015 Eq. 14, 2016 Eq. 14, Wang 2024
// Eq. 9; the thesis states the argument in words on p. 75, together with the
// measurement: the induction time decreases as the heat flux increases and as
// the Reynolds number decreases).  With the option on,
//
//     t_ind <- t_ind * (tau_w / tau_ref)^p
//
// applied to the law's t_ind (or to a prescribed inductionTimeUniform) before
// the Scheil clock advances and before the site-quality and neighbour-seeding
// divisions, and re-clipped at inductionTimeMax.  Because it acts on t_ind and
// nowhere else, every consumer inherits it unchanged: the clock, the
// stochastic threshold (which is a threshold on the same clock) and the
// fouling macro-step's induction criterion, which reads the stored
// inductionTime field.
//
// tau_w is the same quantity the wall-shear growth-rate factor reads, formed
// in fluid/wallShearField.H from the turbulence model's effective stress on
// the coupled patch faces, and shared between the two closures so that one
// field is built per chemistry step however many closures read it.  tau_ref is
// a DECLARED reference and fixes the condition at which the term is one, so an
// inductionA calibrated at that condition keeps its meaning there; p IS a
// fitted closure parameter and is counted as one.  At p = 1 the term is the
// reciprocal of the growth-rate factor at m = 1, the same residence time
// entering the onset clock in place of the rate.
// Spec: the onset-shear specification
//
// The shipped inductionA and inductionB are a PROVISIONAL fit to Turner and
// Smith (1998) Tables 1, 2 and 3, constrained by their five Omega < 7 lower
// bounds; residuals 2.18x max on three points, and inductionB moves 34 % with
// the critical deposit mass the fit needs.  The front DIRECTION is robust; its
// SPEED is uncertain by about a factor of two.
// Spec: the induction-gate specification


// --- Stochastic onset and coverage closure (SOC, upgrade-programme C-02) -----
//
// An extension of the induction gate above, off by default, whose off path is
// bit-for-bit the gate as it stands.
//
// WHAT IT CHANGES ABOUT WHAT THE MODEL PREDICTS.  The gate above opens every
// face at exactly its own deterministic t_ind, so a band of faces at similar
// conditions opens within a few chemistry steps and the rate steps from zero
// to full at one instant.  With this closure the onset time is a DISTRIBUTION
// whose mean is that same t_ind, the first deposit appears at scattered sites
// biased towards the hottest and most supersaturated faces, a front carries
// bare surface ahead of it and advances as the tail of the distribution opens,
// and the deposit profile is smooth at the cell scale because the reacting
// fraction of a face rises over a coverage time.  Long-time mass and the
// anchored rate are unchanged, because the factor is exactly one at full
// coverage with the area polynomial off.
//
// THE LAW.  Heterogeneous nucleation on a surface is a Poisson process, so at
// constant supersaturation the induction time of a sample is exponentially
// distributed about the deterministic mean.  Each wall cell is therefore given
// its own threshold on the Scheil clock,
//
//     xi_f = lambda_k (-ln u_f)^(1/k),   lambda_k = 1/Gamma(1 + 1/k)
//
// with u_f uniform on (0,1) and lambda_k chosen so that E[xi_f] = 1 and the
// MEAN onset time is the deterministic t_ind exactly.  k = 1 is the Poisson
// case; k -> infinity (onsetSpread 0) returns every threshold to 1 and
// recovers the gate above.  The face nucleates when Psi_f reaches xi_f.
//
// THE COVERAGE.  After nucleation the covered fraction of the face grows by
// the Avrami form for point nuclei spreading laterally at constant speed,
//
//     theta_f(t) = 1 - exp(-((t - t_n,f)/tau_c)^m),   m = 2 in two dimensions,
//
// and the fraction of the chemistry step's precipitation kept on the face is
// the STEP AVERAGE of theta_f, so the factor advances correctly whatever the
// step length.  theta_f is algebraic in the fouling clock and the face's own
// nucleation time, so it needs no ODE state and survives a macro-step.
// tau_c = 0 recovers the step from bare to fully active.
//
// speciesProperties keys read here:
//
//   stochasticOnset    bool    [false]  master switch; requires inductionGate
//   onsetSpread        scalar  [1]      Weibull shape k; 0 means k -> infinity,
//                                       a single deterministic threshold
//   onsetSeed          label   [1]      run seed; the threshold field is a hash
//                                       of this and the cell's decomposition-
//                                       independent index, so serial and
//                                       parallel runs agree bit for bit
//   siteQualitySigma   scalar  [0]      log-normal spread of the surface's own
//                                       nucleation activity, unit mean; scales
//                                       1/t_ind on the face
//   coverageTime       scalar  [0]      tau_c [s]; 0 is the step
//   coverageExponent   scalar  [2]      m of the Avrami form
//   areaPolynomial     list    [()]     c_i of a(delta) = 1 + sum c_i
//                                       (delta/areaThicknessRef)^i, a hook for
//                                       a fitted surface-area amplification
//   areaThicknessRef   scalar  [1e-6]   delta_ref [m] of that polynomial
//   neighbourSeeding   scalar  [0]      beta; a bare face's clock runs at
//                                       (1 + beta theta_nb)/t_ind, with
//                                       theta_nb the mean coverage of its
//                                       edge-neighbours on the wall patch
//   attachmentSigma    scalar  [0]      sigma_eta of a PERSISTENT per-face
//                                       attachment efficiency of unit mean,
//                                       log-normal, multiplying the post-onset
//                                       rate: how efficiently ions and
//                                       crystallites integrate into the
//                                       deposit already on that face
//   porosityRange      list    [()]     two values; the face's deposit
//                                       porosity is drawn uniformly in this
//                                       range instead of taking the case's
//                                       single depositPorosity.  Deposit MASS
//                                       stays the conserved quantity, so a
//                                       porous face is thicker and insulates
//                                       more per mole
//   lateralGrowth      scalar  [0]      c_s; the deposition increment on a
//                                       face is spread over its wall-patch
//                                       neighbourhood by a mass-conserving
//                                       Gaussian kernel of width c_s times the
//                                       local thickness, which is what crystal
//                                       growth normal to a bumpy surface does
//   attachmentProbability
//                      scalar  [1]      p_a, the mean STICKING fraction.  The
//                                       face's efficiency becomes
//                                       min(1, p_a exp(sigma z - sigma^2/2)),
//                                       so p_a = 1 with no spread is exactly
//                                       one and every earlier run is
//                                       reproduced.  Below one, the wall keeps
//                                       eta of the reaction and the rest
//                                       becomes suspended solid: the ions have
//                                       left solution and are never restored
//   suspendedDiffusivity
//                      scalar  [1e-11]  D_p [m2/s] of the suspended solid, a
//                                       Stokes-Einstein value for micron
//                                       particles and negligible against
//                                       advection
//   particleSticking   scalar  [0]      RESERVED for the design-use programme:
//                                       re-deposition of suspended particles
//                                       on covered faces.  Parsed, warned
//                                       about and otherwise inert
//
// PARAMETER STATUS.  k = 1 is assumed from Poisson nucleation theory; the
// corpus holds no heated-wall CaCO3 measurement of the spread.  tau_c, sigma_s
// and beta have no source and are assumed, with sensitivity sweeps declared in
// the specification.  The area polynomial is a hypothesis hook and is NOT
// calibration-neutral: any non-zero coefficient changes the anchor and needs a
// re-fit of A_r, which is why it ships empty.
// Spec: the stochastic-onset specification
// --- Wall-shear residence-time factor (Paakkonen match programme, M4) -------
//
// A per-face multiplicative factor on the chemistry-path deposition rate,
// off by default, whose off path is bit for bit the solver without it.
//
// WHAT IT CHANGES ABOUT WHAT THE MODEL PREDICTS.  The rate law
// A_r exp(-Ea/(R T_s)) (Omega - 1)^n depends on the flow only through the
// surface temperature and the near-wall speciation, so at a held wall
// temperature and a held composition the model returns the same areal rate at
// every velocity.  The calibration anchor's own law does not: Paakkonen 2015
// Eq. (14) and 2016 Eq. (14) multiply the surface-integration rate by a
// residence time t_sf = mu_l/(rho_l V^2) with V the friction velocity, and
// rho_l V^2 IS the wall shear stress, so their rate carries a factor
// 1/tau_w.  Wang 2024 Eq. (9) carries the same factor.  With this option on,
// a face under high shear deposits more slowly at the same temperature and
// supersaturation, which is the mechanism the test section's own constant-wall-
// temperature series shows and this solver has never had.
//
// THE FACTOR.
//
//     f = clip( (tau_ref/tau_w)^m , f_min , f_max )
//
// tau_w is taken from the turbulence model's effective stress tensor on the
// coupled patch face, tau_w = |(-n) . devRhoReff|, which is the same quantity
// the Kern-Seaton removal term reads and the same one OpenFOAM's
// wallShearStress function object reports, so no correlation enters here.  A
// wall cell carrying more than one coupled face takes the area-weighted mean.
//
// tau_ref is a DECLARED reference, not a fitted quantity: it fixes the
// condition at which f = 1, so a prefactor A_r calibrated at that condition
// keeps its value, its units and its meaning, and switching the option on
// leaves the calibration leg unmoved and changes only the other legs.  m IS a
// fitted closure parameter and is counted as one wherever a result quotes it.
// At m = 1 the factor is exactly Paakkonen's residence time made
// dimensionless by that reference.
//
// WHERE IT ACTS, AND THE CONSERVATION THAT FOLLOWS.  In fluid/shearFactor.H,
// immediately after the induction gate, by multiplying into the SAME
// gateFactor: the reaction extent booked as calcite and the increment applied
// to the transported totals are scaled by one number, so the fraction of the
// reaction the factor removes is treated as never having happened and its
// calcium is still in solution.  A factor above one extrapolates the same
// blend, which the unpack already implements for the surface-area polynomial,
// and is limited per cell so that no mapped species is driven negative.  The
// three closures compose multiplicatively.
//
// speciesProperties keys read here:
//
//   shearFactor           bool   [false] master switch
//   shearFactorTauRef     scalar [-]     tau_ref [Pa]; required when on
//   shearFactorExponent   scalar [1]     m
//   shearFactorMin        scalar [0.05]  f_min
//   shearFactorMax        scalar [20]    f_max
//   shearFactorSource     word   [wallShearStress]
//                                        wallShearStress = re-formed every
//                                        chemistry step from the turbulence
//                                        model; frozen = captured once, on
//                                        the first chemistry step, and held,
//                                        which is exact while the flow is
//                                        frozen and is what every anchor case
//                                        runs
//
// PARAMETER STATUS.  The form is the anchor's own and is used unchanged.  m
// has a literature value of 1 and the test section's own Fig. 9 (Paakkonen 2012, three
// series at held initial wall temperature) bounds it at 0.72 to 1.67.  f_min
// and f_max are numerical clips; a run in which either binds on any face is
// reported as such and is not quoted as a result.
// Spec: the shear-factor specification
List<bool> shearFactorFluid(fluidRegions.size(), false);
List<scalar> shearFactorTauRefFluid(fluidRegions.size(), 0.0);
List<scalar> shearFactorExponentFluid(fluidRegions.size(), 1.0);
List<scalar> shearFactorMinFluid(fluidRegions.size(), 0.05);
List<scalar> shearFactorMaxFluid(fluidRegions.size(), 20.0);
List<word> shearFactorSourceFluid(fluidRegions.size(), word("wallShearStress"));
// Set true once a frozen field has been captured, so it is captured once.
List<bool> shearFactorCapturedFluid(fluidRegions.size(), false);


// --- The wall-shear floor (intermittent duty, feature 1) --------------------
//
// One floor on the wall shear stress, applied where the shared field is FORMED
// (fluid/wallShearField.H), so that the growth-rate residence-time factor and
// the induction shear term read one number and cannot disagree about it:
//
//     tau_w <- max(tau_w, wallShearFloor)                              [Pa]
//
// WHY.  With the draw shut, tau_w goes to zero, the residence-time factor runs
// to its upper clip and the induction term leaves t_ind unlengthened.  Neither
// is the physics of a chamber in which natural convection still moves water
// past the sheath.  The floor stands for that convection and is a DECLARED
// closure: the duty-cycle specification section 2.4 derives 0.05 to
// 0.16 Pa for a heated chamber of appliance scale from a Grashof-number
// estimate at the sheath-to-water temperature difference, and every result
// carries the band.
//
//   wallShearFloor      scalar  [0]  Pa; 0 is off and no branch is taken
List<scalar> wallShearFloorFluid(fluidRegions.size(), 0.0);
// The fraction of kinetic wall faces sitting AT the floor on the last
// chemistry step, carried so the duty-phase report can print it.
List<scalar> wallShearFloorFractionFluid(fluidRegions.size(), 0.0);


// --- Reservoir depletion balance (upgrade-programme row B-07) ----------------
//
// A zero-dimensional balance on the composition of the circuit OUTSIDE the
// simulated domain: the tank, the pipework and the fittings of a closed loop,
// or the vessel around an element.  The reservoir composition is applied as a
// uniform, time-varying value on the named inlet patches and is advanced once
// per chemistry step.  Off by default (reservoirVolume 0), and the off path is
// bit-for-bit the solver without this feature.
//
// The equation integrated is the exact closed-circuit form
//
//     V_res dc_res,j/dt = -( dN_dep,j/dt + dN_fluid,j/dt )
//                         + Q ( c_mk,j - c_res,j )
//
// in which dN_dep,j/dt is the rate at which chemistry removes species j from
// solution and dN_fluid,j/dt is the rate of change of the domain's dissolved
// inventory.  Their sum is exactly what the domain imported from the reservoir,
// so no boundary-flux integration is needed and the circuit inventory
//
//     N_res,j + N_fluid,j + N_dep,j - N_makeup,j + N_bleed,j
//
// is constant to round-off.  With the domain inventory stationary the equation
// reduces to the quasi-steady form -sum_f phi_j,f A_f + Q (c_mk,j - c_res,j)
// that the programme row states.
//
// The chemistry sink is measured on the SOLUTION side, as the change in
// sum(C_j V_cell) across the PhreeqcRM call.  It is deliberately NOT taken from
// the kinetic calcite field: with a scaled KINETICS -formula coefficient (V-14
// and V-15 both use one) a mole of reaction extent draws only a fraction of a
// mole of calcium, and a balance driven from the reaction extent would remove
// calcium the solution never lost.
//
// speciesProperties keys read here:
//
//   reservoirVolume        scalar  [0]        m3; volume of the circuit outside
//                                             the simulated domain.  Zero is off
//   reservoirInletPatches  words   [(inlet)]  patches driven by the reservoir;
//                                             every transported species must
//                                             carry a plain fixedValue there
//   makeupFlowRate         scalar  [0]        m3/s; an equal bleed leaves at the
//                                             reservoir composition, so V_res is
//                                             constant
//   makeupComposition      dict    [all 0]    mol/m3 per species name
//
// Spec: the reservoir-balance specification
List<scalar> reservoirVolumeFluid(fluidRegions.size(), 0.0);
List<scalar> makeupFlowRateFluid(fluidRegions.size(), 0.0);
List<wordList> reservoirInletPatchesFluid(fluidRegions.size());
List<labelList> reservoirInletIDsFluid(fluidRegions.size());
List<scalarList> reservoirCresFluid(fluidRegions.size());
List<scalarList> reservoirCmkFluid(fluidRegions.size());
List<scalarList> reservoirNfluidPrevFluid(fluidRegions.size());
List<scalarList> reservoirNfluidPreChemFluid(fluidRegions.size());
List<scalarList> reservoirNdepFluid(fluidRegions.size());
List<scalarList> reservoirNmkFluid(fluidRegions.size());
List<scalarList> reservoirNblFluid(fluidRegions.size());
List<scalarList> reservoirNtot0Fluid(fluidRegions.size());
PtrList<IOdictionary> reservoirStateFluid(fluidRegions.size());

List<bool> inductionGateFluid(fluidRegions.size(), false);
List<scalar> inductionAFluid(fluidRegions.size(), 1.053188);
List<scalar> inductionBFluid(fluidRegions.size(), 5.729808e8);
List<scalar> inductionTimeUniformFluid(fluidRegions.size(), -1.0);
List<scalar> inductionOmegaMinFluid(fluidRegions.size(), 1.0);
List<scalar> inductionTimeMaxFluid(fluidRegions.size(), 1e30);
// Wall-shear term on the induction time (track M3).  Exponent zero is the
// option off and the multiplier is then never formed.
List<scalar> inductionShearExponentFluid(fluidRegions.size(), 0.0);
List<scalar> inductionShearTauRefFluid(fluidRegions.size(), 0.0);
List<bool> inductionShearOnFluid(fluidRegions.size(), false);

// Stochastic onset and coverage closure (SOC).  See the header comment above.
List<bool> stochasticOnsetFluid(fluidRegions.size(), false);
List<scalar> onsetSpreadFluid(fluidRegions.size(), 1.0);
List<label> onsetSeedFluid(fluidRegions.size(), 1);
List<scalar> siteQualitySigmaFluid(fluidRegions.size(), 0.0);
List<scalar> coverageTimeFluid(fluidRegions.size(), 0.0);
List<scalar> coverageExponentFluid(fluidRegions.size(), 2.0);
List<scalarList> areaPolynomialFluid(fluidRegions.size());
List<scalar> areaThicknessRefFluid(fluidRegions.size(), 1e-6);
List<scalar> neighbourSeedingFluid(fluidRegions.size(), 0.0);
List<scalar> attachmentSigmaFluid(fluidRegions.size(), 0.0);
List<scalarList> porosityRangeFluid(fluidRegions.size());
List<scalar> lateralGrowthFluid(fluidRegions.size(), 0.0);
List<scalar> attachmentProbabilityFluid(fluidRegions.size(), 1.0);
List<scalar> suspendedDiffusivityFluid(fluidRegions.size(), 1.0e-11);
List<scalar> particleStickingFluid(fluidRegions.size(), 0.0);
List<bool> suspendedActiveFluid(fluidRegions.size(), false);
// --- The deposit basis (B-02).  See the file header. ---------------------
// Defaults reproduce the dense-calcite basis the solver used before, so a
// case that sets none of these keys is unaffected bit-for-bit.
// --- The mineral PhreeqcRM is asked about (F-18) -------------------------
// The solver reads the saturation index and the kinetic reaction extent out
// of the selected output by column heading.  Those headings carry the phase
// name, so the phase name has to be a key rather than a literal if the
// solver is to model a mineral other than calcite.  The default is
// "Calcite", which reproduces the headings the code carried before
// (si_Calcite, k_Calcite, KIN_Calcite) exactly.
wordList phreeqcMineralFluid(fluidRegions.size(), word("Calcite"));
scalarList depositPorosityFluid(fluidRegions.size(), 0.0);
scalarList kappaSolidFluid(fluidRegions.size(), 2.19);
scalarList kappaWaterFluid(fluidRegions.size(), 0.66);
scalarList molarVolumeFluid(fluidRegions.size(), 36.93e-6);
// Derived, formed once so that no extra arithmetic enters an inner loop.
scalarList VmEffFluid(fluidRegions.size(), 36.93e-6);
scalarList kappaScaleEffFluid(fluidRegions.size(), 2.19);
// Registered copies, so the boundary condition can find the one source.
PtrList<uniformDimensionedScalarField> depositKappaEffFluid(fluidRegions.size());
PtrList<uniformDimensionedScalarField> depositKappaSolidFluid(fluidRegions.size());

// --- Per-face deposit basis (SOC section 2.7) --------------------------------
// With porosityRange set, each wall face carries its own porosity, so the
// thickness and the thermal resistance a mole of deposit produces differ from
// face to face while the MASS stays what PhreeqcRM computed.  With the range
// empty these three carry the case's single value on every cell and every
// arithmetic below is the number it was before this feature existed.
List<scalarField> VmEffCellFluid(fluidRegions.size());
PtrList<volScalarField> depositPorosityFieldFluid(fluidRegions.size());
PtrList<volScalarField> depositKappaEffFieldFluid(fluidRegions.size());

forAll(fluidRegions, i)
{
    IOdictionary speciesProperties
    (
        IOobject
        (
            "speciesProperties",
            runTime.constant(),
            fluidRegions[i],
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    );

    const wordList speciesNames(speciesProperties.lookup("species"));

    phreeqcMineralFluid[i] =
        speciesProperties.getOrDefault<word>("phreeqcMineral", "Calcite");

    if (phreeqcMineralFluid[i].empty())
    {
        FatalErrorInFunction
            << "phreeqcMineral must name a PHASES entry of the database, "
            << "got an empty word in region " << fluidRegions[i].name()
            << exit(FatalError);
    }

    SctFluid[i] = speciesProperties.getOrDefault<scalar>("Sct", 0.7);
    kernSeatonKrFluid[i] =
        speciesProperties.getOrDefault<scalar>("kernSeatonKr", 0.0);

    if (kernSeatonKrFluid[i] < 0)
    {
        FatalErrorInFunction
            << "kernSeatonKr must be >= 0, got " << kernSeatonKrFluid[i]
            << ".  A negative removal coefficient would grow the deposit "
            << "without bound." << exit(FatalError);
    }
    if (kernSeatonKrFluid[i] > 0)
    {
        Info<< "  Kern-Seaton removal ENABLED: K_r = "
            << kernSeatonKrFluid[i] << " m.s/kg" << endl;
    }
    // --- Deposition model (front-migration Track B; see the header) -------
    {
        const word depModel =
            speciesProperties.getOrDefault<word>
            ("depositionModel", "chemistry");

        if (depModel == "chemistry")
        {
            depositionThermalFluid[i] = false;
        }
        else if (depModel == "thermal")
        {
            depositionThermalFluid[i] = true;
        }
        else
        {
            // G4: a typo must not fall back to the default silently.
            FatalErrorInFunction
                << "depositionModel '" << depModel << "' in region "
                << fluidRegions[i].name() << " is not recognised.  The two "
                << "valid values are 'chemistry' (the default: the "
                << "deposition rate comes from PhreeqcRM's reaction extent) "
                << "and 'thermal' (a composition-independent surface law in "
                << "the deposit-surface temperature; PhreeqcRM is not "
                << "called).  Spec: "
                << "the front-migration specification"
                << exit(FatalError);
        }

        if (depositionThermalFluid[i])
        {
            thermalAFluid[i] =
                speciesProperties.getOrDefault<scalar>("thermalA", 0.0);
            thermalEaFluid[i] =
                speciesProperties.getOrDefault<scalar>("thermalEa", 0.0);
            thermalOnsetTFluid[i] =
                speciesProperties.getOrDefault<scalar>("thermalOnsetT", 0.0);
            thermalMultiplierFluid[i] =
                speciesProperties.getOrDefault<scalar>
                ("thermalMultiplier", 1.0);
            thermalSurfaceTFluid[i] =
                speciesProperties.getOrDefault<word>
                ("thermalSurfaceT", "patchFace");

            // G5: values that cannot mean anything.
            if
            (
                thermalAFluid[i] < 0
             || thermalEaFluid[i] < 0
             || thermalMultiplierFluid[i] < 0
             || thermalOnsetTFluid[i] < 0
            )
            {
                FatalErrorInFunction
                    << "thermalA, thermalEa, thermalMultiplier and "
                    << "thermalOnsetT must all be >= 0; got "
                    << thermalAFluid[i] << ", " << thermalEaFluid[i] << ", "
                    << thermalMultiplierFluid[i] << ", "
                    << thermalOnsetTFluid[i] << " in region "
                    << fluidRegions[i].name() << "." << exit(FatalError);
            }
            if
            (
                thermalSurfaceTFluid[i] != "patchFace"
             && thermalSurfaceTFluid[i] != "wallCell"
            )
            {
                FatalErrorInFunction
                    << "thermalSurfaceT '" << thermalSurfaceTFluid[i]
                    << "' is not recognised.  Use 'patchFace' (the fluid-side "
                    << "patch face, which carries the deposit-surface "
                    << "temperature) or 'wallCell' (the wall-adjacent cell "
                    << "centre, which is what chemistryTemperature wall hands "
                    << "the PhreeqcRM path)." << exit(FatalError);
            }

            // G3: the induction gate acts inside the chemistry step, which is
            // skipped here, so it would declare an onset mechanism that does
            // nothing while thermalOnsetT is the onset that acts.
            if (speciesProperties.getOrDefault<bool>("inductionGate", false))
            {
                FatalErrorInFunction
                    << "depositionModel thermal and inductionGate cannot be "
                    << "used together in region " << fluidRegions[i].name()
                    << ".  The gate suppresses the reaction at the PhreeqcRM "
                    << "unpack, and the thermal model never calls PhreeqcRM, "
                    << "so the gate would silently do nothing.  The thermal "
                    << "model's own onset is thermalOnsetT."
                    << exit(FatalError);
            }

            // G6: the wall-shear residence-time factor scales the
            // reaction extent at the PhreeqcRM unpack, and this model never
            // calls PhreeqcRM, so the factor would silently do nothing.  The
            // check sits here, beside G3, because the guards of the thermal
            // model are evaluated before the shear factor's own keys are read.
            if (speciesProperties.getOrDefault<bool>("shearFactor", false))
            {
                FatalErrorInFunction
                    << "shearFactor and depositionModel thermal cannot be "
                    << "used together in region " << fluidRegions[i].name()
                    << ".  The factor scales the reaction extent at the "
                    << "PhreeqcRM unpack, and the thermal model never calls "
                    << "PhreeqcRM, so the factor would silently do nothing."
                    << nl
                    << "    Set depositionModel chemistry, or shearFactor "
                    << "false." << exit(FatalError);
            }

            // G1: a KINETICS block in the PHREEQC input would also be
            // configured to deposit, from an engine that is never called.  The
            // case would read as a chemistry case and behave as a thermal one.
            {
                const word pqiName =
                    speciesProperties.getOrDefault<word>
                    ("phreeqcInputFile", "scaleFoam_chemistry.pqi");
                const fileName pqiPath = runTime.constant()/pqiName;

                IFstream pqi(pqiPath);
                if (pqi.good())
                {
                    label lineNo = 0;
                    string line;
                    while (pqi.good())
                    {
                        pqi.getLine(line);
                        lineNo++;

                        // First non-blank token, comments stripped.  PHREEQC
                        // comments start with # and keywords start in
                        // column 1, but leading blanks are tolerated here.
                        const std::string raw(line);
                        std::size_t b = raw.find_first_not_of(" \t");
                        if (b == std::string::npos) continue;
                        if (raw[b] == '#') continue;
                        std::size_t e = raw.find_first_of(" \t\r#", b);
                        const std::string tok =
                            raw.substr(b, (e == std::string::npos) ? e : e - b);

                        if (tok == "KINETICS")
                        {
                            FatalErrorInFunction
                                << "depositionModel thermal is set for region "
                                << fluidRegions[i].name()
                                << ", and the PHREEQC input " << pqiPath
                                << " declares a KINETICS block at line "
                                << lineNo << "." << nl
                                << "    The thermal law deposits, and the "
                                << "kinetics block would also be configured "
                                << "to deposit, from an engine this model "
                                << "never calls.  The case would read as a "
                                << "chemistry case and behave as a thermal "
                                << "one." << nl
                                << "    Remove the KINETICS block, or set "
                                << "depositionModel chemistry."
                                << exit(FatalError);
                        }
                    }
                }
                else
                {
                    WarningInFunction
                        << "Could not open " << pqiPath << " to check it for "
                        << "a KINETICS block; the depositionModel thermal "
                        << "guard has not been applied." << endl;
                }
            }

            Info<< "  Deposition model: THERMAL for region "
                << fluidRegions[i].name() << nl
                << "    n_dot_s = m A exp(-E/(R T_s)) H(T_s - T_on)"
                << "  [mol/(m2 s)]" << nl
                << "    A      = " << thermalAFluid[i] << " mol/(m2 s)" << nl
                << "    E      = " << thermalEaFluid[i] << " J/mol" << nl
                << "    T_on   = " << thermalOnsetTFluid[i] << " K" << nl
                << "    m      = " << thermalMultiplierFluid[i] << nl
                << "    T_s    = " << thermalSurfaceTFluid[i]
                << (thermalSurfaceTFluid[i] == "patchFace"
                        ? " (fluid-side interface face)"
                        : " (wall-adjacent cell centre)") << nl
                << "    NOTE: PhreeqcRM is NOT called, no species field "
                << "changes, and the deposit draws nothing from solution."
                << nl
                << "    NOTE: the constants above are manufactured "
                << "demonstration values, not calibrated parameters." << endl;
        }
    }

    // --- Induction gate keys (see the header comment above) ---
    inductionGateFluid[i] =
        speciesProperties.getOrDefault<bool>("inductionGate", false);

    if (inductionGateFluid[i])
    {
        inductionAFluid[i] =
            speciesProperties.getOrDefault<scalar>("inductionA", 1.053188);
        inductionBFluid[i] =
            speciesProperties.getOrDefault<scalar>("inductionB", 5.729808e8);
        inductionTimeUniformFluid[i] =
            speciesProperties.getOrDefault<scalar>
            ("inductionTimeUniform", -1.0);
        inductionOmegaMinFluid[i] =
            speciesProperties.getOrDefault<scalar>("inductionOmegaMin", 1.0);
        inductionTimeMaxFluid[i] =
            speciesProperties.getOrDefault<scalar>("inductionTimeMax", 1e30);

        // Wall-shear term on the induction time (track M3).  An exponent of
        // zero is the option off, and the multiplier is then never formed, so
        // the arithmetic of the gate is exactly what it was.
        inductionShearExponentFluid[i] =
            speciesProperties.getOrDefault<scalar>
            ("inductionShearExponent", 0.0);
        inductionShearOnFluid[i] =
            (mag(inductionShearExponentFluid[i]) > 0);

        // The gate suppresses the reaction at unpack by restoring the packed
        // totals.  That is exact only because the ADR-018 drift reset
        // recomputes H from the restored Ca and C and resets H2O, O and Charge
        // to their initial values -- and that reset exists only when
        // kineticsWallOnly is true (phreeqcStep.H, hDriftFixActiveFluid).
        // Without it the suppressed reaction would leave a residue in the
        // non-transported components that the next step would carry forward.
        if (!speciesProperties.getOrDefault<bool>("kineticsWallOnly", false))
        {
            FatalErrorInFunction
                << "inductionGate requires kineticsWallOnly true.  The gate "
                << "suppresses the reaction by restoring the packed totals, "
                << "which leaves no residue only while the drift reset "
                << "recomputes the non-transported components each step; "
                << "that reset runs only for kineticsWallOnly cases.  A face "
                << "is also not defined outside the wall row."
                << exit(FatalError);
        }
        if (inductionBFluid[i] < 0)
        {
            FatalErrorInFunction
                << "inductionB must be >= 0, got " << inductionBFluid[i]
                << ".  A negative barrier makes induction SHORTER at lower "
                << "supersaturation, which inverts the front." << exit(FatalError);
        }
        if (inductionTimeMaxFluid[i] <= 0)
        {
            FatalErrorInFunction
                << "inductionTimeMax must be > 0, got "
                << inductionTimeMaxFluid[i] << exit(FatalError);
        }

        if (inductionShearOnFluid[i])
        {
            // tau_ref fixes the condition at which the term is one and
            // therefore the meaning of the calibrated inductionA.  There is
            // no default that could be right, so an absent key reads as zero
            // and aborts here.
            inductionShearTauRefFluid[i] =
                speciesProperties.getOrDefault<scalar>
                ("inductionShearTauRef", 0.0);

            if (inductionShearTauRefFluid[i] <= 0)
            {
                FatalErrorInFunction
                    << "inductionShearTauRef must be > 0 Pa, got "
                    << inductionShearTauRefFluid[i] << " in region "
                    << fluidRegions[i].name() << ", while "
                    << "inductionShearExponent is "
                    << inductionShearExponentFluid[i] << "." << nl
                    << "    It is the declared reference wall shear at which "
                    << "the shear term on the induction time is one, so it "
                    << "fixes the condition inductionA is calibrated at.  Set "
                    << "it to that leg's own plate-mean wall shear stress in "
                    << "Pa." << exit(FatalError);
            }

            if (inductionShearExponentFluid[i] < 0)
            {
                WarningInFunction
                    << "inductionShearExponent = "
                    << inductionShearExponentFluid[i]
                    << " is negative, so the induction time SHORTENS as the "
                    << "wall shear rises.  That inverts the residence-time "
                    << "argument the term rests on.  Admissible only as a "
                    << "declared bounding study." << endl;
            }
        }

        Info<< "  Induction gate ENABLED for region "
            << fluidRegions[i].name() << ":" << endl;
        if (inductionTimeUniformFluid[i] >= 0)
        {
            Info<< "    prescribed uniform t_ind = "
                << inductionTimeUniformFluid[i] << " s (law bypassed)" << endl;
        }
        else
        {
            Info<< "    log10(t_ind/s) = " << inductionAFluid[i] << " + "
                << inductionBFluid[i] << " / (T^3 (ln Omega)^2)" << endl;
        }
        Info<< "    Omega_min = " << inductionOmegaMinFluid[i]
            << ", t_ind capped at " << inductionTimeMaxFluid[i] << " s" << endl;
        if (inductionShearOnFluid[i])
        {
            Info<< "    wall-shear term ON: t_ind *= (tau_w/tau_ref)^p, "
                << "tau_ref = " << inductionShearTauRefFluid[i] << " Pa, p = "
                << inductionShearExponentFluid[i] << nl
                << "    Paakkonen 2015 Eq. 14 residence time on the onset "
                << "clock; tau_ref is a declared reference and p is a fitted "
                << "parameter." << endl;
        }
    }

    else if
    (
        mag(speciesProperties.getOrDefault<scalar>
            ("inductionShearExponent", 0.0)) > 0
    )
    {
        // The key lives inside the gate's block, so with the gate off it
        // would be read by nobody and the run would quietly carry no shear
        // term at all.  A key that changes nothing is worse than an error.
        FatalErrorInFunction
            << "inductionShearExponent is set in region "
            << fluidRegions[i].name() << " while inductionGate is false.  "
            << "The term multiplies the gate's induction time, so with no "
            << "gate there is no induction time for it to act on and the key "
            << "would be silently ignored.  Set inductionGate true, or remove "
            << "the key." << exit(FatalError);
    }

    // --- Stochastic onset and coverage keys (see the header comment above) ---
    stochasticOnsetFluid[i] =
        speciesProperties.getOrDefault<bool>("stochasticOnset", false);

    if (stochasticOnsetFluid[i])
    {
        // The closure is an extension of the clock the gate keeps.  Without
        // the gate there is no Psi_f for a threshold to act on, and the rate
        // fires at t = 0 on every face regardless of what is drawn here.
        if (!inductionGateFluid[i])
        {
            FatalErrorInFunction
                << "stochasticOnset requires inductionGate true.  The closure "
                << "replaces the gate's fixed threshold on the nucleation "
                << "clock by a random one of unit mean and multiplies the "
                << "rate by a coverage fraction; with the gate off there is "
                << "no clock and no onset to draw." << exit(FatalError);
        }

        onsetSpreadFluid[i] =
            speciesProperties.getOrDefault<scalar>("onsetSpread", 1.0);
        onsetSeedFluid[i] =
            speciesProperties.getOrDefault<label>("onsetSeed", 1);
        siteQualitySigmaFluid[i] =
            speciesProperties.getOrDefault<scalar>("siteQualitySigma", 0.0);
        coverageTimeFluid[i] =
            speciesProperties.getOrDefault<scalar>("coverageTime", 0.0);
        coverageExponentFluid[i] =
            speciesProperties.getOrDefault<scalar>("coverageExponent", 2.0);
        areaPolynomialFluid[i] =
            speciesProperties.getOrDefault<scalarList>
            ("areaPolynomial", scalarList());
        areaThicknessRefFluid[i] =
            speciesProperties.getOrDefault<scalar>("areaThicknessRef", 1e-6);
        neighbourSeedingFluid[i] =
            speciesProperties.getOrDefault<scalar>("neighbourSeeding", 0.0);
        attachmentSigmaFluid[i] =
            speciesProperties.getOrDefault<scalar>("attachmentSigma", 0.0);
        porosityRangeFluid[i] =
            speciesProperties.getOrDefault<scalarList>
            ("porosityRange", scalarList());
        lateralGrowthFluid[i] =
            speciesProperties.getOrDefault<scalar>("lateralGrowth", 0.0);
        attachmentProbabilityFluid[i] =
            speciesProperties.getOrDefault<scalar>
            ("attachmentProbability", 1.0);
        suspendedDiffusivityFluid[i] =
            speciesProperties.getOrDefault<scalar>
            ("suspendedDiffusivity", 1.0e-11);
        particleStickingFluid[i] =
            speciesProperties.getOrDefault<scalar>("particleSticking", 0.0);

        if (onsetSpreadFluid[i] < 0)
        {
            FatalErrorInFunction
                << "onsetSpread must be >= 0, got " << onsetSpreadFluid[i]
                << ".  It is the Weibull shape k; 0 selects the deterministic "
                << "limit k -> infinity." << exit(FatalError);
        }
        if (coverageTimeFluid[i] < 0)
        {
            FatalErrorInFunction
                << "coverageTime must be >= 0, got " << coverageTimeFluid[i]
                << " s.  Zero is the step from bare to fully active."
                << exit(FatalError);
        }
        if (coverageExponentFluid[i] <= 0)
        {
            FatalErrorInFunction
                << "coverageExponent must be > 0, got "
                << coverageExponentFluid[i] << exit(FatalError);
        }
        if (siteQualitySigmaFluid[i] < 0)
        {
            FatalErrorInFunction
                << "siteQualitySigma must be >= 0, got "
                << siteQualitySigmaFluid[i] << exit(FatalError);
        }
        if (neighbourSeedingFluid[i] < 0)
        {
            FatalErrorInFunction
                << "neighbourSeeding must be >= 0, got "
                << neighbourSeedingFluid[i]
                << ".  A negative beta would make a face next to a covered "
                << "one nucleate LATER, which inverts the patch spreading."
                << exit(FatalError);
        }
        if (areaThicknessRefFluid[i] <= 0)
        {
            FatalErrorInFunction
                << "areaThicknessRef must be > 0, got "
                << areaThicknessRefFluid[i] << " m" << exit(FatalError);
        }
        if (attachmentSigmaFluid[i] < 0)
        {
            FatalErrorInFunction
                << "attachmentSigma must be >= 0, got "
                << attachmentSigmaFluid[i] << exit(FatalError);
        }
        if (attachmentProbabilityFluid[i] <= 0
         || attachmentProbabilityFluid[i] > 1)
        {
            FatalErrorInFunction
                << "attachmentProbability must satisfy 0 < p_a <= 1, got "
                << attachmentProbabilityFluid[i] << " in region "
                << fluidRegions[i].name() << ".  It is the mean fraction of"
                << " the reaction that anchors to the wall; a value above one"
                << " would build more deposit than the chemistry produced."
                << exit(FatalError);
        }
        if (suspendedDiffusivityFluid[i] < 0)
        {
            FatalErrorInFunction
                << "suspendedDiffusivity must be >= 0, got "
                << suspendedDiffusivityFluid[i] << " in region "
                << fluidRegions[i].name() << exit(FatalError);
        }
        if (particleStickingFluid[i] != 0)
        {
            WarningInFunction
                << "particleSticking is set to "
                << particleStickingFluid[i] << " in region "
                << fluidRegions[i].name() << ", and is RESERVED: re-deposition"
                << " of suspended particles on covered faces belongs to the"
                << " design-use programme and is not implemented.  The run"
                << " continues with suspended solid that never returns to the"
                << " wall." << endl;
        }
        if (lateralGrowthFluid[i] < 0)
        {
            FatalErrorInFunction
                << "lateralGrowth must be >= 0, got "
                << lateralGrowthFluid[i]
                << ".  It is the kernel width in units of the local deposit "
                << "thickness; a negative width has no meaning."
                << exit(FatalError);
        }
        if (!porosityRangeFluid[i].empty())
        {
            const scalarList& pr = porosityRangeFluid[i];
            if (pr.size() != 2)
            {
                FatalErrorInFunction
                    << "porosityRange takes exactly two values, got "
                    << pr.size() << exit(FatalError);
            }
            if (pr[0] < 0 || pr[1] >= 1 || pr[0] > pr[1])
            {
                FatalErrorInFunction
                    << "porosityRange must satisfy 0 <= min <= max < 1, got "
                    << pr << exit(FatalError);
            }
        }

        Info<< "  Stochastic onset ENABLED for region "
            << fluidRegions[i].name() << ":" << endl;
        if (onsetSpreadFluid[i] <= 0)
        {
            Info<< "    threshold deterministic (onsetSpread 0, k -> infinity)"
                << endl;
        }
        else
        {
            Info<< "    threshold Weibull, shape k = " << onsetSpreadFluid[i]
                << ", unit mean, seed " << onsetSeedFluid[i] << endl;
        }
        Info<< "    coverage tau_c = " << coverageTimeFluid[i]
            << " s, m = " << coverageExponentFluid[i] << endl;
        Info<< "    site-quality sigma = " << siteQualitySigmaFluid[i]
            << ", neighbour seeding beta = " << neighbourSeedingFluid[i]
            << endl;
        Info<< "    attachment sigma = " << attachmentSigmaFluid[i]
            << ", attachment probability = "
            << attachmentProbabilityFluid[i]
            << ", lateral growth c_s = " << lateralGrowthFluid[i] << endl;
        Info<< "    suspended solid carries what does not stick, D_p = "
            << suspendedDiffusivityFluid[i] << " m2/s" << endl;

        // The suspended phase is created whenever the closure is on, so that
        // the balance line is available in every run of it.  With p_a = 1 and
        // no spread the source is identically zero and the field stays at
        // zero, which is what keeps the deterministic limit exact.
        suspendedActiveFluid[i] = true;
        if (!porosityRangeFluid[i].empty())
        {
            Info<< "    deposit porosity drawn uniformly in "
                << porosityRangeFluid[i]
                << ": mass is the conserved quantity, so thickness and "
                << "thermal resistance vary face by face" << endl;
        }
        if (!areaPolynomialFluid[i].empty())
        {
            Info<< "    area polynomial c = " << areaPolynomialFluid[i]
                << ", delta_ref = " << areaThicknessRefFluid[i] << " m" << nl
                << "    WARNING: a non-empty areaPolynomial changes the rate "
                << "at full coverage and invalidates the A_r calibration "
                << "until it is re-fitted." << endl;
        }
    }

    // --- Wall-shear factor keys (see the header comment above) -----------
    shearFactorFluid[i] =
        speciesProperties.getOrDefault<bool>("shearFactor", false);

    if (shearFactorFluid[i])
    {
        shearFactorExponentFluid[i] =
            speciesProperties.getOrDefault<scalar>("shearFactorExponent", 1.0);
        shearFactorMinFluid[i] =
            speciesProperties.getOrDefault<scalar>("shearFactorMin", 0.05);
        shearFactorMaxFluid[i] =
            speciesProperties.getOrDefault<scalar>("shearFactorMax", 20.0);
        shearFactorSourceFluid[i] =
            speciesProperties.getOrDefault<word>
            ("shearFactorSource", "wallShearStress");

        // The composition with depositionModel thermal is refused above,
        // beside the thermal model's own guards, because those are evaluated
        // before this block reads its keys.

        // Wall shear is a property of a coupled patch face.  A kinetic cell
        // away from the wall row has no face to read it from, and the same
        // drift-reset argument the induction gate rests on applies to the
        // restored totals here.
        if (!speciesProperties.getOrDefault<bool>("kineticsWallOnly", false))
        {
            FatalErrorInFunction
                << "shearFactor requires kineticsWallOnly true.  The factor "
                << "reads the wall shear stress on a coupled patch face and "
                << "scales the reaction extent of the cell behind it; a "
                << "kinetic cell away from the wall row has no such face.  "
                << "The restoration of the suppressed fraction is also exact "
                << "only while the drift reset recomputes the "
                << "non-transported components each step, which runs for "
                << "kineticsWallOnly cases." << exit(FatalError);
        }

        // tau_ref sets the condition at which f = 1 and therefore the meaning
        // of the calibrated prefactor.  There is no default that could be
        // right, so an absent key reads as zero and aborts here.
        shearFactorTauRefFluid[i] =
            speciesProperties.getOrDefault<scalar>("shearFactorTauRef", 0.0);

        if (shearFactorTauRefFluid[i] <= 0)
        {
            FatalErrorInFunction
                << "shearFactorTauRef must be > 0 Pa, got "
                << shearFactorTauRefFluid[i] << " in region "
                << fluidRegions[i].name() << "." << nl
                << "    It is the declared reference wall shear at which the "
                << "factor is one, so it fixes the condition the prefactor "
                << "A_r is calibrated at.  Set it to that leg's own "
                << "plate-mean wall shear stress in Pa."
                << exit(FatalError);
        }

        if
        (
            shearFactorMinFluid[i] <= 0
         || shearFactorMinFluid[i] > shearFactorMaxFluid[i]
        )
        {
            FatalErrorInFunction
                << "shearFactorMin must be > 0 and <= shearFactorMax; got "
                << shearFactorMinFluid[i] << " and "
                << shearFactorMaxFluid[i] << " in region "
                << fluidRegions[i].name() << "." << exit(FatalError);
        }

        if
        (
            shearFactorSourceFluid[i] != "wallShearStress"
         && shearFactorSourceFluid[i] != "frozen"
        )
        {
            FatalErrorInFunction
                << "shearFactorSource '" << shearFactorSourceFluid[i]
                << "' is not recognised.  Use 'wallShearStress' (the default: "
                << "re-formed from the turbulence model every chemistry step) "
                << "or 'frozen' (captured once on the first chemistry step "
                << "and held, which is exact while the flow is frozen)."
                << exit(FatalError);
        }

        Info<< "  Wall-shear factor ENABLED for region "
            << fluidRegions[i].name() << ":" << nl
            << "    f = clip((tau_ref/tau_w)^m, " << shearFactorMinFluid[i]
            << ", " << shearFactorMaxFluid[i] << ")" << nl
            << "    tau_ref = " << shearFactorTauRefFluid[i] << " Pa, m = "
            << shearFactorExponentFluid[i] << ", source "
            << shearFactorSourceFluid[i] << nl
            << "    Paakkonen 2015 Eq. 14 residence-time closure; tau_ref is "
            << "a declared reference and m is a fitted parameter." << endl;

        if (shearFactorExponentFluid[i] < 0)
        {
            WarningInFunction
                << "shearFactorExponent = " << shearFactorExponentFluid[i]
                << " is negative, so the deposition rate RISES with wall "
                << "shear.  That inverts the residence-time argument the "
                << "closure rests on.  Admissible only as a declared bounding "
                << "study." << endl;
        }
    }

    // --- The wall-shear floor (see the header comment above) -------------
    wallShearFloorFluid[i] =
        speciesProperties.getOrDefault<scalar>("wallShearFloor", 0.0);

    if (wallShearFloorFluid[i] < 0)
    {
        FatalErrorInFunction
            << "wallShearFloor = " << wallShearFloorFluid[i]
            << " Pa in region " << fluidRegions[i].name()
            << "; it is the smallest wall shear stress a shear closure is"
            << " allowed to read and cannot be negative.  Leave it unset,"
            << " or zero, to switch the floor off." << exit(FatalError);
    }

    if (wallShearFloorFluid[i] > 0)
    {
        if (!shearFactorFluid[i] && !inductionShearOnFluid[i])
        {
            WarningInFunction
                << "wallShearFloor = " << wallShearFloorFluid[i]
                << " Pa is set in region " << fluidRegions[i].name()
                << " and neither shear closure is on (shearFactor false,"
                << " inductionShearExponent 0), so nothing reads it and the"
                << " floor acts on nothing." << endl;
        }

        if
        (
            shearFactorFluid[i]
         && wallShearFloorFluid[i] >= shearFactorTauRefFluid[i]
        )
        {
            FatalErrorInFunction
                << "wallShearFloor = " << wallShearFloorFluid[i]
                << " Pa is at or above shearFactorTauRef = "
                << shearFactorTauRefFluid[i] << " Pa in region "
                << fluidRegions[i].name() << "." << nl
                << "    The residence-time factor is (tau_ref/tau_w)^m and is"
                << " one at the reference, so a floor at or above the"
                << " reference makes the factor one or less on every face at"
                << " zero flow: a chamber at rest would deposit no faster than"
                << " the calibration leg did at its own shear, which inverts"
                << " the meaning of the closure." << nl
                << "    Set wallShearFloor below shearFactorTauRef, or declare"
                << " a different reference." << exit(FatalError);
        }

        if
        (
            inductionShearOnFluid[i]
         && wallShearFloorFluid[i] >= inductionShearTauRefFluid[i]
        )
        {
            WarningInFunction
                << "wallShearFloor = " << wallShearFloorFluid[i]
                << " Pa is at or above inductionShearTauRef = "
                << inductionShearTauRefFluid[i] << " Pa in region "
                << fluidRegions[i].name() << ".  The induction term is"
                << " t_ind (tau_w/tau_ref)^p, so a chamber at rest is left"
                << " with an induction time no shorter than the calibration"
                << " leg's, which inverts the mechanism the term was built"
                << " for." << endl;
        }

        Info<< "  Wall-shear floor ENABLED for region "
            << fluidRegions[i].name() << ": tau_w <- max(tau_w, "
            << wallShearFloorFluid[i] << " Pa)" << nl
            << "    A declared natural-convection closure, read by every"
            << " shear closure that is on." << nl
            << "    Spec: the duty-cycle specification section 2."
            << endl;
    }

    tempDepDFluid[i] = speciesProperties.getOrDefault<bool>("temperatureDependentD", false);

    // --- The deposit basis, read once (B-02) -----------------------------
    depositPorosityFluid[i] =
        speciesProperties.getOrDefault<scalar>("depositPorosity", 0.0);
    kappaSolidFluid[i] =
        speciesProperties.getOrDefault<scalar>("kappaScale", 2.19);
    kappaWaterFluid[i] =
        speciesProperties.getOrDefault<scalar>("kappaWater", 0.66);
    molarVolumeFluid[i] =
        speciesProperties.getOrDefault<scalar>("molarVolume", 36.93e-6);
    const scalar depositMolarMass =
        speciesProperties.getOrDefault<scalar>("molarMass", 0.1000869);

    if (depositPorosityFluid[i] < 0 || depositPorosityFluid[i] >= 1)
    {
        FatalErrorInFunction
            << "depositPorosity must satisfy 0 <= eps < 1, got "
            << depositPorosityFluid[i] << " in region "
            << fluidRegions[i].name() << ".  A porosity of one is a layer of"
            << " pure water and gives an infinite thickness for any deposited"
            << " mass." << exit(FatalError);
    }
    if (kappaSolidFluid[i] <= 0 || kappaWaterFluid[i] <= 0)
    {
        FatalErrorInFunction
            << "kappaScale and kappaWater must be > 0, got "
            << kappaSolidFluid[i] << " and " << kappaWaterFluid[i]
            << " in region " << fluidRegions[i].name() << exit(FatalError);
    }
    if (molarVolumeFluid[i] <= 0 || depositMolarMass <= 0)
    {
        FatalErrorInFunction
            << "molarVolume and molarMass must be > 0, got "
            << molarVolumeFluid[i] << " and " << depositMolarMass
            << " in region " << fluidRegions[i].name() << exit(FatalError);
    }

    // eps = 0 gives VmEff = V_m/1.0 and kappaEff = 0*k_w + 1*k_s = k_s,
    // both exact, which is what makes the dense limit bit-for-bit.
    const scalar eps = depositPorosityFluid[i];
    VmEffFluid[i] = molarVolumeFluid[i]/(1.0 - eps);
    kappaScaleEffFluid[i] =
        eps*kappaWaterFluid[i] + (1.0 - eps)*kappaSolidFluid[i];

    depositKappaEffFluid.set
    (
        i,
        new uniformDimensionedScalarField
        (
            IOobject
            (
                "depositKappaEff",
                runTime.constant(),
                fluidRegions[i],
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            dimensionedScalar
            (
                "depositKappaEff",
                dimPower/dimLength/dimTemperature,
                kappaScaleEffFluid[i]
            )
        )
    );
    depositKappaSolidFluid.set
    (
        i,
        new uniformDimensionedScalarField
        (
            IOobject
            (
                "depositKappaSolid",
                runTime.constant(),
                fluidRegions[i],
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            dimensionedScalar
            (
                "depositKappaSolid",
                dimPower/dimLength/dimTemperature,
                kappaSolidFluid[i]
            )
        )
    );

    // The per-face basis.  Uniform here; createPhreeqcRM.H draws the random
    // porosity on the wall row when porosityRange is given, and recomputes
    // these two from it.  The field is written only in that case, so a case
    // that does not ask for a random porosity writes exactly what it did.
    {
        const IOobject::writeOption porosityWrite =
            porosityRangeFluid[i].empty()
          ? IOobject::NO_WRITE
          : IOobject::AUTO_WRITE;

        VmEffCellFluid[i].setSize(fluidRegions[i].nCells(), VmEffFluid[i]);

        depositPorosityFieldFluid.set
        (
            i,
            new volScalarField
            (
                IOobject
                (
                    "depositPorosity",
                    runTime.timeName(),
                    fluidRegions[i],
                    IOobject::READ_IF_PRESENT,
                    porosityWrite
                ),
                fluidRegions[i],
                dimensionedScalar("eps", dimless, depositPorosityFluid[i])
            )
        );

        depositKappaEffFieldFluid.set
        (
            i,
            new volScalarField
            (
                IOobject
                (
                    "depositKappaEffField",
                    runTime.timeName(),
                    fluidRegions[i],
                    IOobject::NO_READ,
                    porosityWrite
                ),
                fluidRegions[i],
                dimensionedScalar
                (
                    "kappaEff",
                    dimPower/dimLength/dimTemperature,
                    kappaScaleEffFluid[i]
                )
            )
        );
    }

    // The basis, printed so that every log states it and the thermal
    // resistance per unit deposited CaCO3 mass is auditable without opening
    // a dictionary.  rho_s is the solid density the molar volume implies;
    // rho_d is the dry CaCO3 mass per unit volume of the layer; the last
    // line, 1/(kappaEff*rho_d), is the quantity that transfers between bases
    // and the one to compare with a measured deposit.
    {
        const scalar rhoSolid = depositMolarMass/molarVolumeFluid[i];
        const scalar rhoDry = (1.0 - eps)*rhoSolid;
        Info<< "  Deposit basis (region " << fluidRegions[i].name() << "):" << nl
            << "    porosity eps           = " << eps << nl
            << "    kappa_solid            = " << kappaSolidFluid[i]
            << " W/(m K)" << nl
            << "    kappa_water            = " << kappaWaterFluid[i]
            << " W/(m K)" << nl
            << "    kappa_eff (parallel)   = " << kappaScaleEffFluid[i]
            << " W/(m K)" << nl
            << "    V_m                    = " << molarVolumeFluid[i]
            << " m3/mol" << nl
            << "    V_m/(1-eps)            = " << VmEffFluid[i]
            << " m3/mol" << nl
            << "    solid density          = " << rhoSolid << " kg/m3" << nl
            << "    dry CaCO3 in the layer = " << rhoDry << " kg/m3" << nl
            << "    resistance per mass    = " << 1.0/(kappaScaleEffFluid[i]*rhoDry)
            << " m4 K/(W kg)" << endl;
        if (eps > SMALL)
        {
            Info<< "    NOTE: this is a POROUS basis.  scaleThickness is the"
                << " thickness of the porous layer, not of the calcite in it."
                << endl;
        }
    }

    if (tempDepDFluid[i])
    {
        Info<< "    Temperature-dependent diffusivity enabled (Stokes-Einstein)"
            << " for region " << fluidRegions[i].name() << endl;
    }

    speciesNamesFluid.set(i, new wordList(speciesNames));
    speciesFluid.set(i, new PtrList<volScalarField>(speciesNames.size()));
    DFluid.set(i, new PtrList<dimensionedScalar>(speciesNames.size()));

    forAll(speciesNames, j)
    {
        const word& speciesName = speciesNames[j];
        const dictionary& speciesDict = speciesProperties.subDict(speciesName);

        Info<< "    Reading species field " << speciesName
            << " for region " << fluidRegions[i].name() << endl;

        speciesFluid[i].set
        (
            j,
            new volScalarField
            (
                IOobject
                (
                    speciesName,
                    runTime.timeName(),
                    fluidRegions[i],
                    IOobject::MUST_READ,
                    IOobject::AUTO_WRITE
                ),
                fluidRegions[i]
            )
        );

        DFluid[i].set
        (
            j,
            new dimensionedScalar("D", dimArea/dimTime, speciesDict)
        );

        Info<< "    " << speciesName
            << ": D = " << DFluid[i][j].value() << " m^2/s" << endl;
    }

    // --- Reservoir depletion balance: keys, checks and initial state (B-07) --
    // See the header comment above for the equation and the keys.
    {
        const fvMesh& mesh = fluidRegions[i];
        const label ns = speciesNames.size();

        reservoirVolumeFluid[i] =
            speciesProperties.getOrDefault<scalar>("reservoirVolume", 0.0);

        if (reservoirVolumeFluid[i] < 0)
        {
            FatalErrorInFunction
                << "reservoirVolume must be >= 0, got "
                << reservoirVolumeFluid[i] << " m3." << exit(FatalError);
        }

        if (reservoirVolumeFluid[i] > 0)
        {
            const scalar Vres = reservoirVolumeFluid[i];

            // G2: the reservoir ledger closes because the chemistry sink,
            // measured on the solution side, accounts for every mole the
            // deposit takes.  The thermal law takes none, so the ledger would
            // report a growing deposit against an undepleted circuit and the
            // residual would still be zero -- a balance that closes while
            // meaning nothing, which is worse than an error.
            if (depositionThermalFluid[i])
            {
                FatalErrorInFunction
                    << "reservoirVolume > 0 and depositionModel thermal "
                    << "cannot be used together in region "
                    << fluidRegions[i].name() << ".  The thermal deposition "
                    << "law draws nothing from solution, so the circuit "
                    << "ledger would close on a deposit it never accounted "
                    << "for." << exit(FatalError);
            }

            makeupFlowRateFluid[i] =
                speciesProperties.getOrDefault<scalar>("makeupFlowRate", 0.0);
            if (makeupFlowRateFluid[i] < 0)
            {
                FatalErrorInFunction
                    << "makeupFlowRate must be >= 0, got "
                    << makeupFlowRateFluid[i] << " m3/s." << exit(FatalError);
            }

            // The macro-step of the fouling acceleration advances the deposit by
            // a multiplier without a matching draw on the solution, so the
            // circuit inventory would not be conserved.  Refuse rather than
            // report a balance that cannot close.
            //
            // ADMITTED IN ONE STATE.  A duty cycle that declares closedParcel
            // true gives the macro-step the matching draw: it debits the
            // chamber by rho_j E_macro at the end of every equilibration
            // window (fluid/dutyParcelDebit.H), so in an OFF phase the
            // inventory does close.  The refusal below then moves to run time
            // and fires only in an ON phase, where the inlet is open and the
            // debit has no meaning.  Spec:
            // the duty-cycle specification section 4.4.
            bool closedParcelDutyRs = false;
            if (runTime.controlDict().found("dutyCycle"))
            {
                const dictionary& dcdRs =
                    runTime.controlDict().subDict("dutyCycle");
                closedParcelDutyRs =
                    dcdRs.getOrDefault<bool>("enabled", false)
                 && dcdRs.getOrDefault<bool>("closedParcel", false);
            }

            if
            (
                !closedParcelDutyRs
             && runTime.controlDict().found("foulingAcceleration")
            )
            {
                const dictionary& fd =
                    runTime.controlDict().subDict("foulingAcceleration");
                if (fd.getOrDefault<bool>("enabled", false))
                {
                    FatalErrorInFunction
                        << "reservoirVolume and foulingAcceleration cannot be "
                        << "used together.  The macro-step advances the deposit "
                        << "by a multiplier without drawing the matching "
                        << "calcium out of solution, so the circuit inventory "
                        << "would not close." << exit(FatalError);
                }
            }

            // chemThreshold leaves the packed array unrepacked for inactive
            // cells, which breaks the identity between the packed change and
            // the field change the sink is measured from.
            if
            (
                runTime.controlDict().getOrDefault<scalar>("chemThreshold", 0.0)
              > 0
            )
            {
                FatalErrorInFunction
                    << "reservoirVolume and chemThreshold cannot be used "
                    << "together: conditional chemistry skips the repack of "
                    << "inactive cells, so the measured chemistry sink would "
                    << "be wrong." << exit(FatalError);
            }

            reservoirInletPatchesFluid[i] =
                speciesProperties.getOrDefault<wordList>
                (
                    "reservoirInletPatches",
                    wordList(1, word("inlet"))
                );

            const wordList& inletNames = reservoirInletPatchesFluid[i];
            labelList inletIDs(inletNames.size(), -1);
            forAll(inletNames, k)
            {
                inletIDs[k] = mesh.boundaryMesh().findPatchID(inletNames[k]);
                if (inletIDs[k] < 0)
                {
                    FatalErrorInFunction
                        << "reservoirInletPatches names patch '"
                        << inletNames[k] << "', which region "
                        << mesh.name() << " does not have." << exit(FatalError);
                }
            }
            reservoirInletIDsFluid[i] = inletIDs;

            // Make-up composition, one entry per species, defaulting to zero.
            scalarList cmk(ns, 0.0);
            if (speciesProperties.found("makeupComposition"))
            {
                const dictionary& md =
                    speciesProperties.subDict("makeupComposition");
                forAll(speciesNames, j)
                {
                    cmk[j] = md.getOrDefault<scalar>(speciesNames[j], 0.0);
                }
            }
            reservoirCmkFluid[i] = cmk;

            // Initial reservoir composition: the area-weighted mean of the
            // inlet patches, so the case's own 0/ files set it.  Each patch
            // must carry a plain fixedValue: uniformFixedValue re-evaluates its
            // Function1 in updateCoeffs and would discard what the solver
            // writes.
            scalarList cres(ns, 0.0);
            scalarList Nf(ns, 0.0);

            forAll(speciesNames, j)
            {
                const volScalarField& Cj = speciesFluid[i][j];

                scalar sumA = 0.0;
                scalar sumAc = 0.0;
                forAll(inletIDs, k)
                {
                    const label pid = inletIDs[k];
                    const fvPatchScalarField& pf = Cj.boundaryField()[pid];

                    if (pf.type() != "fixedValue")
                    {
                        FatalErrorInFunction
                            << "Species " << speciesNames[j] << " on patch "
                            << inletNames[k] << " is of type '" << pf.type()
                            << "'.  The reservoir balance writes the inlet "
                            << "value directly, so the condition must be a "
                            << "plain fixedValue; uniformFixedValue would "
                            << "re-evaluate its own Function1 in updateCoeffs "
                            << "and discard it." << exit(FatalError);
                    }

                    const scalarField& magSf = pf.patch().magSf();
                    sumA  += gSum(magSf);
                    sumAc += gSum(magSf*pf);
                }

                if (sumA <= SMALL)
                {
                    FatalErrorInFunction
                        << "reservoirInletPatches has zero total area in region "
                        << mesh.name() << exit(FatalError);
                }

                cres[j] = sumAc/sumA;
                Nf[j] = gSum(Cj.primitiveField()*mesh.V());
            }

            scalarList Ndep(ns, 0.0);
            scalarList Nmk(ns, 0.0);
            scalarList Nbl(ns, 0.0);
            scalarList Ntot0(ns, 0.0);
            forAll(speciesNames, j)
            {
                Ntot0[j] = Vres*cres[j] + Nf[j];
            }

            // Restart: continue the depletion and the ledger rather than
            // resetting the reservoir to the 0/ composition.
            reservoirStateFluid.set
            (
                i,
                new IOdictionary
                (
                    IOobject
                    (
                        "reservoirState",
                        runTime.timeName(),
                        "uniform",
                        mesh,
                        IOobject::READ_IF_PRESENT,
                        IOobject::AUTO_WRITE
                    )
                )
            );
            IOdictionary& rs = reservoirStateFluid[i];

            bool restarted = false;
            if (rs.found("cRes"))
            {
                scalarList cResRead(rs.lookup("cRes"));
                if (cResRead.size() == ns)
                {
                    cres = cResRead;
                    rs.readIfPresent("Ndep", Ndep);
                    rs.readIfPresent("Nmakeup", Nmk);
                    rs.readIfPresent("Nbleed", Nbl);
                    rs.readIfPresent("Ntot0", Ntot0);
                    restarted = true;
                }
                else
                {
                    FatalErrorInFunction
                        << "uniform/reservoirState holds " << cResRead.size()
                        << " reservoir concentrations but the case transports "
                        << ns << " species." << exit(FatalError);
                }
            }

            reservoirCresFluid[i] = cres;
            reservoirNfluidPrevFluid[i] = Nf;
            reservoirNfluidPreChemFluid[i] = Nf;
            reservoirNdepFluid[i] = Ndep;
            reservoirNmkFluid[i] = Nmk;
            reservoirNblFluid[i] = Nbl;
            reservoirNtot0Fluid[i] = Ntot0;

            // Apply the reservoir composition to the inlet at once, so a
            // restart does not run one interval on the 0/ value.
            forAll(speciesNames, j)
            {
                volScalarField& Cj = speciesFluid[i][j];
                forAll(inletIDs, k)
                {
                    Cj.boundaryFieldRef()[inletIDs[k]] == cres[j];
                }
            }

            Info<< "  Reservoir balance ENABLED for region " << mesh.name()
                << ":" << nl
                << "    V_res            = " << Vres << " m3" << nl
                << "    makeupFlowRate   = " << makeupFlowRateFluid[i]
                << " m3/s" << nl
                << "    inlet patches    = " << inletNames << nl
                << "    restart state    = "
                << (restarted ? "read from uniform/reservoirState" : "none")
                << endl;
            forAll(speciesNames, j)
            {
                Info<< "    " << speciesNames[j] << ": c_res = " << cres[j]
                    << " mol/m3, N_res = " << Vres*cres[j]
                    << " mol, N_fluid = " << Nf[j]
                    << " mol, c_makeup = " << cmk[j] << " mol/m3" << endl;
            }
        }
    }

    Info<< endl;
}

// ---------------------------------------------------------------------------
// Bulk saturation-ratio surrogate.  See fluid/omegaSurrogate.H for why this
// exists and how accurate it is.  Declared and read here as a self-contained
// pass so that nothing above it changes.
// ---------------------------------------------------------------------------
List<bool>          omegaSurrogateOnFluid(fluidRegions.size(), false);
PtrList<volScalarField> OmegaBulkFluid(fluidRegions.size());
PtrList<scalarField> omegaXiFluid(fluidRegions.size());
PtrList<scalarField> omegaTFluid(fluidRegions.size());
PtrList<scalarField> omegaLnOFluid(fluidRegions.size());
scalarList omegaRefCaFluid(fluidRegions.size(), 0.0);
labelList  omegaIdxCaFluid(fluidRegions.size(), -1);
scalarList omegaShiftFluid(fluidRegions.size(), 0.0);
labelList  omegaIdxC4Fluid(fluidRegions.size(), -1);
scalarList omegaRefC4Fluid(fluidRegions.size(), 0.0);

forAll(fluidRegions, i)
{
    IOdictionary speciesProperties
    (
        IOobject
        (
            "speciesProperties",
            runTime.constant(),
            fluidRegions[i],
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    );

    if (!speciesProperties.found("omegaSurrogate")) continue;

    const dictionary& od = speciesProperties.subDict("omegaSurrogate");

    const word caName = od.get<word>("calciumField");
    const wordList& sn = speciesNamesFluid[i];
    forAll(sn, j)
    {
        if (sn[j] == caName) omegaIdxCaFluid[i] = j;
    }
    if (omegaIdxCaFluid[i] < 0)
    {
        FatalErrorInFunction
            << "omegaSurrogate names calciumField " << caName
            << ", and the species list is " << sn << exit(FatalError);
    }

    omegaRefCaFluid[i] = od.get<scalar>("refCa");

    // Anchor to the solver's own thermodynamics.  A table built outside the
    // solver carries a uniform offset, because PhreeqcRM converts between
    // moles per litre of solution and moles per kilogram of water and an
    // offline calculation does not.  The offset is a constant on ln Omega, so
    // one number removes it.  The solver prints the value the overlap implies
    // every write, so this is measured rather than guessed.
    omegaShiftFluid[i] = od.getOrDefault<scalar>("lnOmegaShift", 0.0);

    // Optional off-path diagnostic.  The table assumes the bulk moves along a
    // single reaction path, calcite removing calcium and carbonate one for
    // one.  Naming the carbonate field here makes the solver measure the
    // departure from that path rather than assume it holds.
    if (od.found("carbonateField"))
    {
        const word c4Name = od.get<word>("carbonateField");
        forAll(sn, j) { if (sn[j] == c4Name) omegaIdxC4Fluid[i] = j; }
        if (omegaIdxC4Fluid[i] < 0)
        {
            FatalErrorInFunction
                << "omegaSurrogate names carbonateField " << c4Name
                << ", and the species list is " << sn << exit(FatalError);
        }
        omegaRefC4Fluid[i] = od.get<scalar>("refC4");
    }

    scalarField xg(od.get<scalarField>("xiGrid"));
    scalarField tg(od.get<scalarField>("TGrid"));
    scalarField lo(od.get<scalarField>("lnOmega"));

    if (xg.size() < 2 || tg.size() < 2)
    {
        FatalErrorInFunction
            << "omegaSurrogate needs at least two points on each grid; got "
            << xg.size() << " extents and " << tg.size() << " temperatures"
            << exit(FatalError);
    }
    if (lo.size() != xg.size()*tg.size())
    {
        FatalErrorInFunction
            << "omegaSurrogate lnOmega has " << lo.size()
            << " values but the grids need " << xg.size()*tg.size()
            << " (" << tg.size() << " temperature rows of " << xg.size()
            << ")" << exit(FatalError);
    }
    for (label k = 1; k < xg.size(); k++)
    {
        if (xg[k] <= xg[k-1])
        {
            FatalErrorInFunction << "xiGrid must increase" << exit(FatalError);
        }
    }
    for (label k = 1; k < tg.size(); k++)
    {
        if (tg[k] <= tg[k-1])
        {
            FatalErrorInFunction << "TGrid must increase" << exit(FatalError);
        }
    }

    omegaXiFluid.set(i, new scalarField(xg));
    omegaTFluid.set(i, new scalarField(tg));
    omegaLnOFluid.set(i, new scalarField(lo));

    OmegaBulkFluid.set
    (
        i,
        new volScalarField
        (
            IOobject
            (
                "OmegaBulk",
                runTime.timeName(),
                fluidRegions[i],
                IOobject::NO_READ,
                IOobject::AUTO_WRITE
            ),
            fluidRegions[i],
            dimensionedScalar("Omega", dimless, 1.0),
            zeroGradientFvPatchScalarField::typeName
        )
    );

    omegaSurrogateOnFluid[i] = true;

    Info<< "  Omega surrogate ON for region " << fluidRegions[i].name()
        << ": reaction-path table, " << xg.size() << " extents to "
        << xg[xg.size()-1] << " mol/m3 and " << tg.size()
        << " temperatures " << tg[0] << " to " << tg[tg.size()-1]
        << " C, reference " << caName << " " << omegaRefCaFluid[i]
        << " mol/m3" << endl;
}
