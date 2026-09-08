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
    PhreeqcRM instantiation, OpenFOAM-to-PHREEQC component mapping, and
    reactive-zone cell selection (chemistryDepth / chemistryLayers).
\*---------------------------------------------------------------------------*/

// Initialize PhreeqcRM for each fluid region
// Reads phreeqc settings from speciesProperties dictionary
// Builds component map between PhreeqcRM components and OF species fields

PtrList<PhreeqcRM> phreeqcFluid(fluidRegions.size());

// Persistent concentration arrays (ncomps * nChemCells) - survives between timesteps
List<std::vector<double>> phreeqcConcFluid(fluidRegions.size());

// Chemistry zone: maps local PhreeqcRM cell index to global OF cell index
// When a chemistry zone is active (chemistryDepth > 0 or chemistryLayers > 0),
// only near-wall cells are sent to PhreeqcRM
PtrList<labelList> chemCellMapFluid(fluidRegions.size());
labelList nChemCellsFluid(fluidRegions.size(), 0);

// Non-transported component indices (H, H2O, O, Charge) per fluid region
labelList hCompIdx(fluidRegions.size(), -1);
labelList h2oCompIdx(fluidRegions.size(), -1);
labelList oCompIdx(fluidRegions.size(), -1);
labelList chargeCompIdx(fluidRegions.size(), -1);

// Reference concentrations for non-transported components (from initial equilibrium)
// Layout: [H(nChemCells), H2O(nChemCells), O(nChemCells), Charge(nChemCells)]
List<std::vector<double>> nonTransportedRefConc(fluidRegions.size());

// Charge-balance species indices (for T-dependent H_excess computation)
labelList caCompIdx(fluidRegions.size(), -1);
labelList cCompIdx(fluidRegions.size(), -1);
labelList naCompIdx(fluidRegions.size(), -1);
labelList clCompIdx(fluidRegions.size(), -1);

// H correction factor: PhreeqcRM_H / ideal_H at initial T (accounts for activity coefficients)
scalarList hCorrectionFluid(fluidRegions.size(), 1.0);

// Whether H-drift fix is active per region (only for kineticsWallOnly cases,
// and only when B-06's transported excess H/O is not in use, see below)
boolList hDriftFixActiveFluid(fluidRegions.size(), false);

// B-06: true when this region's species list maps a species to PhreeqcRM's
// own "H" and "O" components directly (spec: the research repository
// TRANSPORTED-EXCESS-H-O-SPEC.md).  When true, H and O are packed and
// unpacked by the ordinary, generic species loop like any other transported
// species (cEqn.H needs no change), the ADR-018 reset is not entered for
// this region (hDriftFixActiveFluid forced false below), and H2O/Charge are
// left untouched in the pack step so PhreeqcRM's own persistent array
// carries them forward from the previous RunCells call rather than being
// re-pinned -- the same mechanism V-18's waterInventoryReset false already
// validated for H2O alone, extended here to H and O by transporting them
// instead of resetting them.  False (default) reproduces every case built
// before this row bit for bit: the flag is derived from the species
// dictionary, never set directly.
boolList transportedExcessHOFluid(fluidRegions.size(), false);

// Whether the drift reset also re-pins the H2O component to the value it held
// after the initial equilibration.  Default true, which is the behaviour every
// case before V-18 ran.  V-18 measured what that pinning costs when the cell
// temperature differs from the temperature the initial equilibration was made
// at: the water mass is held fixed while PhreeqcRM converts the returned
// totals to mol/L on the solution volume at the cell temperature, so every
// concentration comes back smaller by the density ratio and the shortfall
// compounds once per chemistry call.  Setting the key false lets the water
// inventory carry forward from the previous call, which is self-correcting.
boolList waterInventoryResetFluid(fluidRegions.size(), true);

// Runtime-parsed equilibrium constants per fluid region (for H-drift correction)
List<EquilibriumCoeffs> eqCoeffsFluid(fluidRegions.size());

// Chemistry temperature model per region: "wall" (T_bottom) or "surface" (T_top)
wordList chemTempModelFluid(fluidRegions.size(), "wall");
// The deposit conductivity is NOT read here.  It is read once, with the rest
// of the deposit basis, in createSpeciesFields.H (B-02), and the effective
// value of the porous layer is kappaScaleEffFluid.  This file used to keep a
// second, independent copy of the key and its 2.19 default.

// Component mapping: phreeqcToSpecies[compIdx] = species field idx, or -1
PtrList<labelList> phreeqcToSpeciesFluid(fluidRegions.size());

// Reverse map: speciesToPhreeqc[speciesIdx] = PhreeqcRM component idx, or -1
PtrList<labelList> speciesToPhreeqcFluid(fluidRegions.size());

// Number of PhreeqcRM components per region
labelList nPhreeqcCompsFluid(fluidRegions.size(), 0);

// Output fields per fluid region
PtrList<volScalarField> SIcalciteFluid(fluidRegions.size());
PtrList<volScalarField> OmegaFluid(fluidRegions.size());
PtrList<volScalarField> pHFluid(fluidRegions.size());

// Kinetic precipitation fields per fluid region
PtrList<volScalarField> precipitationRateFluid(fluidRegions.size());
PtrList<volScalarField> calciteMolesFluid(fluidRegions.size());
PtrList<volScalarField> scaleThicknessFluid(fluidRegions.size());
// Kern-Seaton deposit mass-balance accounting (see scaleAccumulation.H).
// scaleDeposited is cumulative GROSS deposition, scaleRemoved cumulative
// removal, both as thickness [m].  The runtime invariant is
//     scaleThickness == scaleDeposited - scaleRemoved
// which is what makes the removal term auditable; without scaleRemoved the
// detached material is untracked and the balance cannot be closed.
PtrList<volScalarField> scaleDepositedFluid(fluidRegions.size());
PtrList<volScalarField> scaleRemovedFluid(fluidRegions.size());

// Conditional chemistry diagnostic field
PtrList<volScalarField> chemistryActiveFluid(fluidRegions.size());

// --- Induction gate state (B-03; spec the induction-gate specification)
// inductionProgress is the dimensionless nucleation clock Psi_f = integral of
// dt/t_ind on each wall cell; the face opens at Psi_f = 1 and never closes.
// READ_IF_PRESENT so a restart continues the clock, and so that a partially
// seeded surface can be prescribed by writing the field.
// inductionTime is the last evaluation of t_ind [s], a diagnostic only.
PtrList<volScalarField> inductionProgressFluid(fluidRegions.size());
PtrList<volScalarField> inductionTimeFluid(fluidRegions.size());

// Local PhreeqcRM indices that were given a KINETICS definition -- the wall
// row when kineticsWallOnly is true.  The gate acts on exactly these cells.
List<labelList> kineticLocalCellsFluid(fluidRegions.size());

// Per-cell correction for the area-to-volume ratio in the deposition rate law
// (A-30).  The rate law converts a SURFACE rate to a volumetric source with
// PARM(4) = a_v, a SINGLE GLOBAL CONSTANT.  That is exact only where every
// reacting cell has the same A_face/V_cell.  On an unstructured mesh with
// extruded layers on a curved wall it is not, and both the deposit thickness
// (scaleAccumulation.H: phi_d = precipRate*V_cell*Vm/A_face) and the aqueous
// depletion come out wrong by exactly a_v_ref/a_v_local.
//
// avScaleFluid[i][localI] = a_v_local / a_v_ref, applied to the kept fraction
// of the returned reaction so that BOTH the deposit and the depletion are
// corrected together.  Empty when the correction is off.
//
// a_v_local is sum(A_face)/V_cell over the chemistry patches, so a cell with
// two reacting faces (an edge or a corner) gets the sum, which is the sink
// that integrates to the true face flux.
List<scalarField> avScaleFluid(fluidRegions.size());
List<bool> avPerCellOnFluid(fluidRegions.size(), false);

// Kinetic calcite discarded while a face was gated [mol/L per cell, local
// indexing].  calciteMoles reports M_phreeqc minus this, so the field carries
// only the reaction extent the gate allowed to count.
List<scalarField> inductionDiscardedFluid(fluidRegions.size());

// --- Stochastic onset and coverage closure state (SOC)
// Spec: the stochastic-onset specification
//
// onsetThreshold is xi_f, the value of the nucleation clock at which THIS face
// nucleates.  It is drawn once at start-up from a hash of onsetSeed and a
// decomposition-independent cell index, is Weibull of unit mean, and is
// READ_IF_PRESENT so a prescribed field of thresholds can be supplied.
// nucleationTime is t_n,f, the fouling-clock time at which the face nucleated,
// and -1 while it is still bare; it is the only new persistent state, and the
// coverage is algebraic in it.
// coverage is theta_f, the covered fraction of the face, a diagnostic: the
// factor the rate is actually multiplied by is the STEP AVERAGE of theta_f.
PtrList<volScalarField> onsetThresholdFluid(fluidRegions.size());
PtrList<volScalarField> nucleationTimeFluid(fluidRegions.size());
PtrList<volScalarField> coverageFluid(fluidRegions.size());

// Site-quality factor s_f of the surface, unit mean, log-normal with spread
// siteQualitySigma.  It multiplies 1/t_ind on the face, so a good site
// nucleates sooner.  Local PhreeqcRM indexing, regenerable from the seed, and
// therefore not written.
List<scalarField> siteQualityFluid(fluidRegions.size());

// Edge-neighbours of each kinetic wall cell on the coupled patches, in the
// indexing of kineticLocalCellsFluid.  Built once from the patch's own
// face-to-face addressing, which is what makes neighbour seeding cheap.
List<labelListList> onsetNeighboursFluid(fluidRegions.size());

// Sticking fraction eta_f of the face: min(1, p_a exp(sigma z - sigma^2/2)),
// with mean attachment probability attachmentProbability and spread
// attachmentSigma.  It is PERSISTENT, so the band it produces lasts the whole
// run; a per-step draw would average away.  It splits the reaction extent the gate allowed
// between the wall and the flow: the wall keeps eta_f of it and the rest
// becomes suspended solid.  The ions have left solution either way.
PtrList<volScalarField> attachmentEfficiencyFluid(fluidRegions.size());

// Suspended calcite, in moles per cubic metre of fluid, and the wall-cell
// source that feeds it.  Both exist only when the closure is on.  The four
// scalars are the running balance in moles: the reaction extent the gate
// allowed, what the wall handed to the flow, what has left the domain, and
// what a clip of a negative transport undershoot removed.  They run from the
// start of a solver invocation, so a case that restarts after deposition has
// begun reads its balance within one invocation.
PtrList<volScalarField> suspendedSolidFluid(fluidRegions.size());
PtrList<volScalarField> suspendedSourceFluid(fluidRegions.size());
List<scalar> suspendedReactedFluid(fluidRegions.size(), 0.0);
List<scalar> suspendedProducedFluid(fluidRegions.size(), 0.0);
List<scalar> suspendedOutFluid(fluidRegions.size(), 0.0);
List<scalar> suspendedClippedFluid(fluidRegions.size(), 0.0);
PtrList<OFstream> suspendedLogFluid(fluidRegions.size());

// Two-ring wall-patch neighbourhood of each kinetic wall cell and the
// distances between the face centres, for the lateral-growth kernel.  The
// entry for a cell includes the cell itself at distance zero, so the kernel
// is normalised over the whole neighbourhood in one pass.
List<labelListList> lateralNeighboursFluid(fluidRegions.size());
List<List<scalarList>> lateralDistancesFluid(fluidRegions.size());

// Position of each mesh cell in kineticLocalCellsFluid, or -1.  The lateral
// kernel needs to go from a wall cell back to its place in the neighbour
// lists, which a search would make quadratic.
List<labelList> onsetKIndexFluid(fluidRegions.size());

// --- Wall-shear residence-time factor state (M4)
// Spec: the shear-factor specification
//
// shearFactor is f = clip((tau_ref/tau_w)^m, f_min, f_max) on every kinetic
// wall cell and one everywhere else.  It is written only when the option is
// on, so switching it off leaves a case's output byte for byte what it was
// before this feature existed.  It is persistent state only under
// shearFactorSource frozen, where it is captured on the first chemistry step
// and held; under wallShearStress it is re-formed every chemistry step and the
// field is a diagnostic.
PtrList<volScalarField> shearFactorFieldFluid(fluidRegions.size());

// The wall shear stress itself, area-weighted onto each kinetic wall cell and
// zero everywhere else, formed in fluid/wallShearField.H.  Two closures read
// it -- the growth-rate factor of SHEAR-FACTOR-SPEC.md and the onset term of
// ONSET-SHEAR-SPEC.md -- so it is built once per chemistry step however many
// of them are on.  It is a working field and is never written.
PtrList<volScalarField> wallShearTauFluid(fluidRegions.size());

// Position of each mesh cell in kineticLocalCellsFluid, or -1, built whenever
// a closure that reads the wall shear is on: the growth-rate factor, the
// onset term, or both.  It carries the wall-face loop back to the local
// PhreeqcRM index without a search.  onsetKIndexFluid holds the same map and
// is built only for the stochastic onset closure, so the two are kept
// separate and either may be absent.
List<labelList> shearKIndexFluid(fluidRegions.size());

// Previous calcite moles (per cell, mol) for rate calculation
List<scalarField> calciteMolesPrevFluid(fluidRegions.size());

// Conservation tracking
PtrList<OFstream> conservationLogFluid(fluidRegions.size());

forAll(fluidRegions, i)
{
    const fvMesh& regionMesh = fluidRegions[i];
    const label nxyz = regionMesh.cells().size();

    Info<< "\n=============================================" << endl;
    Info<< "Initializing PhreeqcRM for region "
        << regionMesh.name() << " (" << nxyz << " cells)" << endl;
    Info<< "=============================================\n" << endl;

    // Read PHREEQC settings from speciesProperties
    IOdictionary speciesProperties
    (
        IOobject
        (
            "speciesProperties",
            runTime.constant(),
            regionMesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    );

    const word phreeqcDatabase =
        speciesProperties.getOrDefault<word>("phreeqcDatabase", "phreeqc.dat");
    const word phreeqcInputFile =
        speciesProperties.getOrDefault<word>("phreeqcInputFile", "scaleFoam_chemistry.pqi");
    const label phreeqcThreads =
        speciesProperties.getOrDefault<label>("phreeqcThreads", 1);

    // Resolve file paths relative to constant/ directory
    const fileName dbPath = runTime.constant()/phreeqcDatabase;
    const fileName inputPath = runTime.constant()/phreeqcInputFile;

    // B-06: does this region's species list transport H and O directly?
    // Checked from the species dictionary alone (phreeqcName entries), before
    // SetComponentH2O is called and before PhreeqcRM's own component list
    // (GetComponents) exists to check against.
    bool transportedExcessHO = false;
    {
        bool hMapped = false, oMapped = false;
        for (const word& sn : speciesNamesFluid[i])
        {
            const word pn =
                speciesProperties.subDict(sn).getOrDefault<word>("phreeqcName", "");
            if (pn == "H") hMapped = true;
            else if (pn == "O") oMapped = true;
        }
        transportedExcessHO = hMapped && oMapped;
    }
    transportedExcessHOFluid[i] = transportedExcessHO;

    // Read kineticsWallOnly early.  Once B-06's transported excess H/O is in
    // use, this narrows to its original KINETICS-zone-selection role only
    // (architecture review F-11): SetComponentH2O and the ADR-018 reset are
    // controlled by transportedExcessHO instead, not by this flag.
    const bool kineticsWallOnly =
        speciesProperties.getOrDefault<bool>("kineticsWallOnly", false);
    hDriftFixActiveFluid[i] = kineticsWallOnly && !transportedExcessHO;

    // Re-pin the H2O component to its initial-equilibration value each
    // chemistry call.  True reproduces every result taken before V-18.
    waterInventoryResetFluid[i] =
        speciesProperties.getOrDefault<bool>("waterInventoryReset", true);

    // Chemistry temperature model: "wall" (T under scale) or "surface" (T at deposit face)
    chemTempModelFluid[i] =
        speciesProperties.getOrDefault<word>("chemistryTemperature", "wall");
    Info<< "  Chemistry temperature: "
        << (chemTempModelFluid[i] == "surface"
            ? "deposit surface (T_top model)"
            : "wall (T_bottom model, default)")
        << endl;

    // Front-migration Track B: say plainly that the engine set up below will
    // not be stepped, so a log cannot be read as a chemistry run.
    // Spec: the front-migration specification
    if (depositionThermalFluid[i])
    {
        Info<< "  depositionModel thermal: PhreeqcRM is initialised for the"
            << " initial composition but RunCells is NEVER called, and the"
            << " chemistry temperature above therefore has no effect."
            << endl;
    }

    // --- CHEMISTRY ZONE: identify near-wall cells for reduced PhreeqcRM ---
    // Preferred: chemistryDepth L (SI m) - physical length, mesh-independent.
    //   All cells within wall-distance L of any chemistry patch are reactive.
    //   Wall-distance = min distance from cell centre to any face centre of a
    //   chemistry patch.  Exact for wall-adjacent cells on rectilinear meshes;
    //   accurate to face-spacing for cells a few layers away.  Axial-leak
    //   protection is automatic - cells axially beyond the patch extent have
    //   larger distance to all patch face centres than wall-normal cells.
    //
    // Legacy (deprecated): chemistryLayers N (integer cell count).  Kept for
    //   backward compatibility; emits a deprecation warning.
    //
    // Default (neither set): all cells are reactive (identity map).
    const label chemistryLayers =
        speciesProperties.getOrDefault<label>("chemistryLayers", 0);
    const scalar chemistryDepth =
        speciesProperties.getOrDefault<scalar>("chemistryDepth", -1.0);

    if (chemistryDepth > 0 && chemistryLayers > 0)
    {
        WarningInFunction
            << "Both 'chemistryDepth' (" << chemistryDepth << " m) and "
            << "'chemistryLayers' (" << chemistryLayers << ") are set.  "
            << "Using chemistryDepth (preferred)."
            << endl;
    }
    else if (chemistryLayers > 0 && chemistryDepth <= 0)
    {
        WarningInFunction
            << "'chemistryLayers' is deprecated.  Prefer "
            << "'chemistryDepth L;' (SI m) - mesh-independent reactive-zone "
            << "selection.  Continuing with legacy layer-count selection."
            << endl;
    }

    // Optional: restrict kinetics to specific patches (partially heated geometries)
    // kineticsPatchList (couponPatch); - only these coupled patches seed the BFS
    // If absent, all mapped (coupled) patches are used (backward compatible)
    wordList kineticsPatchList;
    if (speciesProperties.found("kineticsPatchList"))
    {
        kineticsPatchList =
            speciesProperties.get<wordList>("kineticsPatchList");
        Info<< "  kineticsPatchList: " << kineticsPatchList << endl;
    }

    // Optional: restrict kinetics to a bounding box (partially heated geometries)
    // kineticsRegion ((x0 y0 z0) (x1 y1 z1)); - only wall cells inside box get kinetics
    // Useful when splitMeshRegions merges all coupled faces into one patch.
    // If absent, no spatial filtering (backward compatible)
    //
    // --- A-29 guard 3 (SOW review F-18, F-57) ---
    // The membership test below (isInKineticsRegion) is built but never
    // called: the KINETICS assignment further down filters on wallCellSet
    // (from kineticsPatchList) alone, so a case setting this key gets no
    // spatial restriction and, before this guard, no warning either -- it
    // would have read the Info line printed here and reasonably believed
    // the restriction was active.  Refuse rather than silently ignore it.
    // Use kineticsPatchList to restrict kinetics to named coupled patches,
    // which is implemented and applied.
    // hasKineticsRegion stays false on every reachable path: the guard
    // above exits before it could ever be set true.  Left declared (rather
    // than removed) because isInKineticsRegion below reads it unconditionally
    // as its "no filter" case, which is the only case that now exists.
    boundBox kineticsBox;
    bool hasKineticsRegion = false;
    if (speciesProperties.found("kineticsRegion"))
    {
        FatalErrorInFunction
            << "'kineticsRegion' is set in speciesProperties but is "
            << "not implemented: the bounding-box membership test is "
            << "built and never applied to the KINETICS cell assignment, "
            << "so every case that sets it would silently get kinetics "
            << "on every wall-adjacent cell instead of the requested "
            << "subset." << nl
            << "    Remove the key, or use 'kineticsPatchList' to "
            << "restrict kinetics to named coupled patches, which is "
            << "implemented and applied." << exit(FatalError);
    }

    // Helper lambda: check if a patch should seed chemistry BFS
    auto isChemistryPatch = [&](const fvPatch& patch) -> bool
    {
        if (!isA<mappedPatchBase>(patch.patch())) return false;
        if (kineticsPatchList.empty()) return true;  // all coupled patches
        for (const word& name : kineticsPatchList)
        {
            if (patch.name().match(name)) return true;
        }
        return false;
    };

    // Helper lambda: check if a cell centre is inside kineticsRegion
    const vectorField& cellCentres = regionMesh.C();
    auto isInKineticsRegion = [&](label cellI) -> bool
    {
        if (!hasKineticsRegion) return true;  // no filter
        return kineticsBox.contains(cellCentres[cellI]);
    };

    if (chemistryDepth > 0)
    {
        // Select cells by wall-distance threshold.
        // Accumulate face centres of all chemistry patches, then for each cell
        // find the minimum distance to any of those centres.  With early-exit
        // once the distance drops below the threshold, this is cheap: O(N_c)
        // average-case on meshes where most cells are far from the patch.
        const fvBoundaryMesh& bMesh = regionMesh.boundary();

        DynamicList<point> wallFaceCentres;
        forAll(bMesh, patchI)
        {
            const fvPatch& patch = bMesh[patchI];
            if (isChemistryPatch(patch))
            {
                const vectorField& Cf = patch.Cf();
                forAll(Cf, faceI)
                {
                    wallFaceCentres.append(Cf[faceI]);
                }
            }
        }

        if (wallFaceCentres.empty())
        {
            FatalErrorInFunction
                << "chemistryDepth = " << chemistryDepth
                << " m requested, but no chemistry patches found.  "
                << "Check that at least one mappedPatchBase patch exists"
                << (kineticsPatchList.empty()
                    ? "" : " matching kineticsPatchList")
                << "." << exit(FatalError);
        }

        const scalar depthSq = chemistryDepth * chemistryDepth;
        labelHashSet chemCellSet;
        forAll(cellCentres, cellI)
        {
            const point& Pc = cellCentres[cellI];
            scalar minD2 = GREAT;
            forAll(wallFaceCentres, fI)
            {
                const scalar d2 = magSqr(Pc - wallFaceCentres[fI]);
                if (d2 < minD2)
                {
                    minD2 = d2;
                    if (minD2 <= depthSq) break;   // early-exit
                }
            }
            if (minD2 <= depthSq)
            {
                chemCellSet.insert(cellI);
            }
        }

        labelList chemCells = chemCellSet.sortedToc();
        nChemCellsFluid[i] = chemCells.size();
        chemCellMapFluid.set(i, new labelList(chemCells));

        Info<< "  Chemistry zone: " << nChemCellsFluid[i] << "/" << nxyz
            << " cells (chemistryDepth=" << chemistryDepth*1e6 << " um, "
            << 100.0*scalar(nChemCellsFluid[i])/scalar(nxyz)
            << " %, wall-distance selection)" << endl;
    }
    else if (chemistryLayers > 0)
    {
        const fvBoundaryMesh& bMesh = regionMesh.boundary();
        const surfaceVectorField& meshSf = regionMesh.Sf();
        const surfaceScalarField& meshMagSf = regionMesh.magSf();

        labelHashSet chemCellSet;
        Map<vector> cellWallNormal;

        // Layer 0: cells adjacent to selected coupled patches.
        // Each cell records the unit normal of its originating patch face.
        forAll(bMesh, patchI)
        {
            const fvPatch& patch = bMesh[patchI];
            if (isChemistryPatch(patch))
            {
                const labelUList& wallCells = patch.faceCells();
                tmp<vectorField> tnf = patch.nf();
                const vectorField& patchNf = tnf();
                forAll(wallCells, faceI)
                {
                    const label cellI = wallCells[faceI];
                    chemCellSet.insert(cellI);
                    if (!cellWallNormal.found(cellI))
                    {
                        cellWallNormal.insert(cellI, patchNf[faceI]);
                    }
                }
            }
        }

        // Expand N-1 layers. Cross only faces within 60 deg of the
        // originating wall normal so axial faces at a partial-coverage
        // patch boundary are not walked. Children inherit the parent's
        // wall normal so the criterion holds across all layers.
        const scalar wallNormalCosTol = 0.5;
        for (label layer = 1; layer < chemistryLayers; layer++)
        {
            labelHashSet nextLayer;
            Map<vector> nextNormal;
            for (const label cellI : chemCellSet)
            {
                const vector& nWall = cellWallNormal[cellI];
                const cell& cFaces = regionMesh.cells()[cellI];
                forAll(cFaces, fi)
                {
                    const label faceI = cFaces[fi];
                    if (faceI >= regionMesh.nInternalFaces()) continue;

                    const label own = regionMesh.faceOwner()[faceI];
                    const label nei = regionMesh.faceNeighbour()[faceI];
                    const label other = (own == cellI) ? nei : own;
                    if (other < 0 || chemCellSet.found(other)) continue;

                    const scalar magS = max(meshMagSf[faceI], SMALL);
                    const vector nFace = meshSf[faceI] / magS;
                    if (mag(nFace & nWall) > wallNormalCosTol)
                    {
                        nextLayer.insert(other);
                        if (!nextNormal.found(other))
                        {
                            nextNormal.insert(other, nWall);
                        }
                    }
                }
            }
            chemCellSet += nextLayer;
            forAllConstIters(nextNormal, iter)
            {
                if (!cellWallNormal.found(iter.key()))
                {
                    cellWallNormal.insert(iter.key(), iter.val());
                }
            }
        }

        // Sort for deterministic ordering
        labelList chemCells = chemCellSet.sortedToc();
        nChemCellsFluid[i] = chemCells.size();
        chemCellMapFluid.set(i, new labelList(chemCells));

        Info<< "  Chemistry zone: " << nChemCellsFluid[i] << "/" << nxyz
            << " cells (" << chemistryLayers << " layers, "
            << 100.0 * scalar(nChemCellsFluid[i]) / scalar(nxyz)
            << " %, wall-normal BFS)" << endl;
    }
    else
    {
        // All cells: identity map
        nChemCellsFluid[i] = nxyz;
        labelList identityMap(nxyz);
        forAll(identityMap, cellI)
        {
            identityMap[cellI] = cellI;
        }
        chemCellMapFluid.set(i, new labelList(identityMap));
    }

    const label nChemCells = nChemCellsFluid[i];
    const labelList& chemCellMap = chemCellMapFluid[i];

    // Create PhreeqcRM instance (sized for chemistry zone, not full mesh)
    phreeqcFluid.set(i, new PhreeqcRM(nChemCells, phreeqcThreads));
    PhreeqcRM& phreeqc = phreeqcFluid[i];

    // Configure error handling
    phreeqc.SetErrorHandlerMode(1);

    // --- Deterministic thread partition (V-18) ---------------------------
    // PhreeqcRM rebalances the cell-to-worker partition between calls using
    // the MEASURED run time of each cell, so with more than one worker the
    // partition is a function of the machine's load and differs run to run.
    // A worker reuses the state of the cell it ran last as the starting
    // estimate for the next, so a cell that changes worker converges from a
    // different estimate and lands on a slightly different answer.  V-18
    // measured that as up to 7.4e-4 of the field range between two runs of
    // the same case with the same binary at four threads, against bit-for-bit
    // reproducibility at one.  A rebalance fraction of zero eliminates the
    // transfers and freezes the partition, which restores reproducibility at
    // any thread count.  Set the key to 0.5 to recover PhreeqcRM's default.
    const scalar rebalanceFraction =
        speciesProperties.getOrDefault<scalar>
        (
            "phreeqcRebalanceFraction",
            0.0
        );
    phreeqc.SetRebalanceFraction(rebalanceFraction);
    Info<< "  Rebalance fraction: " << rebalanceFraction
        << (rebalanceFraction > 0
            ? " (partition varies with machine load)"
            : " (partition frozen: reproducible run to run)") << endl;

    // Include H2O/H/O/Charge in component list for long-duration wall-only
    // kinetics cases where O-drift from CaCO3 precipitation must be
    // corrected (3 O atoms removed per formula unit), or whenever B-06's
    // transported excess H/O is in use (which needs H and O to exist as
    // PhreeqcRM components regardless of kineticsWallOnly, spec A3).
    phreeqc.SetComponentH2O(kineticsWallOnly || transportedExcessHO);

    // Concentration units: mol/L
    phreeqc.SetUnitsSolution(2);
    phreeqc.SetUnitsPPassemblage(1);    // mol/L water
    phreeqc.SetUnitsExchange(1);
    phreeqc.SetUnitsSurface(1);
    phreeqc.SetUnitsGasPhase(1);
    phreeqc.SetUnitsSSassemblage(1);
    phreeqc.SetUnitsKinetics(1);

    Info<< "  Units set: solution=mol/L, phases=mol/L water" << endl;

    // Representative volume, porosity, saturation
    // Open channel flow: phi=1, S=1, RV=1 L
    std::vector<double> rv(nChemCells, 1.0);
    std::vector<double> por(nChemCells, 1.0);
    std::vector<double> sat(nChemCells, 1.0);

    phreeqc.SetRepresentativeVolume(rv);
    phreeqc.SetPorosity(por);
    phreeqc.SetSaturation(sat);

    Info<< "  Open channel: porosity=1.0, saturation=1.0, RV=1.0 L" << endl;

    // Enable selected output
    phreeqc.SetSelectedOutputOn(true);

    // Load thermodynamic database
    IRM_RESULT status = phreeqc.LoadDatabase(dbPath);
    if (status < 0)
    {
        FatalErrorInFunction
            << "PhreeqcRM: Failed to load database: " << dbPath
            << exit(FatalError);
    }
    Info<< "  Database loaded: " << dbPath << endl;
    if (phreeqcMineralFluid[i] != "Calcite")
    {
        Info<< "  phreeqcMineral: " << phreeqcMineralFluid[i]
            << " (selected-output headings si_" << phreeqcMineralFluid[i]
            << ", k_/KIN_" << phreeqcMineralFluid[i] << "; the fields "
            << "SI_calcite and calciteMoles carry this mineral)" << endl;
    }

    // Load equilibrium constants for H-drift correction (ADR-018).
    // The table is carbonate specific and covers only the four databases it
    // lists, so it is consulted only when the H-drift correction is actually
    // active, that is when the excess hydrogen and oxygen are NOT transported.
    // A case that transports them, which is every case run at chemistry
    // interval 1, never reaches computeIdealHexcess and must not be refused a
    // database on account of a correction it does not use (F-18).
    if (hDriftFixActiveFluid[i])
    {
    eqCoeffsFluid[i] = lookupEquilibriumCoeffs(phreeqcDatabase);
    const EquilibriumCoeffs& eqCoeffs = eqCoeffsFluid[i];

    {
        scalar T25 = 298.15;
        Info<< "  Equilibrium constants for " << phreeqcDatabase << ":" << nl
            << "    Kw(25C)  = 10^" << phreeqcLogK(T25, eqCoeffs.kw[0], eqCoeffs.kw[1], eqCoeffs.kw[2], eqCoeffs.kw[3], eqCoeffs.kw[4], eqCoeffs.kw[5]) << nl
            << "    K2(25C)  = 10^" << phreeqcLogK(T25, eqCoeffs.k2[0], eqCoeffs.k2[1], eqCoeffs.k2[2], eqCoeffs.k2[3], eqCoeffs.k2[4], eqCoeffs.k2[5]) << " (association)" << nl
            << "    K1(25C)  = 10^" << phreeqcLogK(T25, eqCoeffs.k1[0], eqCoeffs.k1[1], eqCoeffs.k1[2], eqCoeffs.k1[3], eqCoeffs.k1[4], eqCoeffs.k1[5]) << " (association)" << endl;
    }
    }

    // Run PHREEQC input file (defines solutions, equilibrium phases, selected output)
    bool workers = true;
    bool initial_phreeqc = true;
    bool utility = true;

    status = phreeqc.RunFile(workers, initial_phreeqc, utility, inputPath);
    if (status < 0)
    {
        FatalErrorInFunction
            << "PhreeqcRM: Failed to run input file: " << inputPath
            << exit(FatalError);
    }
    Info<< "  Input file executed: " << inputPath << endl;

    // Discover components
    int ncomps = phreeqc.FindComponents();
    if (ncomps < 0)
    {
        FatalErrorInFunction
            << "PhreeqcRM: FindComponents failed"
            << exit(FatalError);
    }
    nPhreeqcCompsFluid[i] = ncomps;

    const std::vector<std::string>& components = phreeqc.GetComponents();
    Info<< "  Components (" << ncomps << "): ";
    for (int k = 0; k < ncomps; k++)
    {
        Info<< components[k].c_str();
        if (k < ncomps - 1) Info<< ", ";
    }
    Info<< endl;

    // Build component map
    const wordList& speciesNames = speciesNamesFluid[i];

    phreeqcToSpeciesFluid.set(i, new labelList(ncomps, -1));
    speciesToPhreeqcFluid.set(i, new labelList(speciesNames.size(), -1));

    labelList& phreeqcToSpecies = phreeqcToSpeciesFluid[i];
    labelList& speciesToPhreeqc = speciesToPhreeqcFluid[i];

    forAll(speciesNames, j)
    {
        const word& speciesName = speciesNames[j];
        const dictionary& speciesDict = speciesProperties.subDict(speciesName);

        const word phreeqcName =
            speciesDict.getOrDefault<word>("phreeqcName", "");

        if (phreeqcName.empty())
        {
            WarningInFunction
                << "Species " << speciesName
                << " has no phreeqcName entry - not mapped to PhreeqcRM"
                << endl;
            continue;
        }

        bool found = false;
        for (int k = 0; k < ncomps; k++)
        {
            if (word(components[k]) == phreeqcName)
            {
                phreeqcToSpecies[k] = j;
                speciesToPhreeqc[j] = k;
                found = true;
                Info<< "  Mapped: " << speciesName
                    << " <-> PhreeqcRM[" << k << "] = "
                    << phreeqcName << endl;
                break;
            }
        }

        if (!found)
        {
            // F-18: this used to be a warning, and a warning is not enough.
            // A species that names a component the library does not have is
            // transported by the flow, is never handed to PHREEQC and is
            // never written back, so it holds its initial value for the whole
            // run while every diagnostic still reports it.  The case that
            // found this declared phreeqcName S(6) against a component list
            // that carries the element as S.
            FatalErrorInFunction
                << "PhreeqcRM component '" << phreeqcName
                << "' not found for species " << speciesName
                << " in region " << fluidRegions[i].name() << "." << nl
                << "A named component that the library does not carry would "
                << "leave the species transported but never reacted, holding "
                << "its initial value for the whole run." << nl
                << "Available components: ";
            for (int k = 0; k < ncomps; k++)
            {
                FatalError<< components[k].c_str() << " ";
            }
            FatalError<< nl
                << "Use one of those, or remove the phreeqcName entry to "
                << "transport the species without chemistry."
                << exit(FatalError);
        }
    }

    // Find non-transported and charge-balance component indices
    for (int k = 0; k < ncomps; k++)
    {
        const word compName(components[k]);
        if (compName == "H") hCompIdx[i] = k;
        else if (compName == "H2O") h2oCompIdx[i] = k;
        else if (compName == "O") oCompIdx[i] = k;
        else if (compName == "Charge") chargeCompIdx[i] = k;
        else if (compName == "Ca") caCompIdx[i] = k;
        else if (compName == "C") cCompIdx[i] = k;
        else if (compName == "Na") naCompIdx[i] = k;
        else if (compName == "Cl") clCompIdx[i] = k;
    }
    Info<< "  Non-transported indices: H=" << hCompIdx[i]
        << " H2O=" << h2oCompIdx[i]
        << " O=" << oCompIdx[i]
        << " Charge=" << chargeCompIdx[i] << endl;

    // Set initial conditions for PhreeqcRM cells
    // ic1 layout: 7 blocks of nChemCells values
    // [0*n..1*n) = SOLUTION, [1*n..2*n) = EQUILIBRIUM_PHASES, ...
    // [6*n..7*n) = KINETICS
    std::vector<int> ic1(7 * nChemCells, -1);

    // Read initial condition mapping from speciesProperties (optional)
    const label initialSolution =
        speciesProperties.getOrDefault<label>("phreeqcInitialSolution", 1);
    const label initialEquilibrium =
        speciesProperties.getOrDefault<label>("phreeqcInitialEquilibrium", -1);
    const label initialKinetics =
        speciesProperties.getOrDefault<label>("phreeqcInitialKinetics", -1);

    // Assign SOLUTION and EQUILIBRIUM_PHASES to all chemistry cells
    for (label localI = 0; localI < nChemCells; localI++)
    {
        ic1[0 * nChemCells + localI] = initialSolution;
        ic1[1 * nChemCells + localI] = initialEquilibrium;
    }

    // Assign KINETICS: wall-adjacent cells within the chemistry zone
    // Build a set of wall-adjacent global cell IDs for fast lookup
    label nKineticCells = 0;
    if (initialKinetics >= 0)
    {
        if (kineticsWallOnly)
        {
            const fvBoundaryMesh& bMesh = regionMesh.boundary();
            labelHashSet wallCellSet;

            // Use kineticsPatchList filter (same as chemistry zone BFS)
            forAll(bMesh, patchI)
            {
                const fvPatch& patch = bMesh[patchI];
                if (isChemistryPatch(patch))
                {
                    const labelUList& wCells = patch.faceCells();
                    forAll(wCells, faceI)
                    {
                        wallCellSet.insert(wCells[faceI]);
                    }
                }
            }

            // Assign kinetics to chemistry-zone cells that are wall-adjacent
            DynamicList<label> kinLocal;
            for (label localI = 0; localI < nChemCells; localI++)
            {
                if (wallCellSet.found(chemCellMap[localI]))
                {
                    ic1[6 * nChemCells + localI] = initialKinetics;
                    kinLocal.append(localI);
                    nKineticCells++;
                }
            }
            // Kept for the induction gate, which acts on exactly this set.
            kineticLocalCellsFluid[i] = labelList(kinLocal);
            Info<< "  Kinetics assigned to " << nKineticCells
                << " wall-adjacent cells (kineticsWallOnly=true";
            if (!kineticsPatchList.empty())
            {
                Info<< ", restricted to " << kineticsPatchList;
            }
            Info<< ")" << endl;
        }
        else
        {
            // Default: kinetics in all chemistry-zone cells
            labelList kinLocal(nChemCells);
            for (label localI = 0; localI < nChemCells; localI++)
            {
                ic1[6 * nChemCells + localI] = initialKinetics;
                kinLocal[localI] = localI;
            }
            kineticLocalCellsFluid[i] = kinLocal;
            nKineticCells = nChemCells;
        }
    }

    // --- A-30: per-cell area-to-volume ratio -----------------------------
    // Build a_v_local = sum(A_face)/V_cell for every cell that carries
    // KINETICS, and divide by the reference value the .pqi's PARM(4) uses.
    // The scale is applied to the kept fraction of the returned reaction in
    // phreeqcStep.H, which corrects the deposit and the depletion together.
    if (speciesProperties.getOrDefault<bool>("perCellAreaVolume", false))
    {
        if (initialKinetics < 0)
        {
            FatalErrorInFunction
                << "'perCellAreaVolume' is on but no KINETICS is defined; "
                << "there is no surface rate to correct." << exit(FatalError);
        }

        const scalar avRef =
            speciesProperties.get<scalar>("areaVolumeRef");
        if (avRef <= 0)
        {
            FatalErrorInFunction
                << "'areaVolumeRef' must be positive; got " << avRef
                << exit(FatalError);
        }

        // sum of reacting face area per cell, global cell indexing
        scalarField sumAf(regionMesh.nCells(), 0.0);
        const fvBoundaryMesh& bMesh2 = regionMesh.boundary();
        forAll(bMesh2, patchI)
        {
            const fvPatch& patch = bMesh2[patchI];
            if (!isChemistryPatch(patch)) continue;
            const labelUList& wCells = patch.faceCells();
            const scalarField& magSf = patch.magSf();
            forAll(wCells, faceI)
            {
                sumAf[wCells[faceI]] += magSf[faceI];
            }
        }

        scalarField avScale(nChemCells, 1.0);
        const labelList& kinCells = kineticLocalCellsFluid[i];
        scalar avMin = GREAT, avMax = -GREAT;
        for (const label localI : kinCells)
        {
            const label cellI = chemCellMap[localI];
            const scalar av = sumAf[cellI] / regionMesh.V()[cellI];
            avScale[localI] = av / avRef;
            avMin = min(avMin, av);
            avMax = max(avMax, av);
        }

        avScaleFluid[i] = avScale;
        avPerCellOnFluid[i] = true;

        Info<< "  Per-cell area-to-volume ratio ON (A-30): a_v over "
            << kinCells.size() << " reacting cells spans "
            << avMin << " to " << avMax << " 1/m; reference (PARM(4)) "
            << avRef << nl;

        // The reference should be the LARGEST a_v so every scale is at most
        // one.  A scale above one asks PhreeqcRM for more reaction than the
        // step returned, which can carry a cell past equilibrium.
        if (avMax > avRef*(1.0 + 1e-6))
        {
            WarningInFunction
                << "areaVolumeRef (" << avRef << ") is below the largest "
                << "a_v on the mesh (" << avMax << "), so "
                << "the correction extrapolates upward in the cells above "
                << "it.  Set PARM(4) in the .pqi and areaVolumeRef here to "
                << avMax << " so that every scale is at most one." << endl;
        }
    }

    status = phreeqc.InitialPhreeqc2Module(ic1);
    if (status < 0)
    {
        FatalErrorInFunction
            << "PhreeqcRM: InitialPhreeqc2Module failed"
            << exit(FatalError);
    }
    Info<< "  Initial conditions set: SOLUTION " << initialSolution;
    if (initialEquilibrium >= 0)
    {
        Info<< ", EQUILIBRIUM_PHASES " << initialEquilibrium;
    }
    if (initialKinetics >= 0)
    {
        Info<< ", KINETICS " << initialKinetics;
        if (kineticsWallOnly)
        {
            Info<< " (wall-only, " << nKineticCells << " cells)";
        }
    }
    Info<< endl;

    // Run initial equilibration
    status = phreeqc.RunCells();
    if (status < 0)
    {
        FatalErrorInFunction
            << "PhreeqcRM: Initial RunCells failed"
            << exit(FatalError);
    }

    // Get initial concentrations (sized for chemistry zone)
    phreeqcConcFluid[i].resize(ncomps * nChemCells);
    status = phreeqc.GetConcentrations(phreeqcConcFluid[i]);

    // Store reference concentrations for non-transported components (H, H2O, O, Charge)
    // Only needed when kineticsWallOnly is true (long-duration O-drift prevention)
    if (hDriftFixActiveFluid[i])
    {
        nonTransportedRefConc[i].resize(4 * nChemCells);
        for (label localI = 0; localI < nChemCells; localI++)
        {
            nonTransportedRefConc[i][0*nChemCells + localI] =
                (hCompIdx[i] >= 0)
              ? phreeqcConcFluid[i][hCompIdx[i]*nChemCells + localI] : 0.0;
            nonTransportedRefConc[i][1*nChemCells + localI] =
                (h2oCompIdx[i] >= 0)
              ? phreeqcConcFluid[i][h2oCompIdx[i]*nChemCells + localI] : 0.0;
            nonTransportedRefConc[i][2*nChemCells + localI] =
                (oCompIdx[i] >= 0)
              ? phreeqcConcFluid[i][oCompIdx[i]*nChemCells + localI] : 0.0;
            nonTransportedRefConc[i][3*nChemCells + localI] =
                (chargeCompIdx[i] >= 0)
              ? phreeqcConcFluid[i][chargeCompIdx[i]*nChemCells + localI] : 0.0;
        }

        if (hCompIdx[i] >= 0)
        {
            Info<< "  Reference H concentration: "
                << nonTransportedRefConc[i][0] << " mol/L" << endl;

            // Compute H correction factor at initial T (30 degC = 303.15 K)
            scalar Ca_init = (caCompIdx[i] >= 0)
                ? phreeqcConcFluid[i][caCompIdx[i]*nChemCells + 0] : 0.0;
            scalar C_init = (cCompIdx[i] >= 0)
                ? phreeqcConcFluid[i][cCompIdx[i]*nChemCells + 0] : 0.0;
            scalar Na_init = (naCompIdx[i] >= 0)
                ? phreeqcConcFluid[i][naCompIdx[i]*nChemCells + 0] : 0.0;
            scalar Cl_init = (clCompIdx[i] >= 0)
                ? phreeqcConcFluid[i][clCompIdx[i]*nChemCells + 0] : 0.0;

            scalar T_init_K = 303.15;  // matches SOLUTION temp in .pqi
            scalar H_ideal = computeIdealHexcess(T_init_K, Ca_init,
                                                  C_init, Na_init, Cl_init,
                                                  eqCoeffsFluid[i]);
            scalar H_phreeqc = nonTransportedRefConc[i][0];

            hCorrectionFluid[i] = H_phreeqc / H_ideal;

            Info<< "  H correction factor: " << hCorrectionFluid[i]
                << " (PhreeqcRM=" << H_phreeqc
                << ", ideal=" << H_ideal << ")" << endl;
        }
    }

    // Populate OF species fields from PhreeqcRM (mol/L -> mol/m3)
    // Only chemistry-zone cells are populated from PhreeqcRM;
    // non-zone cells retain their initial values from field construction
    forAll(speciesNames, j)
    {
        if (speciesToPhreeqc[j] >= 0)
        {
            const label compIdx = speciesToPhreeqc[j];
            volScalarField& Cj = speciesFluid[i][j];

            for (label localI = 0; localI < nChemCells; localI++)
            {
                const label globalI = chemCellMap[localI];
                Cj[globalI] =
                    phreeqcConcFluid[i][compIdx * nChemCells + localI] * 1000.0;
            }
            Cj.correctBoundaryConditions();

            Info<< "  " << speciesNames[j]
                << ": initial range [" << min(Cj).value()
                << ", " << max(Cj).value() << "] mol/m3" << endl;
        }
    }

    // Create output fields
    SIcalciteFluid.set
    (
        i,
        new volScalarField
        (
            IOobject
            (
                "SI_calcite",
                runTime.timeName(),
                regionMesh,
                IOobject::NO_READ,
                IOobject::AUTO_WRITE
            ),
            regionMesh,
            dimensionedScalar("SI", dimless, 0.0)
        )
    );

    OmegaFluid.set
    (
        i,
        new volScalarField
        (
            IOobject
            (
                "Omega",
                runTime.timeName(),
                regionMesh,
                IOobject::NO_READ,
                IOobject::AUTO_WRITE
            ),
            regionMesh,
            dimensionedScalar("Omega", dimless, 0.0)
        )
    );

    pHFluid.set
    (
        i,
        new volScalarField
        (
            IOobject
            (
                "pH",
                runTime.timeName(),
                regionMesh,
                IOobject::NO_READ,
                IOobject::AUTO_WRITE
            ),
            regionMesh,
            dimensionedScalar("pH", dimless, 7.0)
        )
    );

    // Create kinetic precipitation fields
    precipitationRateFluid.set
    (
        i,
        new volScalarField
        (
            IOobject
            (
                "precipitationRate",
                runTime.timeName(),
                regionMesh,
                IOobject::NO_READ,
                IOobject::AUTO_WRITE
            ),
            regionMesh,
            dimensionedScalar("precipRate", dimMoles/dimVolume/dimTime, 0.0)
        )
    );

    calciteMolesFluid.set
    (
        i,
        new volScalarField
        (
            IOobject
            (
                "calciteMoles",
                runTime.timeName(),
                regionMesh,
                IOobject::NO_READ,
                IOobject::AUTO_WRITE
            ),
            regionMesh,
            dimensionedScalar("calciteMoles", dimMoles/dimVolume, 0.0)
        )
    );

    scaleThicknessFluid.set
    (
        i,
        new volScalarField
        (
            IOobject
            (
                "scaleThickness",
                runTime.timeName(),
                regionMesh,
                IOobject::READ_IF_PRESENT,
                IOobject::AUTO_WRITE
            ),
            regionMesh,
            dimensionedScalar("delta", dimLength, 0.0)
        )
    );

    // Written only when the gate is on, so that turning it off leaves a case's
    // output byte for byte what it was before this feature existed.  The
    // alternative, two fields of zeros in every archived run, would make an
    // honest regression against an older result impossible to state simply.
    const IOobject::writeOption inductionWrite = inductionGateFluid[i]
        ? IOobject::AUTO_WRITE
        : IOobject::NO_WRITE;

    inductionProgressFluid.set
    (
        i,
        new volScalarField
        (
            IOobject
            (
                "inductionProgress",
                runTime.timeName(),
                regionMesh,
                IOobject::READ_IF_PRESENT,
                inductionWrite
            ),
            regionMesh,
            dimensionedScalar("Psi", dimless, 0.0)
        )
    );

    inductionTimeFluid.set
    (
        i,
        new volScalarField
        (
            IOobject
            (
                "inductionTime",
                runTime.timeName(),
                regionMesh,
                IOobject::NO_READ,
                inductionWrite
            ),
            regionMesh,
            dimensionedScalar("tInd", dimTime, 0.0)
        )
    );

    // --- Wall-shear residence-time factor: field and wall-cell index -------
    // Spec: the shear-factor specification
    //
    // Written only when the option is on, for the same reason the gate's two
    // fields are.  Initialised to one, which is the value every cell outside
    // the kinetic wall row keeps for the whole run.
    shearFactorFieldFluid.set
    (
        i,
        new volScalarField
        (
            IOobject
            (
                "shearFactor",
                runTime.timeName(),
                regionMesh,
                IOobject::NO_READ,
                shearFactorFluid[i]
                    ? IOobject::AUTO_WRITE
                    : IOobject::NO_WRITE
            ),
            regionMesh,
            dimensionedScalar("f", dimless, 1.0)
        )
    );

    wallShearTauFluid.set
    (
        i,
        new volScalarField
        (
            IOobject
            (
                "wallShearTau",
                runTime.timeName(),
                regionMesh,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            regionMesh,
            dimensionedScalar("tau", dimPressure, 0.0)
        )
    );

    if (shearFactorFluid[i] || inductionShearOnFluid[i])
    {
        labelList& sIndex = shearKIndexFluid[i];
        sIndex.setSize(regionMesh.nCells(), -1);
        const labelList& kinCellsSf = kineticLocalCellsFluid[i];
        const labelList& chemMapSf = chemCellMapFluid[i];
        forAll(kinCellsSf, k)
        {
            sIndex[chemMapSf[kinCellsSf[k]]] = kinCellsSf[k];
        }

        label nWallKin = 0;
        forAll(sIndex, cellI)
        {
            if (sIndex[cellI] >= 0) nWallKin++;
        }
        reduce(nWallKin, sumOp<label>());
        Info<< "  Wall shear read on " << nWallKin
            << " kinetic wall cells" << endl;

        if (nWallKin == 0)
        {
            FatalErrorInFunction
                << "a wall-shear closure is on in region "
                << regionMesh.name()
                << " and no kinetic wall cell was found, so it would have "
                << "nothing to act on.  Check that KINETICS is assigned "
                << "(phreeqcInitialKinetics) and that kineticsWallOnly is "
                << "true." << exit(FatalError);
        }
    }

    // --- Stochastic onset and coverage closure: fields and random draws -----
    // Spec: the stochastic-onset specification
    //
    // Written only when the closure is on, so that switching it off leaves a
    // case's output byte for byte what it was before this feature existed.
    const IOobject::writeOption socWrite = stochasticOnsetFluid[i]
        ? IOobject::AUTO_WRITE
        : IOobject::NO_WRITE;

    onsetThresholdFluid.set
    (
        i,
        new volScalarField
        (
            IOobject
            (
                "onsetThreshold",
                runTime.timeName(),
                regionMesh,
                IOobject::READ_IF_PRESENT,
                socWrite
            ),
            regionMesh,
            dimensionedScalar("xi", dimless, 1.0)
        )
    );

    nucleationTimeFluid.set
    (
        i,
        new volScalarField
        (
            IOobject
            (
                "nucleationTime",
                runTime.timeName(),
                regionMesh,
                IOobject::READ_IF_PRESENT,
                socWrite
            ),
            regionMesh,
            dimensionedScalar("tNuc", dimTime, -1.0)
        )
    );

    coverageFluid.set
    (
        i,
        new volScalarField
        (
            IOobject
            (
                "coverage",
                runTime.timeName(),
                regionMesh,
                IOobject::NO_READ,
                socWrite
            ),
            regionMesh,
            dimensionedScalar("theta", dimless, 0.0)
        )
    );

    attachmentEfficiencyFluid.set
    (
        i,
        new volScalarField
        (
            IOobject
            (
                "attachmentEfficiency",
                runTime.timeName(),
                regionMesh,
                IOobject::READ_IF_PRESENT,
                socWrite
            ),
            regionMesh,
            dimensionedScalar("eta", dimless, 1.0)
        )
    );

    // --- Suspended solid (SOC section 2.9) --------------------------------
    // The field exists only when the closure is on, so a case that does not
    // ask for it writes exactly the files it wrote before.  The boundary
    // condition is chosen per patch: a wall holds a zero gradient, an open
    // boundary takes inletOutlet, which is zero where the flow enters and a
    // zero gradient where it leaves, and a constraint patch keeps its own
    // type.  That is the specification's inlet and outlet condition without
    // the case having to name either patch.
    if (suspendedActiveFluid[i])
    {
        wordList cpTypes
        (
            regionMesh.boundary().size(),
            zeroGradientFvPatchScalarField::typeName
        );

        forAll(regionMesh.boundary(), patchI)
        {
            const fvPatch& fp = regionMesh.boundary()[patchI];
            if (polyPatch::constraintType(fp.type()))
            {
                cpTypes[patchI] = fp.type();
            }
            else if (fp.type() == polyPatch::typeName)
            {
                cpTypes[patchI] = inletOutletFvPatchScalarField::typeName;
            }
        }

        suspendedSolidFluid.set
        (
            i,
            new volScalarField
            (
                IOobject
                (
                    "CaCO3susp",
                    runTime.timeName(),
                    regionMesh,
                    IOobject::READ_IF_PRESENT,
                    IOobject::AUTO_WRITE
                ),
                regionMesh,
                dimensionedScalar("cp", dimMoles/dimVolume, 0.0),
                cpTypes
            )
        );

        forAll(suspendedSolidFluid[i].boundaryFieldRef(), patchI)
        {
            fvPatchScalarField& pf =
                suspendedSolidFluid[i].boundaryFieldRef()[patchI];
            if (isA<inletOutletFvPatchScalarField>(pf))
            {
                refCast<inletOutletFvPatchScalarField>(pf).refValue() = 0.0;
            }
        }

        suspendedSourceFluid.set
        (
            i,
            new volScalarField
            (
                IOobject
                (
                    "suspendedSource",
                    runTime.timeName(),
                    regionMesh,
                    IOobject::NO_READ,
                    IOobject::AUTO_WRITE
                ),
                regionMesh,
                dimensionedScalar("Sp", dimMoles/dimVolume/dimTime, 0.0)
            )
        );

        // The balance below reads the boundary flux off the matrix, which
        // OpenFOAM only builds when the field is declared to need one.
        regionMesh.setFluxRequired(suspendedSolidFluid[i].name());

        suspendedLogFluid.set
        (
            i,
            new OFstream
            (
                runTime.path()/"suspendedBalance_" + regionMesh.name() + ".dat"
            )
        );
        suspendedLogFluid[i]
            << "# time(s)\treacted(mol)\tproduced(mol)\twall(mol)"
            << "\tsuspended(mol)\tout(mol)\tclipped(mol)\tresidual(mol)"
            << endl;
    }

    siteQualityFluid[i].setSize(nChemCells, 1.0);

    if (stochasticOnsetFluid[i])
    {
        // A decomposition-independent index per cell.  cellProcAddressing maps
        // each processor cell back to the cell it was in the undecomposed
        // mesh, so a run on any number of processors draws the same threshold
        // for the same piece of wall.  In serial the local index IS that
        // index.  Without the file a parallel run would draw a different field
        // per decomposition, which would make an ensemble unreproducible, so
        // the solver says so rather than drawing silently.
        labelList meshCellId(regionMesh.nCells());
        forAll(meshCellId, cellI)
        {
            meshCellId[cellI] = cellI;
        }

        if (Pstream::parRun())
        {
            IOobject addrIO
            (
                "cellProcAddressing",
                regionMesh.facesInstance(),
                polyMesh::meshSubDir,
                regionMesh,
                IOobject::READ_IF_PRESENT,
                IOobject::NO_WRITE
            );

            if (addrIO.typeHeaderOk<labelIOList>(true))
            {
                labelIOList addr(addrIO);
                if (addr.size() == regionMesh.nCells())
                {
                    meshCellId = addr;
                }
                else
                {
                    FatalErrorInFunction
                        << "cellProcAddressing has " << addr.size()
                        << " entries for " << regionMesh.nCells()
                        << " cells in region " << regionMesh.name()
                        << exit(FatalError);
                }
            }
            else
            {
                WarningInFunction
                    << "stochasticOnset in parallel without "
                    << "cellProcAddressing for region " << regionMesh.name()
                    << ".  The threshold field is drawn from the LOCAL cell "
                    << "index, so it depends on the decomposition and this "
                    << "run cannot be compared with a serial one."
                    << endl;
            }
        }

        const label seed = onsetSeedFluid[i];
        const scalar kShape = onsetSpreadFluid[i];
        const scalar sigmaS = siteQualitySigmaFluid[i];
        // lambda_k = 1/Gamma(1 + 1/k) puts the mean of the threshold at one,
        // so the MEAN onset time stays the deterministic t_ind exactly.
        const scalar lambdaK = (kShape > 0)
            ? 1.0/Foam::exp(Foam::lgamma(1.0 + 1.0/kShape))
            : 1.0;

        const scalar sigmaEta = attachmentSigmaFluid[i];
        const scalar pAttach = attachmentProbabilityFluid[i];
        const bool attachDraw = (sigmaEta > 0 || pAttach < 1.0);
        const scalarList& pRange = porosityRangeFluid[i];
        const bool porosityOn = !pRange.empty();
        const scalar pMin = porosityOn ? pRange[0] : 0.0;
        const scalar pMax = porosityOn ? pRange[1] : 0.0;

        volScalarField& xi = onsetThresholdFluid[i];
        volScalarField& eta = attachmentEfficiencyFluid[i];
        volScalarField& poro = depositPorosityFieldFluid[i];
        volScalarField& kappaEffFld = depositKappaEffFieldFluid[i];
        scalarField& VmEffCell = VmEffCellFluid[i];
        scalarField& sQual = siteQualityFluid[i];
        const labelList& kinCells = kineticLocalCellsFluid[i];

        // Draw on the kinetic wall cells only; every other cell keeps xi = 1,
        // which is the value the gate uses and costs nothing.
        forAll(kinCells, k)
        {
            const label localI = kinCells[k];
            const label globalI = chemCellMap[localI];
            const uint64_t idx = uint64_t(meshCellId[globalI]);

            // splitmix64: a hash, never a sequential generator, so the value a
            // cell gets does not depend on the order cells are visited in.
            const uint64_t base =
                socHash(uint64_t(seed)*0x9E3779B97F4A7C15ull ^ (idx + 1ull));

            if (kShape > 0)
            {
                const scalar u = socUniform(socHash(base ^ 0x1ull));
                xi[globalI] = lambdaK*Foam::pow(-Foam::log(u), 1.0/kShape);
            }

            if (sigmaS > 0)
            {
                // Box-Muller from two further draws of the same stream.
                const scalar u1 = socUniform(socHash(base ^ 0x2ull));
                const scalar u2 = socUniform(socHash(base ^ 0x3ull));
                const scalar z =
                    Foam::sqrt(-2.0*Foam::log(u1))
                   *Foam::cos(2.0*constant::mathematical::pi*u2);
                sQual[localI] = Foam::exp(sigmaS*z - 0.5*sigmaS*sigmaS);
            }

            if (attachDraw)
            {
                // A different salt on the same stream, so the sticking
                // fraction is independent of the onset threshold and of the
                // site quality.  The clip at one is what makes it a fraction:
                // a face cannot keep more of the reaction than happened on it.
                scalar etaDraw = pAttach;
                if (sigmaEta > 0)
                {
                    const scalar u1 = socUniform(socHash(base ^ 0x4ull));
                    const scalar u2 = socUniform(socHash(base ^ 0x5ull));
                    const scalar z =
                        Foam::sqrt(-2.0*Foam::log(u1))
                       *Foam::cos(2.0*constant::mathematical::pi*u2);
                    etaDraw *=
                        Foam::exp(sigmaEta*z - 0.5*sigmaEta*sigmaEta);
                }
                eta[globalI] = min(1.0, etaDraw);
            }

            if (porosityOn)
            {
                const scalar u = socUniform(socHash(base ^ 0x6ull));
                const scalar eps = pMin + (pMax - pMin)*u;
                poro[globalI] = eps;
                VmEffCell[globalI] = molarVolumeFluid[i]/(1.0 - eps);
                kappaEffFld[globalI] =
                    eps*kappaWaterFluid[i] + (1.0 - eps)*kappaSolidFluid[i];
            }
        }

        xi.correctBoundaryConditions();
        eta.correctBoundaryConditions();
        if (porosityOn)
        {
            poro.correctBoundaryConditions();
            kappaEffFld.correctBoundaryConditions();
        }

        // Edge-neighbours on the coupled patches, for neighbour seeding.  The
        // patch's own faceFaces addressing is edge connectivity within the
        // patch, so a processor boundary cuts the neighbourhood; that is
        // recorded as a limitation of the parallel path rather than repaired,
        // because a wall patch is not decomposed in any case in the base.
        labelList& kIndex = onsetKIndexFluid[i];
        kIndex.setSize(regionMesh.nCells(), -1);
        forAll(kinCells, k)
        {
            kIndex[chemCellMap[kinCells[k]]] = k;
        }

        labelListList& nbr = onsetNeighboursFluid[i];
        nbr.setSize(kinCells.size());
        labelListList& lat = lateralNeighboursFluid[i];
        List<scalarList>& latD = lateralDistancesFluid[i];
        const scalar cLat = lateralGrowthFluid[i];

        if (neighbourSeedingFluid[i] > 0 || cLat > 0)
        {
            // The edge-neighbours come from the patch's own face-to-face
            // addressing, so no search over the mesh is needed.  A processor
            // boundary cuts the neighbourhood, which is recorded as a
            // limitation of the parallel path rather than repaired, because
            // no case in the base decomposes a wall patch.
            const fvBoundaryMesh& bMesh = regionMesh.boundary();
            forAll(bMesh, patchI)
            {
                const fvPatch& patch = bMesh[patchI];
                if (!isA<mappedPatchBase>(patch.patch())) continue;

                const labelUList& fc = patch.faceCells();
                const labelListList& ff = patch.patch().faceFaces();

                forAll(fc, faceI)
                {
                    const label k = kIndex[fc[faceI]];
                    if (k < 0) continue;

                    DynamicList<label> nk(ff[faceI].size());
                    forAll(ff[faceI], n)
                    {
                        const label kn = kIndex[fc[ff[faceI][n]]];
                        if (kn >= 0 && kn != k)
                        {
                            nk.append(kn);
                        }
                    }
                    nbr[k] = labelList(nk);
                }
            }

            label nWithNbr = 0;
            label nEdges = 0;
            forAll(nbr, k)
            {
                if (!nbr[k].empty()) nWithNbr++;
                nEdges += nbr[k].size();
            }
            reduce(nWithNbr, sumOp<label>());
            reduce(nEdges, sumOp<label>());
            Info<< "  Wall-face adjacency: " << nWithNbr
                << " wall cells with edge-neighbours, " << nEdges/2
                << " edges" << endl;
        }

        if (cLat > 0)
        {
            // The lateral kernel reaches the neighbours' neighbours, which is
            // as far as a kernel a couple of cells wide can carry mass and as
            // far as it can go while staying cheap.  Each entry holds the cell
            // itself first, at distance zero, so the kernel normalises over
            // the whole neighbourhood in one pass.
            vectorField faceCentre(kinCells.size(), Zero);
            const fvBoundaryMesh& bMesh = regionMesh.boundary();
            forAll(bMesh, patchI)
            {
                const fvPatch& patch = bMesh[patchI];
                if (!isA<mappedPatchBase>(patch.patch())) continue;

                const labelUList& fc = patch.faceCells();
                const vectorField& cf = patch.Cf();
                forAll(fc, faceI)
                {
                    const label k = kIndex[fc[faceI]];
                    if (k >= 0) faceCentre[k] = cf[faceI];
                }
            }

            lat.setSize(kinCells.size());
            latD.setSize(kinCells.size());
            label nEntries = 0;
            forAll(kinCells, k)
            {
                labelHashSet ring;
                ring.insert(k);
                forAll(nbr[k], a)
                {
                    const label k1 = nbr[k][a];
                    ring.insert(k1);
                    forAll(nbr[k1], b)
                    {
                        ring.insert(nbr[k1][b]);
                    }
                }

                DynamicList<label> ids(ring.size());
                ids.append(k);
                for (const label kk : ring)
                {
                    if (kk != k) ids.append(kk);
                }

                lat[k] = labelList(ids);
                scalarList d(ids.size());
                forAll(ids, n)
                {
                    d[n] = mag(faceCentre[ids[n]] - faceCentre[k]);
                }
                latD[k] = d;
                nEntries += ids.size();
            }
            reduce(nEntries, sumOp<label>());
            Info<< "  Lateral growth kernel: c_s = " << cLat
                << ", " << nEntries << " face pairs in the two-ring "
                << "neighbourhood" << endl;
        }

        scalar xiMin = GREAT;
        scalar xiMax = -GREAT;
        scalar xiSum = 0;
        label nXi = 0;
        forAll(kinCells, k)
        {
            const scalar v = xi[chemCellMap[kinCells[k]]];
            xiMin = min(xiMin, v);
            xiMax = max(xiMax, v);
            xiSum += v;
            nXi++;
        }
        reduce(xiMin, minOp<scalar>());
        reduce(xiMax, maxOp<scalar>());
        reduce(xiSum, sumOp<scalar>());
        reduce(nXi, sumOp<label>());
        if (nXi > 0)
        {
            Info<< "  Onset thresholds on " << nXi << " wall cells: mean "
                << xiSum/nXi << ", range [" << xiMin << ", " << xiMax << "]"
                << endl;
        }
    }

    scaleDepositedFluid.set
    (
        i,
        new volScalarField
        (
            IOobject
            (
                "scaleDeposited",
                runTime.timeName(),
                regionMesh,
                IOobject::READ_IF_PRESENT,
                IOobject::AUTO_WRITE
            ),
            regionMesh,
            dimensionedScalar("deposited", dimLength, 0.0)
        )
    );

    scaleRemovedFluid.set
    (
        i,
        new volScalarField
        (
            IOobject
            (
                "scaleRemoved",
                runTime.timeName(),
                regionMesh,
                IOobject::READ_IF_PRESENT,
                IOobject::AUTO_WRITE
            ),
            regionMesh,
            dimensionedScalar("removed", dimLength, 0.0)
        )
    );

    chemistryActiveFluid.set
    (
        i,
        new volScalarField
        (
            IOobject
            (
                "chemistryActive",
                runTime.timeName(),
                regionMesh,
                IOobject::NO_READ,
                IOobject::AUTO_WRITE
            ),
            regionMesh,
            dimensionedScalar("active", dimless, 1.0)
        )
    );

    // Initialize previous calcite moles from initial selected output
    // Sized for chemistry zone (local PhreeqcRM indexing)
    calciteMolesPrevFluid[i].setSize(nChemCells, 0.0);
    inductionDiscardedFluid[i].setSize(nChemCells, 0.0);

    if (initialKinetics >= 0)
    {
        phreeqc.SetCurrentSelectedOutputUserNumber(1);
        const int ncol_init = phreeqc.GetSelectedOutputColumnCount();
        const int nrow_init = phreeqc.GetSelectedOutputRowCount();

        if (ncol_init > 0 && nrow_init > 0)
        {
            std::vector<double> so_init;
            phreeqc.GetSelectedOutput(so_init);

            // Find the kinetic reaction extent column of the modelled
            // mineral (F-18: phreeqcMineral, default Calcite)
            const std::string kHeadingInit =
                "k_" + phreeqcMineralFluid[i];
            const std::string kinHeadingInit =
                "KIN_" + phreeqcMineralFluid[i];
            int colKCalciteInit = -1;
            for (int col = 0; col < ncol_init; col++)
            {
                std::string heading;
                phreeqc.GetSelectedOutputHeading(col, heading);
                if (heading == kHeadingInit || heading == kinHeadingInit)
                {
                    colKCalciteInit = col;
                    break;
                }
            }

            if (colKCalciteInit >= 0)
            {
                for (label localI = 0; localI < nChemCells; localI++)
                {
                    // Store initial moles (mol/L) for rate calculation
                    calciteMolesPrevFluid[i][localI] =
                        so_init[colKCalciteInit * nrow_init + localI];
                }
                Info<< "  Initial calcite moles: "
                    << calciteMolesPrevFluid[i][0] << " mol/L" << endl;
            }
        }
    }

    // Open conservation log file
    conservationLogFluid.set
    (
        i,
        new OFstream(runTime.path()/"conservationCheck_" + regionMesh.name() + ".dat")
    );
    conservationLogFluid[i]
        << "# time(s)";
    forAll(speciesNames, j)
    {
        conservationLogFluid[i] << "\t" << speciesNames[j] << "_total(mol)";

        // Reservoir balance columns (B-07); absent unless reservoirVolume is set
        if (reservoirVolumeFluid[i] > 0)
        {
            conservationLogFluid[i]
                << "\t" << speciesNames[j] << "_reservoir(mol)"
                << "\t" << speciesNames[j] << "_deposit(mol)"
                << "\t" << speciesNames[j] << "_residual(mol)";
        }
    }
    conservationLogFluid[i] << endl;

    Info<< "\nPhreeqcRM initialization complete for region "
        << regionMesh.name() << "\n" << endl;
}
