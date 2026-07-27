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

// Persistent concentration arrays (ncomps * nChemCells) — survives between timesteps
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

// Whether H-drift fix is active per region (only for kineticsWallOnly cases)
boolList hDriftFixActiveFluid(fluidRegions.size(), false);

// Runtime-parsed equilibrium constants per fluid region (for H-drift correction)
List<EquilibriumCoeffs> eqCoeffsFluid(fluidRegions.size());

// Chemistry temperature model per region: "wall" (T_bottom) or "surface" (T_top)
wordList chemTempModelFluid(fluidRegions.size(), "wall");
scalarList kappaScaleFluid(fluidRegions.size(), 2.19);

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

// Conditional chemistry diagnostic field
PtrList<volScalarField> chemistryActiveFluid(fluidRegions.size());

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

    // Read kineticsWallOnly early — controls SetComponentH2O and H-drift fix
    const bool kineticsWallOnly =
        speciesProperties.getOrDefault<bool>("kineticsWallOnly", false);
    hDriftFixActiveFluid[i] = kineticsWallOnly;

    // Chemistry temperature model: "wall" (T under scale) or "surface" (T at deposit face)
    chemTempModelFluid[i] =
        speciesProperties.getOrDefault<word>("chemistryTemperature", "wall");
    kappaScaleFluid[i] =
        speciesProperties.getOrDefault<scalar>("kappaScale", 2.19);

    Info<< "  Chemistry temperature: "
        << (chemTempModelFluid[i] == "surface"
            ? "deposit surface (T_top model)"
            : "wall (T_bottom model, default)")
        << endl;

    // --- CHEMISTRY ZONE: identify near-wall cells for reduced PhreeqcRM ---
    // Preferred: chemistryDepth L (SI m) — physical length, mesh-independent.
    //   All cells within wall-distance L of any chemistry patch are reactive.
    //   Wall-distance = min distance from cell centre to any face centre of a
    //   chemistry patch.  Exact for wall-adjacent cells on rectilinear meshes;
    //   accurate to face-spacing for cells a few layers away.  Axial-leak
    //   protection is automatic — cells axially beyond the patch extent have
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
            << "'chemistryDepth L;' (SI m) — mesh-independent reactive-zone "
            << "selection.  Continuing with legacy layer-count selection."
            << endl;
    }

    // Optional: restrict kinetics to specific patches (partially heated geometries)
    // kineticsPatchList (couponPatch); — only these coupled patches seed the BFS
    // If absent, all mapped (coupled) patches are used (backward compatible)
    wordList kineticsPatchList;
    if (speciesProperties.found("kineticsPatchList"))
    {
        kineticsPatchList =
            speciesProperties.get<wordList>("kineticsPatchList");
        Info<< "  kineticsPatchList: " << kineticsPatchList << endl;
    }

    // Optional: restrict kinetics to a bounding box (partially heated geometries)
    // kineticsRegion ((x0 y0 z0) (x1 y1 z1)); — only wall cells inside box get kinetics
    // Useful when splitMeshRegions merges all coupled faces into one patch.
    // If absent, no spatial filtering (backward compatible)
    boundBox kineticsBox;
    bool hasKineticsRegion = false;
    if (speciesProperties.found("kineticsRegion"))
    {
        List<vector> boxPts(speciesProperties.lookup("kineticsRegion"));
        kineticsBox = boundBox(boxPts[0], boxPts[1]);
        hasKineticsRegion = true;
        Info<< "  kineticsRegion: " << kineticsBox.min()
            << " to " << kineticsBox.max() << endl;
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

    // Include H2O/H/O/Charge in component list only for long-duration
    // wall-only kinetics cases where O-drift from CaCO3 precipitation
    // must be corrected (3 O atoms removed per formula unit)
    phreeqc.SetComponentH2O(kineticsWallOnly);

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

    // Load equilibrium constants for H-drift correction (ADR-018)
    eqCoeffsFluid[i] = lookupEquilibriumCoeffs(phreeqcDatabase);
    const EquilibriumCoeffs& eqCoeffs = eqCoeffsFluid[i];

    {
        scalar T25 = 298.15;
        Info<< "  Equilibrium constants for " << phreeqcDatabase << ":" << nl
            << "    Kw(25C)  = 10^" << phreeqcLogK(T25, eqCoeffs.kw[0], eqCoeffs.kw[1], eqCoeffs.kw[2], eqCoeffs.kw[3], eqCoeffs.kw[4], eqCoeffs.kw[5]) << nl
            << "    K2(25C)  = 10^" << phreeqcLogK(T25, eqCoeffs.k2[0], eqCoeffs.k2[1], eqCoeffs.k2[2], eqCoeffs.k2[3], eqCoeffs.k2[4], eqCoeffs.k2[5]) << " (association)" << nl
            << "    K1(25C)  = 10^" << phreeqcLogK(T25, eqCoeffs.k1[0], eqCoeffs.k1[1], eqCoeffs.k1[2], eqCoeffs.k1[3], eqCoeffs.k1[4], eqCoeffs.k1[5]) << " (association)" << endl;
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
                << " has no phreeqcName entry — not mapped to PhreeqcRM"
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
            WarningInFunction
                << "PhreeqcRM component '" << phreeqcName
                << "' not found for species " << speciesName
                << ". Available: ";
            for (int k = 0; k < ncomps; k++)
            {
                Serr<< components[k].c_str() << " ";
            }
            Serr<< endl;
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
            for (label localI = 0; localI < nChemCells; localI++)
            {
                if (wallCellSet.found(chemCellMap[localI]))
                {
                    ic1[6 * nChemCells + localI] = initialKinetics;
                    nKineticCells++;
                }
            }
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
            for (label localI = 0; localI < nChemCells; localI++)
            {
                ic1[6 * nChemCells + localI] = initialKinetics;
            }
            nKineticCells = nChemCells;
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
                                                  eqCoeffs);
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

    if (initialKinetics >= 0)
    {
        phreeqc.SetCurrentSelectedOutputUserNumber(1);
        const int ncol_init = phreeqc.GetSelectedOutputColumnCount();
        const int nrow_init = phreeqc.GetSelectedOutputRowCount();

        if (ncol_init > 0 && nrow_init > 0)
        {
            std::vector<double> so_init;
            phreeqc.GetSelectedOutput(so_init);

            // Find KIN_Calcite or k_Calcite column
            int colKCalciteInit = -1;
            for (int col = 0; col < ncol_init; col++)
            {
                std::string heading;
                phreeqc.GetSelectedOutputHeading(col, heading);
                if (heading == "k_Calcite" || heading == "KIN_Calcite")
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
    }
    conservationLogFluid[i] << endl;

    Info<< "\nPhreeqcRM initialization complete for region "
        << regionMesh.name() << "\n" << endl;
}
