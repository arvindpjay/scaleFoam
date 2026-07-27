# Source Provenance and Licensing

scaleFoam is a derivative work of **OpenFOAM** and is distributed under the
**GNU General Public License version 3** (see [`LICENSE`](../LICENSE)), the same
terms under which OpenFOAM is released.

## Components

| Component | Origin | License | How it is used |
|---|---|---|---|
| Solver base | OpenFOAM v2312 `chtMultiRegionFoam` (ESI / OpenCFD) | GPL-3 | Modified in place; see below |
| Geochemistry | PhreeqcRM v3.8.8 (USGS) | Public domain | Linked as an external shared library; **not vendored** |
| Thermodynamic databases | PHREEQC `phreeqc.dat`, `llnl.dat`, `diagenesis.dat`, `geothermal.dat` (USGS) | Public domain | Redistributed unmodified in `chemistry/` |

PhreeqcRM is **not** included in this repository. It is fetched and built
separately into `deps/` (see the build instructions in the README) and is
excluded by `.gitignore`.

## Per-file classification

Every file under `src/` carries a header stating its origin. There are two
categories.

**Derived from OpenFOAM (32 files).** These retain the OpenFOAM Foundation and
OpenCFD copyright lines, with a line added recording modification for scaleFoam.
They are the `chtMultiRegionFoam` skeleton — region setup, PIMPLE controls,
momentum, pressure, energy, solid conduction, Courant-number utilities — with
combustion, radiation, and MRF removed.

**Original to scaleFoam (11 files).** These carry an Arvind Prakash Jay
copyright line and the GPL-3 notice:

| File | Purpose |
|---|---|
| `fluid/createPhreeqcRM.H` | PhreeqcRM instantiation, component mapping, reactive-zone cell selection |
| `fluid/phreeqcStep.H` | SNIA pack / react / unpack cycle, optional Strang splitting |
| `fluid/cEqn.H` | Aqueous species transport, molecular + turbulent diffusion |
| `fluid/createSpeciesFields.H` | Species field construction from `speciesProperties` |
| `fluid/scaleAccumulation.H` | Wall deposit thickness accumulation |
| `fluid/foulingPseudoCFL.H` | Adaptive fouling macro-step control |
| `fluid/computeHexcess.H` | Temperature-dependent charge balance (H-drift correction) |
| `fluid/conservationCheck.H` | Per-species mass conservation diagnostics |
| `derivedFvPatchFields/scaleResistanceCoupledMixed/…FvPatchScalarField.H` | Deposit-resistance CHT boundary condition (declaration) |
| `derivedFvPatchFields/scaleResistanceCoupledMixed/…FvPatchScalarField.C` | Deposit-resistance CHT boundary condition (implementation) |
| `testPhreeqcLink/testPhreeqcLink.C` | PhreeqcRM link and database-load verification utility |

To regenerate this classification:

```bash
OF=$FOAM_APP/solvers/heatTransfer/chtMultiRegionFoam
for f in $(find src -name '*.H' -o -name '*.C' | grep -v /Make/); do
  find "$OF" -name "$(basename $f)" -print -quit | grep -q . \
    && echo "DERIVED  $f" || echo "ORIGINAL $f"
done
```

## Third-party codes that are *not* part of scaleFoam

Several existing OpenFOAM–PHREEQC couplings were reviewed during design. **No
code from any of them is present in this repository.** The reading notes and the
contrast with scaleFoam are in [PRIOR-ART.md](PRIOR-ART.md).
