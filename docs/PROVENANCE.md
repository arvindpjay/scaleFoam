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

**Original to scaleFoam (13 files).** These carry an Arvind Prakash Jay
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
| `fluid/stochasticOnset.H` | Arithmetic of the stochastic nucleation and growth model: the seed hash, the Avrami coverage and its step average, the surface-area polynomial (commit `048c2d8`) |
| `fluid/suspendedSolid.H` | Transport of the suspended-solid field and the closed species balance across solution, wall, suspension and outlet (commit `37c0ddf`) |
| `derivedFvPatchFields/scaleResistanceCoupledMixed/…FvPatchScalarField.H` | Deposit-resistance CHT boundary condition (declaration) |
| `derivedFvPatchFields/scaleResistanceCoupledMixed/…FvPatchScalarField.C` | Deposit-resistance CHT boundary condition (implementation) |
| `testPhreeqcLink/testPhreeqcLink.C` | PhreeqcRM link and database-load verification utility |

**Cases added for the random-onset model.** Written by
Arvind Prakash Jay, under the repository's own GPL-3 licence:

| Case | Purpose | Commit |
|---|---|---|
| `cases/verification/v21_stochastic_onset/v21a_reduction` | reduction to the unchanged solver at the random-onset model's fixed-threshold limits | `048c2d8` |
| `cases/verification/v21_stochastic_onset/v21b_onset_statistics` | onset-time distribution against the Weibull closed form | `048c2d8` |
| `cases/verification/v21_stochastic_onset/v21c_coverage` | coverage fraction and its step average against the Avrami closed form | `048c2d8` |
| `cases/verification/v21_stochastic_onset/v21d_mass_balance` | deposit ledger under a fractional rate factor over many chemistry steps | `048c2d8` |
| `cases/verification/v21_stochastic_onset/v21e_lateral_growth` | lateral-growth smoothing: mass conservation and the jaggedness index | `bfab9fd` |
| `cases/verification/v21_stochastic_onset/v21f_suspended_balance` | suspended-solid transport and the closed species balance | `37c0ddf` |
| `cases/verification/v21_stochastic_onset/v21g_attachment_and_porosity` | attachment efficiency and per-face deposit porosity | `bfab9fd` |
| `cases/demonstration/d01_front_migration/optionA/soc_d2` | front-migration ensemble under the random-onset model (D-2) | `eacf4fd`, merged `841a6cb` |
| `cases/demonstration/d03_mid_heated_channel` | mid-heated-channel onset band under the random-onset model (D-3) | `a67c6a2`, merged `dfcbc09` |
| `cases/validation/paakkonen/w03s_stochastic_anchor` | random-onset-model compatibility with the calibration anchor (W-03s) | `8319af3`, merged `715b813` |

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
