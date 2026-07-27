# scaleFoam

Coupled OpenFOAM–PhreeqcRM solver for transient CaCO₃ crystallization fouling on heated surfaces.

> **Research code.** scaleFoam is developed as part of ongoing PhD research at the
> University of Cincinnati. It is released for transparency and reproducibility of
> the results reported in that work. Kinetic parameters are provisional, and the
> items in [Known Limitations](#known-limitations) are open questions rather than
> settled behaviour. Read that section before using results quantitatively.

## What It Does

scaleFoam predicts calcium carbonate scale formation by coupling three physics that no
existing open-source tool combines (see [docs/PRIOR-ART.md](docs/PRIOR-ART.md) for the
review this claim rests on):

1. **Flow, heat transfer, and species transport** — OpenFOAM v2312 (chtMultiRegionFoam base) with turbulent species diffusion (kOmegaSST, Sct)
2. **Geochemical speciation and kinetic precipitation** — PhreeqcRM v3.8.8 (USGS) computes activity-based supersaturation Ω, pH, and precipitation rates using the full thermodynamic database
3. **Dynamic thermal resistance feedback** — custom `scaleResistanceCoupledMixed` BC adds scale insulation at the wall: δ grows → R_f increases → T_wall rises → more precipitation

The coupling uses SNIA (Sequential Non-Iterative Approach) with optional Strang splitting. An adaptive fouling macro-stepping algorithm (`foulingPseudoCFL`, ADR-033) enables 128× speedup for long-duration runs by exploiting the timescale separation between fast fields (flow, T, C) and slow deposit growth.

## Current Status

| Tag | Milestone | Key Result |
|-----|-----------|------------|
| v0.1.0 | Build environment, PhreeqcRM link | V-01: retrograde solubility confirmed |
| v0.2.0 | Passive species transport | V-03 advection, V-04 diffusion, V-05 CHT — all PASS |
| v0.3.0 | SNIA equilibrium coupling | V-06: mass conserved to machine precision; W-01: Engesgaard-Kipp benchmark PASS |
| v0.4.0 | Thermal coupling (T → PhreeqcRM) | V-07: SI=0 everywhere, Ca varies with T (retrograde) |
| v0.5.0 | Kinetic precipitation + thermal resistance BC | V-08: scale accumulates at wall, rate correlates with T, 5/5 checks PASS |
| v0.6.0 | Acceleration infrastructure | Frozen flow + chemistry interval: 4.3× speedup, <3% error |
| v0.7.0 | Turbulent species diffusion (Sct) | Backward compatible, enables RANS validation cases |
| v0.8.0 | H-drift fix + custom fouling RATES | T-dependent charge balance, engineering-calibrated rate law |
| v0.9.0 | Wall-region chemistry (chemistryLayers) | PhreeqcRM cell subsetting: 3.6× speedup, 3% error |
| v0.11.0 | foulingPseudoCFL + chemistryTemperature | 128× acceleration, wall/surface deposition model, database-agnostic H-drift |
| **v0.12.0** | **chemistryDepth (physical-length reactive zone)** | **Mesh-independent reactive-zone specification; exact parity with chemistryLayers=5** |

**9 verification cases, 14 validation cases, 10 sensitivity studies.** See [cases/README.md](cases/README.md) for the full index.

## Verification and Validation Cases

| Case | Description | Status |
|------|-------------|--------|
| V-01–V-09 | 9 verification cases (SI, advection, diffusion, CHT, mass conservation, equilibrium, kinetics, dissolving wall) | All PASS |
| W-01 | Engesgaard-Kipp reactive front benchmark | PASS |
| W-03 | Pääkkönen laminar channel (24 h) | PASS |
| W-03t | Pääkkönen turbulent Re=6000 (calibrated, 24 h) | PASS |
| W-04 | Pääkkönen CHT with thermal feedback (24 h, +14.4% self-acceleration) | 5/5 PASS |
| W-06 | Pääkkönen Re + q'' parametric sweep (7 cases) | DONE |
| S-01–S-07L | Sensitivity: splitting, chemistry interval, Sct, mesh, threading, reaction order, kappaScale × chemistryTemperature | All DONE |
| S-09 | PHREEQC database comparison (5 databases, analytical) | DONE |

Each case has an `Allrun` script, `README.md`, and post-processing scripts.

## Known Limitations

These are open items, listed because results are easier to interpret correctly when
the failure modes are known.

**Cell-scale oscillation in the deposit profile.** Wall-coupled SNIA produces a
saturating cell-scale ripple in δ(x), amplitude ≈ 2 % of mean deposit thickness at
24 h. It is a numerical artefact of an explicit reactive sink rather than a physical
instability, and the (Ω−1)ⁿ amplifier is the identified origin. Deposit profiles are
therefore reported as an envelope plus a σ_zebra noise band rather than as raw
per-cell values. Patankar source linearization is the identified fix and is not yet
implemented.

**Reactive-zone depth is a constrained parameter.** `chemistryDepth` must satisfy
Δy₁ ≤ chemistryDepth ≲ 3Δy₁. Larger values let chemistry compete for calcium across
too many cells and shift the solution from reaction-limited to supply-limited — a
regime change, not a resolution effect. Values outside this band produce results that
look plausible and are not.

**Mesh-convergence criterion not yet validated.** A non-dimensional three-part mesh
criterion in (Re, Sc, Da_mt) is proposed, but its validation sweep has not been rerun
since the reactive-zone API changed. A re-fit of the rate prefactor A_r of order
20–30 % is expected when it is.

**Kinetic parameters are provisional.** A_r, E_a, and n are engineering-calibrated
against the Pääkkönen (2016) dataset, not independently measured. An experimental
calibration campaign is in progress and these values will change.

**Growth only — no removal term.** There is no re-entrainment or shear-removal model.
The predicted sensitivity to Reynolds number is therefore weaker than experiment, and
the model produces no Kern-Seaton asymptote: R_f(t) accelerates under constant heat
flux rather than levelling off. Predicted peak-to-mean deposit ratios (2–20×) should
be read as growth-only upper bounds.

**Regime of validity.** Ω_bulk < 10; filtered or deionised feed water; T_wall < 120 °C;
laminar to low-turbulent (τ_w < 0.1 Pa). Single-phase only — no boiling. The upper
temperature bound is set by the calibrated range of `phreeqc.dat`; `diagenesis.dat` is
installed for higher-temperature work but is not yet validated here.

## Directory Structure

```
src/scaleFoam/                  # Solver source (based on chtMultiRegionFoam)
  fluid/
    cEqn.H                      # Species transport (molecular + turbulent diffusion)
    createPhreeqcRM.H           # PhreeqcRM initialization, component mapping
    phreeqcStep.H               # SNIA pack/react/unpack cycle
    scaleAccumulation.H         # Wall thickness tracking
    foulingPseudoCFL.H          # Adaptive fouling macro-step CFL computation
    computeHexcess.H            # T-dependent charge balance (H-drift fix)
    createSpeciesFields.H       # Species field setup from speciesProperties
  derivedFvPatchFields/
    scaleResistanceCoupledMixed/  # CHT BC carrying the deposit thermal resistance
  scaleFoam.C                   # Main solver (PIMPLE + chemistry + Strang)
cases/                          # All verification, validation, sensitivity cases
chemistry/                      # PHREEQC input files (.pqi) and databases
docs/                           # Provenance and prior-art review
```

## Key Runtime Parameters

| Parameter | Location | Default | Description |
|-----------|----------|---------|-------------|
| `frozenFlow` | `system/fluid/fvSolution` | `false` | Skip momentum/pressure solve |
| `chemistryInterval` | `system/controlDict` | `1` | Run PhreeqcRM every N steps |
| `splittingMethod` | `system/controlDict` | `SNIA` | `SNIA` or `Strang` |
| `kineticsWallOnly` | `constant/fluid/speciesProperties` | `false` | KINETICS at wall cells only |
| `Sct` | `constant/fluid/speciesProperties` | `0.7` | Turbulent Schmidt number |
| `chemistryTemperature` | `constant/fluid/speciesProperties` | `wall` | `wall` (T under scale) or `surface` (T at deposit face, ADR-026) |
| `kappaScale` | `constant/fluid/speciesProperties` | `2.19` | Scale thermal conductivity for surface model [W/(mK)] |
| `temperatureDependentD` | `constant/fluid/speciesProperties` | `false` | Stokes-Einstein D(T) scaling |
| `chemistryDepth` | `constant/fluid/speciesProperties` | — | Reactive-zone depth [m]. Keep within Δy₁–3Δy₁ |
| `chemistryLayers` | `constant/fluid/speciesProperties` | `0` | Legacy cell-count subsetting (deprecated; use `chemistryDepth`) |
| `phreeqcDatabase` | `constant/fluid/speciesProperties` | `phreeqc.dat` | PHREEQC database (phreeqc/llnl/diagenesis/geothermal) |
| `foulingAcceleration` | `system/controlDict` | (disabled) | Adaptive macro-stepping (ADR-033): `enabled`, `maxDeltaT`, `maxDeltaScale`, `equilibrationSteps`, `writeInterval` |

## Build

Prerequisites: OpenFOAM v2312 (ESI), PhreeqcRM v3.8.8, GCC 11+, CMake.

PhreeqcRM is not vendored here. Build it as a shared library first (no MPI required):

```bash
git clone https://github.com/usgs-coupled/phreeqcrm.git deps/PhreeqcRM/src
cmake -S deps/PhreeqcRM/src -B deps/PhreeqcRM/build \
      -DCMAKE_INSTALL_PREFIX=$PWD/deps/PhreeqcRM/install \
      -DBUILD_SHARED_LIBS=ON -DPHREEQCRM_DISABLE_MPI=ON
cmake --build deps/PhreeqcRM/build --target install -j
```

Then build the solver:

```bash
source /usr/lib/openfoam/openfoam2312/etc/bashrc
export PHREEQCRM_DIR=$PWD/deps/PhreeqcRM/install

cd src/scaleFoam && wmake
```

## Quick Start

```bash
cd cases/verification/v08_kinetic_precipitation
./Allclean && ./Allrun     # mesh + solver + post-processing
python3 plot.py            # verification plots
```

## Reproducing the Verification Suite

```bash
./Alltest                  # runs the verification cases and reports PASS/FAIL
```

Individual validation cases run from their own directories via `./Allrun`. Each case
README states its acceptance criteria and expected runtime. The long-duration
Pääkkönen cases (W-03t, W-04, W-06) take roughly 3–6 h wall-clock each without
`foulingAcceleration` enabled.

## Requirements

- OpenFOAM v2312 (ESI OpenCFD)
- PhreeqcRM v3.8.8 (compiled as shared library, no MPI required)
- GCC 11+, CMake
- Python 3 with matplotlib and numpy (for plots)

## References

- Pääkkönen et al. (2016), *Applied Thermal Engineering* 97:73–81 — experimental validation target
- Engesgaard & Kipp (1992) — reactive transport benchmark (W-01)
- Plummer, Wigley & Parkhurst (1978) — calcite rate law in phreeqc.dat
- Sportisse (2000) — SNIA vs Strang splitting theory
- Parkhurst & Wissmeier (2015) — PhreeqcRM

## License

GPL-3.0. scaleFoam is a derivative work of OpenFOAM and is distributed under the same
terms — see [`LICENSE`](LICENSE).

PhreeqcRM and the PHREEQC thermodynamic databases are USGS public-domain software and
are not covered by that license. Component-by-component provenance is recorded in
[docs/PROVENANCE.md](docs/PROVENANCE.md).

## Disclaimer

scaleFoam is research software written by the author in the course of doctoral
study at the University of Cincinnati. It is distributed under the GPL-3 and, as
stated in sections 15 and 16 of that license, comes with **no warranty of any
kind**. The [Known Limitations](#known-limitations) above are not exhaustive.

The author is employed by A.O. Smith Corporation, which supports this doctoral
work. The software, the methods, and any results or opinions expressed in this
repository are the author's own, and are not statements of A.O. Smith Corporation
or of the University of Cincinnati. A.O. Smith Corporation makes no representation
concerning this software and accepts no responsibility or liability for it, for its
outputs, or for any use made of it by others.

Calcium carbonate scale formation is a general consequence of water chemistry and
of the retrograde solubility of CaCO₃ on any heated surface. It is an
industry-wide phenomenon in water heating and heat exchange equipment, and nothing
in this repository should be read as a statement about the performance of any
manufacturer's products.

## Citation

If you use scaleFoam, please cite:

```bibtex
@software{jay_scalefoam,
  author = {Jay, Arvind Prakash},
  title  = {{scaleFoam}: a coupled {OpenFOAM}--{PhreeqcRM} solver for
            {CaCO3} crystallization fouling on heated surfaces},
  year   = {2026},
  url    = {https://github.com/arvindpjay/scaleFoam}
}
```

## Author

Arvind Prakash Jay — PhD Research, University of Cincinnati, Dept. of Mechanical Engineering

Advisor: Dr. Milind Jog
