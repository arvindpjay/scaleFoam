# scaleFoam

Coupled OpenFOAM–PhreeqcRM solver for transient CaCO₃ crystallization fouling on heated surfaces.

> **Research code.** scaleFoam is developed as part of ongoing PhD research at the
> University of Cincinnati. It is released for transparency and reproducibility of
> the results reported in that work. Kinetic parameters are provisional, and the
> items in [Known Limitations](#known-limitations) are open questions rather than
> settled behaviour. Read that section before using results quantitatively.

[**ABOUT.md**](ABOUT.md) is the standing description of the solver: what is inside it,
every knob it has, every case it has run with the numbers and their conditions, the ranges
it has been exercised in, and what it does not do. Read that for the state of the physics.
This page is the shorter route in — what it is, how to build it and how to run a case.

## What It Does

scaleFoam predicts calcium carbonate scale formation by coupling three physics that no
existing open-source tool combines (see [docs/PRIOR-ART.md](docs/PRIOR-ART.md) for the
review this claim rests on):

1. **Flow, heat transfer, and species transport** — OpenFOAM v2312 (chtMultiRegionFoam base) with turbulent species diffusion (kOmegaSST, Sct)
2. **Geochemical speciation and kinetic precipitation** — PhreeqcRM v3.8.8 (USGS) computes activity-based supersaturation Ω, pH, and precipitation rates using the full thermodynamic database
3. **Dynamic thermal resistance feedback** — custom `scaleResistanceCoupledMixed` BC adds scale insulation at the wall: δ grows → R_f increases → T_wall rises → more precipitation

The coupling uses SNIA (Sequential Non-Iterative Approach) with optional Strang splitting. An adaptive fouling macro-stepping algorithm (`foulingPseudoCFL`) exploits the timescale separation between the fast fields (flow, T, C) and slow deposit growth. Repaired on 5 September 2026, it reproduces a complete unaccelerated fouling-resistance history to 1.6 % on resistance and 0.24 % on deposition rate at 33× less wall clock.

## Current Status

| Tag | Milestone | Key Result |
|-----|-----------|------------|
| v0.1.0 | Build environment, PhreeqcRM link | V-01: retrograde solubility confirmed |
| v0.2.0 | Passive species transport | V-03 advection, V-04 diffusion, V-05 CHT — all PASS |
| v0.3.0 | SNIA equilibrium coupling | V-06: mass conserved to machine precision; W-01: Engesgaard-Kipp benchmark PASS |
| v0.4.0 | Thermal coupling (T → PhreeqcRM) | V-07: SI=0 everywhere, Ca varies with T (retrograde) |
| v0.5.0 | Kinetic precipitation + thermal resistance BC | V-08: scale accumulates at wall, rate correlates with T |
| v0.6.0 | Acceleration infrastructure | Frozen flow + chemistry interval: 4.3× speedup, <3% error |
| v0.7.0 | Turbulent species diffusion (Sct) | Backward compatible, enables RANS validation cases |
| v0.8.0 | H-drift fix + custom fouling RATES | T-dependent charge balance, engineering-calibrated rate law |
| v0.9.0 | Wall-region chemistry (chemistryLayers) | PhreeqcRM cell subsetting: 3.6× speedup, 3% error |
| v0.11.0 | foulingPseudoCFL + chemistryTemperature | Macro-stepping, wall/surface deposition model |
| v0.12.0 | chemistryDepth (physical-length reactive zone) | Mesh-independent reactive zone; exact parity with chemistryLayers=5 |
| v0.13.0 | Transported excess H and O | Removes the water-inventory reset artefact; wall row stays saturated at 1 call/step |
| v0.14.0 | Induction gate, Kern–Seaton removal, reservoir balance | Onset front matches its closed form to one cell; removal verified, held at zero |
| v0.15.0 | Fixed total power, other minerals, `depositionModel thermal` | Element-like flux redistribution; gypsum and anhydrite lines to 1 part in 10⁹ |
| v0.16.0 | Conserving deposit interface | Two patch heat rates agree to 6e-5 %, from 26.6 % apart at 7.2 µm |
| v0.17.0 | Rebuilt calibration anchor on the flow channel's own geometry | Earlier "Re 6000" label and whole-domain heating corrected; every calibration number restated |
| v0.18.0 | Stochastic nucleation and growth model | 7 verification cases; every default reduces it bit for bit to the fixed-threshold gate |
| v0.19.0 | Macro-step repair, substrate settle, wall-shear onset term | 33× less wall clock at 1.6 % on resistance; settle guard; shear exponent bounded 1 ≤ p ≤ 2.11 |
| v0.20.0 | Intermittent duty: shear floor, duty schedule, closed parcel | 11/11 graded checks; second draw within 0.994 % of the first |
| **v0.21.0** | **Per-cell reacting area, bulk saturation lookup** | **V-22: geometry error 136 % → 0.00 % on a mesh of unequal wall cells; lookup within 0.0003 % mean of PhreeqcRM** |

**24 verification cases, 8 validation families, 10 sensitivity studies, 10 unit tests.** See [cases/README.md](cases/README.md) for the full index.

## Verification and Validation Cases

| Case | Description | Status |
|------|-------------|--------|
| V-00–V-09 | Link test, calcite SI, advection, diffusion, CHT, mass conservation, non-isothermal equilibrium, kinetic precipitation, dissolving wall | PASS |
| V-10, V-10b | Kinetics against an experimental point; the exploratory channel and its precursor | DONE |
| V-11 | Damköhler sweep, 0.01 to 100 | PASS |
| V-12, V-13 | Surface reaction at 90 °C and against diffusion; splitting error against cell diffusion number | PASS |
| V-14 | Thermal feedback against the exponential-integral solution (0.755 % in thickness) | PASS |
| V-15, V-16 | Induction front against its closed form; constant-temperature fixed point (0.02 %) | PASS |
| V-17 | Fixed-power strip against conduction (energy 0.24 %, profile 3 %) | PASS |
| V-18 | Reproducibility byte for byte at any thread count | PASS |
| V-19 | Reservoir depletion against the exponential closed form (0.3 %) | PASS |
| V-20 | Turbulent friction factor, Nusselt number and near-wall profiles at Re 6000 and 12,000, bands declared first | 3/8, every miss accounted for |
| V-21 (a–g) | Stochastic nucleation and growth model: limits, Weibull draw, coverage quadrature, ledger, lateral growth, species balance, attachment | 7/7 PASS |
| **V-22** | **Per-cell reacting area against the closed-form batch solution on unequal wall cells** | **PASS** |
| W-01 | Engesgaard-Kipp reactive front benchmark | PASS |
| Pääkkönen family | The calibration channel: isothermal, turbulent anchor (rebuilt on the test section's own geometry, 5 Sep 2026), conjugate, fixed power, constant wall temperature, Re and q'' sweep, flux/calcium matrix, fouling-resistance references, accelerated histories, onset calibration | Rate short by 7–12× everywhere; velocity dependence reproduced at 3 of 4 points; see [ABOUT.md](ABOUT.md) |
| Wang tube | An independent apparatus, five velocities, band declared before the runs | **FAIL on both criteria** — exponent 0.060 against a measured 0.754 |
| Annular test section | 18 h, conjugate, measured porous deposit basis | Mechanism reproduced at the right size; the front does not migrate |
| Sulphate tube | Gypsum kinetics, Pitzer database, delay times along the tube | Ordered correctly, span 4.1 against 6.5 |
| S-01–S-09 | Sensitivity: splitting, chemistry interval, chemistry layers, Sct, mesh, threading, reaction order, scale conductivity, database comparison | DONE |
| T-01–T-10 | Unit tests: rate law, minimal coupling, Kern–Seaton integrator, start-up guards, shear factor, deposit macro-step, onset shear, onset with macro-step, substrate settle, duty cycle | PASS |

Each case has an `Allrun` script, `README.md`, and post-processing scripts.

## Known Limitations

These are open items, listed because results are easier to interpret correctly when
the failure modes are known. [ABOUT.md](ABOUT.md) carries the full account with numbers.

**The absolute rate is short by a factor of 7 to 12.** On the calibration channel's own
rebuilt geometry, at every condition and on both parameter sets. The shortfall is located:
the model's near-wall mass-transfer coefficient checks against two textbook correlations
(1.14–1.19 × Chilton-Colburn, 0.89–0.97 × Berger-Hau), so it sits in the surface reaction
step, and it concentrates where the measured rate is already at 70–90 % of what diffusion
can deliver. Two regimes are involved, and no single pair of kinetic constants reaches both.

**The one comparison in an independent apparatus fails its declared band.** Five legs of the
Wang (2016) tube, kinetics held and unrefitted, return a Reynolds exponent of 0.060 against
a measured 0.754 and magnitudes 0.10–0.24 of measurement. A measured Re^0.75 against a
returned Re^0.06 says the mass-transfer coefficient depends far too weakly on velocity.

**Deposit does not act on the flow.** No roughness, no blockage, no moving boundary — the
deposit occupies no volume in the mesh. Any effect of scale on the convective coefficient is
absent, and cases whose deposit exceeds about 1.6 % of the passage are outside validity.

**Cell-scale oscillation in the deposit profile.** Wall-coupled SNIA produces a saturating
cell-scale ripple in δ(x), about 2 % of mean thickness at 24 h. It is a numerical artefact of
an explicit reactive sink and the (Ω−1)ⁿ amplifier is its origin. Deposit profiles are
reported as an envelope plus a noise band. Patankar source linearization is the identified fix
and is not yet implemented.

**Reactive-zone depth is a constrained parameter.** `chemistryDepth` must satisfy
Δy₁ ≤ chemistryDepth ≲ 3Δy₁. Larger values let chemistry compete for calcium across too many
cells and shift the solution from reaction-limited to supply-limited, which is a change of
regime dressed as a change of resolution. Values outside this band produce results that look
plausible and are wrong.

**Mesh convergence is measured but not extrapolated.** Three wall-normal levels move the rate
7.12 % between the two coarser and 1.28 % between the two finer, but the observed order is
2.75, outside the 1–2 that Richardson extrapolation needs, so no extrapolated value and no
grid convergence index is quoted. The study has not been re-run on the rebuilt geometry.

**Kinetic parameters are provisional.** E_a is converted from Turner and Smith (1998); A_r is
one fitted parameter; the reaction order n = 2 is a stated assumption, because no
heated-surface CaCO₃ study reviewed fits it. An experimental campaign is in progress.

**Removal is implemented and held at zero.** The Kern–Seaton term is verified against its exact
integral by a unit test and set to zero in every production case and every reported result: the
experiments compared against sit near 0.1 Pa, where removal is under 2 % of deposition over the
comparison window. So the model produces no Kern-Seaton asymptote, and predicted peak-to-mean
deposit ratios should be read as growth-only upper bounds.

**The onset law and the shear floor are declared closures.** The induction constants are a
provisional fit to induction times in a heated tube between 60 and 76 °C. The wall-shear floor
that stands in for natural convection in a closed chamber is banded 0.05–0.16 Pa from a
Grashof-number estimate and is not yet swept.

**The deposit conductivity default has no source.** 2.19 W/(m K) sits at the dense
polycrystalline ceiling, is carried from the case history, and the solver defaults it
independently in three places. Set it and the porosity explicitly.

**Regime of validity.** Ω_bulk < 10; filtered or deionised feed; T_wall < 120 °C; laminar to
low-turbulent (τ_w < 0.1 Pa); single-phase only, no boiling. The upper temperature bound is set
by the calibrated range of `phreeqc.dat` — the four-term calcite line is fitted to primary data
to 90 °C.


## Directory Structure

```
src/scaleFoam/                  # Solver source (based on chtMultiRegionFoam)
  fluid/
    cEqn.H                      # Species transport (molecular + turbulent diffusion)
    createPhreeqcRM.H           # PhreeqcRM setup, component mapping, per-cell a_v
    phreeqcStep.H               # SNIA pack/react/unpack cycle, kept-fraction path
    omegaSurrogate.H            # Bulk saturation ratio from a reaction-path table
    scaleAccumulation.H         # Wall thickness tracking
    foulingPseudoCFL.H          # Adaptive fouling macro-step
    foulingDepositLedger.H      # Deposit balance across the two clocks
    inductionGate.H             # Onset clock per wall face
    stochasticOnset.H           # Random onset, coverage, attachment, lateral growth
    suspendedSolid.H            # Transported unattached solid
    thermalDeposition.H         # Chemistry-free deposition mode
    shearFactor.H               # Residence-time factor on the growth rate
    wallShearField.H            # Shared wall-shear field and its floor
    reservoirBalance.H          # Finite reservoir with optional make-up
    createDutyCycle.H, duty*.H  # Intermittent duty: schedule, closed parcel, ledger
    computeHexcess.H            # T-dependent charge balance
    createSpeciesFields.H       # Species and closure setup from speciesProperties
  solid/
    interfaceHeatFlux.H         # Plate-integrated interface flux
    substrateSettleGuard.H      # Settle phase before the first macro-step
  derivedFvPatchFields/
    scaleResistanceCoupledMixed/  # CHT BC carrying the deposit thermal resistance
  scaleFoam.C                   # Main solver (PIMPLE + chemistry + Strang)
src/utilities/avStats/          # Wall-cell height and a_v spread on any patch
cases/                          # Verification, validation, sensitivity, unit tests
chemistry/                      # PHREEQC input files (.pqi) and databases
docs/                           # Provenance and prior-art review
```

Case READMEs sometimes point to "the research repository". That is the author's
dissertation record — the decision log, the evidence notes and the method
specifications — which is held separately and is not distributed here.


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
| `foulingAcceleration` | `system/controlDict` | (disabled) | Adaptive macro-stepping: `enabled`, `maxDeltaT`, `maxDeltaScale`, `deltaRef`, `startTime`, and the equilibration-window drift test `equilibrationTolerance`, `equilibrationCheckSteps`, `equilibrationMinSteps`, `writeOffset` |
| `perCellAreaVolume`, `areaVolumeRef` | `constant/fluid/speciesProperties` | `false` | Take the reacting area of each wall cell from the mesh instead of one global `PARM(4)`. Set `areaVolumeRef` to the largest a_v on the mesh, which `avStats` reports |
| `omegaSurrogate {...}` | `constant/fluid/speciesProperties` | (absent) | Bulk saturation ratio from a reaction-extent and temperature table instead of full speciation. `lnOmegaShift` anchors it to PhreeqcRM's own thermodynamics; the solver prints the implied value at each write. Naming `carbonateField` reports the departure from the single reaction path |
| `inductionGate`, `stochasticOnset` | `constant/fluid/speciesProperties` | `false` | Onset clock per wall face, and the random-onset extension. Every default reduces the latter bit for bit to the former |
| `kernSeatonKr` | `constant/fluid/speciesProperties` | `0` | Removal constant. Verified, held at zero in every reported result |
| `depositionModel` | `constant/fluid/speciesProperties` | `chemistry` | `thermal` grows the deposit from an Arrhenius surface law and never calls the geochemical engine |
| `phreeqcMineral` | `constant/fluid/speciesProperties` | `Calcite` | `Gypsum`, `Anhydrite` for the sulphate cases |
| `reservoirVolume` | `constant/fluid/speciesProperties` | `0` | Finite reservoir that depletes as the deposit grows, with optional make-up |
| `wallShearFloor` | `constant/fluid/speciesProperties` | `0` | Floor under the wall shear both shear closures read. A declared closure for natural convection in a closed chamber |
| `dutyCycle {...}` | `system/controlDict` | (disabled) | On/off draw schedule, the chamber as a closed parcel under acceleration, and the step cap that keeps a macro-step from over-drawing it |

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
cd ../utilities/avStats && wmake      # optional mesh utility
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
