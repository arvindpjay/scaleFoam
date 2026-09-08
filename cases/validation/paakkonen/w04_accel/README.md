# W-04 Accelerated: foulingPseudoCFL Validation (ADR-033)

## Purpose

Validate the adaptive fouling macro-stepping algorithm against the unaccelerated
W-04 CHT baseline: same physics, same mesh, same parameters, only the
time-integration strategy differs. Since 2026-09-02 the case carries a second
job, which is to supply the W-04 numbers on the conserving interface after the
A-12 correction; that is the dated section at the end.

> **The settings this case runs on are the last dated section, "Re-run on the
> current calibration basis, 2026-09-03".** The Case Setup table below and
> every number above that section are the pre-ADR-086 basis and are kept as
> history.

## Case Setup

Identical to `../w04_cht/` (Pääkkönen 2D channel, CHT thermal feedback):

| Parameter | Value |
|-----------|-------|
| Geometry | 215 mm × 19 mm, 100 × 80 mesh |
| Re | 6000 |
| q'' | 49 kW/m² |
| A_r | 1.366 mol/(m² s) |
| Ea | 48 kJ/mol |
| n | 2 |
| kappaScale | 2.19 W/(m K) |
| chemistryInterval | 10 |
| chemistryLayers | 5 |
| frozenFlow | true (Phase 2) |

## foulingAcceleration Parameters

```
foulingAcceleration
{
    enabled             true;
    startTime           200;        // [s] macro-stepping begins after equilibration
    maxDeltaT           3600;       // [s] safety cap on macro-step
    maxDeltaScale       5e-6;       // [m] max thickness increment per step
    deltaRef            1e-6;       // [m] floor for fractional CFL criterion
    equilibrationSteps  200;        // micro-steps per equilibration cycle
    equilibrationTime   20;         // [s] max equilibration time per cycle
    writeInterval       21600;      // [s] output every 6 h of fouling time
    reportInterval      1;          // log every macro-step
    kappaScale          2.19;       // [W/(m·K)]
}
```

## Algorithm

Three-state machine in `scaleFoam.C` (ADR-033):

1. **NORMAL** (t = 0–200 s): Standard solver — flow development, chemistry, scale
   accumulation at physical rate.
2. **MACRO_READY**: Compute adaptive `dtFoul` from CFL criteria, advance scale
   thickness by `dtFoul`, write if scheduled, transition to EQUILIBRATING.
3. **EQUILIBRATING**: 200 micro-steps (20 s) of normal solver (T, C, SI update)
   with scale accumulation skipped.  Fast fields re-equilibrate to the new scale
   profile, then return to MACRO_READY.

CFL criteria (minimized across all wall faces):
- Absolute: `dtFoul <= maxDeltaScale / delta_dot`
- Fractional: `dtFoul <= 0.2 * max(delta, deltaRef) / delta_dot`

## Results

### Accuracy vs Baseline

| Time | Baseline delta_max | Accel delta_max | Error | Baseline T_max | Accel T_max | dT |
|------|-------------------|-----------------|-------|---------------|-------------|-----|
| 6 h  | 2.38 um | 2.38 um | -0.3% | 92.71 C | 92.51 C | 0.20 C |
| 12 h | 4.89 um | 4.87 um | -0.4% | 93.89 C | 93.59 C | 0.30 C |
| 18 h | 7.51 um | 7.47 um | -0.4% | 95.10 C | 94.80 C | 0.30 C |
| 24 h | 10.24 um | 10.20 um | -0.5% | 96.31 C | 96.01 C | 0.31 C |

All errors within 2% acceptance criterion.  Axial profiles overlap within line width.

### Performance

| Metric | Baseline | Accelerated |
|--------|----------|-------------|
| Wall-clock | ~10,400 s (2.9 h) | **81 s** |
| Speedup | — | **128x** |
| Timesteps | 864,000 | ~5,800 micro-steps |
| Macro-steps | — | 29 |
| dtFoul range | — | 1,826 – 3,600 s |

The CFL adapts from ~1,850 s (thin scale, fractional criterion) to 3,600 s
(maxDeltaT cap) as scale grows past ~1 um.

## Files

| File | Description |
|------|-------------|
| `system/controlDict` | foulingAcceleration sub-dictionary |
| `log.scaleFoam.accel` | Solver log |
| `foulingAcceleration.dat` | Macro-step log (step, time, dtFoul, maxDelta, maxRate) |
| `plot_accel_comparison.py` | Comparison plotting script (3 figures) |
| `w04_accel_axial_profiles.png` | Axial delta and T_wall at 6/12/18/24 h (accel vs baseline) |
| `w04_accel_time_evolution.png` | Time evolution + adaptive step size |
| `w04_accel_error_summary.png` | Error bars + axial error profile at 24 h |

## How to Run

```bash
# Requires completed W-04 baseline (../w04_cht/) for initial condition at t=5
source /usr/lib/openfoam/openfoam2312/etc/bashrc
cp -r ../w04_cht/5 .
scaleFoam > log.scaleFoam.accel 2>&1
python3 plot_accel_comparison.py
```

## Related

- **ADR-033**: Adaptive fouling macro-stepping over constant scaleMultiplier
- **STAGE-ACCELERATION.md**: Full design document with scientific basis
- **foulingPseudoCFL.H**: CFL computation header (`src/scaleFoam/fluid/`)
- **W-04 baseline**: `../w04_cht/`

---

## Discussion

The case answers two separate questions and they should not be confused. The
first is numerical: does the fouling macro-stepping algorithm reproduce the
unaccelerated baseline? Before A-12 it did, to better than 0.5 % in thickness at
every write time, and that result is unaffected by A-12 because it is a
statement about time integration, not about the interface. The second is
physical: how much does a deposit accelerate its own growth under a fixed heat
flux? That answer changed completely at A-12 and is in the dated section below.

## Provenance

See the dated section below for the re-run's artefacts. The tables in the
sections above are from the pre-A-12 run and are kept with it.

---
## Re-run on the conserving interface, 2026-09-02

**Everything above this line was produced with the pre-A-12 boundary condition
and is kept as history.** V-14 measured that condition as non-conserving once a
deposit exists (37 % excess flux out of the water at 24 µm), and A-12 corrected
it by moving the deposit resistance onto the neighbour conductance of each side.
See the research repository and
the research repository in the project record.

Re-run 2026-09-02 with the solver on branch `a12-interface-fix`, boundary
condition commit `e474bfa`, baseline `master` `60fa54d`. Same `Allrun`, same
mesh, same parameters, 28 macro-steps, 226 s wall clock, transcript in `run.out`.

### What was measured

At the peak-deposit face (cell index 16, $x \approx 35$ mm), from the written
boundary fields of `21600/`, `43200/`, `64800/` and `86400/`:

| Time | $\delta_{max}$ (µm) | water-side surface $T$ (°C) | metal surface $T$ (°C) | $T_{metal}-T_{water}$ (K) | $q''\delta/\lambda_{scale}$ (K) |
|---|---|---|---|---|---|
| 6 h | 2.3245 | 70.2183 | 70.2653 | 0.0470 | 0.0520 |
| 12 h | 4.6496 | 70.2180 | 70.3127 | 0.0947 | 0.1040 |
| 18 h | 6.9747 | 70.2178 | 70.3641 | 0.1463 | 0.1561 |
| 24 h | 9.2998 | 70.2175 | 70.4155 | 0.1979 | 0.2081 |

Maxima over the whole interface, which is where the earlier
$T_{wall,max}$ was read: water side 92.3520 °C at 6 h and 92.3526 °C at 24 h;
metal side 92.3683 °C at 6 h and 92.4214 °C at 24 h.

Growth rate between write times: 9.3006 µm/day (6 to 12 h), 9.3004 (12 to 18 h),
9.3002 (18 to 24 h).

### The numbers this replaces

| Quantity | Pre-A-12 (above, from `../w04_cht`) | A-12 re-run | Closed-form bound |
|---|---|---|---|
| $\delta_{max}$ at 24 h | 10.24 µm | 9.2998 µm | (none) |
| Wall-temperature rise, 6 to 24 h | **+4.45 K** | **+0.0006 K** at the water-side surface; **+0.150 K** at the metal under the deposit peak | $q''\delta/\lambda = 0.208$ K at 9.2998 µm on the dense basis, 0.23 K at the earlier 10.24 µm |
| Rate acceleration, 6 to 24 h | **+14.4 %** | **$-0.004$ %** | (none) |

### Why

Under a fixed heat flux with hydrodynamics the solver does not let the deposit
change, the water-side surface temperature is $T_{bulk} + q''/h$ and the deposit
alters neither term. The deposit's resistance raises the **metal** temperature
instead, by $q''\delta/\lambda_{scale}$, which the table above reproduces to
within 5 % of the nominal flux (the local interface flux at $x \approx 35$ mm is
about 95 % of the 49 kW/m² imposed on the heater's outer face, because axial
conduction in the solid redistributes it). The rate law is handed the
wall-adjacent cell temperature, which is the water side, so it sees no change and
the growth is linear.

The pre-A-12 rise came from the interface inconsistency: the condition placed the
metal temperature at the fluid face and delivered the flux through the clean
conductance, so the reacting cell was handed a temperature that rose with
$R_{scale}/R_{base} = 2\kappa_f\delta/(\lambda_{scale}\Delta y_1)$ and therefore
with $1/\Delta y_1$.

**The sign and the mechanism of thermal feedback stand. The magnitude at the
water-side surface, under a fixed flux and with no roughness or blockage
feedback on $h$, is zero to the precision of this run.** Any self-acceleration
claim now has to rest on a mechanism the solver does not yet carry.

### Status of the acceptance criteria after the re-run

| # | Criterion | Result |
|---|---|---|
| 1 | $R_f(t)$ monotonically increasing | PASS, linear |
| 2 | $T_{wall}$ increases over time | **FAIL at the water-side surface** (+0.0006 K). PASS at the metal (+0.150 K under the deposit peak). The criterion does not say which surface it means, and that is the finding |
| 3 | Rate responds to $T_{wall}$ change | **FAIL** ($-0.004$ % over 6 to 24 h) |
| 4 | $R_f(t)$ trend: no asymptote | PASS, and now for the trivial reason that growth is linear |
| 5 | Conservation | PASS, and now verified: V-14 measures the interface imbalance at $6\times10^{-5}$ % |

Criteria 2 and 3 are the re-run's finding, in the same way V-14's criteria 2 and
3 were its finding. The case is doing its job.

### Provenance

| Artefact | Made by | From |
|---|---|---|
| `w04_time_evolution.png`, `.pdf`; `w04_axial_profiles.*`; `w04_Rf_comparison.*` | `plot_w04_results.py` | `log.scaleFoam.phase2` and the written time directories |
| `w04_twall_option{1,2,3}.*` | `plot_twall_options.py` | `log.scaleFoam.phase2` |
| the tables above | the written boundary fields of `21600/`, `43200/`, `64800/`, `86400/` | this run |
| macro-step record | the solver | `foulingAcceleration.dat` |

`plot_accel_comparison.py` needs a completed `../w04_cht` in the same tree and
was not run: the baseline in this worktree has not been re-run on the corrected
interface.

## The same run on two declared deposit bases, 2026-09-02 (B-02)

**Everything above is on the dense basis**, which is the basis the solver had no
way of stating before B-02: the thickness was the volume the precipitated moles
would occupy as a dense single crystal, $V_m = 36.93\times10^{-6}$ m³/mol, and
the conductivity was 2.19 W/(m K), at the dense polycrystalline ceiling. The
calibration anchor's own deposit was measured porous: Pääkkönen 2015 reports
$\varepsilon = 0.93 \pm 0.02$, and its Table 1 endpoints $\lambda_l = 0.66$ and
$\lambda_{\mathrm{CaCO_3}} = 5.09$ W/(m K) return
$\lambda_f = 0.9701$ W/(m K) through the parallel law, against the
$0.97 \pm 0.10$ that paper reports.

`Allrun` now takes the basis from the environment, so the two runs below differ
in nothing else:

```
TAG=_dense                            ./Allrun     # the basis above
EPS=0.93 KS=5.09 KW=0.66 TAG=_porous  ./Allrun     # the anchor's measured basis
```

Both were run with the solver on branch `b02-porosity-basis`, built from
`master` `eaa2f9e`. Numbers from `results_dense/dense_summary.txt` and
`results_porous/porous_summary.txt`, both written by `basis_compare.py` from the
written boundary fields of the run named in each file.

### At the peak-deposit face, cell 16, $x = 35.48$ mm

| Quantity, at 24 h | dense, $\varepsilon = 0$, $\lambda_{eff} = 2.19$ | measured, $\varepsilon = 0.93$, $\lambda_{eff} = 0.9701$ | ratio | predicted ratio |
|---|---|---|---|---|
| deposit thickness | 9.2998 µm | 132.6491 µm | 14.264 | $1/(1-\varepsilon) = 14.286$ |
| growth rate, 6 to 12 h | 9.3006 µm/day | 132.6880 µm/day | 14.267 | 14.286 |
| $T_{metal}-T_{water}$ | 0.1979 K | 6.4815 K | 32.75 | $\lambda_s^{(0)}/\left(\left(1-\varepsilon\right)\lambda_{eff}\right) = 32.25$ |
| $q''\delta/\lambda_{eff}$ | 0.2081 K | 6.7001 K | 32.20 | 32.25 |
| ratio of the two | 0.9513 | 0.9674 | — | — |
| metal-side rise, 6 to 24 h | $+0.1501$ K | $+4.9944$ K | 33.27 | 32.25 |
| water-side rise, 6 to 24 h | $-0.0008$ K | $-0.0263$ K | — | — |
| rate change, 18 to 24 h against 6 to 12 h | $-0.0037$ % | $-0.1098$ % | — | — |
| deposit peak position | 35.48 mm | 35.48 mm | 1.000 | 1 |
| water-side temperature peak | 213.92 mm, 92.3533 °C | 213.92 mm, 92.3804 °C | — | — |

### Discussion

**The dense run reproduces A-12 exactly.** 9.2998 µm, $+0.1501$ K at the metal,
$-0.0008$ K at the water side and $-0.004$ % of rate change are the same numbers
the A-12 re-run recorded, produced here by a different binary. That is the
case-level statement of the byte-level regression: at $\varepsilon = 0$ the B-02
solver is the A-12 solver.

**The two ratios are parameter-free predictions and both land.** Holding the
chemistry fixed, a basis change multiplies the thickness by $1/(1-\varepsilon)$
and the deposit resistance by
$\lambda_s^{(0)}/\left(\left(1-\varepsilon\right)\lambda_{eff}\right)$. Measured
14.264 against 14.286 and 32.75 against 32.25, the residuals being the small
difference in deposited moles that the different feedback between the two runs
produces.

**The self-acceleration finding does not change sign or size.** The water-side
surface still does not rise, the rate still does not accelerate, and the reason
is the one A-12 gave: under a fixed flux with hydrodynamics the solver does not
let the deposit change, the water-side temperature is $T_{bulk}+q''/h$ and the
deposit alters neither term. Making the deposit fourteen times thicker and twice
as insulating per unit thickness moves the metal by 5 K and the reacting cell by
26 mK. **Thermal feedback on the rate is not a basis problem.**

**What the basis does change is the thermal statement**, which is what Chapter 6
and Chapter 7 need. This run precipitates 25.2 g/m² of calcite at the peak face
in 24 h, which is $9.2998$ µm at 2710 kg/m³ and is the same mass on either
basis because the chemistry is untouched. That mass overheats the metal beneath
it by 0.198 K if it is read as a dense crystal and by 6.48 K if it is read as
the deposit the anchor measured. Its fouling resistance is
$4.25\times10^{-6}$ m²K/W on the dense basis and $1.369\times10^{-4}$ m²K/W on
the measured one, a factor 32 apart for one and the same deposited mass. Which
of the two a measured $R_f(t)$ should be compared with is now a stated choice
rather than an accident of a hard-coded molar volume. No absolute comparison
against a published $R_f$ is made here: a published figure belongs to its own
case at its own conditions and its own elapsed time.

**And it exposes a limit the dense basis hid.** At 132.6 µm the deposit is 7.8
times the first cell height of 17.08 µm, so the cell whose temperature and
calcium concentration the rate law reads lies inside the volume the deposit
would occupy. Against the 19 mm channel the same deposit is 0.70 %, below the
1.6 % at which the corpus reports the velocity field to start moving, so bulk
blockage is not yet the binding problem; near-wall resolution is. The dense
basis reported 9.3 µm for the same mass and made neither question visible.

### Provenance for this section

| Artefact | Made by | From |
|---|---|---|
| `results_dense/dense_summary.txt` | `basis_compare.py` | run directory `cases/validation/paakkonen/_b02_w04_dense`, transcript `run_dense.out` |
| `results_porous/porous_summary.txt` | `basis_compare.py` | run directory `cases/validation/paakkonen/_b02_w04_porous`, transcript `run_porous.out` |
| `results_*/macro_steps.txt` | `grep` of each run's `log.scaleFoam.phase2` | the same runs |
| `results_*/speciesProperties` | `Allrun` | the declared basis of each run |
| `results_*/foulingAcceleration.dat` | the solver | the same runs |

Both scratch run directories are excluded by `.gitignore`; the summaries,
macro-step records and declared bases are committed, and `Allrun` reproduces
either run from the repository.

---
## Re-run on the current calibration basis, 2026-09-03 (programme row A-12)

**Everything above this line was produced on the pre-ADR-086 calibration
basis** — activation energy 48 kJ/mol, the water-inventory reset on, no
temperature-dependent diffusivity, SNIA at chemistry interval 10 — and is kept
with it. The interface itself was already the conserving one for the
2026-09-02 section; what changes here is the chemistry and transport basis, so
that this case and the anchor family report on the same footing.

### Why the case is re-run

Section 6.5 of the proposal (thermal coupling under constant heat flux) and
Figure 6.7 (deposit thickness and wall temperature along the channel at 24 h)
rest on W-04. The numbers they carry, **+4.45 K** of metal-temperature rise and
**+14.4 %** of rate acceleration between 6 and 24 h, were produced on the
boundary condition V-14 measured as non-conserving once a deposit exists (37 %
excess flux out of the water at 24 µm;
the research repository). The closed-form
bound on the metal rise at this case's own parameters is
$q''\delta/\lambda = 0.23$ K on the dense basis at the 10.24 µm that run
reported. Programme row A-12 calls for the case re-run on the corrected
interface; the 2026-09-02 section did that at the old calibration, and this
section does it on the basis the anchor family now runs on.

### Every setting changed, and its source

The reference is `../w03t_reanchor_c`, the re-anchoring run of ADR-086, which
is the anchor family's current basis. Its own reference is the anchor
`../w03t_matched_window`.

| # | Setting | Was | Is | File | Source |
|---|---|---|---|---|---|
| 1 | Transported species | `(C_Ca C_C4 C_Na C_Cl)`, ADR-018 water-inventory reset on | `(C_Ca C_C4 C_Na C_Cl C_Hex C_Oex)`, reset not consulted | `constant/fluid/speciesProperties`, `0.orig/C_Hex`, `0.orig/C_Oex`, `system/fluid/changeDictionaryDict` | ADR-079, programme row B-06, the research repository; pattern from `w03t_reanchor_c` and `cases/verification/v12_surface_reaction_90C` configuration c |
| 2 | Excess H/O diffusivity | — | $2.3\times10^{-9}$ m²/s, water self-diffusion at 298.15 K, scaled by the same `DratioT` as every other species | `constant/fluid/speciesProperties` | spec A1, a stated assumption, no measured value exists for a bookkeeping quantity |
| 3 | Excess H/O initial and inlet values | — | 5.6838981 and 17.649143 mol/m³ | `0.orig/C_Hex`, `0.orig/C_Oex`, `system/fluid/changeDictionaryDict` | PhreeqcRM's own initial equilibration of `SOLUTION 0`/`SOLUTION 1`. This case's two `SOLUTION` blocks are character for character those of `w03t_reanchor_c` (pH 8.0, Ca 3.40, C(4) 5.95, Na 5.95, Cl 6.80 mmol/kgw at 30 °C), so its values apply unchanged. The solver's `C_Hex: initial range` / `C_Oex: initial range` lines in `log.scaleFoam.phase1` are the check |
| 4 | Diffusivity model | constant $D_j$ | `temperatureDependentD true` | `constant/fluid/speciesProperties` | the anchor's locked transport model, `w03t_matched_window` Configuration; carried by `w03t_reanchor_c` |
| 5 | Thread partition | defaulted | `phreeqcRebalanceFraction 0`, stated | `constant/fluid/speciesProperties` | ADR-078; stated for reproducibility, unchanged behaviour |
| 6 | Activation energy | 48 000 J/mol (Inskeep and Bloom 1985) | **54 000 J/mol**, the effective Turner and Smith (1998) value | `w03_fouling.pqi`, written into `constant/w03_fouling.pqi` by `Allrun` | ADR-065 Decision 2 |
| 7 | Pre-exponential factor | 1.366 mol/(m² s) | **1.366 mol/(m² s), unchanged** | as above | ADR-086 Decision 4 holds $A_r$ until the S-05 elasticity is re-measured on the transported-excess basis; ADR-067 Decision 6 forbids fitting it to the corrected 42.9 µm/day target |
| 8 | Reaction order | 2 | **2, unchanged** | as above | ADR-064 |
| 9 | Calcite solubility | whatever the database carried | four-term Plummer and Busenberg (1982) `-analytic -171.9065 -0.077993 2839.319 71.595`, taken from `chemistry/phreeqc.dat` as loaded, no `PHASES` override | `constant/phreeqc.dat`, copied by `Allrun` | ADR-073 Decisions 1 and 2 |
| 10 | Rate-law parameters | hard-coded in the committed `.pqi` and copied verbatim | written from `AR` and `EA` at the top of `Allrun` by a `sed` step, and echoed | `Allrun` | the anchor family's own pattern (`w03t_matched_window`, `w03t_reanchor_c`), so the run's parameters live in one place |
| 11 | Operator splitting, phase 2 | SNIA at `chemistryInterval` 10 | **Strang at `chemistryInterval` 1** | `Allrun`, via `foamDictionary` on `system/controlDict` | ADR-072 Decision 2, which measured a $-4.78\%$ splitting error at interval 10 and $-0.73\%$ at interval 1, on the anchor's own cell and chemistry step. ADR-083 pairs chemistry interval 1 with the transported excess species, which change 1 supplies |
| 12 | Operator splitting, phase 1 | committed value, whatever a previous run left | SNIA, set explicitly | `Allrun` | reproducibility: `Allrun` mutates `system/controlDict` in place, so phase 1 now pins what phase 2 changes |
| 13 | Archive directory | `results/` | `results_reanchored/` (`TAG` default) | `Allrun` | keeps this run's logs and declared basis beside, not on top of, `results_dense/` and `results_porous/` |
| 14 | `div(phiV,C_Hex)`, `div(phiV,C_Oex)` | absent | `Gauss linearUpwind default`, the scheme the other four species use here | `system/fluid/fvSchemes` | required by change 1; `w03t_reanchor_c` uses the same scheme for the same two species. The first launch aborted on the missing entry (`Entry 'div(phiV,C_Hex)' not found`) and this is the fix |
| 15 | Linear solver for `C_Hex`, `C_Oex` | absent | added to the existing `PBiCGStab`/`DILU` group | `system/fluid/fvSolution` | as above |
| 16 | Axial-profile trim | first 15 mm dropped | no trim by default; `W04_TRIM_MM` sets one | `plot_w04_results.py` | there is no unheated inlet in this case — `system/solid/changeDictionaryDict` puts the 49 kW/m² on the whole `heatedWall` patch — and the trim removed the 77.7 % rise into the deposit peak, which sits at about 35 mm |

**Not changed, deliberately.** The 24 h duration (`endTime` 86405 s), the whole
`foulingAcceleration` sub-dictionary, the 100 × 80 mesh with
$\Delta y_1 = 17.08$ µm, $a_v = 58548$ 1/m, $Re$ = 6000, $q''$ = 49 kW/m²,
`chemistryLayers` 5, $Sc_t$ = 0.7, `frozenFlow` in phase 2,
`scaleResistanceCoupledMixed` at both sides of the interface, and the dense
deposit basis ($\varepsilon = 0$, $\lambda_{eff}$ = 2.19 W/(m K)). The
2.19 W/(m K) is carried from the case's history and is **not sourced to a
measurement** in the project record (architecture review D1); every number
below is on that declared basis and the porous basis of B-02 is a second run,
not a correction.

### What the run is expected to show

1. **The metal-side rise is the closed form and nothing more.** Under a fixed
   heat flux with hydrodynamics the solver does not let the deposit change, the
   water-side surface temperature is $T_{bulk} + q''/h$ and the deposit alters
   neither term; the deposit's resistance raises the metal instead, by
   $q''\delta/\lambda_{eff}$. V-14 reproduces that to 0.023 % at two
   $(\delta, \lambda)$ pairs and on a halved first cell. At this case's peak
   face the local interface flux is about 95 % of the 49 kW/m² imposed on the
   heater's outer face, because axial conduction in the solid redistributes it,
   so the measured drop should land a few per cent below the nominal closed
   form. **The bound is 0.23 K** at the 10.24 µm the pre-A-12 run reported and
   0.208 K at the 9.2998 µm the 2026-09-02 re-run reported.
2. **A thinner deposit than the 2026-09-02 re-run's 9.2998 µm.** On the anchor,
   the same basis change moved the rate to 0.679 of the former anchor's
   (ADR-086 Decision 3); the three physical changes alone would have moved it
   to about 0.086 and removing the reset gave back a factor of about 7.9. The
   metal rise scales with the thickness, so a smaller rise than the
   2026-09-02 run's $+0.150$ K is expected, further below the bound.
3. **Rate change between 6 and 24 h at the 0.1 % level or below**, against the
   $+14.4\%$ this case reported before the interface was corrected and
   $-0.004\%$ on the 2026-09-02 re-run. The rate law is handed the
   wall-adjacent cell temperature, which is the water side, so it sees no
   change and the growth is linear.
4. **The water-side surface temperature flat to a millikelvin** over the same
   window.

If instead the metal rise exceeds $q''\delta/\lambda_{eff}$, or the rate
accelerates by more than the splitting and macro-step tolerances, the
interface or the macro-step is at fault and nothing downstream may be quoted.

### How to run and what to plot

    ./Allrun                                   # 24 h of fouling, macro-stepped
    python3 basis_compare.py . 21600           # the deposit and its temperatures
    python3 plot_w04_results.py                # time evolution and axial profiles

`basis_compare.py` is the script that produces the numbers Section 6.5 needs:
it reads the deposit basis from the run's own
`constant/fluid/speciesProperties`, then reports, at the wall row of the
coupled patch and at the face where the deposit is thickest, the thickness at
each write, the water-side and metal-side interface temperatures, their
difference against $q''\delta/\lambda_{eff}$, and the growth rate between
writes with its change. Its window starts at the first production write,
21 600 s, because the 5 s write is the flow-development endpoint and the wall
is still warming through it.

`plot_w04_results.py` produces the axial profiles that stand behind Figure 6.7
(`w04_axial_profiles.png`/`.pdf`, deposit thickness and wall temperature along
the channel at the last write) together with the time evolution
(`w04_time_evolution.*`) and the fouling-resistance comparison
(`w04_Rf_comparison.*`). **It now plots the whole 215 mm.** It used to drop the
first 15 mm as an "unheated inlet"; the mesh has no unheated inlet, the heat
flux is imposed over the whole `heatedWall` patch, and the trim removed the
77.7 % rise into the deposit peak at about 35 mm. Pass `W04_TRIM_MM=15` to
recover the old view for comparison with the earlier figures, and say so in any
caption that uses it.

`plot_accel_comparison.py` still needs a completed `../w04_cht` in the same
tree on the same basis and cannot be run here; the accuracy-against-baseline
table in the first half of this README is a statement about time integration
and is unaffected by anything in this section.

### Run record

| | |
|---|---|
| Worktree | `/home/andam/scaleFoam-wt/w04rerun`, branch `run-w04rerun` |
| Solver | the installed `scaleFoam` at `$FOAM_USER_APPBIN`, built from `master` on 2026-09-02; **not rebuilt for this run** |
| Launch | `setsid nohup ./Allrun > allrun.detached.out 2>&1 < /dev/null & disown` |
| PID | **3755001** (the `Allrun` shell, also the process group; its phase-2 `scaleFoam` child was 3758177). Launched 2026-09-03 02:32:51 |
| Transcript | `allrun.detached.out`; solver logs `log.scaleFoam.phase1`, `log.scaleFoam.phase2`, archived to `results_reanchored/` |
| Threads | `phreeqcThreads 4`, serial solver, no domain decomposition |

### Launch and verification, 2026-09-03

The first launch aborted 5 ms into phase 1 on
`Entry 'div(phiV,C_Hex)' not found in dictionary "system/fluid/fvSchemes/divSchemes"`:
declaring the two species in `speciesProperties` is not enough, they need a
divergence scheme and a linear solver of their own. Changes 14 and 15 above are
that fix. The case was cleaned and relaunched.

Verified two minutes after the relaunch:

- Phase 1 complete, phase 2 advancing, no `FATAL` and no error in either log.
- `Rebalance fraction: 0 (partition frozen: reproducible run to run)`.
- `Mapped: C_Hex <-> PhreeqcRM[1] = H` and `C_Oex <-> PhreeqcRM[2] = O`,
  which is what makes `createPhreeqcRM.H` derive `transportedExcessHO` and skip
  the ADR-018 reset for this region.
- `C_Hex: initial range [5.6838981, 5.6838981]` and
  `C_Oex: initial range [17.649143, 17.649143]`. Both bounds are equal, so
  PhreeqcRM's own equilibration of this case's `SOLUTION 1` returns exactly the
  value the fields were given; the values carried from `w03t_reanchor_c` are
  this case's own. Compare `C_Ca: initial range [3.3845014, 3.4]`, where the
  lower bound is the equilibrated wall row and the upper the field.
- `-parms 1.366 54000 2 58548` in `constant/w03_fouling.pqi`, echoed by
  `Allrun`.
- Deposit basis `eps = 0.0, kappa_s = 2.19, kappa_w = 0.66, kappa_eff = 2.19`.
- The one warning is `'chemistryLayers' is deprecated`, which the whole anchor
  family carries; `chemistryDepth` is not used by any production case
  (architecture review D1).

Phase 2 advanced at about 4.7 flow steps per second on four PhreeqcRM threads
with six other jobs on the machine. The macro-step count is unchanged from the
2026-09-02 run at 28 to 29, so about 7,800 micro-steps are expected in total and
the run should take **half an hour to an hour**, against 226 s at
`chemistryInterval` 10. Chemistry every flow step, not the acceleration, is
what costs the difference.
