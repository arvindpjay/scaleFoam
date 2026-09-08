# scaleFoam Case Directory

Every case in the repository, by category. Status is taken from each case's own
README, which is the authoritative record for that case. A case marked
"(under revision)" was being changed when this index was last rebuilt.

## Directory Structure

```
cases/
├── verification/        V-00 to V-22
├── validation/
│   ├── w01_calcite_precipitation_front/
│   ├── w07_pool/, w07_pool_optimized/, w07_pool_ss/
│   ├── wang/, annular/, sulphate/
│   └── paakkonen/        the calibration channel: anchor, conjugate, sweeps,
│                         matrix, fouling-resistance references, onset
├── sensitivity/          S-01 to S-09, including S-02b and S-07 Long
└── tests/                T-01 to T-10
```

## Naming Convention

| Prefix | Category | Description |
|--------|----------|-------------|
| `v##` | Verification | Unit tests against analytical solutions or closed forms |
| `w##` | Validation | Comparison against experimental or benchmark data |
| `s##` | Sensitivity | Parameter sweeps and sensitivity studies |
| `t##` | Test | Developer unit/integration tests |

## Verification Cases

| ID | Directory | Description | Status |
|----|-----------|-------------|--------|
| V-00 | [verification/v00_linktest](verification/v00_linktest/) | OpenFOAM + PhreeqcRM link test | PASS |
| V-01 | [verification/v01_phreeqc_si](verification/v01_phreeqc_si/) | PHREEQC database verification, calcite SI vs T | PASS |
| V-03 | [verification/v03_species_advection](verification/v03_species_advection/) | Species advection (step function) | PASS (existing result; cannot currently be re-run, `0/` was never committed) |
| V-04 | [verification/v04_species_diffusion](verification/v04_species_diffusion/) | Species diffusion (Gaussian) | PASS (existing result; same missing-`0/` gap as V-03) |
| V-05 | [verification/v05_cht_clean_wall](verification/v05_cht_clean_wall/) | Conjugate heat transfer, clean wall | PASS |
| V-06 | [verification/v06_mass_conservation](verification/v06_mass_conservation/) | Mass conservation (PhreeqcRM round-trip) | PASS |
| V-07 | [verification/v07_nonisothermal_equilibrium](verification/v07_nonisothermal_equilibrium/) | Non-isothermal equilibrium | PASS, 4/4 |
| V-08 | [verification/v08_kinetic_precipitation](verification/v08_kinetic_precipitation/) | Kinetic precipitation | PASS, 5/5 |
| V-09 | [verification/v09_dissolving_wall](verification/v09_dissolving_wall/) | Dissolving wall, Leveque mass transfer | PASS, 3/3 |
| V-10 | [verification/v10_exp_kin01](verification/v10_exp_kin01/) | Experimental-geometry kinetics matrix (9 legs) | No acceptance criterion defined; shakedown case, all 9 legs completed |
| V-10b | [verification/v10b_exp_channel](verification/v10b_exp_channel/) | Blind-prediction channel matrix (47+ sub-cases) | Locked pre-run spec never updated with a Results section; the matrix has run (see its README Status) |
| V-10b precursor | [verification/v10b_precursor](verification/v10b_precursor/) | Flow-development sanity check for V-10b | PASS, 4/4 |
| V-11 | [verification/v11_damkohler_sweep](verification/v11_damkohler_sweep/) | Damkohler sweep, one reacting wall | Reaction-limited regime established (0.07% at Da=0.1); transport-limited bias (8-13%) not fully explained |
| V-12 | [verification/v12_surface_reaction_diffusion](verification/v12_surface_reaction_diffusion/) | First-order surface reaction into a stagnant layer | (under revision) — Built and run 2026-09-02 |
| V-13 | [verification/v13_timestep_splitting](verification/v13_timestep_splitting/) | Time-step refinement and splitting scheme | (under revision) — 4/4 PASS |
| V-14 | [verification/v14_thermal_feedback](verification/v14_thermal_feedback/) | Thermal feedback, deposit growth into its own resistance | PASS after the 2 Sep 2026 interface fix — 0.755 % in thickness, flux closed to 0.08 % |
| V-15 | [verification/v15_induction_front](verification/v15_induction_front/) | Onset front against its closed form | PASS — within one cell |
| V-16 | [verification/v16_fixed_point](verification/v16_fixed_point/) | Constant wall temperature, plateau thickness | PASS — 0.02 % |
| V-17 | [verification/v17_fixed_power_strip](verification/v17_fixed_power_strip/) | Fixed total power through a conducting strip, against conduction | PASS — energy 0.24 %, profile 3 % |
| V-18 | [verification/v18_reproducibility_and_drift](verification/v18_reproducibility_and_drift/) | Run-to-run reproducibility at any thread count | PASS — byte for byte |
| V-19 | [verification/v19_reservoir_depletion](verification/v19_reservoir_depletion/) | Finite reservoir against the exponential closed form | PASS — 0.3 % |
| V-20 | [verification/v20_turbulent_flow](verification/v20_turbulent_flow/) | Friction factor, Nusselt number and near-wall profiles at Re 6000 and 12,000 | 3/8 — bands declared first, every miss accounted for in the README |
| V-21 | [verification/v21_stochastic_onset](verification/v21_stochastic_onset/) | Stochastic nucleation and growth model, seven sub-cases | 7/7 PASS |
| V-22 | [verification/v22_area_volume](verification/v22_area_volume/) | Per-cell reacting area against the closed-form batch solution on unequal wall cells | PASS — cross-column spread 0.00 % on thickness, mass balance 8.7e-6 |

## Validation Cases

| ID | Directory | Description | Status |
|----|-----------|-------------|--------|
| W-01 | [validation/w01_calcite_precipitation_front](validation/w01_calcite_precipitation_front/) | Calcite front (CaCl2 displacing NaHCO3) | PASS (qualitative smoke test; not the Engesgaard and Kipp benchmark, corrected in a prior session) |
| W-03 | [validation/paakkonen/w03_isothermal](validation/paakkonen/w03_isothermal/) | Laminar isothermal scaling | PASS, 5/5 |
| W-03t (anchor) | [validation/paakkonen/w03t_matched_window](validation/paakkonen/w03t_matched_window/) | Turbulent calibration anchor | Measured agreement 0.315x (ADR-067, supersedes ADR-031's 0.79x) |
| W-03t baseline | [validation/paakkonen/w03t_baseline](validation/paakkonen/w03t_baseline/) | Uncalibrated default-kinetics baseline | PASS (Phase 1 + Phase 2 complete) |
| W-03t recalibrated | [validation/paakkonen/w03t_recalibrated](validation/paakkonen/w03t_recalibrated/) | Calibrated production run, A_r=1.366 | Run completed (86405 s); final numbers not independently recorded in this directory |
| W-03t recal_dt | [validation/paakkonen/w03t_recal_dt](validation/paakkonen/w03t_recal_dt/) | A_r recalibration sweep with D(T) | All 4 legs within Paakkonen's +/-47% band; transport-ceiling finding (7.3x in A_r gives 1.53x in rate) |
| W-03t chemlayers N=2 | [validation/paakkonen/w03t_chemlayers_n2](validation/paakkonen/w03t_chemlayers_n2/) | chemistryLayers=2 speedup test | Run completed; speedup/accuracy criteria not evaluable (no timing or scale-thickness data recorded) |
| W-03t chemlayers N=5 | [validation/paakkonen/w03t_chemlayers_n5](validation/paakkonen/w03t_chemlayers_n5/) | chemistryLayers=5 speedup test | Incomplete: README, controlDict and the run on disk disagree on endTime (3600 / 86400 / 5518 s) |
| EA147 (Re=6000, Re=12000) | [validation/paakkonen/ea147_re6000](validation/paakkonen/ea147_re6000/), [ea147_re12000](validation/paakkonen/ea147_re12000/) | Ea-discriminating test | ADR-067 DONE: transport closure damps the Re-ratio response 5.22x vs pure Arrhenius |
| KS-regression | [validation/paakkonen/ks_regression](validation/paakkonen/ks_regression/) | Zero-removal regression guard | PASS, 1800/1800 bit-for-bit |
| W-06 | [validation/paakkonen/w06_parametric_sweep](validation/paakkonen/w06_parametric_sweep/) | Re/q'' parametric sweep (6 legs) | ADR-067 supersedes the SF/EXP ratios recorded; trend directions hold, see its README |
| W-04 | [validation/paakkonen/w04_cht](validation/paakkonen/w04_cht/), [w04_cht_recheck](validation/paakkonen/w04_cht_recheck/) | CHT with thermal feedback | (under revision) — 5/5 PASS (+4.45 C, +14.4% over 24 h) |
| W-04 accelerated | [validation/paakkonen/w04_accel](validation/paakkonen/w04_accel/) | foulingPseudoCFL validation (ADR-033) | (under revision) — 128x speedup, 81 s vs ~10,400 s |
| W-05 | [validation/paakkonen/w05_const_twall](validation/paakkonen/w05_const_twall/) | Constant T_wall, 2x2 behavior matrix | (under revision) — ADR-034, Status: DONE |
| W-07 | [validation/w07_pool](validation/w07_pool/) | Static pool natural convection (original 6") | Deliverable: k_m = 9.5e-6 m/s, Da_m = 0.002-0.018 (deep reaction-limited) |
| W-07 optimized | [validation/w07_pool_optimized](validation/w07_pool_optimized/) | 4" glass tube pool with water bath | Phase 1: near-coupon physics preserved within 1-2%; Phase 2 completed but final numbers not recorded |
| W-07 steady-state | [validation/w07_pool_ss](validation/w07_pool_ss/) | buoyantPimpleFoam/buoyantSimpleFoam snapshot | Not currently reproducible: `controlDict` specifies `buoyantPimpleFoam`, which crashes; results shown are from an earlier `buoyantSimpleFoam` run |

## Sensitivity Studies

| ID | Directory | Description | Status |
|----|-----------|-------------|--------|
| S-01 | [sensitivity/s01_splitting_comparison](sensitivity/s01_splitting_comparison/) | Operator splitting (SNIA vs Strang) | Strang shows no measurable benefit at this dt; does not transfer to the anchor (laminar, different mesh) |
| S-02 | [sensitivity/s02_chemistry_interval](sensitivity/s02_chemistry_interval/) | Chemistry interval (N_couple) | Same transferability caveat as S-01 |
| S-02b | [sensitivity/s02b_chemlayers_accuracy](sensitivity/s02b_chemlayers_accuracy/) | chemistryLayers accuracy study | N=5 is the sweet spot (3.6x speedup, 2-3% error); N=2 too aggressive (28% error) |
| S-03 | [sensitivity/s03_sct_sensitivity](sensitivity/s03_sct_sensitivity/) | Turbulent Schmidt number | Negligible effect (~1%); no `constant/` committed, cannot be re-run from this checkout |
| S-04 | [sensitivity/s04_mesh_sensitivity](sensitivity/s04_mesh_sensitivity/) | Wall-normal mesh refinement | Baseline mesh (Ny=80) grid-independent within 0.3% of fine mesh |
| S-05 | [sensitivity/s05_phreeqcrm_threading](sensitivity/s05_phreeqcrm_threading/) | PhreeqcRM threading benchmark | Speedup saturates at 4 threads (2.0x); 1/4/8/16 threads bit-identical |
| S-06 | [sensitivity/s06_reaction_order](sensitivity/s06_reaction_order/) | Reaction order (n = 1.3, 2.0, 2.9) | 2.16x sensitivity ratio; n fixed at 2 for production (ADR-064) |
| S-07 | [sensitivity/s07_scale_conductivity](sensitivity/s07_scale_conductivity/) | Scale thermal conductivity (5,000 s) | 1.10x ratio understates the true effect at this short duration (see S-07 Long) |
| S-07 Long | [sensitivity/s07_long](sensitivity/s07_long/) | kappaScale x chemistryTemperature (86,400 s) | 1.53x sensitivity ratio at 24 h |
| S-09 | [sensitivity/s09_database_validation](sensitivity/s09_database_validation/) | PHREEQC database comparison (5 databases) | stimela.dat matches P&B (1982) exactly; diagenesis.dat selected for Stage 6 (ADR-030) |

## Developer Tests

| ID | Directory | Description | Status |
|----|-----------|-------------|--------|
| T-01 | [tests/t01_kinetics_unit](tests/t01_kinetics_unit/) | Single-cell kinetics batch test | PASS, 4/4 |
| T-02 | [tests/t02_kinetics_coupling](tests/t02_kinetics_coupling/) | Minimal OF kinetics coupling test | PASS, 5/5 (existing result; cannot currently be re-run, same missing-`0/` gap as V-03/V-04) |
| T-03 | [tests/t03_kern_seaton_unit](tests/t03_kern_seaton_unit/) | Kern-Seaton removal unit test | PASS, 7/7 |

## Case-folder standard

Every case in this directory (except where noted "under revision") follows
a common structure: `Allrun`/`Allclean` scripts, a `plot.py` (or equivalent)
that saves both PNG and PDF, and a `README.md` with Purpose, Configuration,
How to run, Results, Discussion, Status and Provenance sections in that
order. See `CASE-AUDIT.md` in this directory for the case-by-case audit
this pass performed, including which cases could not be brought fully to
the standard and why.
