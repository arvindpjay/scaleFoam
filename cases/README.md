# scaleFoam Case Directory

All simulation cases organized by category.

## Directory Structure

```
cases/
├── verification/              9 cases (V-00 through V-09)
├── validation/
│   ├── w01_engesgaard_kipp/   Reactive transport benchmark
│   └── paakkonen/             Pääkkönen heated channel suite (13 cases)
│       ├── w03_isothermal/
│       ├── w03t_baseline/
│       ├── w03t_recalibrated/
│       ├── w03t_recal_dt/
│       ├── w03t_chemlayers_n5/
│       ├── w03t_chemlayers_n2/
│       ├── w04_cht/
│       ├── w04_accel/              foulingPseudoCFL validation (128× speedup)
│       ├── w05_const_twall/        Constant T_wall — 2×2 matrix (ADR-034)
│       ├── w06_parametric_sweep/   Re + q'' sweep (6 sub-cases)
│       └── scripts/
├── sensitivity/               10 cases (S-01 through S-09 + S-07L)
└── tests/                     2 cases (T-01, T-02)
```

## Naming Convention

| Prefix | Category | Description |
|--------|----------|-------------|
| `v##` | Verification | Unit tests against analytical solutions |
| `w##` | Validation | Comparison against experimental or benchmark data |
| `s##` | Sensitivity | Parameter sweeps and sensitivity studies |
| `t##` | Test | Developer unit/integration tests |

## Verification Cases

| ID | Directory | Description | Status |
|----|-----------|-------------|--------|
| V-00 | [verification/v00_linktest](verification/v00_linktest/) | OpenFOAM + PhreeqcRM link test | PASS |
| V-01 | [verification/v01_phreeqc_si](verification/v01_phreeqc_si/) | PHREEQC database verification — calcite SI vs T | PASS |
| V-03 | [verification/v03_species_advection](verification/v03_species_advection/) | Species advection (step function) | PASS |
| V-04 | [verification/v04_species_diffusion](verification/v04_species_diffusion/) | Species diffusion (Gaussian) | PASS |
| V-05 | [verification/v05_cht_clean_wall](verification/v05_cht_clean_wall/) | Conjugate heat transfer — clean wall | PASS |
| V-06 | [verification/v06_mass_conservation](verification/v06_mass_conservation/) | Mass conservation (PhreeqcRM round-trip) | PASS |
| V-07 | [verification/v07_nonisothermal_equilibrium](verification/v07_nonisothermal_equilibrium/) | Non-isothermal equilibrium | PASS |
| V-08 | [verification/v08_kinetic_precipitation](verification/v08_kinetic_precipitation/) | Kinetic precipitation (5 checks) | PASS |
| V-09 | [verification/v09_dissolving_wall](verification/v09_dissolving_wall/) | Dissolving wall — Lévêque mass transfer | PASS |

## Validation Cases

| ID | Directory | Description | Status |
|----|-----------|-------------|--------|
| W-01 | [validation/w01_engesgaard_kipp](validation/w01_engesgaard_kipp/) | Calcite front (CaCl2 displacing NaHCO3) | PASS |
| W-03–W-06 | [validation/paakkonen/](validation/paakkonen/) | Pääkkönen heated channel suite (14 cases) | DONE |

See [validation/paakkonen/README.md](validation/paakkonen/README.md) for the full Pääkkönen case index.

## Sensitivity Studies

| ID | Directory | Description | Status |
|----|-----------|-------------|--------|
| S-01 | [sensitivity/s01_splitting_comparison](sensitivity/s01_splitting_comparison/) | Operator splitting (SNIA vs Strang) | DONE |
| S-02 | [sensitivity/s02_chemistry_interval](sensitivity/s02_chemistry_interval/) | Chemistry interval (N_couple) | DONE |
| S-02b | [sensitivity/s02b_chemlayers_accuracy](sensitivity/s02b_chemlayers_accuracy/) | chemistryLayers accuracy | DONE |
| S-03 | [sensitivity/s03_sct_sensitivity](sensitivity/s03_sct_sensitivity/) | Turbulent Schmidt number | DONE |
| S-04 | [sensitivity/s04_mesh_sensitivity](sensitivity/s04_mesh_sensitivity/) | Wall-normal mesh refinement | DONE |
| S-05 | [sensitivity/s05_phreeqcrm_threading](sensitivity/s05_phreeqcrm_threading/) | PhreeqcRM threading benchmark | DONE |
| S-06 | [sensitivity/s06_reaction_order](sensitivity/s06_reaction_order/) | Reaction order (n = 1.3, 2.0, 2.9) | DONE |
| S-07 | [sensitivity/s07_scale_conductivity](sensitivity/s07_scale_conductivity/) | Scale thermal conductivity (5,000 s) | DONE |
| S-07L | [sensitivity/s07_long](sensitivity/s07_long/) | kappaScale × chemistryTemperature (86,400 s) | DONE |
| S-09 | [sensitivity/s09_database_validation](sensitivity/s09_database_validation/) | PHREEQC database comparison (5 databases) | DONE |

## Developer Tests

| ID | Directory | Description | Status |
|----|-----------|-------------|--------|
| T-01 | [tests/t01_kinetics_unit](tests/t01_kinetics_unit/) | Single-cell kinetics batch test | PASS |
| T-02 | [tests/t02_kinetics_coupling](tests/t02_kinetics_coupling/) | Minimal OF kinetics coupling test | PASS |
