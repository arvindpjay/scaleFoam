# T-02: Minimal OpenFOAM Kinetics Coupling Test

## Purpose

Minimal integration test verifying that scaleFoam's PhreeqcRM KINETICS coupling works end-to-end in a small OpenFOAM case. Tests the pack/run/unpack cycle, field creation, and species-chemistry interaction at the solver level.

## What It Tests

- scaleFoam compiles and runs with KINETICS enabled
- SI_calcite, precipitationRate, and calciteMoles fields are created and populated
- Precipitation occurs where supersaturated (SI > 0)
- Calcite moles accumulate monotonically over timesteps
- Rate is consistent (no first-timestep artifacts from initialization)

## Case Setup

Small OpenFOAM mesh (from V-08 geometry), 5 timesteps. Uses same supersaturated solution chemistry and kinetic parameters as V-08 but runs only long enough to verify coupling — not for quantitative validation.

## Acceptance Criteria

| # | Criterion | Result |
|---|-----------|--------|
| 1 | Solver completes 5 timesteps | PASS |
| 2 | SI_calcite > 0 (supersaturated) | PASS |
| 3 | precipitationRate > 0 | PASS |
| 4 | calciteMoles monotonically increasing | PASS |
| 5 | Rate consistent (max/min ratio < 10) | PASS |

**T-02: 5/5 CHECKS PASSED**

## How to Run

```bash
source /usr/lib/openfoam/openfoam2312/etc/bashrc
cd ~/scaleFoam/cases/t02_kinetics_coupling
./Allclean && ./Allrun
python3 check_results.py
```

Part of the Alltest suite (`cases/Alltest` runs T-01, T-02, and V-08).

## Files

- `Allrun` / `Allclean` — run/clean scripts
- `check_results.py` — 5 acceptance criteria checks against `log.scaleFoam`
- `0/` — initial conditions
- `constant/` — mesh, thermophysical, species, PHREEQC input
- `system/` — controlDict, fvSchemes, fvSolution

## Test ID

T-02 in project/VALIDATION.md
