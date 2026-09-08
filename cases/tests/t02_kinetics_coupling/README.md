# T-02: Minimal OpenFOAM Kinetics Coupling Test


## Purpose


Minimal integration test verifying that scaleFoam's PhreeqcRM KINETICS coupling works end-to-end in a small OpenFOAM case. Tests the pack/run/unpack cycle, field creation, and species-chemistry interaction at the solver level.

### What It Tests


- scaleFoam compiles and runs with KINETICS enabled
- SI_calcite, precipitationRate, and calciteMoles fields are created and populated
- Precipitation occurs where supersaturated (SI > 0)
- Calcite moles accumulate monotonically over timesteps
- Rate is consistent (no first-timestep artifacts from initialization)

## Configuration


Small OpenFOAM mesh (from V-08 geometry), 5 timesteps. Uses same supersaturated solution chemistry and kinetic parameters as V-08 but runs only long enough to verify coupling — not for quantitative validation.

## How to run


```bash
source /usr/lib/openfoam/openfoam2312/etc/bashrc
cd ~/scaleFoam/cases/t02_kinetics_coupling
./Allclean && ./Allrun
python3 check_results.py
```

Part of the Alltest suite. Corrected 2026-09-02: this line previously
claimed `cases/Alltest` "runs T-01, T-02, and V-08"; reading
`~/scaleFoam/Alltest` shows it actually runs T-01, then T-03
(`t03_kern_seaton_unit`), then T-02, then a `wmake` compile check, and
never invokes V-08.

## Results

### Acceptance Criteria


| # | Criterion | Result |
|---|-----------|--------|
| 1 | Solver completes 5 timesteps | PASS |
| 2 | SI_calcite > 0 (supersaturated) | PASS |
| 3 | precipitationRate > 0 | PASS |
| 4 | calciteMoles monotonically increasing | PASS |
| 5 | Rate consistent (max/min ratio < 10) | PASS |

**T-02: 5/5 CHECKS PASSED** (as recorded before this pass; see Status).

## Status

T-02 in project/VALIDATION.md. **This case's `Allrun` cannot currently
complete from a clean checkout**, the same defect found in V-03/V-04
(verification cases): `git ls-files` shows no `0/` or `0.orig/` was ever
committed, so `scaleFoam` cannot find its initial fields. This is a third
instance of the same gap; it looks systematic rather than case-specific.
Attempted 2026-09-02 (branch `case-hygiene`); not completed, existing
5/5 PASS record predates this pass and was not reproduced. `~/scaleFoam/Alltest`
would fail on this case today for the same reason (see How to run for the
correction to what `Alltest` actually runs).

## Provenance

- `Allrun` / `Allclean` — run/clean scripts
- `check_results.py` — 5 acceptance criteria checks against `log.scaleFoam`
- `constant/` — mesh, thermophysical, species, PHREEQC input (0/ is
  claimed by an earlier version of this README but does not exist; see
  Status)
- `system/` — controlDict, fvSchemes, fvSolution
