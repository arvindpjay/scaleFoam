# V-00: OpenFOAM + PhreeqcRM Link Test

## Purpose

Minimal OpenFOAM case used to verify that the `testPhreeqcLink` solver compiles
and runs correctly, linking both OpenFOAM and PhreeqcRM libraries. This is the
build-system smoke test from Stage 0 (STAGE-0.6).

## What It Tests

- `wmake` can compile a solver that includes both OpenFOAM and PhreeqcRM headers
- The resulting binary loads an OpenFOAM mesh and initializes a PhreeqcRM instance
- `phreeqc.dat` is loaded and `FindComponents()` returns the expected species list

This case does **not** solve any equations — `endTime = 0`.

## Case Setup

| Parameter | Value |
|-----------|-------|
| Mesh | 4 x 4 x 1 cells (blockMesh) |
| Solver | `testPhreeqcLink` |
| endTime | 0 (no time stepping) |
| Fields | T (uniform 300 K) |

## How to Run

```bash
cd ~/scaleFoam/cases/v00_linktest/
blockMesh
testPhreeqcLink
```

## Expected Output

```
Mesh: 16 cells, 50 points
Created field T, avg = 300 K
PhreeqcRM: loaded phreeqc.dat, found 7 components: H2O, H, O, Charge, C, Ca, Cl
```

## Files

| File | Description |
|------|-------------|
| `system/controlDict` | Case control (endTime = 0) |
| `system/blockMeshDict` | 4x4x1 mesh |
| `constant/` | Mesh and thermo properties |
| `0/` | Initial fields |
| `phreeqc.dat` | PHREEQC thermodynamic database |

## Validation ID

Not a formal verification case. Infrastructure test only (STAGE-0.6).
