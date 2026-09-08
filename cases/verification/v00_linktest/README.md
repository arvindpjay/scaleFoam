# V-00: OpenFOAM + PhreeqcRM Link Test

## Purpose

Minimal infrastructure smoke test (Stage 0, STAGE-0.6): verify that a solver
built against both the OpenFOAM and PhreeqcRM toolchains compiles, links,
builds a mesh, creates a field and initializes a PhreeqcRM instance. This
case solves no equations (`endTime 0`) and is not a physics verification
case; it exists to catch a broken build environment before any other case
is trusted.

## Configuration

- Geometry/mesh: `system/blockMeshDict`, 4x4x1 cells (16 cells, 50 points),
  unit cube, patches `walls` and `frontAndBack`.
- Solver: `testPhreeqcLink` (`src/testPhreeqcLink/testPhreeqcLink.C`), a
  standalone toolchain check, not `scaleFoam`; it is not built or rebuilt by
  this pass, only invoked. `system/controlDict`: `endTime 0`.
- Chemistry: `phreeqc.dat` (this directory), the standard database; the test
  loads it and calls PhreeqcRM's `FindComponents()`.
- No `0/` or `constant/{g,regionProperties,...}` are present or needed; the
  solver creates its own field internally and does not read one from disk.
  (The pre-2026-09-02 README's Files table claimed `constant/` held "mesh
  and thermo properties" and `0/` held "initial fields" — neither exists;
  corrected here.)

## How to run

```bash
source /usr/lib/openfoam/openfoam2312/etc/bashrc
./Allrun
```

Runs in well under a second; re-run 2026-09-02 (see Provenance).

## Results

| Quantity | Value | Source |
|---|---|---|
| Mesh cells | 16 | `log.testPhreeqcLink` |
| Mesh points | 50 | `log.testPhreeqcLink` |
| Field T, average | 300 K | `log.testPhreeqcLink` |
| PhreeqcRM components found | 7: H2O, H, O, Charge, C, Ca, Cl | `log.testPhreeqcLink` |
| Result | "OpenFOAM + PhreeqcRM linking successful" | `log.testPhreeqcLink` |

No figure: this case produces no time series or spatial field to plot (a
single instantaneous toolchain report), so no `plot.py` is included.

## Discussion

This establishes only that the two libraries link and initialize together
in the current build environment; it says nothing about the solver's
physics or numerics, which the V-01 and later cases address. A failure here
blocks trusting any other case's build.

## Status

PASS: 7/7 expected components found, mesh and field created, no runtime
error. Re-run 2026-09-02, branch `case-hygiene`, using the existing
toolchain binary at `/home/andam/OpenFOAM/andam-v2312/platforms/linux64GccDPInt32Opt/bin/testPhreeqcLink`
(not rebuilt this pass; this case does not exercise `scaleFoam` itself).

## Provenance

- `log.testPhreeqcLink`, `log.blockMesh`: this pass, 2026-09-02, `./Allrun`.
- Previously this case had no `Allrun`/`Allclean`; both added this pass.
