# W-07 Steady-State: Natural Convection Pool Snapshot

## Purpose

Get a quick steady-state estimate of the temperature and velocity field for
the optimized 4" pool natural-convection geometry, to evaluate flow patterns
before committing to the full transient CHT case (`w07_pool_optimized`).

## Configuration

- Geometry: same 4" tube as `w07_pool_optimized`, `r_tube` = 44.4 mm, height
  = 200 mm; coupon face is a wall boundary condition, no solid CHT region.
  Three fluid blocks: inner (40x120), mid (30x120), annulus (20x120).
- Boundary conditions: `couponFace` fixedValue T = 335 K; `tubeWall`
  fixedValue T = 298 K (water bath); `top` fixedValue T = 298 K; `ptfeWall`
  zeroGradient.
- Solver as currently configured: `system/controlDict` sets
  `application buoyantPimpleFoam` (transient PIMPLE). This does **not**
  match this README's title and the results below, which are from an
  earlier `buoyantSimpleFoam` (steady SIMPLE) run — see Status.

## How to run

No `Allrun`/`Allclean` existed before this pass; none is added here because
the case cannot currently be run to completion (see Status) and adding a
script that reproduces a known crash would misrepresent the case as
working. To attempt it:

```bash
source /usr/lib/openfoam/openfoam2312/etc/bashrc
blockMesh
buoyantPimpleFoam   # as configured; see Status for the known outcome
```

To reproduce the recorded results, `application` in `system/controlDict`
would need to be reverted to `buoyantSimpleFoam` and the case run for
5000 iterations, matching the state `plot_ss_results.py` was written
against (it reads a time directory named `5000`).

## Results

| Quantity | Value | Source |
|---|---|---|
| $T_{wall}$ (mean, iteration 5000) | ~61.8 C | prior session's run, recorded in this README before 2026-09-02; no log or time directory on disk to requote |
| $h_{mean}$ | 365 W/(m2 K) | as above |
| Bulk $T$ | 27.9 C | as above |
| Max \|U\| | ~25 mm/s | as above |

Figures (on disk, from the same prior run): `w07_ss_results.png` (2x2: T
full, T zoom, U + vectors, wall profiles), `w07_ss_flow.png` (full-domain T
and vectors, and \|U\|), `w07_ss_topdown.png` (top-down h distribution).

## Discussion

`h_mean` = 365 W/(m2K) is lower than the transient CHT value in
`w07_pool_optimized` because a SIMPLE steady solve captures one frozen
snapshot of an inherently unsteady natural-convection flow, not a
time average; SIMPLE residuals for this geometry do not converge below
about 0.16. The case is a quick-look diagnostic, not a validation result:
it was used once, ahead of the transient case, and has not been maintained
since.

## Status

**Not reproducible as currently configured.** `system/controlDict` specifies
`buoyantPimpleFoam`; per the architecture review (D1.12a,
the research repository), a run of this case
with `buoyantPimpleFoam` ends in a floating-point exception in the pressure
solver at $t = 0.02$ s. No log file is present in this directory to requote
that directly (`find . -iname "log*"` finds none on 2026-09-02); the
`buoyantPimpleFoam` key in `controlDict` and the absence of any log or time
directory are consistent with that finding. The results and figures above
are retained from an earlier, genuinely completed `buoyantSimpleFoam` run
(Session 77) and are not from the `buoyantPimpleFoam` configuration
currently on disk. This README's title previously stated
`buoyantSimpleFoam` as the case's solver (A-23, review finding on
`w07_pool_ss`); corrected 2026-09-02, branch `case-hygiene`, to state the
dictionary as it stands and to flag the mismatch rather than resolve it by
picking one side.

Acceptance criterion: none stated for this case; it is a diagnostic, not a
pass/fail validation leg.

## Provenance

- Results table and figures: prior session (Session 77 per History below);
  `plot_ss_results.py` reads a `5000` time directory that is not currently
  on disk (cleaned after the plots were made).
- `buoyantPimpleFoam` / FPE finding: the research repository
  D1.12a (PhdResearch repository, read-only reference, not modified by this
  pass).
- Dictionary check: `system/controlDict` line 9, read 2026-09-02.

## History

- Session 77: case created, `buoyantSimpleFoam` SIMPLE run complete, plots
  generated (5000 iterations, results above).
- Undated: `system/controlDict` changed to `buoyantPimpleFoam`; no
  successful run recorded against that configuration.
