# W-03t chemistryLayers N=5 -- Speedup Test

Variant of `w03t_baseline` with `chemistryLayers 5` enabled (ADR-019).
(This README named the base case `w03t_paakkonen_turbulent`, its name
before a later rename; corrected 2026-09-02.)

## Purpose

Measure wall-clock speedup from running PhreeqcRM on only 500 near-wall
cells instead of all 8000 fluid cells. Expected ~3.8x total speedup
(PhreeqcRM is 78% of wall-clock time at 8000 cells).

## Configuration

| Parameter | Base (`w03t_baseline`) | This case |
|-----------|-------------------------|-----------|
| `chemistryLayers` | 0 (all cells) | **5** (500/8000 cells) |
| `endTime` (as documented here) | 86,400 s (24h) | 3,600 s (1h, timing test) |
| `endTime` (as actually set, `system/controlDict`) | -- | **86,400 s** |

**Corrected 2026-09-02.** `system/controlDict` sets `endTime 86400`, not
`3600` as this README's table stated; the two disagree. `deltaT` is 0.1 s
in both. Everything else is identical: mesh, BCs, fouling rate, turbulence
model.

## How to run

```bash
source /usr/lib/openfoam/openfoam2312/etc/bashrc
./Allrun
```

## Results

`conservationCheck_fluid.dat` has rows through t = 5518 s only, well short
of either the README's intended 3600 s or the actual `endTime` of 86400 s:
the run on disk is incomplete, not a finished 1-hour timing test. No
wall-clock timing is recorded anywhere in this directory (no log file), so
acceptance criterion 3 (wall-clock speedup) cannot be checked from what is
here. Species totals at the last recorded step (t = 5518 s):

| Species | Total (mol) |
|---|---|
| C_Ca | 1.3867115e-05 |
| C_C4 | 2.4272592e-05 |
| C_Na | 2.4275806e-05 |
| C_Cl | 2.7747103e-05 |

Source: `conservationCheck_fluid.dat`, last row.

## Discussion

This case's purpose (measuring speedup) requires a completed run with
timing captured to a log, neither of which is available. The
`endTime` mismatch between this README and `system/controlDict` suggests
the case was edited after the README was written (toward a longer,
non-timing run) without the README being updated, or the README's
intended configuration was never applied. Either way, the criteria below
are not evaluable from the data on disk.

## Status

**Not evaluable.** Acceptance criterion 1 (chemistry zone 500/8000 cells)
is satisfied by `constant/fluid/speciesProperties` (`chemistryLayers 5`,
verified 2026-09-02) but not confirmed from a startup log. Criteria 2 and
3 cannot be checked: no scale-thickness or SI data is recorded in
`conservationCheck_fluid.dat` (species totals only), and no timing log
exists. Not re-run this pass, given the `endTime` discrepancy needs a
decision (which value is intended) before a re-run is meaningful. Branch
`case-hygiene`, reviewed 2026-09-02.

## Provenance

- `conservationCheck_fluid.dat`: existing on disk, incomplete (5518 of
  intended run length), not regenerated this pass.
- `system/controlDict`: read 2026-09-02 to find the `endTime` discrepancy.
