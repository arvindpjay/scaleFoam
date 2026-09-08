# W-03t chemistryLayers N=2 -- Speedup Test

Variant of `w03t_baseline` with `chemistryLayers 2` enabled (ADR-019).
(This README named the base case `w03t_paakkonen_turbulent`, its name
before a later rename; corrected 2026-09-02.)

## Purpose

Measure wall-clock speedup from running PhreeqcRM on only 200 near-wall
cells instead of all 8000 fluid cells, and compare with N=5 (500 cells) to
study the effect of chemistry zone size on accuracy and speedup.

## Configuration

| Parameter | Base (`w03t_baseline`) | This case |
|-----------|-------------------------|-----------|
| `chemistryLayers` | 0 (all cells) | **2** (200/8000 cells) |
| `endTime` | 86,400 s (24h) | 3,600 s (1h, timing test) |

`system/controlDict` confirms `endTime 3600` (verified 2026-09-02, matches
this table, unlike the N=5 case's README, which disagreed with its own
`controlDict`). Everything else is identical: mesh, BCs, fouling rate,
turbulence model.

## How to run

```bash
source /usr/lib/openfoam/openfoam2312/etc/bashrc
./Allrun
```

## Results

`conservationCheck_fluid.dat` has rows through t = 3600 s, matching
`endTime`: this run completed. No wall-clock timing is recorded anywhere
in this directory (no log file), so acceptance criterion 3 (wall-clock
speedup) cannot be checked from what is here. Species totals at the final
step:

| Species | Total (mol) |
|---|---|
| C_Ca | 1.3876061e-05 |
| C_C4 | 2.4288825e-05 |
| C_Na | 2.4293477e-05 |
| C_Cl | 2.7765686e-05 |

Source: `conservationCheck_fluid.dat`, last row (t = 3600 s).

## Discussion

The run completed at its stated `endTime`, unlike the N=5 sibling case
(see `../w03t_chemlayers_n5/README.md`). No scale-thickness, SI or timing
data is captured in this directory, so acceptance criteria 2 and 3 remain
unverified from what is on disk, even though the run itself finished
cleanly.

## Status

Acceptance criterion 1 (chemistry zone 200/8000 cells) is satisfied by
`constant/fluid/speciesProperties` (`chemistryLayers 2`, verified
2026-09-02) but not confirmed from a startup log. Criteria 2 and 3 are
**not evaluable**: no scale-thickness/SI data or timing log is recorded.
Not re-run this pass. Branch `case-hygiene`, reviewed 2026-09-02.

## Provenance

- `conservationCheck_fluid.dat`: existing on disk, complete to `endTime`,
  not regenerated this pass.
- `system/controlDict`: read 2026-09-02.
