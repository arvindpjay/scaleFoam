# W-03t chemistryLayers — Speedup Test

Variant of `w03t_paakkonen_turbulent` with `chemistryLayers 5` enabled (ADR-019).

## Purpose

Measure wall-clock speedup from running PhreeqcRM on only 500 near-wall cells
instead of all 8000 fluid cells. Expected ~3.8x total speedup (PhreeqcRM is 78%
of wall-clock time at 8000 cells).

## What Changed vs Base Case

| Parameter | Base (`w03t_paakkonen_turbulent`) | This case |
|-----------|----------------------------------|-----------|
| `chemistryLayers` | 0 (all cells) | **5** (500/8000 cells) |
| `endTime` | 86,400 s (24h) | 3,600 s (1h, timing test) |

Everything else is identical: mesh, BCs, fouling rate, turbulence model.

## Run

```bash
source /usr/lib/openfoam/openfoam2312/etc/bashrc
./Allrun
```

## Acceptance Criteria

1. Chemistry zone reported as 500/8000 cells (6.25%) at startup
2. SI, rate, and scale thickness at wall match base case within 1%
3. Wall-clock time per step is measurably lower than base case
