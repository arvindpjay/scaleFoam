# W-03t chemistryLayers N=2 — Speedup Test

Variant of `w03t_paakkonen_turbulent` with `chemistryLayers 2` enabled (ADR-019).

## Purpose

Measure wall-clock speedup from running PhreeqcRM on only 200 near-wall cells
instead of all 8000 fluid cells. Compare with N=5 (500 cells) to study the
effect of chemistry zone size on accuracy and speedup.

## What Changed vs Base Case

| Parameter | Base (`w03t_paakkonen_turbulent`) | This case |
|-----------|----------------------------------|-----------|
| `chemistryLayers` | 0 (all cells) | **2** (200/8000 cells) |
| `endTime` | 86,400 s (24h) | 3,600 s (1h, timing test) |

Everything else is identical: mesh, BCs, fouling rate, turbulence model.

## Run

```bash
source /usr/lib/openfoam/openfoam2312/etc/bashrc
./Allrun
```

## Acceptance Criteria

1. Chemistry zone reported as 200/8000 cells (2.5%) at startup
2. SI, rate, and scale thickness at wall match base case
3. Wall-clock time per step is measurably lower than N=5 case
