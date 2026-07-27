# W-03t Recalibrated Production Run

Variant of `w03t_paakkonen_turbulent` with recalibrated A_r and chemistryLayers 5.

## Purpose

Match Pääkkönen experimental scale growth rate (29 μm/day) at Re=6000, q''=49 kW/m².
Uses chemistryLayers 5 for 3.6x speedup (validated at 3% scale error).

## What Changed vs Base Case

| Parameter | Base (`w03t_paakkonen_turbulent`) | This case |
|-----------|----------------------------------|-----------|
| `A_r` (PARM 1) | 0.2355 | **1.366** (x5.8) |
| `chemistryLayers` | 0 (all 8000 cells) | **5** (500 cells) |
| `endTime` | 86,400 s | 86,405 s (24h from t=5) |
| `writeInterval` | 86,400 | 21,600 (every 6h) |

Everything else is identical: mesh, BCs, Ea, n, turbulence model.

## Calibration

Interim calibration (A_r=0.2355) produced 5.0 um/day. Paakkonen target is 29 um/day.
Rate stabilizes by t=100 s with zero drift (linear growth, no removal mechanism).
Scale factor: 29/5 = 5.8, so A_r_new = 0.2355 x 5.8 = 1.366.

## Run

```bash
source /usr/lib/openfoam/openfoam2312/etc/bashrc
./Allrun
```

## Expected Results

- Scale growth: ~29 um/day (matching Paakkonen)
- Scale at 24h: ~29 um
- Thermal feedback: delta_T_wall from R_scale = delta/k_CaCO3
- Wall-clock: ~3.5h (3.6x faster than baseline via chemistryLayers)
