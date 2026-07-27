# W-06b: Paakkonen q''=62 kW/m² Parametric Run

Cross-validation case: tests heat flux dependence with A_r unchanged from calibration.

## Purpose

W-03t (Re=6000, q''=49 kW/m²) is the calibration point. This case raises q'' to
62 kW/m² at identical Re and chemistry (A_r=1.366) to test the thermal sensitivity
of the supersaturation calculation.

Physically: higher q'' → higher T_wall (~+4-5°C) → higher Ω → higher rate.
Expected ~50-80% rate increase vs W-03t from Pääkkönen Fig. 5 scaling.

## What Changed vs W-03t Recalibrated

| Parameter | W-03t (`w03t_recalibrated`) | This case |
|-----------|---------------------------|-----------|
| Re | 6000 | 6000 (unchanged) |
| `U_in` | 0.127 m/s | 0.127 m/s (unchanged) |
| q'' | 49 kW/m² | **62 kW/m²** |
| A_r | 1.366 | 1.366 (unchanged) |
| chemistryLayers | 5 | 5 (unchanged) |
| All other settings | identical | identical |

## Run

```bash
source /usr/lib/openfoam/openfoam2312/etc/bashrc
./Allrun
```

Expected wall-clock: ~3.5 h (same as W-03t)

## Expected Results

- Scale growth rate higher than W-03t (15.3 µm/day)
- T_wall increases ~4-5°C at higher q'' (same convective coefficient)
- Ω increases, Arrhenius rate rises with T_wall
- Pääkkönen experimental range at Re=6000, q''=62: significantly higher than q''=49

## Post-Processing

```bash
python3 ../scripts/w06_paakkonen_re_sweep.py
```
