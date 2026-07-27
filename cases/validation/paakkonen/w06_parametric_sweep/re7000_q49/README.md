# W-06a: Paakkonen Re=12000 Parametric Run

Cross-validation case: tests Re dependence with A_r unchanged from calibration.

## Purpose

W-03t (Re=6000, q''=49 kW/m²) is the calibration point. This case runs at Re=12000
with identical chemistry (A_r=1.366) to test whether scaleFoam correctly predicts
the rate reduction driven by T_wall drop at higher velocity.

Physically: higher Re → thinner thermal BL → lower T_wall → lower Ω (retrograde
solubility) → exponential rate reduction. This is the dominant effect over improved
transport. Expected ~6-8× rate reduction vs W-03t from Pääkkönen Fig. 5.

## What Changed vs W-03t Recalibrated

| Parameter | W-03t (`w03t_recalibrated`) | This case |
|-----------|---------------------------|-----------|
| Re | 6000 | **12000** |
| `U_in` | 0.127 m/s | **0.2530 m/s** |
| `k_inlet` | 6.0e-5 m²/s² | **2.4e-4 m²/s²** |
| `omega_inlet` | 5.33 s⁻¹ | **10.63 s⁻¹** |
| Phase 1 dt | 0.005 s | **0.0025 s** (CFL safety) |
| q'' | 49 kW/m² | 49 kW/m² (unchanged) |
| A_r | 1.366 | 1.366 (unchanged) |
| chemistryLayers | 5 | 5 (unchanged) |
| Mesh | identical | identical (y+≈0.33 at Re=12000, still resolved) |

## Mesh y+ Check at Re=12000

y+(Re=12000) ≈ y+(Re=6000) × (Re_12/Re_6)^0.875 ≈ 0.18 × 1.83 ≈ 0.33.
Wall-resolved. No mesh change needed.

## Run

```bash
source /usr/lib/openfoam/openfoam2312/etc/bashrc
./Allrun
```

Expected wall-clock: ~3.5 h (similar to W-03t; frozen flow in phase 2)

## Expected Results

- Scale growth rate significantly lower than W-03t (15.3 µm/day)
- T_wall estimated ~62°C (vs ~86°C at Re=6000): large Ω reduction
- Pääkkönen experimental range at Re≈12000, q''=49: ~5-8 µm/day
- If scaleFoam falls within ±50%, the retrograde-solubility model is validated

## Post-Processing

```bash
python3 ../scripts/w06_paakkonen_re_sweep.py
```
