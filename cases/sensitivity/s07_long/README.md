# S-07 Long-Duration: kappaScale × chemistryTemperature Sensitivity

## Purpose

Full 86,400 s (24 h) sensitivity study combining scale thermal conductivity
(kappaScale) with the chemistry temperature model (ADR-026). Uses
foulingPseudoCFL acceleration (~260 s wall-clock per run).

Extends the original S-07 (5,000 s, Session 57: sensitivity 1.10×) to
long duration where cumulative thermal feedback becomes significant.

## Parameters

- **kappaScale:** 0.5, 1.0, 2.0 W/(mK) — porous/aragonite to dense calcite
- **chemistryTemperature:** `wall` (T under scale) / `surface` (T at deposit face)
- **Total runs:** 6 (3 × 2)

## Base Case

W-04 Paakkonen CHT: Re=6000, q''=49 kW/m², A_r=1.366, D(T) enabled,
chemistryLayers 5, phreeqcThreads 4, foulingPseudoCFL enabled.

## Results (86,400 s)

| κ [W/mK] | wall (µm) | surface (µm) | gap | ΔT_scale |
|---|---|---|---|---|
| 0.5 (porous) | 29.83 | 28.42 | 4.7% | ~2.9°C |
| 1.0 (mixed) | 23.55 | 23.03 | 2.2% | ~1.2°C |
| 2.0 (dense) | 19.48 | 19.29 | 0.9% | ~0.5°C |

**Sensitivity ratio (κ=0.5 / κ=2.0):**
- wall model: 1.53×
- surface model: 1.47×

## Key Findings

1. **kappaScale sensitivity is 1.53× at 24 h** — much larger than 1.10× at 5,000 s.
   Thermal feedback is a cumulative long-duration effect.
2. **Wall/surface gap scales inversely with κ** — lower conductivity = thicker thermal
   barrier = larger ΔT across scale = bigger difference between models.
3. **At κ=0.5 the gap is 4.7%** with ΔT ≈ 2.9°C — already material at 24 h.
   For multi-day runs the gap would grow further.
4. **Surface model consistently predicts less deposition** — it is the conservative
   lower bound as designed (ADR-026).

## Files

| File | Purpose |
|---|---|
| `Allrun` | Full 6-run sweep script |
| `post.py` | Post-processing: summary table + 2-panel plot |
| `s07_long_results.png` | Scale thickness evolution + wall vs surface bar chart |
| `results/` | Per-run logs |

## Related

- S-07 (original, 5,000 s): `../s07_scale_conductivity/`
- ADR-026: chemistryTemperature wall/surface model
- ADR-034: W-05 constant T_wall (completes 2×2 behavior matrix)
- ADR-007: aragonite vs calcite conductivity
