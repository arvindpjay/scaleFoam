# W-05: Constant T_wall — 2×2 Behavior Matrix Completion

**ADR-034** | **Status: DONE** | **scaleFoam v0.11.x**

## Purpose

Complete the 2×2 behavior matrix of thermal BC × chemistry temperature model.
Same Paakkonen geometry as W-04 but with `fixedValue T = 323 K` at the heated
wall instead of conjugate heat transfer (CHT).

| | `wall` (T_bottom) | `surface` (T_top) |
|---|---|---|
| **Const q'' (CHT, S-07)** | Accelerating | Linear |
| **Const T_wall (W-05)** | **Linear** | **Asymptotic** |

## Setup

- Geometry: Paakkonen 2D channel (H=19 mm, L=215 mm, 2 mm SS316L substrate)
- Re = 6000, T_bulk = 303 K (30°C), T_wall = 323 K (50°C)
- A_r = 1.366, Ea = 48000, n = 2 (same as W-04)
- foulingPseudoCFL acceleration, 86,400 s production
- Sweep: kappaScale = {0.5, 1.0, 2.0} × chemistryTemperature = {wall, surface}

## Key Difference from W-04

The fluid-side T BC at `fluid_to_solid` is `fixedValue 323 K` instead of
`scaleResistanceCoupledMixed`. The solid region exists (required by chtMultiRegion
framework) but is thermally decoupled — both sides see fixedValue 323 K.

## Results (6 runs, ~130 s each)

| kappaScale | wall (µm) | surface (µm) | gap (%) |
|:----------:|:---------:|:------------:|:-------:|
| 0.5 | 11.30 | 11.01 | 2.6 |
| 1.0 | 11.30 | 11.15 | 1.3 |
| 2.0 | 11.30 | 11.22 | 0.7 |

### Key Findings

1. **Wall mode is κ-independent** (all 11.30 µm): T_chem = T_wall = const,
   κ never enters the calculation. Confirms perfectly linear growth.

2. **Surface mode gives weak asymptotic behavior**: 0.7–2.6% less scale.
   The growth rate for κ=0.5 declines ~5% over 24 h (0.47 → 0.45 µm/h).
   At this scale thickness (11 µm), ΔT_scale = q'' × δ / κ ≈ 0.3°C — too
   small for a visible Kern-Seaton plateau.

3. **CHT (S-07) produces 1.7–2.6× more scale** than constant T_wall:
   - κ=2.0: S-07 wall = 19.5 µm vs W-05 wall = 11.3 µm (1.73×)
   - κ=0.5: S-07 wall = 29.8 µm vs W-05 wall = 11.3 µm (2.64×)
   - Self-acceleration under CHT is the dominant effect.

4. **Kern-Seaton asymptote requires thicker scale**: at 11 µm the thermal
   resistance is negligible. For a visible plateau, δ must reach ~100+ µm
   (months of operation in real water heaters), or higher q'' / lower κ.

## Figures

- `w05_2x2_matrix.png` — 4-panel: full 2×2 behavior matrix
- `w05_vs_s07.png` — Direct W-05 vs S-07 comparison (κ=2.0)
- `w05_asymptote_rate.png` — Growth rate decay (surface model)

## Implications for Water Heaters

Water heaters operate closer to constant T_wall (thermostat-controlled) than
constant q''. The W-05 results show that under these conditions, thermal
feedback through the scale layer is minimal at short timescales. The fouling
asymptote attributed to Kern-Seaton in the literature requires either:
- Thick scale deposits (months-years of operation)
- A removal mechanism (not modeled)
- Both effects acting together

This finding supports the ADR-026 conclusion that `chemistryTemperature`
mode selection matters primarily for long-duration predictions.

## Reproduction

```bash
source /usr/lib/openfoam/openfoam2312/etc/bashrc
./Allrun          # ~15 min total
python3 post.py   # generate plots
```
