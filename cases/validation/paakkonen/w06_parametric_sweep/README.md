# W-06 Parametric Sweep

Cross-validation of scaleFoam against Pääkkönen et al. (2016) Fig. 5.
All cases use the calibrated kinetic parameters from W-03t (A_r = 1.366, Ea = 48 kJ/mol, n = 2)
with **no refitting** — only Re and q'' vary.

Baseline case: `../w03t_recalibrated/` (Re = 6000, q'' = 49 kW/m²)

## Cases

| Directory | Re | q'' (kW/m²) | Growth (µm/day) | Mass rate (×10⁻⁶ kg/m²s) | SF/EXP |
|-----------|---:|------------:|----------------:|-------------------------:|-------:|
| (baseline: ../w03t_recalibrated) | 6000 | 49 | 9.3 | 0.292 | 0.79 |
| [re7000_q49](re7000_q49/) | 7000 | 49 | 8.5 | 0.267 | 1.30 |
| [re9000_q49](re9000_q49/) | 9000 | 49 | 8.3 | 0.260 | 2.16 |
| [re12000_q49](re12000_q49/) | 12000 | 49 | 7.9 | 0.249 | 2.76 |
| [re6000_q52](re6000_q52/) | 6000 | 52.5 | 9.5 | 0.298 | 0.75 |
| [re6000_q59](re6000_q59/) | 6000 | 59 | 11.3 | 0.353 | 0.74 |
| [re6000_q62](re6000_q62/) | 6000 | 62 | 13.4 | 0.419 | 0.79 |

All runs: 86,405 s simulated time, kOmegaSST, chemistryLayers = 5, D(T) enabled.

## Key Findings

**q'' sweep (Re = 6000 fixed):**
- scaleFoam: 9.3 → 13.4 µm/day (1.44×) for q'' = 49 → 62
- Pääkkönen: 0.370 → 0.530 ×10⁻⁶ kg/m²s (1.43×)
- Near-perfect trend agreement. SF/EXP = 0.74–0.79× (all within 95% CI).

**Re sweep (q'' = 49 fixed):**
- scaleFoam: 9.3 → 7.9 µm/day (0.85×) for Re = 6000 → 12000
- Pääkkönen: 0.370 → 0.080 ×10⁻⁶ kg/m²s (0.22×)
- Direction correct, but scaleFoam slope is too flat. Cause: no removal/erosion
  term — Pääkkönen's steep Re dependence comes from shear-driven removal at
  higher Re, which a deposition-only model cannot capture. This is a known
  limitation, not a model defect (ADR-031).

## Figures

| File | Description |
|------|-------------|
| [scripts/w06_vs_paakkonen_fig5.png](scripts/w06_vs_paakkonen_fig5.png) | 2×2 panel: scaleFoam vs Pääkkönen Fig. 5 (all 4 q'' panels) |
| [scripts/w06_thickness_vs_time.png](scripts/w06_thickness_vs_time.png) | Scale thickness vs time for all 7 cases |
| [scripts/w06_growth_rate_summary.png](scripts/w06_growth_rate_summary.png) | Growth rate bar chart with Pääkkönen reference band |

## Scripts

| File | Description |
|------|-------------|
| [scripts/w06_vs_paakkonen_fig5.py](scripts/w06_vs_paakkonen_fig5.py) | 2×2 comparison plot (mass deposition rate basis) |
| [scripts/w06_paakkonen_re_sweep.py](scripts/w06_paakkonen_re_sweep.py) | Thickness vs time + growth rate bar chart |

## Reproducing

```bash
cd ~/scaleFoam/cases/validation/paakkonen/w06_parametric_sweep
python3 scripts/w06_vs_paakkonen_fig5.py
python3 scripts/w06_paakkonen_re_sweep.py
```
