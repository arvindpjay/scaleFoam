# W-03t: Pääkkönen 2D Channel — Turbulent Baseline

## Purpose

Turbulent validation of scaleFoam against Pääkkönen et al. (2016) experimental conditions. This is the baseline turbulent case from which all subsequent W-03t variants (recalibrated, chemlayers, recal_dt) are derived.

## What It Tests

- kOmegaSST turbulence model at Re=6000 with y+ < 1
- Turbulent species diffusion (D_eff = D_mol + nu_t/Sc_t) added in v0.7.0
- Wall-only kinetics at Pääkkönen heat flux (49 kW/m²)
- Two-phase run strategy with frozen flow acceleration
- Baseline deposition rate before calibration (default PHREEQC kinetics)

## Case Setup

| Parameter | Value |
|-----------|-------|
| Re | 6000 |
| q'' | 49 kW/m² |
| T_inlet | 303 K (30°C) |
| Channel length | 215 mm (15 mm unheated + 200 mm heated) |
| Channel height | 19 mm (Pääkkönen thesis §3.4.1) |
| Mesh | 100 x 80 (8000 cells) |
| Wall y+ | 0.18 |
| Turbulence | kOmegaSST |
| Sct | 0.7 |
| Phase 1 | 0–5 s (full PIMPLE, flow + turbulence development) |
| Phase 2 | 5–86,400 s (frozen flow, energy + species only) |

## Results

Phase 1 PASS (flow converged), Phase 2 PASS (default kinetics, 86,400 s).

This case uses default (uncalibrated) Plummer kinetics. The deposition rate is low because the default rate parameters do not match the Pääkkönen experimental rate. See `w03t_recalibrated/` for the calibrated version (A_r=1.366).

## Relationship to Other W-03t Cases

| Case | Description |
|------|-------------|
| **w03t_paakkonen_turbulent** (this) | Baseline with default kinetics |
| w03t_recalibrated | Calibrated A_r=1.366, 86,400 s production run |
| w03t_recal_dt | A_r recalibration sweep with D(T) enabled |
| w03t_chemlayers | chemistryLayers=5 speedup test |
| w03t_chemlayers_n2 | chemistryLayers=2 speedup test |

## How to Run

```bash
source /usr/lib/openfoam/openfoam2312/etc/bashrc
cd ~/scaleFoam/cases/w03t_paakkonen_turbulent
./Allclean && ./Allrun
python3 post.py
```

## Files

- `Allrun` / `Allclean` — run/clean scripts (two-phase strategy)
- `post.py` — acceptance criteria checks
- `plot_preliminary.py` — preliminary result plots
- `w03t_preliminary.png` — preliminary comparison figure
- `system/` — controlDict, fvSchemes, fvSolution for fluid/solid
- `constant/` — mesh, turbulence, thermophysical, species, PHREEQC input

## Validation ID

W-03t in project/VALIDATION.md
