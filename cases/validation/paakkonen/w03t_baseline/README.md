# W-03t: Pääkkönen 2D Channel — Turbulent Baseline


## Purpose


Turbulent validation of scaleFoam against Pääkkönen et al. (2016) experimental conditions. This is the baseline turbulent case from which all subsequent W-03t variants (recalibrated, chemlayers, recal_dt) are derived.

### What It Tests


- kOmegaSST turbulence model at Re=6000 with y+ < 1
- Turbulent species diffusion (D_eff = D_mol + nu_t/Sc_t) added in v0.7.0
- Wall-only kinetics at Pääkkönen heat flux (49 kW/m²)
- Two-phase run strategy with frozen flow acceleration
- Baseline deposition rate before calibration (default PHREEQC kinetics)

## Configuration


| Parameter | Value |
|-----------|-------|
| Re | 6000 |
| q'' | 49 kW/m² |
| T_inlet | 303 K (30°C) |
| Channel length | 215 mm, heated over its whole length |
| Channel height | 19 mm (Pääkkönen thesis §3.4.1) |
| Mesh | 100 x 80 (8000 cells) |
| Wall y+ | 0.18 |
| Turbulence | kOmegaSST |
| Sct | 0.7 |
| Phase 1 | 0–5 s (full PIMPLE, flow + turbulence development) |
| Phase 2 | 5–86,400 s (frozen flow, energy + species only) |

## How to run


```bash
source /usr/lib/openfoam/openfoam2312/etc/bashrc
cd ~/scaleFoam/cases/w03t_paakkonen_turbulent
./Allclean && ./Allrun
python3 post.py
```

## Results


Phase 1 PASS (flow converged), Phase 2 PASS (default kinetics, 86,400 s).

This case uses default (uncalibrated) Plummer kinetics. The deposition rate is low because the default rate parameters do not match the Pääkkönen experimental rate. See `w03t_recalibrated/` for the calibrated version (A_r=1.366).

## Discussion

### Relationship to Other W-03t Cases


| Case | Description |
|------|-------------|
| **w03t_baseline** (this) | Baseline with default kinetics |
| w03t_recalibrated | Calibrated A_r=1.366, 86,400 s production run |
| w03t_recal_dt | A_r recalibration sweep with D(T) enabled |
| w03t_chemlayers_n5 | chemistryLayers=5 speedup test |
| w03t_chemlayers_n2 | chemistryLayers=2 speedup test |

Corrected 2026-09-02: this table previously named this case and the N=5
speedup case by their pre-rename directory names
(`w03t_paakkonen_turbulent`, `w03t_chemlayers`).

## Status


W-03t in project/VALIDATION.md. **PASS**: Phase 1 (flow converged),
Phase 2 (default kinetics, 86400 s). This is the uncalibrated baseline;
`w03t_recalibrated/` is the calibrated production case. Heavy 86400 s run;
not re-run this pass, existing data reviewed. Directory-name references
corrected 2026-09-02 (see Discussion). Solver commit not recorded; branch
`case-hygiene`.

## Provenance


- `Allrun` / `Allclean` — run/clean scripts (two-phase strategy)
- `post.py` — acceptance criteria checks
- `plot_preliminary.py` — preliminary result plots
- `w03t_preliminary.png` — preliminary comparison figure
- `system/` — controlDict, fvSchemes, fvSolution for fluid/solid
- `constant/` — mesh, turbulence, thermophysical, species, PHREEQC input
