# S-04: Wall-Normal Mesh Sensitivity


## Purpose


Quantify the sensitivity of CaCO₃ deposition rate to wall-normal mesh
resolution. Tests whether the baseline mesh (Ny=80, dy₁=17 μm) is adequate
for transport-limited fouling predictions.

### What It Tests


- Concentration boundary layer resolution at Sc ≈ 700 (bulk) to ~120 (wall)
- Grid independence of the surface deposition rate
- With D(T) enabled (v0.10.0), Sct=0.7, chemistryLayers 5

## Configuration


**Base case:** w03t_recalibrated (Re=6000, q''=49 kW/m², A_r=1.366)

**Parametric variable:** Wall-normal cell count (Ny), keeping expansion ratio=50
and the 35%/30%/35% grading split constant.

| Mesh | Ny_fluid | dy₁ [μm] | a_v [1/m] | Cells in δ_m |
|------|----------|----------|-----------|--------------|
| coarse | 40 | 32.9 | 30,375 | ~2.9 |
| baseline | 80 | 17.1 | 58,540 | ~5.5 |
| fine | 160 | 8.7 | 115,004 | ~11 |

**Critical:** PARM(4) = a_v = 1/dy₁ in the .pqi file must be updated for each
mesh. The Allrun computes dy₁ analytically and writes the correct a_v.

## How to run


```
cd ~/scaleFoam/cases/s04_mesh_sensitivity
./Allclean && ./Allrun
python3 post.py
```

## Results


| Mesh | Rate [mol/m³/s] | Growth [μm/day] | SI_max | Δ from baseline |
|------|-----------------|------------------|--------|-----------------|
| coarse | 0.163 | 17.1 | 1.465 | +12% |
| baseline | 0.280 | 15.3 | 1.308 | — |
| fine | 0.549 | 15.2 | 1.269 | **−0.3%** |

**Note:** Volumetric rate (mol/m³/s) scales as 1/dy₁ by construction (a_v = 1/dy₁
in the PHREEQC RATES block). This is not a mesh convergence issue — it is the
correct conversion from surface rate [mol/m²/s] to volumetric rate [mol/m³/s].
The physically meaningful metric is the growth rate [μm/day] = surface
deposition rate.

### Acceptance Criteria


| # | Criterion | Result |
|---|-----------|--------|
| 1 | Growth rate change (baseline→fine) < 10% | **0.3% — PASS** |
| 2 | Monotonic convergence | **PASS** (17.1 → 15.3 → 15.2) |
| 3 | All runs physically reasonable | **PASS** |

**S-04: 3/3 CHECKS PASSED** (0.3% change baseline→fine)

Richardson extrapolation: p = 5.45, estimated exact rate = 15.2 μm/day,
GCI(fine) ≈ 0%.

## Discussion

### Key Finding: Baseline Mesh Is Grid-Independent


The baseline mesh (Ny=80, dy₁=17 μm, ~5.5 cells in δ_m) produces a growth
rate within 0.3% of the fine mesh (Ny=160, dy₁=8.7 μm, ~11 cells in δ_m).

The coarse mesh (Ny=40, dy₁=33 μm, ~3 cells in δ_m) overpredicts by 12%
because the wall-adjacent cell averages over too much of the concentration
boundary layer, seeing higher Ca concentration and thus higher Ω.

**Conclusion:** Ny=80 (dy₁≈17 μm, y⁺≈0.18) is sufficient for grid-independent
fouling rate predictions. No further mesh refinement needed.

## Status


S-04 in project/VALIDATION.md. Finding: the baseline mesh (Ny=80, dy1=17 um)
is grid-independent (within 0.3% of the fine Ny=160 mesh); the coarse Ny=40
mesh overpredicts by 12%. This is a heavy multi-mesh sweep (architecture
review D1.12a: "blockMeshDict regenerated per leg"); not re-run this pass,
existing results reviewed.

## Provenance


- `Allrun` / `Allclean` — run/clean scripts (computes dy₁ and a_v per mesh)
- `w03_fouling.pqi` — template .pqi (a_v replaced by Allrun)
- `speciesProperties.base` — template speciesProperties
- `constant.orig/` — physics files
- `post.py` — comparison script, generates 4-panel plot
- `s04_mesh_sensitivity.png` — comparison figure
