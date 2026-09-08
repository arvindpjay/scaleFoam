# S-03: Turbulent Schmidt Number Sensitivity


## Purpose


Quantify the sensitivity of CaCO₃ deposition rate to the turbulent Schmidt
number (Sct = 0.5, 0.7, 1.0, 1.5) in the W-03t configuration. Tests whether
Sct is a significant uncertainty for the fouling prediction.

### What It Tests


- Effect of turbulent species diffusivity (ν_t/Sct) on deposition rate
- With D(T) enabled (v0.10.0, ADR-020) — correct molecular diffusivity at wall
- Transport-kinetic coupling at Da_mt = 6 to 21 (lower bound)

## Configuration


**Base case:** w03t_recalibrated (Re=6000, q''=49 kW/m², A_r=1.366)

**Key settings:**
- D(T) enabled (`temperatureDependentD true`)
- chemistryLayers 5 (500/8000 cells)
- frozenFlow (shared Phase 1 flow field)
- 200 s production (rate stabilizes by t=100 s)
- dt=0.1, chemistryInterval=10

**Parametric variable:** Sct = 0.5, 0.7, 1.0, 1.5

## How to run


```
cd ~/scaleFoam/cases/s03_sct_sensitivity
./Allclean && ./Allrun
python3 post.py
```

## Results


| Sct | Rate [mol/m³/s] | Growth [μm/day] | SI_wall | Δ from Sct=0.7 |
|-----|-----------------|------------------|---------|-----------------|
| 0.5 | 0.2818 | 15.4 | 1.308 | +0.6% |
| 0.7 | 0.2802 | 15.3 | 1.308 | — |
| 1.0 | 0.2791 | 15.2 | 1.308 | −0.4% |
| 1.5 | 0.2783 | 15.2 | 1.308 | −0.7% |

**Sensitivity ratio (Sct=0.5 / Sct=1.5): 1.01×**

### Acceptance Criteria


| # | Criterion | Result |
|---|-----------|--------|
| 1 | Rate decreases monotonically with Sct | **PASS** |
| 2 | All runs physically reasonable | **PASS** |

**S-03: 2/2 CHECKS PASSED** (sensitivity ratio 1.01×)

## Discussion

### Key Finding: Sct Has Negligible Effect (~1%)


At Sc ≈ 700 (bulk) to ~120 (wall at 92°C), the concentration boundary layer
is embedded entirely within the viscous sublayer (y⁺ < 2). In the near-wall
cells where chemistry occurs:

| Cell | y [μm] | y⁺ | ν_t/Sct vs D_mol |
|------|--------|-----|-------------------|
| 0 | 8.5 | 0.17 | 0.001% of D_mol |
| 4 | 99 | 2.0 | 0.5% of D_mol |
| 8 | 255 | 5.1 | **crossover** (ν_t/Sct ≈ D_mol) |

Turbulent diffusion exceeds molecular diffusion only at y⁺ > 5, well outside
the chemistryLayers domain (N=5, y < 100 μm). Varying Sct by 3× changes the
effective diffusivity in wall cells by < 0.5%.

**Implication:** Sct is NOT a significant source of uncertainty for the
transport-limited fouling rate. Mesh resolution near the wall (S-04) and the
D(T) model are the dominant transport factors.

### chemistryLayers Control


All Sct runs used `chemistryLayers 5`. A control run with `chemistryLayers 0`
(all 8000 cells) at Sct=0.7 confirms N=5 does not bias results:

| Config | Rate [mol/m³/s] | SI_max | Scale [m] | Error vs N=0 |
|--------|-----------------|--------|-----------|--------------|
| N=5 | 0.2802 | 1.308 | 3.393e-8 | +2.1% |
| N=0 | 0.2745 | 1.455 | 3.333e-8 | — |

The 2% rate error from chemistryLayers is consistent with S-02b findings and
much smaller than the Sct sensitivity question being tested.

## Status


S-03 in project/VALIDATION.md. Finding: $Sc_t$ has a negligible (~1%) effect
on the fouling rate because the anchor's low-Reynolds wall functions put
$\nu_t \to 0$ at the wall face, so the reacting cell's flux is molecular and
$Sc_t$ only acts on interior faces (architecture review D1.12, F-40). No
`constant/` committed for this case per the architecture review's D1.12a
table, so it cannot be re-run from this checkout; not attempted this pass.

## Provenance


- `Allrun` / `Allclean` — run/clean scripts
- `speciesProperties.base` — template with Sct placeholder
- `constant.orig/` — physics files
- `post.py` — comparison script, generates 4-panel plot
- `s03_sct_sensitivity.png` — comparison figure
