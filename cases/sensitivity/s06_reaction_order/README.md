# S-06: Reaction Order Sensitivity


## Purpose


Quantify the sensitivity of CaCO₃ deposition rate to the reaction order
n in R = A_r exp(-Ea/RT) (Ω-1)^n. Tests n = 1.3, 2.0, 2.9 spanning the
Zuddas & Mucci (1998) range (5–70°C). Closes ADR-006 caveat (fixed n
approximation).

### What It Tests


- Effect of reaction order on deposition rate, scale thickness, and SI at wall
- Whether the constant-n=2 assumption is valid across the operating temperature
  range (wall T ≈ 30–92°C in W-03t)
- Whether transport limitation dampens the kinetic sensitivity
- All three n values within Pääkkönen ±47% uncertainty band

## Configuration


**Base case:** w03t_recalibrated (Re=6000, q''=49 kW/m², A_r=1.366)

**Key settings:**
- D(T) enabled (`temperatureDependentD true`)
- chemistryLayers 5 (500/8000 cells)
- phreeqcThreads 4
- frozenFlow (shared Phase 1 flow field)
- 5,000 s production (rate stabilizes by ~100 s, no CHT)
- dt=0.1, chemistryInterval=10

**Parametric variable:** PARM(3) = n in w03_fouling.pqi

| Run | n | Source | Temperature range |
|-----|---|--------|-------------------|
| n_1.3 | 1.3 | Zuddas & Mucci (1998) | 5°C |
| n_2.0 | 2.0 | Nancollas & Reddy (1971) | 25°C (baseline) |
| n_2.9 | 2.9 | Zuddas & Mucci (1998) | 70°C |

## How to run


```
cd ~/scaleFoam/cases/s06_reaction_order
./Allclean && ./Allrun
python3 post.py
```

## Results


| n | Rate [mol/m³/s] | Growth [μm/day] | SI_wall | Scale at 5000 s [μm] | Δ from n=2 |
|---|-----------------|------------------|---------|----------------------|------------|
| 1.3 | 0.1678 | 9.1 | 1.347 | 0.53 | −41% |
| 2.0 | 0.2802 | 15.3 | 1.308 | 0.88 | baseline |
| 2.9 | 0.3632 | 19.8 | 1.279 | 1.14 | +29% |

**Sensitivity ratio (n=2.9 / n=1.3): 2.16×**

Wall-clock time: ~15 min per n value, ~50 min total (sequential, 5,000 s production).

### Acceptance Criteria


| # | Criterion | Result |
|---|-----------|--------|
| 1 | All runs converge to steady-state rate | **PASS** |
| 2 | Growth rate increases monotonically with n | **PASS** |
| 3 | All runs physically reasonable (no negative rates/SI) | **PASS** |

**S-06: 3/3 CHECKS PASSED** (sensitivity ratio 2.16×)

## Discussion

### Key Finding: Moderate Sensitivity, Dampened by Transport


The 2.16× sensitivity ratio across the full Zuddas-Mucci range (n = 1.3–2.9)
represents a moderate effect. Higher n amplifies the kinetic driving force
(Ω-1)^n, but transport limitation (Da_mt = 6 to 21 (lower bound)) prevents proportional rate
increase — faster kinetics deplete Ca²⁺ at the wall, reducing the effective
supersaturation.

**SI feedback:** Higher n → lower steady-state SI_wall (1.347 → 1.279),
confirming that the wall chemistry self-regulates. The kinetic rate increases
with n, but the thermodynamic driving force decreases in compensation.

**Pääkkönen comparison — BASIS CORRECTED 2026-09-01 (ADR-064).**

The comparison below previously ran on thickness against Pääkkönen's
29 μm/day. That is the dense-crystal-versus-porous-deposit comparison
**ADR-031 prohibits**: scaleFoam reports thickness at calcite density
(2710 kg/m³) while the Pääkkönen deposit is 59% porous (1104 kg/m³).
ADR-031 mandates a mass-deposition-rate basis. Converting the same
simulation output, mdot'' = deltadot * rho:

| n   | δ̇ (μm/day) | ṁ'' (1e-6 kg/m²s) | vs Pääkkönen | verdict |
|-----|------------|-------------------|--------------|---------|
| 1.3 | 9.1        | 0.285             | 0.77×        | inside  |
| 2.0 | 15.3       | 0.480             | 1.30×        | inside  |
| 2.9 | 19.8       | 0.621             | 1.68×        | OUTSIDE |

Pääkkönen: 29 μm/day at 1104 kg/m³ = 0.371e-6 kg/m²s, ±47% band
0.196–0.545.

**The ranking inverts.** On the mandated basis n=2.9 is the value the
data *rejects*, not the closest match. The prohibited basis made every n
look like an underprediction, so larger always looked better. The 2.16×
sensitivity ratio is unaffected — it is simulation-to-simulation.

### ADR-006 Context


Zuddas & Mucci (1998) showed n varies from 1.3 (5°C) to 2.9 (70°C).
For a heated wall with spatial temperature variation (30–92°C in W-03t),
n is not truly constant. ADR-006 accepted fixed n=2 as a simplification,
requiring this sensitivity study to quantify the approximation error.

**Conclusion (revised 2026-09-01, ADR-064):** The 2.16× sensitivity is
significant but bounded. **n stays fixed at 2**, and the earlier reading
that "n ≈ 2.5–2.9 would be more appropriate" is withdrawn — it rested on
the prohibited thickness basis corrected above.

Three reasons n is fixed rather than fitted:

1. **Regime.** Teng et al. (2000) put the spiral-growth to 2D-nucleation
   transition at Ω = 2.23. Every condition in this programme sits above
   it — closest approach 1.33× — so the rate law is applied wholly inside
   the mixed growth regime rather than across the mechanism change. The
   order used is an effective one for that regime.
2. **The two modern determinations for that regime bracket 2 from
   opposite sides**: Bergwerff & van Paassen (2021) recalculate the
   classical seeded-growth data to 1.77; Zuddas & Mucci (1998) give 2.9
   at 70°C. Sources that disagree in *direction* are a reason to state a
   value and report its sensitivity, not to calibrate one.
3. **A_r and n are confounded.** A_r = 1.366 was itself fitted at n = 2,
   so any change in n requires an A_r re-fit that invalidates every
   result currently in the proposal and in Chapters 5 and 6.

No dataset in the validation ladder can identify n. It is therefore a
stated assumption carrying the 2.16× band from this study, not a
calibrated parameter. Temperature-dependent n remains implementable as a
PHREEQC BASIC interpolation and remains out of scope.

## Status


S-06 in project/VALIDATION.md. Finding: 2.16x sensitivity ratio across
$n$ = 1.3-2.9 (Zuddas-Mucci range); on-disk configuration runs $n$ = 2.9
(architecture review D1.12a). $n$ is fixed at 2 by ADR-064 for the
production model; this case is a sensitivity study, not a calibration.
Not re-run this pass; existing data reviewed, not regenerated.

## Provenance


- `Allrun` / `Allclean` — run/clean scripts
- `w03_fouling.pqi` — base .pqi template (PARM(3) replaced by Allrun)
- `speciesProperties.base` — species and chemistry config
- `post.py` — comparison script, generates 4-panel plot
- `s06_reaction_order.png` — comparison figure
- `results/n_*/` — logs and final time directories per n value
