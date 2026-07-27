# S-06: Reaction Order Sensitivity

## Purpose

Quantify the sensitivity of CaCO₃ deposition rate to the reaction order
n in R = A_r exp(-Ea/RT) (Ω-1)^n. Tests n = 1.3, 2.0, 2.9 spanning the
Zuddas & Mucci (1998) range (5–70°C). Closes ADR-006 caveat (fixed n
approximation).

## What It Tests

- Effect of reaction order on deposition rate, scale thickness, and SI at wall
- Whether the constant-n=2 assumption is valid across the operating temperature
  range (wall T ≈ 30–92°C in W-03t)
- Whether transport limitation dampens the kinetic sensitivity
- All three n values within Pääkkönen ±47% uncertainty band

## Case Setup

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

## Results

| n | Rate [mol/m³/s] | Growth [μm/day] | SI_wall | Scale at 5000 s [μm] | Δ from n=2 |
|---|-----------------|------------------|---------|----------------------|------------|
| 1.3 | 0.1678 | 9.1 | 1.347 | 0.53 | −41% |
| 2.0 | 0.2802 | 15.3 | 1.308 | 0.88 | baseline |
| 2.9 | 0.3632 | 19.8 | 1.279 | 1.14 | +29% |

**Sensitivity ratio (n=2.9 / n=1.3): 2.16×**

Wall-clock time: ~15 min per n value, ~50 min total (sequential, 5,000 s production).

## Acceptance Criteria

| # | Criterion | Result |
|---|-----------|--------|
| 1 | All runs converge to steady-state rate | **PASS** |
| 2 | Growth rate increases monotonically with n | **PASS** |
| 3 | All runs physically reasonable (no negative rates/SI) | **PASS** |

**S-06: 3/3 CHECKS PASSED** (sensitivity ratio 2.16×)

## Key Finding: Moderate Sensitivity, Dampened by Transport

The 2.16× sensitivity ratio across the full Zuddas-Mucci range (n = 1.3–2.9)
represents a moderate effect. Higher n amplifies the kinetic driving force
(Ω-1)^n, but transport limitation (Da_mt = 5.8) prevents proportional rate
increase — faster kinetics deplete Ca²⁺ at the wall, reducing the effective
supersaturation.

**SI feedback:** Higher n → lower steady-state SI_wall (1.347 → 1.279),
confirming that the wall chemistry self-regulates. The kinetic rate increases
with n, but the thermodynamic driving force decreases in compensation.

**Pääkkönen comparison:**
- n=1.3: 9.1 μm/day (−68%, outside ±47% band)
- n=2.0: 15.3 μm/day (−47%, borderline)
- n=2.9: 19.8 μm/day (−32%, within ±47% band)

n=2.9 gives the closest match to Pääkkönen's experimental rate (29 μm/day),
consistent with their wall temperature (~65–92°C) falling in the upper range
of Zuddas & Mucci's data.

## ADR-006 Context

Zuddas & Mucci (1998) showed n varies from 1.3 (5°C) to 2.9 (70°C).
For a heated wall with spatial temperature variation (30–92°C in W-03t),
n is not truly constant. ADR-006 accepted fixed n=2 as a simplification,
requiring this sensitivity study to quantify the approximation error.

**Conclusion:** The 2.16× sensitivity is significant but bounded. The
fixed-n=2 approximation introduces up to ~40% rate error depending on
the effective wall temperature. For the Pääkkönen conditions (wall 65–92°C),
n ≈ 2.5–2.9 would be more appropriate. Temperature-dependent n could be
implemented as a PHREEQC BASIC interpolation but is not essential for the
current dissertation scope — the sensitivity is documented and bounded.

## How to Run

```
cd ~/scaleFoam/cases/s06_reaction_order
./Allclean && ./Allrun
python3 post.py
```

## Files

- `Allrun` / `Allclean` — run/clean scripts
- `w03_fouling.pqi` — base .pqi template (PARM(3) replaced by Allrun)
- `speciesProperties.base` — species and chemistry config
- `post.py` — comparison script, generates 4-panel plot
- `s06_reaction_order.png` — comparison figure
- `results/n_*/` — logs and final time directories per n value

## Sensitivity ID

S-06 in project/VALIDATION.md
