# S-07: Scale Thermal Conductivity Sensitivity

## Purpose

Quantify the sensitivity of CaCO3 deposition rate to the scale layer
thermal conductivity (kappaScale) in the scaleResistanceCoupledMixed BC.
Tests kappaScale = 0.5, 1.0, 2.0 W/(mK) spanning porous/aragonite-rich
deposits to dense calcite. Quantifies ADR-007 (aragonite vs calcite
polymorph) impact on fouling rate via the thermal feedback mechanism.

## What It Tests

- Effect of scale conductivity on wall temperature rise and fouling rate
- Whether lower conductivity (more insulating scale) accelerates fouling
  through increased thermal resistance (R_scale = delta/kappaScale)
- Magnitude of the thermal feedback loop: lower kappa -> higher R_scale
  -> higher T_wall -> higher Omega -> faster precipitation
- Whether transport limitation dampens the thermal feedback sensitivity

## Case Setup

**Base case:** W-04 Paakkonen CHT (Re=6000, q''=49 kW/m2, A_r=1.366)

**Key settings:**
- scaleResistanceCoupledMixed BC (CHT thermal feedback active)
- D(T) enabled (`temperatureDependentD true`)
- chemistryLayers 5 (500/8000 cells)
- phreeqcThreads 4
- frozenFlow (shared Phase 1 flow field)
- 5,000 s production (rate stabilizes by ~100 s)
- dt=0.1, chemistryInterval=10

**Parametric variable:** kappaScale in scaleResistanceCoupledMixed BC

| Run | kappaScale [W/(mK)] | Physical meaning |
|-----|---------------------|------------------|
| kappa_0.5 | 0.5 | Porous or aragonite-rich deposit |
| kappa_1.0 | 1.0 | Mixed polymorph deposit |
| kappa_2.0 | 2.0 | Dense calcite (near baseline 2.19) |

**Literature context:**
- Pure calcite: ~2.19 W/(mK) (Robertson 1988)
- Aragonite: ~0.5-1.0 W/(mK) (estimated, porous microstructure)
- Industrial deposits: 0.5-2.5 W/(mK) (Bott 1995, depending on porosity)

## Results

| kappaScale [W/(mK)] | Rate [mol/m3/s] | Growth [um/day] | SI_wall | Scale at 5000 s [um] | T_wall_max [C] |
|---------------------|-----------------|------------------|---------|----------------------|----------------|
| 0.5 | 0.3169 | 17.3 | 1.315 | 0.94 | 92.7 |
| 1.0 | 0.2982 | 16.3 | 1.312 | 0.91 | 92.5 |
| 2.0 | 0.2891 | 15.8 | 1.310 | 0.90 | 92.4 |

**Sensitivity ratio (kappa=0.5 / kappa=2.0): 1.10x**

Wall-clock time: ~20 min per variant, ~60 min total (sequential, 5,000 s production).

## Acceptance Criteria

| # | Criterion | Result |
|---|-----------|--------|
| 1 | All runs converge to steady-state rate (CV < 5%) | **PASS** |
| 2 | Growth rate increases with decreasing kappaScale | **PASS** |
| 3 | All runs physically reasonable (no negative rates/SI) | **PASS** |

**S-07: 3/3 CHECKS PASSED** (sensitivity ratio 1.10x)

## Limitation: Thermal Feedback Requires Longer Simulation

The 1.10x sensitivity ratio at 5,000 s understates the true kappaScale
effect because the accumulated scale is only ~1 um thick. At this
thickness, the thermal resistance is negligible regardless of kappaScale:

    R_scale = delta / kappa = 1e-6 / 0.5 = 2e-6 m2K/W
    dT_scale = R_scale * q'' = 2e-6 * 49000 = 0.1 C

The 0.3 C temperature differential between kappa=0.5 and kappa=2.0
is too small for the thermal feedback loop to amplify meaningfully.

**The kappaScale sensitivity is inherently a long-duration effect.**
The thermal feedback loop (scale insulates wall -> T_wall rises ->
Omega increases -> faster fouling -> more scale) requires sufficient
scale thickness for R_scale to produce meaningful dT_wall. From W-04
(24 h, corrected 215 mm geometry, kappaScale=2.19), scale reached
10.24 um with +4.45 C wall temperature rise and +14.4%
self-acceleration. At 50+ um, the kappaScale effect would diverge
significantly across variants.

  NOTE (2026-09-01): this sentence previously read "~29 um ... and
  +18.7% self-acceleration". Both were wrong and came from different
  places than the +4.45 C beside them. 29 um/day is Paakkonen's
  EXPERIMENTAL rate, not a W-04 output; +18.7% is the superseded 75 mm
  run (Session 42). The corrected 215 mm run (Session 59) gives
  10.24 um and +14.4%, which is where +4.45 C already came from.
  See project/VALIDATION.md, W-04.

**Options to resolve this:**
1. Run S-07 at 86,400 s (24 h) — physically correct but ~3 h per variant
2. Implement adaptive scale-time acceleration (foulingPseudoCFL) — see
   stages/STAGE-ACCELERATION.md for design. Exploits the timescale
   separation (tau_chem ~ 100 s << tau_scale ~ 86,400 s) to advance
   the deposit with macro-timesteps while re-solving fast fields between
   steps. Estimated speedup: 100-1000x for long-duration fouling runs.

**Interpretation of current results:** At early times (t < 1 h),
kappaScale has minimal impact on instantaneous fouling rate. The
sensitivity emerges through cumulative thermal feedback over hours
to days. This is itself a useful finding — it means kappaScale
uncertainty does not significantly affect short-term rate predictions,
only long-term scale accumulation and thermal performance.

## ADR-007 Context

ADR-007 accepted kappaScale = 2.19 W/(mK) (pure calcite) as the
baseline, noting that aragonite or porous deposits could have
significantly lower conductivity. This sensitivity study quantifies
the approximation error: if the actual scale contains aragonite
(kappa ~ 0.5-1.0), how much does the growth rate change?

The mechanism is the thermal feedback loop:
1. Scale grows with thermal resistance R_scale = delta / kappaScale
2. Lower kappaScale -> higher R_scale for the same thickness
3. Higher R_scale -> higher wall temperature
4. Higher T_wall -> higher saturation ratio Omega
5. Higher Omega -> faster precipitation rate
6. Positive feedback under constant heat flux conditions

At 5,000 s this feedback is negligible (delta ~ 1 um). A 24 h or
longer simulation — or the foulingPseudoCFL acceleration method —
is needed to fully resolve the kappaScale sensitivity.

## How to Run

```
cd ~/scaleFoam/cases/s07_scale_conductivity
./Allclean && ./Allrun
python3 post.py
```

## Files

- `Allrun` / `Allclean` — run/clean scripts
- `w03_fouling.pqi` — PHREEQC input (same for all runs)
- `speciesProperties.base` — species and chemistry config
- `post.py` — comparison script, generates 4-panel plot
- `s07_scale_conductivity.png` — comparison figure
- `results/kappa_*/` — logs and final time directories per kappaScale

## Sensitivity ID

S-07 in project/VALIDATION.md
