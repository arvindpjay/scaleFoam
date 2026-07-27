# W-04 Accelerated: foulingPseudoCFL Validation (ADR-033)

Validation of the adaptive fouling macro-stepping algorithm against the
unaccelerated W-04 CHT baseline.  Same physics, mesh, and parameters —
only the time-integration strategy differs.

## Case Setup

Identical to `../w04_cht/` (Pääkkönen 2D channel, CHT thermal feedback):

| Parameter | Value |
|-----------|-------|
| Geometry | 215 mm × 19 mm, 100 × 80 mesh |
| Re | 6000 |
| q'' | 49 kW/m² |
| A_r | 1.366 mol/(m² s) |
| Ea | 48 kJ/mol |
| n | 2 |
| kappaScale | 2.19 W/(m K) |
| chemistryInterval | 10 |
| chemistryLayers | 5 |
| frozenFlow | true (Phase 2) |

## foulingAcceleration Parameters

```
foulingAcceleration
{
    enabled             true;
    startTime           200;        // [s] macro-stepping begins after equilibration
    maxDeltaT           3600;       // [s] safety cap on macro-step
    maxDeltaScale       5e-6;       // [m] max thickness increment per step
    deltaRef            1e-6;       // [m] floor for fractional CFL criterion
    equilibrationSteps  200;        // micro-steps per equilibration cycle
    equilibrationTime   20;         // [s] max equilibration time per cycle
    writeInterval       21600;      // [s] output every 6 h of fouling time
    reportInterval      1;          // log every macro-step
    kappaScale          2.19;       // [W/(m·K)]
}
```

## Algorithm

Three-state machine in `scaleFoam.C` (ADR-033):

1. **NORMAL** (t = 0–200 s): Standard solver — flow development, chemistry, scale
   accumulation at physical rate.
2. **MACRO_READY**: Compute adaptive `dtFoul` from CFL criteria, advance scale
   thickness by `dtFoul`, write if scheduled, transition to EQUILIBRATING.
3. **EQUILIBRATING**: 200 micro-steps (20 s) of normal solver (T, C, SI update)
   with scale accumulation skipped.  Fast fields re-equilibrate to the new scale
   profile, then return to MACRO_READY.

CFL criteria (minimized across all wall faces):
- Absolute: `dtFoul <= maxDeltaScale / delta_dot`
- Fractional: `dtFoul <= 0.2 * max(delta, deltaRef) / delta_dot`

## Results

### Accuracy vs Baseline

| Time | Baseline delta_max | Accel delta_max | Error | Baseline T_max | Accel T_max | dT |
|------|-------------------|-----------------|-------|---------------|-------------|-----|
| 6 h  | 2.38 um | 2.38 um | -0.3% | 92.71 C | 92.51 C | 0.20 C |
| 12 h | 4.89 um | 4.87 um | -0.4% | 93.89 C | 93.59 C | 0.30 C |
| 18 h | 7.51 um | 7.47 um | -0.4% | 95.10 C | 94.80 C | 0.30 C |
| 24 h | 10.24 um | 10.20 um | -0.5% | 96.31 C | 96.01 C | 0.31 C |

All errors within 2% acceptance criterion.  Axial profiles overlap within line width.

### Performance

| Metric | Baseline | Accelerated |
|--------|----------|-------------|
| Wall-clock | ~10,400 s (2.9 h) | **81 s** |
| Speedup | — | **128x** |
| Timesteps | 864,000 | ~5,800 micro-steps |
| Macro-steps | — | 29 |
| dtFoul range | — | 1,826 – 3,600 s |

The CFL adapts from ~1,850 s (thin scale, fractional criterion) to 3,600 s
(maxDeltaT cap) as scale grows past ~1 um.

## Files

| File | Description |
|------|-------------|
| `system/controlDict` | foulingAcceleration sub-dictionary |
| `log.scaleFoam.accel` | Solver log |
| `foulingAcceleration.dat` | Macro-step log (step, time, dtFoul, maxDelta, maxRate) |
| `plot_accel_comparison.py` | Comparison plotting script (3 figures) |
| `w04_accel_axial_profiles.png` | Axial delta and T_wall at 6/12/18/24 h (accel vs baseline) |
| `w04_accel_time_evolution.png` | Time evolution + adaptive step size |
| `w04_accel_error_summary.png` | Error bars + axial error profile at 24 h |

## How to Run

```bash
# Requires completed W-04 baseline (../w04_cht/) for initial condition at t=5
source /usr/lib/openfoam/openfoam2312/etc/bashrc
cp -r ../w04_cht/5 .
scaleFoam > log.scaleFoam.accel 2>&1
python3 plot_accel_comparison.py
```

## Related

- **ADR-033**: Adaptive fouling macro-stepping over constant scaleMultiplier
- **STAGE-ACCELERATION.md**: Full design document with scientific basis
- **foulingPseudoCFL.H**: CFL computation header (`src/scaleFoam/fluid/`)
- **W-04 baseline**: `../w04_cht/`
