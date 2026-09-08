# S-07 Long-Duration: kappaScale × chemistryTemperature Sensitivity


## Purpose


Full 86,400 s (24 h) sensitivity study combining scale thermal conductivity
(kappaScale) with the chemistry temperature model (ADR-026). Uses
foulingPseudoCFL acceleration (~260 s wall-clock per run).

Extends the original S-07 (5,000 s, Session 57: sensitivity 1.10×) to
long duration where cumulative thermal feedback becomes significant.

## Configuration

### Parameters


- **kappaScale:** 0.5, 1.0, 2.0 W/(mK) — porous/aragonite to dense calcite
- **chemistryTemperature:** `wall` (T under scale) / `surface` (T at deposit face)
- **Total runs:** 6 (3 × 2)

### Base Case


W-04 Paakkonen CHT: Re=6000, q''=49 kW/m², A_r=1.366, D(T) enabled,
chemistryLayers 5, phreeqcThreads 4, foulingPseudoCFL enabled.

## How to run

```bash
source /usr/lib/openfoam/openfoam2312/etc/bashrc
./Allrun
python3 post.py
```

## Results

### Results (86,400 s)


| κ [W/mK] | wall (µm) | surface (µm) | gap | ΔT_scale |
|---|---|---|---|---|
| 0.5 (porous) | 29.83 | 28.42 | 4.7% | ~2.9°C |
| 1.0 (mixed) | 23.55 | 23.03 | 2.2% | ~1.2°C |
| 2.0 (dense) | 19.48 | 19.29 | 0.9% | ~0.5°C |

**Sensitivity ratio (κ=0.5 / κ=2.0):**
- wall model: 1.53×
- surface model: 1.47×

## Discussion

### Key Findings


1. **kappaScale sensitivity is 1.53× at 24 h** — much larger than 1.10× at 5,000 s.
   Thermal feedback is a cumulative long-duration effect.
2. **Wall/surface gap scales inversely with κ** — lower conductivity = thicker thermal
   barrier = larger ΔT across scale = bigger difference between models.
3. **At κ=0.5 the gap is 4.7%** with ΔT ≈ 2.9°C — already material at 24 h.
   For multi-day runs the gap would grow further.
4. **Surface model consistently predicts less deposition** — it is the conservative
   lower bound as designed (ADR-026).

## Status

Sensitivity ratio 1.53x at 24 h (Results table above), not a pass/fail
acceptance test. Heavy case: 6 runs of 86400 s simulated time each
(`foulingPseudoCFL` acceleration, ~260 s wall-clock per run per the Purpose
note above); not re-run this pass. Solver commit not recorded; branch
`case-hygiene`, reviewed 2026-09-02.

**This case carries two different deposit conductivities and always has**
(found 2026-09-02, B-02). `constant/fluid/speciesProperties:47` sets
`kappaScale 2.0`, which the `chemistryTemperature surface` correction uses, while
`system/{fluid,solid}/changeDictionaryDict` and
`system/controlDict` set 2.19, which the boundary condition used. The results
above were therefore produced with the deposit conducting at 2.19 W/(m K) in the
thermal network and at 2.0 W/(m K) in the temperature handed to the rate law.
B-02 makes `speciesProperties` the one source of truth for the deposit basis, so
**the next run of this case will warn, name both entries, and use 2.0 W/(m K)
everywhere**, and its numbers will move. Decide which value the case means, and
set it in `speciesProperties`, before re-running. The case is on the A-12 list of
cases that must be re-run on the conserving interface in any event
(the research repository §4), and its
`chemistryTemperature surface` setting still carries the double correction that
note's §5 describes.

## Provenance

| File | Purpose |
|---|---|
| `Allrun` | Full 6-run sweep script |
| `post.py` | Post-processing: summary table + 2-panel plot |
| `s07_long_results.png` | Scale thickness evolution + wall vs surface bar chart |
| `conservationCheck_fluid.dat`, `foulingAcceleration.dat` | Per-step data from the run on disk |

Corrected 2026-09-02: this table previously listed a `results/` directory
of "per-run logs" that is not present on disk (`ls` finds none); removed
rather than left as a dangling claim.

### Related


- S-07 (original, 5,000 s): `../s07_scale_conductivity/`
- ADR-026: chemistryTemperature wall/surface model
- ADR-034: W-05 constant T_wall (completes 2×2 behavior matrix)
- ADR-007: aragonite vs calcite conductivity
