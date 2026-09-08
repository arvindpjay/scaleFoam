# V-08: Kinetic Precipitation Verification


## Purpose


Verify that scaleFoam's KINETICS coupling produces physically correct
kinetic calcite precipitation, accumulates scale at the fluid-solid
interface, and that the custom thermal resistance boundary condition
(`scaleResistanceCoupledMixed`) is active. This is the core verification
for Stage 4: two-way coupling where T drives chemistry and scale growth
modifies the thermal field.

### What It Tests


- PhreeqcRM KINETICS integration (Plummer et al. 1978 rate law from phreeqc.dat)
- Precipitation rate extraction via selected output (k_Calcite / KIN_Calcite)
- precipitationRate, calciteMoles, scaleThickness field computation
- Scale accumulation at mapped (coupled) fluid-solid patches
- scaleResistanceCoupledMixed BC reads scaleThickness and modifies KDelta

## Configuration


**Geometry:** 2D channel with solid substrate (identical to V-07)
- Fluid: 200 mm x 15 mm, 50 x 20 cells (two-segment grading, corrected 2026-09-02, A-28: `system/blockMeshDict:55` gives a wall-adjacent cell of 1.017 mm, the coarsest cell in its segment, not a fine near-wall cell; same grading law as V-05, see its README Notes for the derivation)
- Solid: 200 mm x 2 mm, 50 x 5 cells (SS 316L)

**Thermal:**
- Inlet T = 300 K (26.85 degC)
- Bottom wall heat flux q'' = 50,000 W/m2
- Produces T range ~24-65 degC across fluid domain

**Flow:**
- U_in = 0.01339 m/s (Re ~ 500, laminar)

**Chemistry:**
- 4 species: Ca 3.5, C(4) 5.88, Na 5.88, Cl 7.0 mmol/kgw
- KINETICS: Calcite with Plummer et al. rate law
- Boosted parameters for verification: PARM(1) = 1e7 cm2/mol, m0 = 1.0 mol
  (baseline would be PARM(1) = 2e4, m0 = 0.01; boosted ~8000x to produce
  measurable precipitation in 15 s)
- Calcite seed provides initial reactive surface area for rate evaluation

**Numerics:**
- dt = 0.02 s, endTime = 15 s (750 timesteps)
- 4 PhreeqcRM threads
- PIMPLE: 1 corrector, 1 non-orthogonal corrector

## How to run


```
cd ~/scaleFoam/cases/v08_kinetic_precipitation
./Allclean && ./Allrun
```

Note: requires `PHREEQCRM_DIR` and `LD_LIBRARY_PATH` set in the
environment before running (see ~/.bashrc).

## Results

### Acceptance Criteria


| # | Criterion | Pass Condition | Result |
|---|-----------|---------------|--------|
| 1 | Precipitation where SI > 0 | > 50% of supersaturated cells | 96% (95/99) — PASS |
| 2 | Rate near wall > bulk | mean rate_wall > rate_bulk | 0.081 > 0.015 (5.4x) — PASS |
| 3 | Scale thickness > 0 | max delta > 0 | 384 nm, all 50 wall cells — PASS |
| 4 | Ca consumed | mean Ca < inlet (3.5) | 2.75 mol/m3 (21.6% removed) — PASS |
| 5 | Calcite moles increase | mean(t=15) > mean(t=5) | 1001.6 > 1001.0 — PASS |

### Stage 5 Acceleration Regression Testing


V-08 served as the regression test bed for all Phase A acceleration features (Stage 5). The baseline configuration ($N_{couple} = 1$, SNIA, no threshold) provides the reference against which all accelerated configurations are compared.

### Runtime Parameters

All acceleration features are controlled via `system/controlDict`:

| Parameter | Default | Description |
|-----------|---------|-------------|
| `chemistryInterval` | `1` | Run PhreeqcRM every $N$ flow timesteps |
| `splittingMethod` | `SNIA` | Operator splitting: `SNIA` or `Strang` |
| `chemThreshold` | `0` | Relative concentration change threshold (0 = disabled) |

Frozen flow (`frozenFlow true` in `system/fluid/fvSolution` PIMPLE dict) is inherited from chtMultiRegionFoam but cannot be tested from $t = 0$ on V-08 — the velocity never develops from zero initial condition.

### Measured Results

| Configuration | Scale (nm) | Error | Ca removed | Clock (s) | Speedup |
|---|---|---|---|---|---|
| Baseline ($N = 1$, SNIA) | 384.0 | — | 21.57% | 193 | 1.0x |
| $N = 5$ | 380.3 | 0.97% | 21.72% | 69 | 2.8x |
| $N = 10$ | 374.0 | 2.6% | 22.08% | 46 | 4.3x |
| $N = 50$ | 341.6 | 10.7% | 22.26% | 32 | 6.4x |
| Strang, $N = 1$ | 385.1 | 0.3% | 21.51% | 206 | 0.94x |
| Strang, $N = 10$ | 374.1 | 2.6% | 22.06% | 46 | 4.3x |
| `chemThreshold = 1e-4` | 383.9 | 0.005% | — | 197 | 1.0x |
| Combined ($N = 10$ + Strang + cond) | 374.1 | 2.6% | — | 45 | 4.3x |

### Key Findings

1. **Chemistry interval ($N_{couple}$) provides the dominant speedup.** $N = 10$ gives 4.3x speedup with 2.6% error. The error scales with the coupling Damkohler number $Da_c = N \cdot \Delta t / \tau_{rxn}$. V-08 uses boosted kinetics ($\tau_{rxn} \sim 0.3$ s), so $N = 10$ gives $Da_c \approx 0.7$. With physical kinetics ($\tau_{rxn} \sim 300$ s), $N = 50$ would give $Da_c \approx 0.003$ — negligible error.

2. **Strang splitting matches SNIA within 0.3%** at the same $\Delta t$. The real benefit of Strang is expected at larger $\Delta t$ (S-01 study pending), where its $O(\Delta t^2)$ accuracy should allow larger chemistry intervals than SNIA's $O(\Delta t)$.

3. **Conditional chemistry provides no speedup** because PhreeqcRM has no cell-skipping API. `SetPrintChemistryMask` controls output only. The feature provides a diagnostic field (`chemistryActive`) showing 2-24% of cells are active at `chemThreshold = 1e-4`.

4. **Frozen flow from $t = 0$ fails** (negative Ca removal). Must enable only after flow reaches steady state (~50 timesteps). This is expected and correct behavior.

## Discussion


### What the plots show

**Cross-section at x = 100 mm (v08_cross_section.png):**

The most physically informative plot. At mid-channel where the thermal
boundary layer is fully developed:

- Temperature drops from 65 degC at the wall (y = 0) to 27 degC at the
  channel center, with the thermal boundary layer spanning ~4 mm.
- Precipitation rate mirrors the temperature profile: 0.045 mol/m3/s at
  the wall, dropping monotonically to effectively zero above y = 6 mm.
  The rate decays exponentially with distance from the wall, tracking the
  temperature gradient.

This is the key physical result: precipitation rate is strongly
correlated with local temperature. At 27 degC (channel center), the
solution is near equilibrium (SI ~ 0) and the rate is negligible. At
65 degC (wall), retrograde solubility drives SI to ~0.9 and the Plummer
rate law produces significant precipitation. The rate law correctly
captures the nonlinear T dependence through three parallel pathways
(k1, k2, k3), each with different activation energies.

**Axial profiles (v08_axial_profiles.png):**

Three panels show T(x), Ca(x), and precipitation rate(x) for near-wall
and centerline cells.

*Temperature (top):* Near-wall T rises rapidly from 33 to 65 degC in
the thermal entry region (x = 0-50 mm), then plateaus. Centerline
remains at ~27 degC throughout — the thermal boundary layer does not
penetrate to the center in this short channel.

*Ca (middle):* Both near-wall and centerline Ca show oscillations in
the entry region (x = 0-25 mm) before settling to steady values:
~2.1 mol/m3 near-wall and ~2.7 mol/m3 at centerline. The near-wall Ca
is lower because higher T drives more precipitation. The inlet value is
3.5 mol/m3, so 40% of Ca is removed near the wall vs 23% at center.

The entry-region oscillations deserve explanation. They arise from the
interplay of three effects:

1. **Thermal development:** Wall temperature climbs steeply in the first
   20 mm, so the local SI (and thus the kinetic rate) changes rapidly
   from cell to cell along x.
2. **SNIA splitting:** Transport and chemistry alternate each timestep.
   In the entry region where gradients are steepest, the operator
   splitting produces oscillatory artifacts: transport delivers fresh
   Ca from inlet, chemistry removes it via precipitation, the next
   transport step re-advects the modified field, etc.
3. **H/Charge drift:** As in V-07, the untransported H and Charge
   components drift from physical values over many timesteps. Near the
   inlet, cells have seen fewer chemistry steps and the drift is small.
   Further downstream, cumulative drift shifts the speciation, affecting
   the SI calculation and thus the kinetic rate.

Ca above the inlet concentration (up to 5.9 mol/m3 at some cells) is
evidence of the same calcite reservoir dissolution seen in V-07: cells
where drift-induced speciation shifts make the stored kinetic calcite
dissolve, releasing Ca. Unlike EQUILIBRIUM_PHASES, kinetic dissolution
is rate-limited, but with the boosted PARM(1) the rates are fast enough
to produce this effect.

*Precipitation rate (bottom):* Near-wall rate peaks at ~1.9 mol/m3/s
at x ~ 15 mm (where T has risen enough for significant supersaturation
but Ca has not yet been depleted), then decays to a steady ~0.04
mol/m3/s. Centerline rates oscillate between -1 and +1 mol/m3/s in the
entry region before settling to ~0. Negative rates indicate transient
dissolution in cells where the SNIA splitting temporarily undersaturates
the solution.

**Scale thickness (v08_scale_thickness.png):**

Scale thickness along the fluid-solid interface shows two distinct
regimes: a spike at x = 0-14 mm (peaking at 384 nm at x = 10 mm) and
a uniform baseline of ~48 nm for x > 22 mm.

The downstream baseline (~48 nm) represents genuine, physically
meaningful kinetic precipitation: all 40 cells from x = 22 to 198 mm
show nearly identical conditions (T ~ 65 degC, Ca ~ 2.15 mol/m3,
SI ~ 0.003, rate ~ 0.045 mol/m3/s). This is the correct behavior of
rate-limited precipitation at a heated wall.

The entry-region spike (328-384 nm) is **predominantly a numerical
artifact** of SNIA operator splitting combined with the one-way scale
accumulation logic. The evidence is in the wall-cell data at t = 15:

| x (mm) | T (degC) | Ca (mol/m3) | SI | rate (mol/m3/s) | scale (nm) |
|--------|----------|-------------|--------|-----------------|------------|
| 2 | 32.4 | 3.08 | +0.035 | +0.40 | 328 |
| 6 | 43.9 | 3.00 | -0.005 | **-0.51** | 356 |
| 10 | 52.5 | **5.00** | 0.000 | +0.15 | **384** |
| 14 | 57.7 | 2.26 | +0.159 | **+1.91** | 117 |
| 18 | 60.5 | 2.22 | +0.011 | +0.15 | 51 |
| 22+ | 62-65 | 2.15-2.20 | 0.002-0.003 | 0.04-0.05 | 47-49 |

Three problems are visible in the entry region:

1. **x = 6 mm has a negative rate** (-0.51 mol/m3/s, dissolution) but
   356 nm of accumulated scale. This cell was precipitating in earlier
   timesteps and is now dissolving — but dissolution does not reduce the
   wall deposit.

2. **x = 10 mm has Ca = 5.0 mol/m3** — well above the inlet value of
   3.5. The kinetic calcite reactant is dissolving back into solution,
   releasing Ca. Yet this cell has the peak scale thickness (384 nm).

3. **The spatial pattern alternates** (+, -, +, +) — a textbook SNIA
   spatial oscillation in the steep-gradient entry region, where
   transport and chemistry compete most intensely.

**Root cause: SNIA ratchet effect.** The `scaleAccumulation.H` code
only accumulates when `moles_precip > 0`:

```cpp
if (moles_precip > 0 && A_face > SMALL)
{
    scaleThick[cellI] += moles_precip * Vm_calcite / A_face;
}
```

In the entry region, SNIA splitting causes oscillating
precipitation/dissolution cycles across timesteps. Positive phases pump
up the scale thickness; negative phases (dissolution) do not reduce it.
This one-way gate acts as a ratchet, systematically inflating the
accumulated scale in regions with oscillating rates. Downstream, where
the solution is quasi-steady (no oscillations), the accumulation is
honest.

The one-way gate has some physical justification: once CaCO3 is
deposited as solid crystalline scale on the wall, it is not easily
re-dissolved by the adjacent fluid. However, the SNIA oscillations are
feeding it false positives — the oscillations themselves are numerical,
not physical.

The absolute thickness (~48 nm downstream in 15 s) is tiny — orders of
magnitude below what would produce measurable thermal resistance. This
is expected: the kinetic parameters are boosted 8000x for structural
verification, but even so, the simulation time (15 s) is far too short
for mm-scale deposits. Real scaling in water heaters develops over
hours to weeks.

**2D contours (v08_contours.png):**

The precipitation rate contour confirms the spatial pattern: highest
rates (dark colors) concentrated near the wall in the entry region
(x = 0-25 mm, y < 3 mm), with moderate rates along the rest of the
wall. The bulk channel (y > 5 mm) shows near-zero rates everywhere.

The temperature contour shows the expected thermal boundary layer
pattern: hot near the wall, cold in the bulk, with the boundary layer
thickening downstream.

### Comparison with V-07

V-07 used EQUILIBRIUM_PHASES (instantaneous equilibrium, SI forced to 0).
V-08 uses KINETICS (rate-limited, SI allowed to be nonzero). Key
differences:

| Feature | V-07 (Equilibrium) | V-08 (Kinetics) |
|---------|-------------------|-----------------|
| SI_calcite | 0 everywhere | [-12.1, 0.91] — rate-limited |
| Ca range | [0.14, 4.61] | [0.95, 5.87] |
| pH range | [8.96, 11.82] | [6.58, 11.93] |
| Rate information | None (instantaneous) | precipRate field available |
| Scale thickness | Not tracked | 0.05-0.38 um |

The wider SI range in V-08 is correct: kinetics allows the solution to
remain supersaturated (SI > 0) because precipitation is not
instantaneous. The wider pH range (reaching 6.58) reflects the H/Charge
drift interacting differently with the kinetic system than with
EQUILIBRIUM_PHASES.

### Thermal feedback magnitude

The scaleResistanceCoupledMixed BC reports:
```
max_delta = 3.84e-07 m, max_R = 2.56e-07 m2K/W
```

The base thermal resistance is approximately:
```
R_base ~ dy_cell / (2 * k_fluid) ~ 0.4e-3 / (2 * 0.6) = 3.3e-4 m2K/W
```

So R_scale / R_base ~ 0.08%. The scale is too thin to measurably affect
the temperature field. This is a structural verification — the BC is
active and computing the correct harmonic mean, but the physical effect
requires mm-scale deposits that develop over much longer simulations.

### Implications for later stages

1. **Realistic kinetics are slow.** With baseline parameters (PARM(1) =
   2e4, m0 = 0.01), precipitation rates would be 8000x lower than this
   test. Meaningful scale thickness (> 0.1 mm) requires simulation times
   of hours to days at physical parameters.

2. **H/Charge drift persists.** The entry-region oscillations and Ca
   above inlet values are symptoms of untransported H/Charge components.
   Adding H as a 5th transported species would mitigate this (planned as
   STAGE-4.X, deferred).

3. **SNIA ratchet inflates entry-region scale.** The one-way
   accumulation gate (`moles_precip > 0`) combined with SNIA oscillations
   produces artificially high scale thickness in steep-gradient regions.
   Mitigation options: transport H as a 5th species (reduces oscillations),
   use Strang splitting (reduces splitting error), or allow dissolution to
   erode the deposit. Validation cases (W-03, W-04) should use longer
   channels where the entry region is a small fraction of the domain.

4. **Thermal feedback requires long runs.** To close the feedback loop
   quantitatively (scale insulates wall, wall heats up, chemistry
   responds), simulations of O(1000) s or more are needed with physical
   parameters. Validation Stage 5 will address this.

## Status

V-08 in project/VALIDATION.md. **PASS**, 5/5 acceptance criteria (Results
table above). The Stage 5 acceleration regression table is a measurement
record, not a pass/fail gate: no threshold is stated for the speedup-vs-error
trade-off it reports. `0.orig/` is committed, so `./Allrun` is reproducible;
not re-run this pass (existing PASS results and Stage 5 table reviewed, not
regenerated). Solver commit not recorded at run time; branch `case-hygiene`,
reviewed 2026-09-02.

## Provenance


- `Allrun` / `Allclean` — run/clean scripts
- `constant/v08_kinetics.pqi` — KINETICS-based PHREEQC input (boosted)
- `constant/fluid/speciesProperties` — 4-species config with phreeqcInitialKinetics
- `post.py` — 5 acceptance criteria checks
- `plot.py` — cross-section, axial profiles, scale thickness, 2D contours
- `v08_cross_section.png` — precipitation rate and T across channel at x=100mm
- `v08_axial_profiles.png` — T, Ca, precipRate axial profiles (wall vs centerline)
- `v08_scale_thickness.png` — scale thickness along fluid-solid interface
- `v08_contours.png` — 2D precipitation rate and temperature contours
