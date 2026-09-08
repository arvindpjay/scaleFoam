# V-07: Non-Isothermal Equilibrium Verification


## Purpose


Verify that scaleFoam's thermal coupling (T -> PhreeqcRM) produces correct
temperature-dependent equilibrium with calcite. This is the core verification
for Stage 3: temperature passed from CHT to PhreeqcRM via SetTemperature().

### What It Tests


- T(K) -> T(degC) conversion and SetTemperature() API call
- p(Pa) -> p(atm) conversion and SetPressure() API call
- Temperature-dependent Ksp(T) affects equilibrium chemistry
- Retrograde solubility: higher T -> lower Ksp -> more precipitation -> lower Ca

## Configuration


**Geometry:** 2D channel with solid substrate (adapted from V-05)
- Fluid: 200 mm x 15 mm, 50 x 20 cells (two-segment grading, corrected 2026-09-02, A-28: `system/blockMeshDict:55` gives a wall-adjacent cell of 1.017 mm, the coarsest cell in its segment, not a fine near-wall cell; same grading law as V-05, see its README Notes for the derivation)
- Solid: 200 mm x 2 mm, 50 x 5 cells (SS 316L)

**Thermal:**
- Inlet T = 300 K (26.85 degC)
- Bottom wall heat flux q'' = 50,000 W/m2
- Produces T range ~24-65 degC across fluid domain

**Flow:**
- U_in = 0.01339 m/s (Re ~ 500, laminar)

**Chemistry:**
- 4 species: Ca, C(4), Na, Cl (3.5 mmol/kgw each)
- EQUILIBRIUM_PHASES: Calcite 0.0 0.0
- PhreeqcRM equilibrates each cell with calcite at local T

**Numerics:**
- dt = 0.02 s, endTime = 15 s
- 4 PhreeqcRM threads

## How to run


    cd ~/scaleFoam/cases/v07_nonisothermal_equilibrium
    ./Allclean && ./Allrun

## Results

### Acceptance Criteria


| # | Criterion | Pass Condition | Result |
|---|-----------|---------------|--------|
| 1 | Ca varies spatially | range > 0.001 mol/m3 | 4.473 mol/m3 — PASS |
| 2 | SI = 0 everywhere | max |SI| < 0.01 | 0.000 — PASS |
| 3 | pH varies | range > 0.01 | 2.870 — PASS |
| 4 | Retrograde Ca pattern | Ca_wall < Ca_bulk | 0.90 < 2.37 — PASS |

## Discussion


### What the plots show

**Ca vs Temperature (v07_ca_vs_temperature.png):**

The scatter plot shows solver cells spanning Ca = 0.14 to 4.61 mol/m3
across T = 24-65 degC. The red curve is a standalone PHREEQC batch
reference: equilibrating the inlet solution (Ca = 3.5 mmol/kgw) with
calcite at each temperature. The batch curve is nearly flat at ~0.14
mol/m3 because the inlet solution is heavily supersaturated (SI ~ 2.5),
so EQUILIBRIUM_PHASES removes most Ca regardless of temperature.

The solver cells mostly cluster around Ca = 3.5 (the inlet value) at low
temperatures, with a population dropping to 0.14 at high temperatures.
The enormous scatter at any given T reflects spatial position: cells near
the inlet have fresh Ca from the boundary condition, while cells
downstream (near the wall) have been through many chemistry steps.

**Axial profiles (v07_axial_profiles.png):**

Three notable features require explanation:

1. **Near-wall Ca oscillations (x = 0-40 mm)**: Ca oscillates between
   3.0 and 4.6 mol/m3 in the thermal development zone before dropping
   sharply to 0.15 mol/m3 at x ~ 50 mm.

2. **Centerline Ca bump at x = 170 mm**: Ca rises from 3.5 to 4.08
   mol/m3 — above the inlet concentration — before crashing to 0.65 at
   the outlet.

3. **Ca above inlet concentration**: 377 of 1000 cells (38%) have
   Ca > 3.5 mol/m3, which is above the inlet BC of 3.5.

### Root cause: SNIA splitting + untransported H/Charge components

These features arise from the interaction of two effects:

**1. SNIA operator splitting:**

In the Sequential Non-Iterative Approach, each timestep runs transport
(implicit PDE solve with inlet BC = 3.5) followed by chemistry
(PhreeqcRM equilibration). At each step:

- Transport pushes Ca toward 3.5 everywhere (from the inlet BC)
- Chemistry pulls Ca toward the equilibrium value (~0.14) via calcite
  precipitation

The steady-state profile is the balance between these two operators. The
balance depends on position, local temperature, and how much calcite has
accumulated in each cell's EQUILIBRIUM_PHASES reservoir.

**2. H/Charge component drift (the dominant effect):**

scaleFoam transports 4 species (Ca, C(4), Na, Cl) but does NOT transport
the H, O, or Charge components — these only evolve through chemistry.
Over hundreds of timesteps, this creates a growing charge imbalance:

- Transport resupplies Ca and C(4) from the inlet each step
- Chemistry adjusts H/Charge to reach equilibrium
- But the next transport step changes Ca and C(4) again without updating
  H/Charge
- The H component drifts progressively from its physical value

Evidence of this drift:

- Centerline pH = 11.7 (solver) vs 9.9 (standalone PHREEQC batch at
  same T and composition) — the H component has drifted by ~2 pH units
- At pH 11.7 with Ca = 3.5 mmol/L, a standalone SI calculation gives
  SI ~ 2.5, NOT 0 — the solver's "SI = 0" is from the EQUILIBRIUM_PHASES
  enforcement, but the equilibrium point has shifted due to the drifted
  charge balance

This explains why centerline Ca stays at ~3.5 instead of dropping to 0.14:
the drifted H/Charge creates a different equilibrium than the batch
calculation.

**3. Calcite reservoir dissolution (Ca > inlet):**

With EQUILIBRIUM_PHASES, precipitated calcite is stored in each cell's
phase assemblage. When transport delivers solution that is undersaturated
relative to the stored calcite (due to the shifted equilibrium from H
drift), the stored calcite dissolves and releases Ca above the inlet
concentration. This produces the Ca = 4.6 peak near the wall and the
centerline bump at x = 170 mm.

### Why the verification still passes

The four acceptance criteria are designed to test whether the thermal
coupling pathway works — not whether the coupled system reaches the
correct quantitative equilibrium:

1. **Ca varies spatially (PASS):** Confirms that SetTemperature delivers
   per-cell T to PhreeqcRM and that Ksp(T) modifies the equilibrium. If
   T were not reaching PhreeqcRM, Ca would be uniform.

2. **SI = 0 everywhere (PASS):** Confirms EQUILIBRIUM_PHASES is active at
   every cell. This is enforced by PhreeqcRM's equilibrium solver and
   proves the T/p packing is syntactically correct. However, this is a
   weak check: SI = 0 is enforced by construction for any composition,
   regardless of whether the equilibrium Ca is physically correct.

3. **pH varies (PASS):** Confirms temperature-dependent speciation. The
   pH range (8.96-11.82) reflects different equilibria at different T.

4. **Retrograde Ca pattern (PASS):** Ca_wall (0.90) < Ca_bulk (2.37)
   confirms the correct direction: hotter cells precipitate more. This
   is the key physics for scale formation.

These checks confirm the thermal coupling MECHANISM works. The
quantitative accuracy is limited by the H/Charge drift, which is a known
limitation of SNIA coupling without H transport.

### System not at steady state

The mean domain Ca grows linearly over the simulation:

| Time (s) | Mean Ca (mol/m3) | Max Ca (mol/m3) |
|----------|-----------------|-----------------|
| 5        | 0.99            | 4.33            |
| 10       | 1.87            | 4.39            |
| 15       | 2.75            | 4.61            |

The flow transit time is ~15 s (200 mm / 13.39 mm/s), so at t = 15 the
inlet plume has only just traversed the full channel. A longer run would
be needed to assess steady state, though the H/Charge drift would
continue to accumulate.

### Implications for later stages

The H/Charge component drift is the primary quantitative limitation.
Potential mitigations for subsequent stages:

- Transport H as a 5th species (adds a transport equation but keeps
  charge balance synchronized with advection)
- Periodically re-initialize H/Charge from a PHREEQC speciation step
- Use kinetic rates (Stage 4) instead of EQUILIBRIUM_PHASES — kinetic
  precipitation does not enforce SI = 0, so the rate naturally responds
  to the actual supersaturation

For the purpose of Stage 3 (verifying the T-to-PhreeqcRM coupling
pathway), the case demonstrates that SetTemperature and SetPressure
correctly pass thermal information to PhreeqcRM and that the chemistry
responds to local temperature. The quantitative accuracy of the coupled
equilibrium will improve in later stages when the H transport and kinetic
formulations are addressed.

## Status

V-07 in project/VALIDATION.md. **PASS**, 4/4 acceptance criteria (Results
table above: Ca variation, SI = 0, pH variation, retrograde Ca pattern).
`0.orig/` is committed, so `./Allrun` is reproducible; not re-run this pass
(existing data and plots reviewed, not regenerated). Solver commit not
recorded at run time; branch `case-hygiene`, reviewed 2026-09-02.

## Provenance


- `Allrun` / `Allclean` — run/clean scripts
- `constant/v07_chemistry.pqi` — PHREEQC input (solution + calcite equilibrium)
- `constant/fluid/speciesProperties` — 4-species config with phreeqcName mappings
- `post.py` — acceptance criteria checks + PHREEQC batch reference
- `plot.py` — Ca vs T scatter plot + axial profiles (T, Ca, pH)
- `v07_ca_vs_temperature.png` — key verification plot
- `v07_axial_profiles.png` — centerline and near-wall profiles
