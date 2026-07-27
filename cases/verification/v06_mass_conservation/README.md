# V-06: Mass Conservation Verification (PhreeqcRM Round-Trip)

## Purpose

Verifies that the PhreeqcRM SNIA coupling preserves species mass when no net
reaction occurs. Tests the pack/unpack cycle: OF (mol/m³) → PhreeqcRM (mol/L)
→ OF (mol/m³), including unit conversion, component mapping, and array indexing.

## Setup

- **Domain:** 1D channel, 1 m × 0.01 m × 0.01 m, 100 cells
- **Flow:** Uniform U = 0.01 m/s, frozenFlow = yes
- **Species:** Ca, C(4), Na, Cl (4 transported species)
- **Chemistry:** Synthetic hard water at calcite equilibrium (SI = 0)
- **BCs:** zeroGradient for all species (no inlet/outlet mass flux change)
- **Duration:** 10 s, dt = 1 s

## Expected Result

After PhreeqcRM initialization, the solution is at exact calcite equilibrium
(SI = 0). Transport of a uniform field with zeroGradient BCs produces no change.
Chemistry at equilibrium produces no change. Therefore all species concentrations
must remain constant to machine precision.

## Pass Criterion

- Concentration change per species: < 1e-10 mol/m³
- Total mass deviation: < 1e-12 mol
- SI_calcite = 0 at every timestep

## Results

**PASS** — All 4 species (Ca, C(4), Na, Cl) conserved to machine precision
across 10 timesteps. SI_calcite = [0, 0] at every step.

## Discussion of Results

### Why this test matters

The SNIA coupling performs two unit conversions per timestep: mol/m3 (OF)
to mol/L (PhreeqcRM) on the way in, and mol/L back to mol/m3 on the way
out. The conversion factor is 1/1000, applied cell-by-cell. Additionally,
PhreeqcRM's internal component ordering may differ from the OpenFOAM species
list — the component mapping (via phreeqcName in speciesProperties) must
correctly associate each OpenFOAM field with its PhreeqcRM component index.

A single indexing error, sign error, or off-by-one bug in the pack/unpack
arrays would produce a systematic drift in concentrations. This test catches
such errors by verifying that a solution already at equilibrium (SI = 0)
passes through the full SNIA cycle — pack, SetConcentrations, RunCells,
GetConcentrations, unpack — with zero change.

### What the results show

All four species (Ca, C(4), Na, Cl) are conserved to machine precision
(deviation < 1e-12 mol) across 10 complete chemistry cycles. The SI_calcite
field remains at exactly 0 at every timestep, confirming that PhreeqcRM
recognizes the solution as already at equilibrium and makes no adjustments.

The test uses zeroGradient boundary conditions so that transport of the
uniform field produces no change, isolating the chemistry pack/unpack cycle
as the sole potential source of error. With frozenFlow enabled, the velocity
and pressure fields are not re-solved, further reducing sources of numerical
noise.

### Limitations

This test does not exercise reactive chemistry — it only confirms the
round-trip conversion is lossless. The absence of reaction means it does not
test the accuracy of PhreeqcRM's equilibrium solver or the correct
extraction of selected output fields (SI, Omega, pH). Those capabilities are
tested in W-01 (reactive front) and V-07 (non-isothermal equilibrium).

## How to Run

```bash
./Allclean && ./Allrun
python3 plot.py
```

## Key Files

- `constant/fluid/speciesProperties` — Species definitions with PhreeqcRM mapping
- `constant/scaleFoam_chemistry.pqi` — PHREEQC equilibrium chemistry
- `conservationCheck_fluid.dat` — Per-timestep mass totals
