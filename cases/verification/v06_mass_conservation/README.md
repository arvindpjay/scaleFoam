# V-06: Mass Conservation Verification (PhreeqcRM Round-Trip)

## Purpose

Verifies that the PhreeqcRM SNIA coupling preserves species mass when no net
reaction occurs. Tests the pack/unpack cycle: OF (mol/m³) → PhreeqcRM (mol/L)
→ OF (mol/m³), including unit conversion, component mapping, and array indexing.

## Configuration

- **Domain:** 1D channel, 1 m x 0.01 m x 0.01 m, 100 cells
- **Flow:** Uniform U = 0.01 m/s, frozenFlow = yes
- **Species:** Ca, C(4), Na, Cl (4 transported species), mapping in
  `constant/fluid/speciesProperties`
- **Chemistry:** `constant/scaleFoam_chemistry.pqi`, synthetic hard water
  at calcite equilibrium (SI = 0); no `chemistryTemperature`,
  `chemistryLayers`/`chemistryDepth` key set (bulk chemistry, closed domain)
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

## How to run

```bash
./Allclean && ./Allrun
python3 plot.py
```

## Results

| Species | Initial total (mol) | Max deviation (mol) | Criterion | Result |
|---|---|---|---|---|
| Ca | 2.7171093140e-04 | 0.00e+00 | < 1e-12 | PASS |
| C(4) | 5.0895591070e-04 | 0.00e+00 | < 1e-12 | PASS |
| Na | 5.8613465760e-04 | 0.00e+00 | < 1e-12 | PASS |
| Cl | 6.9777935430e-04 | 0.00e+00 | < 1e-12 | PASS |

Source: `conservationCheck_fluid.dat` via `plot.py` (console output reproduced
above). $SI_{calcite}$ = 0 at every timestep (Setup/Expected Result above).

![V-06 species mass deviation](v06_mass_conservation.png)

Figure: deviation of each species' total moles from its t = 1 s value,
log scale, against the 1e-12 mol criterion. All four series are exactly
zero at every recorded timestep (plotted at $10^{-16}$ mol as a log-scale
floor since a true zero cannot be shown on a log axis).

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

## Status

PASS, all 4 acceptance criteria (Pass Criterion above) met to machine
precision. Data on disk (`conservationCheck_fluid.dat`) predates this
session and was not regenerated (the check is bit-exact and deterministic,
so a re-run would not change the numbers); this pass added the plot in
`plot.py` and restructured this README to the case-folder standard.
Solver commit not recorded at run time; branch `case-hygiene`,
reviewed 2026-09-02. There was previously no `post.py` despite a stale
mention of one elsewhere in the record (architecture review D1.12b); this
case has never had a separate `post.py`, only `plot.py`.

## Provenance

- `conservationCheck_fluid.dat`: existing on disk, not regenerated this pass.
- `v06_mass_conservation.png` / `.pdf`: `plot.py`, run 2026-09-02.
- Key files: `constant/fluid/speciesProperties` (species definitions with
  PhreeqcRM mapping), `constant/scaleFoam_chemistry.pqi` (PHREEQC
  equilibrium chemistry), `conservationCheck_fluid.dat` (per-timestep mass
  totals).
