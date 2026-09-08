> **SUPERSEDED INTERPRETATION — ADR-067 (2026-09-01).** The comparison against Pääkkönen
> recorded below is wrong three ways, and the errors partly cancel: a Reynolds number transposed by
> 20× (the $Re = 12000$ point on Fig. 5 read as $Re = 6000$; the published $Re = 6000$ value is
> $7.40\times10^{-6}$ kg/m²s), a wet-layer basis compared against precipitated CaCO₃ (5.48×), and a
> run predating temperature-dependent diffusivity. **Measured agreement is 0.315×, not 0.79×.**
> The $q$ sensitivity is 1.43× modelled against 2.97× measured, not 1.43 against 1.44; the
> experimental half of that pair was fabricated. $Da_{mt}$ is a **lower bound of 6 to 21**; the
> value 5.8 must not be quoted. The run outputs below are the runs as executed and are left intact.
> See `w03t_matched_window/` for the corrected comparison.

# Pääkkönen Validation Suite

All validation cases based on the heated rectangular channel geometry of
Pääkkönen et al. (2015, 2016). Geometry: 2D channel, H = 19 mm, L_heated = 200 mm,
synthetic hard water (CaCO3 system).

Reference:
  Pääkkönen et al., Int. J. Heat Mass Transf. 97 (2016) 618-630.

## Case Index

| Directory | ID | Description | Re | q'' (kW/m²) | Status |
|-----------|----|-------------|---:|------------:|--------|
| [w03_isothermal](w03_isothermal/) | W-03 | Laminar isothermal baseline | — | — | DONE |
| [w03t_baseline](w03t_baseline/) | W-03t | Turbulent baseline (default kinetics) | 6000 | 49 | DONE |
| [w03t_recalibrated](w03t_recalibrated/) | W-03t | Production run, A_r = 1.366 | 6000 | 49 | DONE |
| [w03t_recal_dt](w03t_recal_dt/) | S-05 | A_r recalibration sweep with D(T) | 6000 | 49 | DONE |
| [w03t_chemlayers_n5](w03t_chemlayers_n5/) | S-02b | chemistryLayers N=5 (3.6× speedup) | 6000 | 49 | DONE |
| [w03t_chemlayers_n2](w03t_chemlayers_n2/) | S-02b | chemistryLayers N=2 (4.6× speedup) | 6000 | 49 | DONE |
| [w04_cht](w04_cht/) | W-04 | CHT with thermal feedback (86,405 s) | 6000 | 49 | DONE |
| [w04_accel](w04_accel/) | W-04a | foulingPseudoCFL validation (128× speedup) | 6000 | 49 | DONE |
| [w06_parametric_sweep/](w06_parametric_sweep/) | W-06 | Re + q'' parametric sweep (6 cases) | 6000–12000 | 49–62 | DONE |

## Calibration Baseline

The calibration target is the W-03t recalibrated case (Re = 6000, q'' = 49 kW/m²):
- A_r = 1.366 mol/(m²·s), Ea = 48 kJ/mol, n = 2
- Growth rate: 9.3 µm/day (dense calcite, ρ = 2710 kg/m³)
- Mass deposition rate: 0.292 × 10⁻⁶ kg/m²s
- Pääkkönen experimental: 0.370 × 10⁻⁶ kg/m²s → SF/EXP = 0.79× (within ±47% CI)

All W-06 parametric sweep cases use identical kinetic parameters (no refitting).

## Density Artefact (ADR-031)

scaleFoam tracks scale thickness using pure calcite density (ρ = 2710 kg/m³).
Pääkkönen reports deposit thickness using porous deposit density (ρ = 1104 kg/m³).
All cross-comparisons use **mass deposition rate** [kg/m²s] to avoid this artefact.

## Key Findings

1. **q'' sensitivity captured:** 1.44× (scaleFoam) vs 1.43× (Pääkkönen) for q'' = 49 → 62
2. **Re trend direction correct** but magnitude limited: deposition-only model has no removal term
3. **Transport-limited regime:** Da_mt = 6 to 21 (lower bound, ADR-067), Ca diffusion to wall limits deposition rate
4. **CHT self-acceleration:** +14.4% rate increase over 86,400 s (W-04), no Kern-Seaton asymptote
5. **foulingPseudoCFL (ADR-033):** Adaptive macro-stepping gives 128× speedup (81 s vs 2.9 h) with 0.4% error vs brute-force W-04 baseline

## Scripts

| File | Description |
|------|-------------|
| [scripts/phase_a_transport_diagnostics.py](scripts/phase_a_transport_diagnostics.py) | Analytical Da, Sh, transport ceiling analysis |
| [w06_parametric_sweep/scripts/](w06_parametric_sweep/scripts/) | W-06 plotting scripts (see sweep README) |
