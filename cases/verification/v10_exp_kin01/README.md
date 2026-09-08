# V-10: Experimental-Geometry Kinetics Matrix

No README existed for this case before this pass (architecture review
D1.12b: "no README; no pass/fail gate"). Written 2026-09-02 from the
existing `Allrun_single`, `Allrun_matrix`, `system/`, `v10_fouling.pqi`
and `matrix/v10_matrix_results.csv` on disk; no run was repeated to
produce this README.

## Purpose

Exercise the coupled CHT + kinetics solver on the experimental coupon
geometry (entry / coupon / exit channel with a heated coupon, matching the
planned beaker/channel hardware) across a Re x $T_{surface}$ matrix, ahead
of any comparison to measured data. This is a scoping and shakedown case,
not a validation case with a closed-form or experimental reference: no
acceptance criterion is defined for it in the project record, and none is
invented here.

## Configuration

- Geometry: entry 0-300 mm, coupon 300-380 mm (80 mm), exit 380-400 mm
  (20 mm), channel height 4 mm, 1 mm SS316L coupon solid below the coupon
  section only (`system/blockMeshDict`).
- Mesh: entry/coupon/exit fluid blocks each 40 cells wall-normal,
  `simpleGrading (1 30 1)` (150+80+10 = 240 cells streamwise); coupon solid
  80x3 cells. Base wall-normal first-cell height from the grading law:
  11.49 um (computed 2026-09-02 from `L=4mm, n=40, r=30`); the architecture
  review notes $a_v$ (PARM(4)) is recomputed per leg from
  `writeCellCentres`, so the exact first-cell height can differ slightly
  leg to leg.
- Boundary conditions: coupon surface `fixedValue` $T$ (not
  scale-resistance coupled; D1.12a), set per leg to 323/343/363 K
  (50/70/90 C).
- Chemistry: `v10_fouling.pqi`, `-parms 1.366 48000 2 80000` in the
  template ($A_r$ = 1.366 mol/(m2 s), $E_a$ = 48000 J/mol, $n$ = 2,
  $a_v$ = 80000 1/m in the template; per-leg $a_v$ is rewritten by
  `Allrun_matrix`); `foulingAcceleration` enabled (`system/controlDict`).
- `Allrun_single`: one leg (Re=400, $T_{surface}$=343 K). `Allrun_matrix`:
  the full 3x3 Re x $T_{surface}$ sweep (Re = 200/400/800,
  $T_{surface}$ = 50/70/90 C), `endTime 3605` s, `deltaT 0.05` s.

## How to run

```bash
source /usr/lib/openfoam/openfoam2312/etc/bashrc
./Allrun_single        # one leg
./Allrun_matrix         # full 9-leg matrix, writes matrix/v10_matrix_results.csv
python3 v10_matrix_postprocess.py
python3 v10_kl_recovery.py
```

## Results

| Re | $T_{surface}$ (C) | $U_{inlet}$ (m/s) | scale max (um) | scale mean (um) | Ca exit (mmol) | Ca depletion (%) | wall-clock (s) |
|---|---|---|---|---|---|---|---|
| 200 | 50 | 0.02229 | 0.794 | 0.598 | 3.499 | 0.0 | 56 |
| 200 | 70 | 0.02229 | 2.244 | 1.642 | 3.497 | 0.1 | 140 |
| 200 | 90 | 0.02229 | 4.815 | 3.581 | 3.495 | 0.2 | 164 |
| 400 | 50 | 0.04459 | 0.521 | 0.080 | 3.500 | 0.0 | 47 |
| 400 | 70 | 0.04459 | 1.446 | 0.190 | 3.500 | 0.0 | 59 |
| 400 | 90 | 0.04459 | 3.281 | 0.511 | 3.500 | 0.0 | 77 |
| 800 | 50 | 0.08917 | 0.602 | 0.129 | 3.500 | 0.0 | 50 |
| 800 | 70 | 0.08917 | 1.696 | 0.313 | 3.500 | 0.0 | 63 |
| 800 | 90 | 0.08917 | 3.809 | 0.797 | 3.500 | 0.0 | 84 |

Source: `matrix/v10_matrix_results.csv` (existing on disk, not regenerated
this pass).

Figures on disk (not regenerated this pass): `v10_full_channel.png`,
`v10_coupon_axial.png`, `v10_Ca_cross_profiles.png`, `v10_T_cross_profiles.png`,
`v10_conc_BL_growth.png`, `v10_diffusion_balance.png`, `v10_arrhenius.png`,
`v10_kl_plots.png`, `v10_kl_summary.png`, `v10_method_comparison.png`,
`v10_single_test.png`.

## Discussion

Scale thickness increases monotonically with $T_{surface}$ at fixed Re
(retrograde solubility: higher wall temperature raises $\Omega$), and Ca
depletion is negligible (under 0.2%) at every leg, consistent with a
dilute inlet condition rather than a closed or highly-converted system.
`v10_kl_recovery.py`'s stated purpose is to recover $A_r$, $E_a$, $n$ from
the simulated deposit data by the same Koutecky-Levich method an
experimentalist would use on real coupon data, and compare against the
known input (1.366, 48000, 2); its printed comparison was not re-run this
pass to quote in this README.

## Status

No acceptance criterion is defined for this case (architecture review
D1.12b, confirmed 2026-09-02: no README existed to define one, and none is
retrofitted here). It functions as a shakedown of the coupled solver on
the experimental geometry across 9 Re/T combinations, all of which
completed (wall-clock column above). Not re-run this pass. Solver commit
not recorded at run time; branch `case-hygiene`, reviewed 2026-09-02.

## Provenance

- `matrix/v10_matrix_results.csv`: written by `Allrun_matrix`, existing on
  disk, not regenerated this pass.
- Figures: `v10_matrix_postprocess.py`, `v10_kl_recovery.py`; not re-run
  this pass.
- This README: written 2026-09-02 from the files above; no prior README
  existed for this case.
- `Allrun` (wraps `Allrun_single`) and `Allclean`: added this pass; neither
  existed before under the standard name (there was no `Allclean` at all).
