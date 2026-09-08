# pm_matrix: the flux and calcium matrix

Track M2 of the Pääkkönen match programme (`project/goals/PAAKKONEN-MATCH-EXECUTION.md`,
ADR-094). Branch `pm-matrix`, worktree `~/scaleFoam-wt/pm-matrix`, from `master` at `8e294ab`
(track M0, `pm_anchor`, already merged). This plan is the work order: what runs, with which
parameters, and what has to be true at the end. Run-by-run record: `PROGRESS.md`.

## Purpose

Track M0 rebuilt the calibration anchor on the test section's own geometry and measured the absolute rate
and the velocity dependence at 49.3 kW/m² for two parameter sets. This track measures the two
targets M0 did not: the heat-flux dependence (T3) and the calcium dependence (T5), plus one
absolute-rate cross-check at the 2015 worked example's own operating point (T1a). Every leg reuses
M0's own case template, mesh, precursor and post-processing so the three tracks cannot drift apart.

## Targets

| id | target | measured value and bound | source |
|---|---|---|---|
| T3 | heat-flux dependence at 0.20 m/s, 49.3 → 61.8 kW/m² | rate ratio 2.97 (ADR-067); panels 50 / 52.5 / 59.2 / 62 kW/m² at Re 6000 | Pääkkönen 2016 Fig. 5; `writing/figures/data/paakkonen2016_fig5_digitised.csv` |
| T1a | absolute rate, the 2015 worked example: 0.267 m/s, 57.6 kW/m² | $5.6\times10^{-6} \pm 1.0\times10^{-6}$ kg/(m² s) wet ($1.02\times10^{-6}$ CaCO₃ basis) | Pääkkönen 2015 §4.1.2; 2012 Fig. 6 and Table 1 |
| T5 | calcium dependence at 0.20 m/s, 55 kW/m² | Ca²⁺ 2.0 / 3.4 / 4.8 mmol/L, fouling-resistance curves | Pääkkönen 2016 Fig. 8; `writing/figures/data/paakkonen2016_fig8_calcium.csv` |

Two parameter sets, reported side by side on every leg: the **declared calibration**
($E_a = 54000$ J/mol, ADR-065, $A_r = 1.366$ mol/(m² s), one fitted parameter) and the
**anchor-fitted calibration** ($E_a = 147700$ J/mol, $A_r = 3.6914\times10^{14}$ mol/(m² s), the
value M0 landed at 0.20 m/s on the base water and 49.3 kW/m², two fitted parameters).

## What is reused from M0, unmodified

- The mesh-study template, `../m1a_mesh_study/level2`.
- The wall-normal grading, $\Delta y_1 = 17.0824$ µm, $a_v = 58539.8$ 1/m, `chemistryDepth`
  114 µm, `kOmegaSST` low-Reynolds-number wall set, $Sc_t = 0.7$, Strang splitting,
  `chemistryInterval` 1, the four-term calcite line, transported excess H and O,
  `temperatureDependentD true`, frozen flow after 5 s, $\Delta t = 0.1$ s, $g = 0$, the plain
  coupled interface, $n = 2$.
- The 0.20 m/s inlet precursor, `../pm_anchor/precursor/oneside_v200`: every leg here runs at
  0.20 m/s except the T1a leg.
- The T1a leg runs at 0.27 m/s and reuses `../pm_anchor/precursor/oneside_v270`, 1.1 % above the
  worked example's literal 0.267 m/s and inside the test section's own $\pm 10$ % velocity uncertainty
  (`REBUILT-ANCHOR-SPEC.md` section 11); this keeps the leg on M0's own velocity grid instead of
  cutting a fifth precursor.
- The base water (Ca 3.40 mmol/L, pH 8.10 held, carbonate by charge balance), from
  `../pm_anchor/water/compositions.csv`.
- `pm_generate.py` here is `../pm_anchor/pm_generate.py` loaded and monkey-patched at four path
  constants (`HERE`, `PRECURSOR`, `WATER_CSV`, `SEED_CSV`); every writer function is M0's own,
  unmodified.
- `post.py`'s readers and metric window (605 to 1205 s) are imported the same way M0 imports them
  from `../m1a_mesh_study/post.py`.

## What is new here

- Two calcium waters, `ca20` (Ca 2.0 mmol/L) and `ca48` (Ca 4.8 mmol/L), built by
  `water/water_precursor.pqi` and `water/run_precursor.py`: the CaCl₂ charge scales with the
  calcium level ($\mathrm{Cl}^- = 2\,\mathrm{Ca}$), the NaHCO₃ dose stays at the recipe's 5.95
  mmol/kgw of Na and a nominal 5.95 of C(4), pH is held at the measured 8.10, and the carbonate is
  solved by charge balance — the same construction as M0's base water, applied at two more calcium
  levels. A third row, `ca34`, reproduces the base water exactly as a check (Ca 3.40 mmol/L is the
  recipe's own default) and is used for the middle calcium leg so that the three-point series
  shares one construction rule.
- Excess hydrogen and oxygen for `ca20` and `ca48`, seeded by `seed_excess.sh` (M0's own idiom,
  path-adjusted) from a first-pass case generated with the placeholder value.

## Case list, 14 legs

All at flux and water as stated, one heated wall, base water unless stated, 1205 s, rate read on
605 to 1205 s exactly as M0's `post.py` takes it.

| leg | $v$, m/s | flux, kW/m² | water | $E_a$, kJ/mol | $A_r$ |
|---|---|---|---|---|---|
| `q525_d54` / `q525_f147` | 0.20 | 52.5 | base | 54 / 147.7 | 1.366 / 3.6914e14 |
| `q592_d54` / `q592_f147` | 0.20 | 59.2 | base | 54 / 147.7 | 1.366 / 3.6914e14 |
| `q618_d54` / `q618_f147` | 0.20 | 61.8 | base | 54 / 147.7 | 1.366 / 3.6914e14 |
| `d54_v027_q576` / `f147_v027_q576` | 0.27 | 57.6 | base | 54 / 147.7 | 1.366 / 3.6914e14 |
| `ca20_d54` / `ca20_f147` | 0.20 | 55.0 | ca20 (Ca 2.0) | 54 / 147.7 | 1.366 / 3.6914e14 |
| `ca34_d54` / `ca34_f147` | 0.20 | 55.0 | ca34 (Ca 3.4) | 54 / 147.7 | 1.366 / 3.6914e14 |
| `ca48_d54` / `ca48_f147` | 0.20 | 55.0 | ca48 (Ca 4.8) | 54 / 147.7 | 1.366 / 3.6914e14 |

The 49.3 kW/m², 0.20 m/s, base-water row is cited directly from M0's `d54_v020` / `f147_v020`,
by case, commit and window in `target_table.csv`, per the programme's acceptance criterion.

## Sequencing

Water precursors (both new levels, seconds) → seed pass for `ca20` and `ca48` (about 1 minute
each) → regenerate every case with real seeds → fourteen production legs, two at once (the
machine is shared with tracks M1 and M4), detached, PID recorded, polled through the log.

## Post-processing

`post.py` (M0's readers and window, this track's own run list): rate on both bases, plate-mean /
deposit-weighted / maximum wall temperature, wall $\Omega$, calcium depletion, conservation, into
`results.csv`. Merged with M0's `results.csv` into `target_table.csv`: one row per target point,
with the measured value and bound, the declared-set value and ratio, the anchor-fitted value and
ratio, inside-or-outside the bound, case, commit, window and basis.

## Figures

`writing/figures/scripts/pm03_rate_vs_flux.py` — rate against heat flux at 0.20 m/s, the digitised
Fig. 5 points at Re 6000 (50, 52.5, 59.2, 62 kW/m² panels) with their bounds, both parameter sets,
M0's 49.3 kW/m² point included.

`writing/figures/scripts/pm04_rate_vs_calcium.py` — rate against calcium at 0.20 m/s, 55 kW/m²:
the measured fouling-resistance slopes (fit over their own linear window, converted to a wet mass
rate by $\lambda_f \rho_f = 0.97 \times 1100 = 1067$ (kg/m³)(W/(m K)) and to CaCO₃ basis by
$1/5.48$) against both parameter sets.

## Acceptance criteria

1. Conservation of every transported species, every leg, within 0.1 %.
2. The 49.3 kW/m², 0.20 m/s row of `target_table.csv` reproduces M0's `d54_v020` /
   `f147_v020` rates exactly (same case and commit, no re-run).
3. Both figures built, zero missing series.
4. Every number in the research repository carries its case, commit, window and basis.

## Cost

Fourteen production legs at 1205 s, M0's own timing (1,411 to 1,737 s each) at four PhreeqcRM
threads, two at once: seven batches, roughly 3.4 hours of wall clock. Two water precursors and two
seed passes, under 5 minutes total.
