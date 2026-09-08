# pm_matrix: the flux and calcium matrix

Track M2 of the Pääkkönen match programme (ADR-094). Specification and work order:
`IMPLEMENTATION-PLAN.md` beside this file. Run-by-run record: `PROGRESS.md`. Target table and
figures are built from `results.csv`, merged with track M0's own `../pm_anchor/results.csv`.

## Purpose

Track M0 rebuilt the calibration anchor on the test section's own geometry and measured the absolute rate
and the velocity dependence (targets T1b and T2) at 49.3 kW/m² for two parameter sets. This track
runs the two targets M0 did not measure — the heat-flux dependence (T3) and the calcium dependence
(T5) — plus one absolute-rate cross-check at the 2015 worked example's own operating point (T1a).
Every leg reuses M0's own case template, mesh, precursor and post-processing.

**5 September 2026, T3 re-based.** The heat-flux target was re-based to the test section's Re 8000 column
(0.27 m/s), mutually consistent with 2012 Fig. 9, with the Re 6000 column (0.20 m/s) kept as the
secondary comparison (`PAAKKONEN-MATCH-EXECUTION.md` section 2). The 49.3 kW/m² point at 0.27 m/s
already existed (`../pm_anchor/d54_v027` / `f147_v027`) and 57.6 kW/m² was already run here
(`d54_v027_q576` / `f147_v027_q576`); four legs were added to complete the 52.5 and 59.2 kW/m²
points at 0.27 m/s on both parameter sets.

## Geometry and mechanics

Identical to M0's rebuilt anchor: fluid $0 \le y \le 0.019$ m over a 2 mm AISI 316L solid, both
spanning $0 \le x \le 0.200$ m at 100 uniform axial cells, one heated wall, `kOmegaSST` low-Re wall
set, $Sc_t = 0.7$, `chemistryDepth` 114 µm, Strang splitting, the four-term calcite line,
transported excess H and O, `temperatureDependentD true`, frozen flow after 5 s, $\Delta t = 0.1$
s, $g = 0$, the plain coupled interface, $n = 2$. Most legs here run at 0.20 m/s, reusing M0's
`oneside_v200` inlet precursor; the T1a pair and the four T3-at-0.27-m/s legs run at 0.27 m/s and
reuse `oneside_v270` (1.1 % above the worked example's literal 0.267 m/s, inside the test section's own
$\pm 10$ % velocity uncertainty).

## Water

Three waters beyond M0's `base` (Ca 3.40 mmol/L): `ca20` and `ca48` at Ca 2.0 and 4.8 mmol/L, built
by the same construction rule as `base` — the CaCl₂ charge scales with the calcium level
($\mathrm{Cl}^- = 2\,\mathrm{Ca}$), NaHCO₃ stays at the recipe's 5.95 mmol/kgw of Na, pH is held at
the measured 8.10, and the carbonate is solved by charge balance. A `ca34` row reproduces `base`
exactly as a check (Ca 3.40 mmol/L is the recipe's own default) and is used for the middle calcium
leg.

| key | Ca, mmol/L | pH | total C(4), mmol/kgw | $SI_{calcite}$ | $\Omega$ |
|---|---|---|---|---|---|
| `ca20` | 2.0 | 8.1000 | 5.90748 | 1.1160 | 13.0627 |
| `ca34` | 3.4 | 8.1000 | 5.86112 | 1.3098 | 20.4062 |
| `ca48` | 4.8 | 8.1000 | 5.82096 | 1.4282 | 26.8037 |
| `base` | 3.4 | 8.1000 | 5.86112 | 1.3098 | 20.4062 |

`ca34` reproduces `base` to six figures on every transported total, confirming the two are the same
construction. The three calcium waters carry $\Omega$ rising with calcium (13.06, 20.41, 26.80),
since more calcium pulls more carbonate through the same charge balance at fixed pH.

## Case list, 18 legs

All one heated wall, 1205 s, rate read on 605 to 1205 s. Two parameter sets throughout: the
**declared calibration** ($E_a = 54000$ J/mol, ADR-065, $A_r = 1.366$ mol/(m² s)) and the
**anchor-fitted calibration** ($E_a = 147700$ J/mol, $A_r = 3.6914\times10^{14}$ mol/(m² s), the
value M0 landed at 0.20 m/s, base water, 49.3 kW/m²).

| leg | $v$, m/s | flux, kW/m² | water | rate, kg/(m² s) CaCO₃ | µm/day | plate-mean $T_w$, °C | $\Omega_w$ mean | Ca depletion |
|---|---|---|---|---|---|---|---|---|
| `q525_d54` | 0.20 | 52.5 | base | $1.78722\times10^{-7}$ | 5.698 | 66.690 | 16.837 | 4.37 % |
| `q525_f147` | 0.20 | 52.5 | base | $2.01295\times10^{-7}$ | 6.418 | 66.690 | 16.518 | 5.99 % |
| `q592_d54` | 0.20 | 59.2 | base | $2.26791\times10^{-7}$ | 7.231 | 71.391 | 16.596 | 5.32 % |
| `q592_f147` | 0.20 | 59.2 | base | $3.11330\times10^{-7}$ | 9.926 | 71.391 | 14.634 | 8.57 % |
| `q618_d54` | 0.20 | 61.8 | base | $2.48271\times10^{-7}$ | 7.915 | 73.216 | 16.502 | 5.73 % |
| `q618_f147` | 0.20 | 61.8 | base | $3.62758\times10^{-7}$ | 11.565 | 73.216 | 13.908 | 9.71 % |
| `d54_v027_q576` | 0.27 | 57.6 | base | $1.47303\times10^{-7}$ | 4.696 | 61.473 | 17.733 | 2.87 % |
| `f147_v027_q576` | 0.27 | 57.6 | base | $1.20129\times10^{-7}$ | 3.830 | 61.473 | 19.048 | 2.93 % |
| `q525_d54_v027` | 0.27 | 52.5 | base | $1.26205\times10^{-7}$ | 4.024 | 58.673 | 17.846 | 2.52 % |
| `q525_f147_v027` | 0.27 | 52.5 | base | $8.33773\times10^{-8}$ | 2.658 | 58.673 | 19.854 | 2.12 % |
| `q592_d54_v027` | 0.27 | 59.2 | base | $1.54530\times10^{-7}$ | 4.927 | 62.351 | 17.697 | 2.99 % |
| `q592_f147_v027` | 0.27 | 59.2 | base | $1.33793\times10^{-7}$ | 4.266 | 62.351 | 18.762 | 3.22 % |
| `ca20_d54` | 0.20 | 55.0 | ca20 (2.0) | $1.21679\times10^{-7}$ | 3.879 | 68.444 | 13.360 | 5.27 % |
| `ca20_f147` | 0.20 | 55.0 | ca20 (2.0) | $1.54306\times10^{-7}$ | 4.920 | 68.444 | 12.619 | 7.92 % |
| `ca34_d54` | 0.20 | 55.0 | ca34 (3.4) | $1.95494\times10^{-7}$ | 6.233 | 68.444 | 16.748 | 4.71 % |
| `ca34_f147` | 0.20 | 55.0 | ca34 (3.4) | $2.38705\times10^{-7}$ | 7.610 | 68.444 | 15.819 | 6.89 % |
| `ca48_d54` | 0.20 | 55.0 | ca48 (4.8) | $2.54043\times10^{-7}$ | 8.099 | 68.444 | 18.995 | 4.16 % |
| `ca48_f147` | 0.20 | 55.0 | ca48 (4.8) | $3.03924\times10^{-7}$ | 9.690 | 68.444 | 17.985 | 6.06 % |

The 49.3 kW/m², 0.20 m/s, base-water row is **not run here**: it is M0's `d54_v020` / `f147_v020`,
cited by case and commit in `target_table.csv`.

## Results against the targets

**T3, heat-flux dependence at 0.20 m/s (secondary).** The test section's own reported ratio between 49.3
and 61.8 kW/m² is 2.97 (ADR-067). The declared calibration gives 1.5607 and the anchor-fitted set
gives 2.2753 — closer, but both below the measured steepness. Against the individual panels at
Re 6000 (wet-layer basis, $10^{-6}$ kg/(m² s)): 49.3 kW/m² measured 7.40 (ratio 0.118 declared,
0.118 anchor-fitted); 52.5 measured 5.30 (0.185, 0.208); 59.2 measured 8.10 — the panel's primary
point, of two digitised points at Re 6000 (0.153, 0.211); 61.8 (the 62 kW/m² panel) measured
22.00, an outlier consistent with the Re-6000 outlier already found in T2 (0.062, 0.090). No flux
point lands inside its bound on either parameter set.

**T3, heat-flux dependence at 0.27 m/s (primary, re-based 5 September 2026).** The test section's Re 8000
column, mutually consistent with 2012 Fig. 9: 49.3 kW/m² measured $0.90 \pm 0.30$, 52.5 measured
$0.95 \pm 0.30$ (the smaller of two digitised points at this panel; the panel also carries
$1.80 \pm 0.90$), 59.2 measured $2.90 \pm 0.60$, all $\times 10^{-6}$ kg/(m² s) wet, measured ratio
59.2/49.3 = 3.2. Against the panels (wet-layer basis): 49.3 kW/m² declared 0.627 (ratio **0.696,
inside the bound**), anchor-fitted 0.357 (ratio 0.397, outside); 52.5 declared 0.692 (ratio
**0.728, inside the bound**), anchor-fitted 0.457 (ratio 0.481, outside); 59.2 declared 0.847
(ratio 0.292, outside), anchor-fitted 0.733 (ratio 0.253, outside). Rate ratio 59.2/49.3 kW/m² at
0.27 m/s: declared calibration **1.3512**, anchor-fitted **2.0537** — both short of the measured
3.2, in the same direction as the 0.20 m/s column's 1.5607 and 2.2753 against 2.97. Two of the
three points land inside their bound on the declared calibration (49.3 and 52.5 kW/m²) — the
first target this track hits at all — while the third (59.2 kW/m²) misses by the same margin the
0.20 m/s column already showed at its own highest flux.

**T1a, the worked example.** 0.27 m/s (literal 0.267), 57.6 kW/m², target $5.6\times10^{-6} \pm
1.0\times10^{-6}$ kg/(m² s) wet. Declared calibration: $8.072\times10^{-7}$ wet, ratio 0.144.
Anchor-fitted: $6.583\times10^{-7}$ wet, ratio 0.118 — lower than the declared set, because the
higher activation energy's steeper velocity fall-off dominates at 0.27 m/s. Neither is inside the
bound.

**T5, calcium dependence.** The measured fouling-resistance slopes (Fig. 8, fit over the full 0 to
5 h digitised range — the best-fitting window at every calcium level, see
`writing/figures/scripts/pm04_rate_vs_calcium.py`), converted to a wet mass rate by $\lambda_f
\rho_f = 1067$ and to CaCO₃ basis by $/5.48$: Ca 2.0 mmol/L, $1.539\times10^{-7}$ kg/(m² s);
Ca 3.4, $3.551\times10^{-7}$; Ca 4.8, $3.945\times10^{-7}$. Both parameter sets under-predict at
every level (declared: 0.79, 0.55, 0.64 of measured; anchor-fitted: 1.00, 0.67, 0.77). The measured
calcium exponent $d\ln(\text{rate})/d\ln(\text{Ca})$ is 1.118 across the three points; the declared
calibration gives 0.845 and the anchor-fitted set gives 0.778 — both shallower than the test section's own
dependence, though closer than the flux or worked-example targets.

Acceptance criterion 2 (the 49.3 kW/m², 0.20 m/s row reproduces M0's own rate): confirmed by
direct citation — see `target_table.csv` row T1b, `case = d54_v020` / `f147_v020`.

## Conservation

Every leg conserves calcium, carbon, sodium and chlorine to within 0.025 % over the whole run,
against the 0.1 % acceptance criterion, and every leg's linearity statistic is within 0.04 % of 1.

## Scripts

| file | what it does |
|---|---|
| `water/water_precursor.pqi`, `water/run_precursor.py` | the two new calcium waters and the `ca34` check |
| `seed_excess.sh` | reads the excess hydrogen and oxygen off PhreeqcRM's own equilibration, for `ca20` and `ca48` |
| `pm_generate.py` | M0's own generator, monkey-patched to this track's water table and output directory |
| `run_legs.sh` | launches a batch detached, with process identifiers recorded |
| `post.py` | every leg's rate on both bases, wall temperature bases, wall $\Omega$, calcium depletion, conservation |
| `build_target_table.py` | merges this track's `results.csv` with M0's into `target_table.csv` |

Figures: `writing/figures/scripts/pm03_rate_vs_flux.py` (two panels since 5 September 2026: (a)
0.20 m/s, Re 6000, secondary; (b) 0.27 m/s, Re 8000, primary) and `pm04_rate_vs_calcium.py` in the
PhdResearch repository, output to `writing/figures/out/`.

## Provenance

Every number carries its case, run directory, commit, metric window and wall-temperature basis in
`PROGRESS.md`, `results.csv` and `target_table.csv`. The rate is the slope of the plate-averaged
areal deposit between the endpoints of the 605 to 1205 s window, taken by `post.py`, which imports
the readers and the metric from `../m1a_mesh_study/post.py` exactly as M0's own `post.py` does.
