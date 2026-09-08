# pm_anchor: the rebuilt Pääkkönen calibration anchor

Track M0 of the Pääkkönen match programme. Branch `pm-anchor`, worktree
`~/scaleFoam-wt/pm-anchor`, from `master` at `31b4c8f`.

The full specification, with every source and every piece of arithmetic, is
`the rebuilt-anchor specification` in the PhdResearch repository. This plan is the
work order: what runs, with which parameters, and what has to be true at the end.

## Purpose

The calibration anchor as it has stood since W-03t departs from Pääkkönen's test section on four counts,
established by the audit of 5 September: the inlet runs 0.127 m/s at a nominal Reynolds number of
6000 where the test section ran 0.18 m/s at that label, because the number was defined on twice the
channel height where the test section's papers use the duct diameter; the heat flux covers the whole
215 mm bottom face while every mesh comment says "15 mm unheated inlet + 200 mm heated", against
the test section's 200 mm plate after a 540 mm approach; the water carries the recipe's 5.95 mmol/kgw of
carbonate closed to air where the test section's water is reported at 5.14 mmol/L; and one wall is heated
where the test section carries heaters in both plates. Every agreement figure in the record was measured
against that geometry.

This case rebuilds the anchor on the test section as its own papers describe it and re-measures the
absolute rate and the velocity dependence on it, for two parameter sets reported side by side.

## Targets

| id | target | measured value and bound | source |
|---|---|---|---|
| T1 | absolute rate at 0.18 m/s and 49.3 kW/m² | $7.40\times10^{-6}$ kg/(m² s) wet layer $\pm 15$ %, that is $1.3468\times10^{-6}$ on the CaCO₃ basis, 42.9 µm/day of dense calcite | P2016 Fig. 5, 50 kW/m² panel; ADR-067 conversion 5.48 |
| T2 | velocity dependence, 0.18 to 0.35 m/s at 49.3 kW/m² | ratio 0.054; points 7.40, 0.90, 0.65, 0.40 $\times10^{-6}$ kg/(m² s) | P2016 Fig. 5; `writing/figures/data/paakkonen2016_fig5_digitised.csv` |

Level 2's own figures, for comparison: rate $2.8764\times10^{-7}$ kg/(m² s), 9.17 µm/day, 0.2136
of T1; velocity ratio 0.058 at 147.7 kJ/mol and about 0.36 at 54 kJ/mol, both on the old geometry.

Two parameter sets are reported side by side for every number, with the count of fitted parameters
beside each:

- **the declared calibration**, $E_a = 54000$ J/mol from Turner and Smith (ADR-065) with
  $A_r = 1.366$ mol/(m² s) held by ADR-086 — one fitted parameter;
- **the anchor-fitted calibration**, $E_a = 147700$ J/mol and $A_r = 4.9520\times10^{13}$
  mol/(m² s) — two fitted parameters, the class Pääkkönen 2016 and Wang 2024 use.

Neither is hidden behind the other, and the declared calibration is not replaced before the
candidacy examination.

## Geometry and mechanics

- Fluid $0 \le y \le 0.019$ m, solid $-0.002 \le y \le 0$ m of AISI 316L, both over
  $0 \le x \le 0.200$ m at 100 uniform axial cells. One cell in the span, `frontAndBack` empty.
- Wall-normal grading unchanged from level 2: three segments at fractions 0.35, 0.30, 0.35 with
  30, 20, 30 cells and expansions 50, 1, 0.02, giving $\Delta y_1 = 17.0824$ µm and
  $a_v = 58539.8$ 1/m. $N_y = 80$, fluid 8,000 cells.
- Symmetry variant: fluid $0 \le y \le 0.0095$ m, top boundary `symmetryPlane`, wall segment held
  byte-identical at fractions 0.700 and 0.300 with 30 and 3 cells and expansions 50 and 1, so
  $\Delta y_1$ and $a_v$ do not move. $N_y = 33$, fluid 3,300 cells.
- Heat flux 49.3 kW/m² on the whole outer face of the solid over the 200 mm, adiabatic elsewhere.
- Inlet: the fully developed turbulent profile from a streamwise-periodic `simpleFoam` precursor
  on the same wall-normal mesh, one per velocity per channel configuration, written cell by cell
  as `U`, `k`, `omega` and `nut`. Inlet temperature uniform 303 K, so the thermal layer starts at
  the plate leading edge, which is what the test section does. Inlet turbulence quantities for the
  precursor from the same rule level 2 used, on the test section's $D_h = 30$ mm: $I = 5$ %,
  $k = 1.5(IU)^2$, $\ell = 0.07 D_h$, $\omega = \sqrt{k}/(C_\mu^{1/4}\ell)$.
- Everything else as level 2: `kOmegaSST` with the low-Reynolds-number wall set, $Sc_t = 0.7$,
  `chemistryDepth` 114 µm, Strang splitting with `chemistryInterval` 1, the four-term calcite line
  of `chemistry/phreeqc.dat`, transported `C_Hex` and `C_Oex`, `temperatureDependentD true`,
  frozen flow after the 5 s development phase, $\Delta t = 0.1$ s, $g = 0$, the plain coupled
  thermal interface with no deposit feedback, $n = 2$.

## Water

Equilibrated by the PHREEQC precursor in `water/`, then transported closed. Three constructions
are computed; the specification section 2 states which is the base and why, and open question Q1
puts the choice to the orchestrator.

| key | construction | total C(4), mmol/kgw | pH | $\Omega$ |
|---|---|---|---|---|
| `closed` | recipe closed to air, pH by charge balance (level 2's water) | 5.9500 | 7.9401 | 14.497 |
| `openair` | alkalinity 5.95 held, equilibrated with CO₂(g) at $10^{-3.5}$ atm | 5.1335 | 8.9307 | 94.397 |
| `ph816` | pH held at the 2015 calculated 8.16, carbonate by charge balance | 5.8266 | 8.1600 | 23.143 |

The test section reports 5.14 mmol/L and a calculated pH of 8.16 against a measured 8.1. The open-air
construction reproduces the carbonate to 0.1 % and misses the measured pH by 0.83 units; the
closed recipe reproduces the measured pH to 0.16 units and carries 16 % more carbonate. The three
statements in the source are mutually inconsistent, and the driving force
$\left(\Omega - 1\right)^2$ differs by 47.9 times between the two ends, so a dedicated leg
measures the choice.

`C_Hex` and `C_Oex` are read off PhreeqcRM's own initial equilibration by `seed_excess.sh`, the
mesh study's script with the case path changed, following `w03t_reanchor_c`.

## Case list

Flux 49.3 kW/m², order 2, 1205 s, four PhreeqcRM threads throughout unless a row says otherwise.

| run | $U$, m/s | test section label | $E_a$, J/mol | $A_r$, mol/(m² s) | heating | water | end time | note |
|---|---|---|---|---|---|---|---|---|
| `flow_v018` | 0.18 | 6000 | chemistry off | — | one wall | base | 60 s | flow and heat check |
| `d54_v018` | 0.18 | 6000 | 54000 | 1.366 | one wall | base | 1205 s | smoke leg, run alone first |
| `d54_v024` | 0.24 | 8000 | 54000 | 1.366 | one wall | base | 1205 s | |
| `d54_v029` | 0.29 | 9700 | 54000 | 1.366 | one wall | base | 1205 s | |
| `d54_v035` | 0.35 | 11700 | 54000 | 1.366 | one wall | base | 1205 s | |
| `f147_v018` | 0.18 | 6000 | 147700 | 4.9520e13 | one wall | base | 1205 s | see Q2 |
| `f147_v024` | 0.24 | 8000 | 147700 | 4.9520e13 | one wall | base | 1205 s | |
| `f147_v029` | 0.29 | 9700 | 147700 | 4.9520e13 | one wall | base | 1205 s | |
| `f147_v035` | 0.35 | 11700 | 147700 | 4.9520e13 | one wall | base | 1205 s | |
| `sym54_v018` | 0.18 | 6000 | 54000 | 1.366 | symmetry | base | 1205 s | heating bound |
| `sym54_v024` | 0.24 | 8000 | 54000 | 1.366 | symmetry | base | 1205 s | |
| `sym54_v029` | 0.29 | 9700 | 54000 | 1.366 | symmetry | base | 1205 s | |
| `sym54_v035` | 0.35 | 11700 | 54000 | 1.366 | symmetry | base | 1205 s | |
| `w2_v018` | 0.18 | 6000 | 54000 | 1.366 | one wall | the other construction | 1205 s | water bound |
| `oldgeom_ref` | 0.127 | 6000 (old basis) | 54000 | 1.366 | one wall | level 2's own | 1205 s | level 2 copied unmodified |

Fifteen solver runs: thirteen measurement legs, the water bound leg and the excess-seed pass, plus
the chemistry-off flow check and eight `simpleFoam` precursors.

`oldgeom_ref` is `m1a_mesh_study/level2` copied without modification and run under this worktree's
binary. It ties the rebuilt numbers to the published record and detects any drift in the binary.

## Sequence

1. Build the solver into this worktree's own `bin/`. Never write to the shared binary.
2. `water/reader_db.py`, then `water/run_precursor.py`. Both are already run; `compositions.csv`
   is in place.
3. `pm_generate.py` writes every run directory. Commit the generated dictionaries before any run.
4. Eight precursors, seconds each. Their converged outlet profiles are written into the inlet
   entries by `pm_generate.py --inlet-from`.
5. `seed_excess.sh` for each water construction in use, about a minute each.
6. `flow_v018`, 8 to 12 minutes, with the bands below declared before it starts.
7. `d54_v018` alone, inspected before anything else launches.
8. The remaining twelve legs, five at a time, three batches.
9. `post.py` writes `results.csv`; `plot.py` writes `pm02_rate_vs_velocity`.
10. README, PROGRESS and the evidence note the research repository.

Every run over a few minutes is launched detached, `setsid nohup <cmd> > log 2>&1 < /dev/null &
disown`, with its process identifier recorded in the case folder and watched by polling the log.
Kill only a process identifier this track started; never by name.

## Bands for the flow check, declared before it runs

On the domain's own $D_h = 2H = 0.038$ m at 0.18 m/s, $Re = 8516$, $Pr = 5.431$: Petukhov Darcy
friction factor 0.03295, Blasius 0.03290, Fanning $C_f$ 0.00824, wall shear 0.1329 Pa, friction
velocity 0.01155 m/s, Gnielinski $Nu_{fd}$ 62.19, Dittus-Boelter 63.08, $h$ 1008 W/(m² K), fully
developed wall-to-bulk difference 48.9 K.

| quantity | band |
|---|---|
| plate-mean wall temperature | 60 to 75 °C |
| maximum wall temperature | below 87 °C |
| $y^+$ maximum | below 1 |
| bulk temperature rise inlet to outlet | within 5 % of 0.692 K |

Level 2's plate mean is 81.9 °C at 0.127 m/s with a maximum of 91.67 °C, where its fully developed
estimate is 98.4 °C, an entrance enhancement of 1.32. The test section's stated surface temperature range
across its whole matrix is 60 to 87 °C. The plate here is 5.3 hydraulic diameters long and is
thermally developing over its whole length, with the momentum layer already developed, so an
enhancement between 1.2 and 1.5 is expected, which is the band above. Any miss is explained rather
than loosened, as V-20 does it.

## Acceptance criteria

1. Conservation of every transported species within 0.1 % over the whole run, on every leg.
2. `oldgeom_ref` reproduces the mesh study's level-2 rate, $2.8764\times10^{-7}$ kg/(m² s) on the
   605 to 1205 s window, within 0.5 %.
3. The flow check's wall temperature is stated with its basis, against level 2's 81.9 °C plate
   mean, the test section's 60 to 87 °C, and Gnielinski and Petukhov as V-20 states them.
4. The rate is constant across the metric window on every leg, linearity within 0.1 %.
5. Every leg completes to `endTime` in a single execution with no restart.
6. `pm02_rate_vs_velocity` is built on the paper's axes with the digitised points and their
   bounds, both parameter sets, the symmetry bound and the old anchor.

## What every leg reports

Rate as the slope of the plate-averaged areal deposit between the endpoints of the 605 to 1205 s
window, taken as `m1a_mesh_study/post.py` and `ea147t_pair/post.py` take it. The slope removes an
offset the kinetic reactant carries: it is initialised at $m_0 = 0.01$ mol per litre of solution
in the wall cell row, and an integral divided by elapsed time would add that offset to the rate.

Into `results.csv`: rate on the CaCO₃ basis in kg/(m² s) and in µm/day of dense calcite at 2710
kg/m³; rate on the wet-layer basis, the CaCO₃ figure times 5.48, which is the basis Fig. 5 is
drawn on; plate-mean, deposit-weighted and maximum wall temperature, each labelled with its basis;
wall $\Omega$ mean and maximum; calcium depletion along the wall row inlet to outlet; the
linearity statistic; conservation for all six species; $y^+$ mean and maximum; and the axial
deposit profile with its peak location. Every number carries case, run directory, commit, window
and wall-temperature basis.

## Plots

`pm02_rate_vs_velocity.png` and `.pdf`, built by
`writing/figures/scripts/pm02_rate_vs_velocity.py`. Axes as P2016 Fig. 5: mass deposition rate in
$10^{-6}$ kg/(m² s) on the wet-layer basis, logarithmic, against inlet velocity from 0.15 to 0.40
m/s, with the test section's Reynolds labels on a second axis. Series: the digitised experimental points of
the 50 kW/m² panel with their 95 % bounds; the four `d54` legs; the four `f147` legs; the four
`sym54` legs; and `oldgeom_ref` as a single marked point at 0.127 m/s, labelled as a different
velocity on a different geometry.

## Cost

| item | count | each | total |
|---|---|---|---|
| inlet precursors, `simpleFoam` | 8 | seconds | under 5 min |
| excess-seed pass | 1 or 2 | about 1 min | 2 min |
| chemistry-off flow check | 1 | 8 to 12 min | 12 min |
| measurement legs at 1205 s | 14 | 1,411 to 1,737 s | about 87 min |

Four threads per run, settled by S-05: 1, 4, 8 and 16 threads give 206, 103, 103 and 112 s, so
there is no thread sweep. Twenty cores, five runs at once. Under two and a half hours of wall
clock after the build.

## Record defects corrected before the campaign

A commit that changes no executed value, made before any run is generated:

- **the heated length.** Fifty-eight tracked `system/blockMeshDict` files say
  `15 mm unheated inlet + 200 mm heated` while the `heatedWall` patch is the entire 215 mm bottom
  face: 44 under `cases/validation/paakkonen/`, 4 under `cases/tests/t04_option_guards/`, 8 under
  `cases/sensitivity/`, 2 under `cases/verification/v20_turbulent_flow/`. Six READMEs state the
  same thing as fact and are corrected with them.
- **the retired calibration in the input-file headers.** Every `w03_fouling.pqi` of the family
  states 48000 J/mol and a target of 29 µm/day, both retired by ADR-065 and ADR-067. Each header
  is rewritten to state that file's own executed `-parms` values, read from the file itself,
  because the executed values genuinely differ across the family.

Verification: `git diff` restricted to `-parms`, `species`, `chemistryDepth`, `Sct`, `q uniform`,
`endTime`, `deltaT` and every `blockMeshDict` `vertices`, `blocks` and `boundary` entry returns
empty, and the shipped `Alltest` passes.

## Open questions, held for the orchestrator

- **Q1, the base water.** ADR-094 specifies the open-air equilibration. It reproduces the test section's
  carbonate to 0.1 % and misses its measured pH by 0.83 units, and it multiplies the driving force
  by 47.9 over level 2's water. The recommendation in the specification is the closed recipe as
  the base with the open-air construction as the bound leg `w2_v018`, so that the velocity
  comparison stays a test of geometry and velocity. Swapping the two roles changes nothing else in
  this plan.
- **Q2, whether $A_r$ for the 147.7 kJ/mol set is re-landed.** $4.9520\times10^{13}$ was landed at
  0.127 m/s on the old geometry against level 2's own rate. On the rebuilt geometry it is an
  estimate, and unless the two sets are put on the same 0.18 m/s rate the velocity comparison
  carries an absolute offset between them. Recommendation: land it on `d54_v018`'s rate using the
  measured elasticity of 0.366, one extra run and about 25 minutes.
- **Q3, whether an approach length is meshed after all.** Cost is a factor near 2.9 on the whole
  campaign, plus a reacting approach worth an extra 6 to 8 % of the plate's own deposition on a
  wall the test section does not heat, or a solver change to mask the reactive zone axially.
- **Q4, whether the substrate stays at 2 mm.** Kept here, with the test section's 20 mm block recorded as a
  limit; a 20 mm leg is proposed to track M4.
- **Q5, whether the base case's top wall should carry the test section's second steel plate held adiabatic.**
  Recorded so that the symmetry leg is read as a bound on two configurations.

## Status

Specification and this plan written, water precursor run, no mesh cut and no solver run. Waiting
on the orchestrator's approval of the specification and on Q1 and Q2.
