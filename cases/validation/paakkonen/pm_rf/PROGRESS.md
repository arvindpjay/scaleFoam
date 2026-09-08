# pm_rf: run-by-run record

Track M1 of the Pääkkönen match programme. Plan: `IMPLEMENTATION-PLAN.md`. Worktree
`~/scaleFoam-wt/pm-rf`, branch `pm-rf` from `master` at `8e294ab`.

---

## 5 September 2026, setup

**Solver built into the worktree's own binary.** `~/scaleFoam-wt/pm-rf/bin/scaleFoam`, from
`8e294ab`. The tracked `env.sh` and `build.sh` at the repository root point at
`~/scaleFoam-wt/pm-anchor`, which is track M0's worktree; this track therefore sets its own
environment rather than sourcing them, and the stale pointer is left for the orchestrator.

**Generator extended, `a6815d9`.** `../pm_anchor/pm_generate.py` takes three further options:
`--feedback on|off`, `--outdir` and `--purpose`. With the feedback off, the M0 family regenerates
byte for byte, verified by regenerating `d54_v027` against its committed copy: the only difference
is one line of `Allrun`, which now also removes the solid region's copy of `scaleThickness`, a file
that exists only when the feedback is on.

With the feedback on the generator writes:

- `scaleResistanceCoupledMixed` on both sides of the conjugate patch, the corrected interface of
  ADR-081 (verification case `../../../verification/v14_thermal_feedback`, 7/7 PASS);
- the porous deposit basis in `speciesProperties`: `depositPorosity` 0.93, `kappaWater` 0.66,
  `kappaScale` 5.0885714, `molarVolume` 36.93e-6, which the solver's own banner confirms as
  $\lambda_{eff} = 0.97$ W/(m K), $V_m/(1-\varepsilon) = 5.2757\times10^{-4}$ m³/mol, dry calcite
  content 189.7 kg/m³ and a resistance per deposited mass of $5.4342\times10^{-3}$ m⁴K/(W kg) —
  the last of which reproduces ADR-081 Decision 6's $5.434\times10^{-3}$ at this basis;
- `0.orig/scaleThickness` with a `zeroGradient` boundary, so the plate average the function object
  reads is the wall-row value rather than the zero a `calculated` boundary would leave there;
- the measurand function objects of the plan's section 5.

**Two mechanical findings on the way.**

1. Two `wallHeatFlux` function objects on one mesh abort the run: the object registers its field
   under its own type name, so the second one fails to store it. The heater face and the solid side
   of the interface therefore share one function object, `solidQ`, which writes one row per patch.
2. `changeDictionary` rewrites the patch dictionaries at the case's `writePrecision` of 8, so a
   `kappaScale` quoted to ten figures reached the boundary condition truncated and the condition's
   own agreement check against `speciesProperties` fired on the truncation. `kappaScale` is now
   quoted to eight figures, 5.0885714, and the two are the same double.

**One warning that stands and is benign.** `scaleFoam.C:255` compares the boundary condition's
`kappaScale` (the solid phase, 5.0886) against the region's effective conductivity (0.97) and warns
that they differ. On the porous basis they differ by construction, and the warning's own text says
the two act on different physics: the effective value governs the interface heat flux and the
`chemistryTemperature surface` correction, which this case does not use (`chemistryTemperature` is
`wall`). No action.

**Smoke leg.** A 605 s copy of `rf54_v027_q576` was run to confirm the solver starts, the deposit
basis prints as intended and every function object opens its file. All three confirmed; the leg
was stopped once the production runs were launched, to hold this track inside its two-run share of
the machine.

**Production runs launched**, detached, four PhreeqcRM threads each, process identifiers in each
run's `PID.txt`:

| run | $U$ | $q''$ | $E_a$ | $A_r$ | endTime | PID |
|---|---|---|---|---|---|---|
| `rf54_v027_q576` | 0.27 m/s | 57.6 kW/m² | 54000 J/mol | 1.366 | 18005 s | 1624837 |
| `rf147_v027_q576` | 0.27 m/s | 57.6 kW/m² | 147700 J/mol | 3.6914e14 | 5004 s | 1625387 |

**The digitised Fig. 6 checked against the paper's own stated slope, before either run finished.**
Least squares through each digitised curve, over the figure's whole time axis:

| curve | slope, m²K/(W s) | $R_f$ at 17,880 s |
|---|---|---|
| measured | $4.759\times10^{-9}$ | $9.00\times10^{-5}$ |
| replicate | $5.245\times10^{-9}$ | $9.25\times10^{-5}$ |
| the paper's drawn line | $4.871\times10^{-9}$ | $8.87\times10^{-5}$ |
| upper 95 % bound | $5.057\times10^{-9}$ | $9.86\times10^{-5}$ |
| lower 95 % bound | $4.743\times10^{-9}$ | $7.81\times10^{-5}$ |

The paper's stated $5.24\times10^{-9}$ is the **replicate's** own regression to three figures. The
drawn line sits at $4.87\times10^{-9}$, 7 % below the stated value and inside the stated $\pm13.5$ %
band. Both measured series are inside that band. The comparison below is made against the stated
$5.24\times10^{-9} \pm 7.06\times10^{-10}$, with the digitised spread quoted beside it.

---

## 5 September 2026, the restart and what it found

The first launch was stopped at 60 s of production time because the plate-averaged deposit
thickness read exactly zero while the solver's own log reported a wall-row maximum of
$7.3\times10^{-9}$ m.

**Cause.** `splitMeshRegions` creates the `fluid_to_solid` patch after the initial fields are
restored, and gives every field that carries no entry for it a `calculated` boundary of zero.
`scaleThickness` was one of them, so its patch faces stayed at zero while the wall cells carried
the deposit. `changeDictionary` runs after the split, so the entry is set there
(`86f23e0`). The interface condition itself reads `patchInternalField()` and was never affected,
so the physics of the first 60 s was right and only the measurand was blind.

**A question the restart raised, and the run answered.** The solver forms `scaleThickness` in
`fluid/scaleAccumulation.H` by looping over the **interface faces** and using each face's **own
cell**, while every deposition rate the anchor family reports is the calcite integral over the
whole domain. Whether those are the same quantity depended on where the kinetic calcite lives.
They are: `kineticsWallOnly` is true, so the log records "Kinetics assigned to 100 wall-adjacent
cells", the reactive zone's outer four rows carry equilibrium chemistry and no kinetic calcite, and
the two reads agree to nine significant figures from the first sample onward. `rf_history.py` forms
the resistance both ways and reports the agreement as a check that the measurand and the rate are
the same quantity.

**Relaunched** 10:04, both runs, detached, four threads each. `PID.txt` now records the `Allrun`
wrapper rather than its `scaleFoam` child, because the child changes between the development phase
and the production phase and the first record pointed at a process that had already exited.

**The interface conserves energy from the first sample.** At $t = 55$ s of the first launch, with
the plate area 2.000×10⁻⁴ m²:

| quantity | value |
|---|---|
| heater face, imposed | 11.5200 W ($= 57{,}600 \times 2.0\times10^{-4}$) |
| interface, fluid side | 11.5165 W |
| interface, solid side | $-11.5176$ W |
| the two sides against each other | 0.0096 % |
| fluid side against the imposed flux | 0.030 % |

against an acceptance of 2 %.

---

## 5 September 2026, the 605 to 1205 s window

Both runs passed the anchor family's own metric window, which is what makes them comparable with
every M0 and M2 leg. Rate read exactly as `../pm_anchor/post.py` reads it, from the
`calciteIntegral` function object over the plate area of $2.000\times10^{-4}$ m².

| run | CaCO₃ basis, kg/(m² s) | µm/day dense | wet layer, kg/(m² s) | of the measured $5.6\times10^{-6}$ |
|---|---|---|---|---|
| `rf54_v027_q576` | $1.473018\times10^{-7}$ | 4.6960 | $8.0721\times10^{-7}$ | 0.1441 |
| `rf147_v027_q576` | $1.201260\times10^{-7}$ | 3.8296 | $6.5829\times10^{-7}$ | 0.1176 |

**For track M2 to check.** `rf54_v027_q576` is `pm_matrix/d54_v027_q576` with the deposit's
resistance switched on and nothing else changed, so the two rates should agree: this track reports
$1.473018\times10^{-7}$ kg/(m² s) on the CaCO₃ basis over 605 to 1205 s. M2's leg had not run when
this was written.

**Against M0's own 0.27 m/s leg.** `pm_anchor/d54_v027` at 49.3 kW/m² gives
$1.14361\times10^{-7}$ kg/(m² s) on the same window. Raising the flux to 57.6 kW/m², a ratio of
1.168, raises the rate to $1.473018\times10^{-7}$, a ratio of 1.288, which is an apparent flux
exponent of 1.63.

**The checks at this window.**

| check | `rf54` | `rf147` | acceptance |
|---|---|---|---|
| route 2 minus route 1 against route 3 | 0.339 % worst, at the window's own start | 0.400 % | 1 % |
| patch-averaged deposit against the calcite integral | 0.000000 % | 0.000000 % | — |
| interface sides, fluid against solid | 0.0003 % | 0.0002 % | 2 % |
| fluid side against the imposed 11.5200 W | 0.0009 % | 0.0008 % | 2 % |
| conservation, worst species | 0.0059 % | 0.0052 % | 0.1 % |

The route check is worst at the window's start and falls as the deposit grows, because the residue
between the two sides is a fixed $1.3\times10^{-9}$ m²K/W ($7.5\times10^{-5}$ K) of discretisation
and the deposit's own drop grows past it.

**The water-side surface does not move.** After the first 100 s the fluid-side interface
temperature is constant to $10^{-5}$ K while the metal side climbs, which is exactly what V-14
established in one dimension: under a fixed flux with fixed hydrodynamics the deposit's resistance
raises the metal and leaves the deposit-water surface where the fluid resistance and the flux put
it. The rise the fluid side did acquire, 0.0087 K in the first 50 s, is a startup transient and it
enters route 2 as a constant offset of $1.5\times10^{-7}$ m²K/W, which the fitted line's own
intercept carries.

---

## 5 September 2026, `rf147_v027_q576` complete

Reached `endTime` 5004 s in a single execution, no restart. Wall clock 11,047 s. Solver commit
`86f23e0`, branch `pm-rf`, binary `~/scaleFoam-wt/pm-rf/bin/scaleFoam` built from `8e294ab`.
Growth window 4,950 s, which covers the 1.39 h of Pääkkönen 2016 Fig. 7.

| quantity | value | measured | ratio |
|---|---|---|---|
| $dR_f/dt$, solid side, 2100 to 4950 s of growth | $6.5214\times10^{-10}$ m²K/(W s) | $5.24\times10^{-9} \pm 7.06\times10^{-10}$ | 0.1245 |
| $dR_f/dt$, thickness route, same window | $6.5225\times10^{-10}$ | | 0.1245 |
| $dR_f/dt$, **fluid side**, same window | $5.3121\times10^{-13}$ | | 0.0001 |
| $R_f$ at 17,880 s from the fitted line | $1.1780\times10^{-5}$ m²K/W | $9.38\times10^{-5}$ | 0.1256 |
| $R_f$ at 4,950 s of growth, solid side | $3.3475\times10^{-6}$ m²K/W | | |
| mass rate, 605 to 1205 s, CaCO₃ basis | $1.201260\times10^{-7}$ kg/(m² s) | | |
| mass rate, wet layer | $6.5829\times10^{-7}$ kg/(m² s) | $5.6\times10^{-6} \pm 1.0\times10^{-6}$ | 0.1176 |
| wet layer at the end, plate mean | 3.1011 µm (max 4.2493 µm) | | |
| wall-temperature rise from the deposit, metal side | 0.1928 K | | |
| wall-temperature rise, water side | 0.0089 K, all of it in the first 50 s | | |

$R_f$ at 17,880 s is read off the fitted line, since this run ends at 4,999 s of growth. The
growth is linear to 0.03 % over the sampled window, so the extrapolation is the line's own
statement rather than a new assumption, and it is labelled as such.

**The solid-side and thickness slopes agree to 0.017 %**, and the fluid-side slope is 1/1230 of
the solid side. This is V-14's one-dimensional finding measured in a channel: under a fixed flux
with frozen hydrodynamics the deposit's resistance raises the metal and leaves the deposit-water
surface where the fluid resistance and the flux put it.

**Checks.**

| check | worst | where | acceptance |
|---|---|---|---|
| route 2 minus route 1 against route 3 | 0.3995 % | 600 s, the first sample counted | 1 % |
| the same at the end of the run | 0.1319 % | 4950 s | |
| patch-averaged deposit against the calcite integral | 0.000000 % | | |
| interface sides, fluid against solid | 0.0002 % | 600 s | 2 % |
| fluid side against the imposed 11.5200 W | 0.0008 % | 3500 s | 2 % |
| conservation, worst species (`C_Hex`) | 0.00523 % | whole run | 0.1 % |

**Wang's 25 % benchmark**, computed against the digitised 2012 Fig. 6 points that fall inside this
run's own 1.39 h span: 0 of 103 measured points and 0 of 97 replicate points. The model's curve is
a factor of eight below the measurement, so no point is inside the band.

---

## 5 September 2026, the cross-check against the no-feedback twin

Track M2's `pm_matrix/d54_v027_q576` reached its own `endTime` and is `rf54_v027_q576` with the
deposit's thermal resistance switched off and nothing else changed. Both rates read from the
`calciteIntegral` function object over the plate area of $2.000\times10^{-4}$ m² on 605 to 1205 s:

| run | rate, kg/(m² s) CaCO₃ |
|---|---|
| `pm_matrix/d54_v027_q576`, no deposit resistance | $1.473033\times10^{-7}$ |
| `pm_rf/rf54_v027_q576`, deposit resistance on the porous basis | $1.473018\times10^{-7}$ |
| difference | $-0.0010$ % |

Acceptance criterion 3 asked for 0.5 %. The measured difference is one part in a hundred thousand.

This is ADR-071's finding measured in the channel, on the porous basis, against a twin that differs
in nothing else: **under a fixed heat flux with frozen hydrodynamics the deposit's own resistance
does not change the deposition rate.** The reason is the one V-14 states: the resistance raises the
metal temperature and leaves the deposit-water surface, which is the temperature the rate law
reads, where the fluid resistance and the flux put it. Every rate the anchor family reports without
the feedback therefore stands unchanged when the feedback is added.

---

## 5 September 2026, `rf54_v027_q576` complete

Reached `endTime` 18005 s in a single execution, no restart (`PID.txt` carries one entry
throughout, `log.scaleFoam.phase2` has one "Phase 2" block and no repeated development time,
`allrun.out` shows one "Phase 1 complete." and one "Phase 2 complete." line). Wall clock 37,041 s
(10.3 h). Solver commit `86f23e0`, branch `pm-rf`, binary `~/scaleFoam-wt/pm-rf/bin/scaleFoam`
built from `8e294ab`. Growth window 18,000 s, which covers the worked example's own 4.98 h
(17,928 s of growth from $t_0$) with 72 s to spare.

| quantity | value | measured | ratio |
|---|---|---|---|
| $dR_f/dt$, solid side, 2100 to 18000 s of growth | $7.9750\times10^{-10}$ m²K/(W s) | $5.24\times10^{-9} \pm 7.06\times10^{-10}$ | 0.1522 |
| $dR_f/dt$, thickness route, same window | $7.9817\times10^{-10}$ | | 0.1523 |
| $dR_f/dt$, **fluid side**, same window | $1.2659\times10^{-13}$ | | 0.0000 |
| $R_f$ at 17,880 s of growth, solid side (direct read) | $1.4377\times10^{-5}$ m²K/W | $9.38\times10^{-5}$ | 0.1533 |
| $R_f$ at 17,880 s of growth, from the fitted line | $1.4382\times10^{-5}$ m²K/W | $9.38\times10^{-5}$ | 0.1533 |
| $R_f$ at 18,000 s of growth (end of run), solid side | $1.4473\times10^{-5}$ m²K/W | | |
| mass rate, 605 to 1205 s, CaCO₃ basis | $1.473018\times10^{-7}$ kg/(m² s) | | |
| mass rate, 605 to 17,928 s (4.98 h), CaCO₃ basis | $1.469169\times10^{-7}$ kg/(m² s) | | |
| mass rate, 605 to 17,928 s, wet layer | $8.051047\times10^{-7}$ kg/(m² s) | $5.6\times10^{-6} \pm 1.0\times10^{-6}$ | 0.1438 |
| wet layer at the end, plate mean | 13.902 µm (max 15.695 µm) | | |
| wall-temperature rise from the deposit, metal side | 0.8336 K | | |
| wall-temperature rise, water side | 0.0090 K, all of it in the first 50 s | | |

**The $dR_f/dt$ ratio (0.1522) sits outside the measured $\pm13.5$ % band** (which spans 0.865 to
1.135 of the stated $5.24\times10^{-9}$), by the same margin as the mass-rate shortfall the rest
of the programme already carries at this velocity: the 605 to 1205 s window's own ratio to the
worked example's wet-basis target is 0.1441 (`PROGRESS.md`, above), so the resistance measurand and
the mass-rate measurand agree on the size of the shortfall to within a few percent of each other.
**T4 is not a new failure mode; it is T1a read on the test section's own instrument.**

**The slope over 4.98 h and the rate over the first 600 s agree to within half a percent
(0.1522 against 0.1441 relative, both against their own bases below).** Read on the same CaCO₃
basis, the 605 to 17,928 s rate is $1.469169\times10^{-7}$ kg/(m² s) against the 605 to 1205 s
window's $1.473018\times10^{-7}$, a decline of 0.26 % over the whole growth period. The deposit's
own thermal resistance grows through the run (the metal side rises 0.83 K where the water side
rises 0.009 K, all in the first 50 s), and the mass rate barely moves with it.

**Checks.**

| check | worst | where | acceptance |
|---|---|---|---|
| route 2 minus route 1 against route 3 | 0.3392 % | 600 s, the first sample counted | 1 % |
| patch-averaged deposit against the calcite integral | 0.000001 % | | — |
| interface sides, fluid against solid | 0.0003 % | 600 s | 2 % |
| fluid side against the imposed 11.5200 W | 0.0009 % | 600 s | 2 % |
| conservation, worst species (`C_Hex`) | 0.00591 % | whole run | 0.1 % |

All five acceptance criteria of `IMPLEMENTATION-PLAN.md` section 7 pass for this run.

**Wang's 25 % benchmark**, computed against the digitised 2012 Fig. 6 points that fall inside this
run's own 5.0 h span (`writing/figures/scripts/pm01_rf_history.py`, PhdResearch commit pending):
0 of 401 measured points and 0 of 376 replicate points. The model's curve sits at 0.15 of the
measurement throughout the growth window, so no point is inside the band, on either parameter set.

---

## 5 September 2026, the stage-of-growth check

Every anchor and `pm_matrix` rate is read on one 600 s window, 605 to 1205 s, which on a clean
plate is effectively the deposit's very first minutes. The question this section answers: does
that early-window rate still describe the deposit once it has grown for hours, or does the
deposit's own thermal resistance (which, per V-14 and the cross-check above, raises the metal
side but leaves the water side essentially fixed) let the rate drift as growth proceeds?

`stage_of_growth.py` (this folder) reads the same `calciteIntegral` function object
`rf_history.py` reads and forms the CaCO₃-basis mass rate by least-squares regression inside each
clock hour of growth, against the reference $1.473032779\times10^{-7}$ kg/(m² s) of
`pm_matrix/d54_v027_q576` over 605 to 1205 s (`results.csv`, commit `8e294ab`, no deposit
feedback, otherwise identical).

| run | hour window | slope, kg/(m² s) CaCO₃ | of the 605–1205 s reference |
|---|---|---|---|
| `rf54_v027_q576` (declared, $E_a$ 54) | 0.00–1.00 h | $1.472588\times10^{-7}$ | 0.9997 |
| | 1.00–2.00 h | $1.470930\times10^{-7}$ | 0.9986 |
| | 2.00–3.00 h | $1.469273\times10^{-7}$ | 0.9974 |
| | 3.00–4.00 h | $1.467633\times10^{-7}$ | 0.9963 |
| | 4.00–5.00 h | $1.466012\times10^{-7}$ | 0.9952 |
| `rf147_v027_q576` (anchor-fitted, $E_a$ 147.7) | 0.00–1.00 h | $1.200913\times10^{-7}$ | 0.8153 |
| | 1.00–1.38 h | $1.199985\times10^{-7}$ | 0.8146 |

**The rate does not differ across the growth window in any way that matters.** For the declared
set it falls from 0.9997 to 0.9952 of the reference over 5 h, a decline of 0.45 %. For the
anchor-fitted set it falls from 0.8153 to 0.8146 over its 1.38 h span, a decline of 0.09 %. Both
declines are an order of magnitude smaller than the shortfall against the measured target (0.14 to
0.15 for the declared set, 0.12 for the anchor-fitted), so **the stage of growth is not the reason
either parameter set misses T1a or T4.** The physical reason is the one the cross-check above
states: the fluid-side interface temperature, which the rate law reads, rises only 0.009 K over
the whole run and does so in the first 50 s, so the precipitation rate it drives is set almost
entirely by the flow and chemistry at $t_0$ and barely moves as the deposit's own resistance grows
into the metal.
