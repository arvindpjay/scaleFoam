# pm_rfwang: the fouling-resistance panels Wang draws, on the test section's own axes

Track M1b of the Pääkkönen match programme (ADR-094,
`project/goals/PAAKKONEN-MATCH-EXECUTION.md`). Worktree `~/scaleFoam-wt/pm-rfwang`, branch
`pm-rfwang` from `pm-rf` at `86a4545`, solver built into `~/scaleFoam-wt/bin-pm-rfwang`.

Template: `../pm_rf/rf54_v027_q576`, which carries the deposit's own thermal resistance on the
conjugate interface. Generator: `pm_generate.py` beside this file, a thin wrapper on
`../pm_anchor/pm_generate.py`, which is the generator that case was itself made with.

---

## 1. Purpose

Wang et al. (2024, Int. J. Heat Mass Transfer 232, 125980) validate their model against
Pääkkönen's test section by drawing their Fig. 5 as two panels of fouling resistance against time over
Pääkkönen 2012 Fig. 8: panel (a) four velocities at 59.2 kW/m², panel (b) three heat fluxes at
0.27 m/s. They report agreement within 25 % on resistance over 80 % of the points after
induction, with both the activation energy and the prefactor fitted to this dataset.

Track M1 put scaleFoam on the test section's measurand at one condition, the 2015 worked example. This
track puts it on the same two panels Wang draws, at the declared one-parameter calibration of
ADR-065, so the comparison is like for like: the same measurand, the same axes, the same seven
curves, and a parameter count stated beside each.

Target T4 of the programme is the fouling resistance against time. This is the panel-by-panel
half of it; M1 is the worked-example half.

## 2. What the test section reports

Pääkkönen 2012 Fig. 8, digitised into
`writing/figures/data/paakkonen2012_fig8_rf.csv` in the PhdResearch repository (calibration about
±2 px per axis, stated in the file's own header; panel a from image `64febd83…37.jpg`, panel b
from `df68b41b…44.jpg`, and the file records that MinerU's image order is not the panel order).

| panel | curves | fixed condition | time axis |
|---|---|---|---|
| a | 0.20, 0.27, 0.33, 0.40 m/s | 59.2 kW/m² | 0 to 400 min plotted, curves to about 360 min |
| b | 53, 59, 62 kW/m² | 0.27 m/s | the same |

Both panels share the vertical axis, fouling resistance in units of 10⁻⁶ m²K/W, drawn from −20 to
100. The curves carry the test section's own induction period at their start, and the negative excursions
early in the higher-velocity and lower-flux curves are the test section's own reading of a surface whose
roughness raises the heat transfer coefficient before any layer of consequence forms.

## 3. The six runs

All at the declared calibration (E_a 54000 J/mol from Turner and Smith, A_r 1.366 mol/(m² s)
fitted to the anchor: one fitted parameter), base water, one heated wall, deposit thermal
resistance on, endTime 21605 s, function objects every 50 s, fields every 300 s.

| run | panel | U, m/s | q″, W/m² | precursor | machine |
|---|---|---|---|---|---|
| `rf54_v020_q592` | a | 0.20 | 59200 | `oneside_v200` | johwsl |
| `rf54_v027_q592` | a and b | 0.27 | 59200 | `oneside_v270` | johwsl |
| `rf54_v033_q592` | a | 0.33 | 59200 | `oneside_v330` | this laptop |
| `rf54_v040_q592` | a | 0.40 | 59200 | `oneside_v400` | this laptop |
| `rf54_v027_q530` | b | 0.27 | 53000 | `oneside_v270` | this laptop |
| `rf54_v027_q620` | b | 0.27 | 62000 | `oneside_v270` | this laptop |

The 59.2 kW/m² leg at 0.27 m/s belongs to both panels and is run once.

The panel b middle curve is labelled 59 kW/m² in the digitised file and 59.2 kW/m² in the paper's
own panel a caption; the two are the same condition and the run is generated at 59200 W/m².

`endTime` 21605 s is the 5 s development phase plus 21600 s, the 360 min the figure's curves
occupy. The function objects sample every 50 s, so each resistance history carries 432 points.

## 3a. How a curve is run, after the macro-step repair

Each curve is two runs, built by `make_accel.py` and driven end to end by `drive_leg.sh`:

- `s_<leg>` is the leg exactly as `pm_generate.py` builds it, run unaccelerated to 605 s. It
  develops the flow, temperature and concentration fields and supplies the clean-wall reference
  temperatures, and its function objects sample every 50 s.
- `a_<leg>` restarts from `s_<leg>/605` with the deposit macro-step from 625 s, landings on a
  900 s grid to 21,605 s of fouling clock, and reads its history from the solver's own
  `foulingAcceleration.dat`.

A settle is reused across legs only where velocity, flux and water are identical; the six legs are
six distinct conditions, so each has its own. The macro-step is the repaired one of ADR-095
(`the deposit macro-step specification`), whose acceptance run reproduces an unaccelerated
18,005 s history of this test section within 1.63 % on the resistance and 0.24 % on the rate for 33 times
less wall clock. Acceptance criterion 1 below therefore reads: every leg reaches `endTime` in one
settle and one accelerated execution.

The 0.20 and 0.27 m/s legs at 59.2 kW/m² also have an unaccelerated run of the same condition on
the work machine, kept as the landing-by-landing cross-check.

## 4. What changes from the template, and what does not

Two things change per run: the inlet velocity, which also selects the fully developed inlet
profile from `../pm_anchor/precursor/oneside_v<NNN>` and the turbulence inlet values that go with
it, and the heat flux on the `heatedWall` face of the solid.

Everything else is `../pm_rf/rf54_v027_q576`: `scaleResistanceCoupledMixed` on both sides of the
conjugate patch at porosity 0.93, `kappaWater` 0.66 and `kappaScale` 5.0885714 W/(m K), so the
parallel law returns the paper's own 0.97 W/(m K) and `scaleThickness` is the wet layer; the
19 mm channel over 2 mm of AISI 316L; the 200 mm plate; N_y 80 with Δy₁ 17.0824 µm and
a_v = 1/Δy₁; `kOmegaSST` with the low-Reynolds-number wall set; Sc_t 0.7; `chemistryDepth`
114 µm; Strang splitting with chemistry every flow step; transported excess hydrogen and oxygen;
`temperatureDependentD true`; the four-term calcite line; reaction order 2; frozen flow after the
development phase; Δt 0.1 s; zero gravity.

## 5. Post-processing and the figure

`rf_history.py` in this folder, carried from `../pm_rf/` and extended to walk a family, forms
R_f(t) three ways per run — from the fluid-side interface temperature, from the solid-side
interface temperature, and from the deposit thickness over the effective conductivity — and
writes `<run>/rf_history.csv` plus a family-level `results.csv`. Route 2, the solid side, is the
route the test section's own thermocouple sits on and the route the comparison is made on.

The figure is `writing/figures/scripts/pm09_rf_wang_panels.py` in the PhdResearch repository,
drawing `writing/figures/out/pm09_rf_wang_panels.{pdf,png}` on Wang's own axes: two panels,
resistance in 10⁻⁶ m²K/W against minutes, the digitised measured curves under ours.

Our curves start where the measured induction ends, which the research repository
sets out: the solver models no induction period, so its origin is placed at the end of the
measured one rather than at the figure's origin.

## 6. Acceptance

| # | criterion | threshold |
|---|---|---|
| 1 | every run reaches `endTime` in a single execution with no restart | pass or fail per run |
| 2 | conservation of every transported species over the whole run | within 0.1 % |
| 3 | route 2 minus route 1 equals route 3, the deposit's own temperature drop | within 1 % |
| 4 | the 0.27 m/s, 59.2 kW/m² leg's rate over 605 to 1205 s is stated against `../pm_rf/rf54_v027_q576`'s at 57.6 kW/m², and the ratio is consistent with the flux sensitivity the family itself measures | reported |
| 5 | each curve's end-of-run resistance and slope are reported against the measured curve with the window and basis on every number | reported |

## 7. Limits

| # | item |
|---|---|
| L-1 | No induction period is modelled; the origin is placed at the end of the measured one. |
| L-2 | Removal is off; Pääkkönen 2016 Table 1 puts it near 1 % of deposition here. |
| L-3 | The deposit occupies no volume and changes neither the flow nor the roughness, so the measured curves' early negative excursion has no counterpart in ours. |
| L-4 | The test section's thermocouple is 2 mm inside a 20 mm block; ours is the interface face of a 2 mm substrate. |
| L-5 | The digitised curves carry about ±2 px per axis, which is about ±0.8×10⁻⁶ m²K/W on resistance. |

## 8. Cost

Six runs of 21,605 s at 4 PhreeqcRM threads, about 7 h each: two on johwsl and four on this
laptop, three of the four at once, so about 14 h of wall clock for the family.
