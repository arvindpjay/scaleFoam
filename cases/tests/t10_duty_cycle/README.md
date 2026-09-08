# T-10: the intermittent-duty features

The unit case for the three things the companion experimental plan asks of the solver before the
continuous-against-cycled test of a small instantaneous heater can be predicted: a floor on the wall
shear, a duty schedule that stops and restarts the draw, and the chamber as a closed parcel under
acceleration. The specification, the plan behind it and the full result tables are
held in the research repository; this README states what the case runs and what it
returned.

## Why the case looks like this

When the faucet closes, a small heater's chamber holds hot water against the sheath with no
flow past it. The regime map built on Pääkkönen's test section orders the measured points by wall shear
first, so a hot wall at zero shear is the corner where the surface takes the largest share of what
transport can deliver, and the induction term of ADR-096 makes it the corner with the shortest
induction. What limits the off-period is that the calcium in the chamber is finite. This case is
the smallest fixture in which all three of those statements can be made to happen and checked.

**The fixture.** A two-dimensional slice: a 3 mm water gap of the order of the product's, over a
2 mm sheath wall, 100 mm long, on the anchor's base water at 0.20 m/s in the draw. The chamber
holds $3.0\times10^{-7}$ m³ of water and $1.02\times10^{-6}$ mol of calcium against
$1.0\times10^{-4}$ m² of wall.

**The outer face of the wall is held at 343 K rather than given a heat flux.** A small instantaneous
element is off while the faucet is shut, and the chamber then sits against metal that is hot and
cooling. A constant flux into a chamber with both ends closed would drive it past boiling within
minutes of flow clock, which is neither what the unit does nor the mechanism under test.

**The sequence.** One on-phase (20 to 1,220 s of duty clock), one off-phase of 3,600 s, one
on-phase again to 7,220 s: about two hours, accelerated within each phase and never across a
transition.

## The ten graded checks

Eleven rows in `results.csv`: G1 is graded twice, once with the dictionaries absent and once with
them present and every switch off.

| # | what it checks | why it is the right check |
|---|---|---|
| G1 | byte identity with all three features off, against the build before they existed, both with the dictionaries absent and with them present and every switch off | the defaults must cost nothing; the second form is the case that matters in practice, where a case picks up the sub-dictionary and never asks for the phase |
| G2 | in the off-phase the wall shear reads the floor on every face, on every chemistry step | the floor is what stands in for the natural convection the slice does not resolve; if it did not bind, the closures would be reading a shear of order $10^{-9}$ Pa |
| G3 | the induction term reads the same floored shear, and its factor is $(\tau_{floor}/\tau_{ref})^{p}$ | the two closures read one field; this is the check that they cannot disagree about it |
| G4 | the chamber's calcium plus the deposit closes over the off-phase | the defect feature 3 exists to fix: a macro-step that books deposit without drawing the matching calcium |
| G5 | the off-phase deposit as a fraction of the calcite a closed parcel of this water precipitates at the wall temperature, from a PHREEQC equilibration, stays below one | a closed chamber cannot lay down more than its own water holds; a fraction above one means the macro-step is over-drawing the parcel, which is what the step bound `parcelStepFraction` exists to prevent |
| G6 | a landing falls on both transitions | the macro-step must step within a state and land on the boundary, so the state at the transition is on disk before the state changes |
| G7 | the draw resumes at the rate it stopped at, within 1 %, over two 300 s windows chosen so that the deposit is nearly the same thickness in both | the boundary conditions were restored to what the case declared and the flow was rebuilt; a rate that did not return would mean something was left in the off state. The windows are thickness-matched because the deposit's own thermal resistance moves the surface temperature the rate law reads, which is physics rather than a failure to restore anything |
| G8 | the deposit ledger closes on the duty run | the two clocks still agree about the moles on the wall, with transitions and settles in between |
| G9 | the reservoir balance with the macro-step is refused in the `on` state and admitted in the `off` state | the pair composes only where the closed-parcel debit gives the macro-step its draw |
| G10 | a wall-shear floor at or above the growth-rate factor's reference is refused at start-up | such a floor inverts the residence-time closure's meaning |

The case also **reports, without grading**, the off-phase deposit against an hour of on-phase
deposit on the slice's own area. A companion experimental test plan estimates 12 mg against 3 mg for the
whole element; the slice holds proportionally less water per unit of wall than the element does,
so its ratio is its own and is read beside the plan's rather than against it.

## Running it

```bash
cd cases/tests/t10_duty_cycle
DUTY_BIN=$HOME/scaleFoam-wt/bin-pm-duty/scaleFoam \
MASTER_BIN=$HOME/scaleFoam-wt/bin-pm-settle/scaleFoam \
./Allrun
```

`DUTY_BIN` is the build under test and `MASTER_BIN` the build before the features existed, which
G1 compares against. `Allrun` builds the mesh and the development stage once in `warmup/`, then
materialises seven legs from it: three for the byte-identity check, the duty run itself, two for
the reservoir guard and one for the shear-floor guard. `check_duty.py` then writes `results.csv`
and prints the verdicts. `Allclean` removes every leg.

## What the legs are

| leg | what it is |
|---|---|
| `warmup` | mesh, dictionaries and the flow and heat development stage, 0 to 20 s, run once and copied |
| `off_master`, `off_duty`, `off_flag` | the byte-identity trio, 20 to 40 s |
| `duty` | the duty run, 20 to 7,220 s of duty clock |
| `g_res_on`, `g_res_off` | a loop reservoir with acceleration, scheduled to reach its first macro-step in the on state and in the off state |
| `g_floor` | a wall-shear floor of 0.60 Pa against a declared reference of 0.55 Pa |

## Traps this case had to work around

- **A patch field constructed from a patch and an internal field starts at zero.** A zero enthalpy
  on the inlet face is a zero temperature, and the thermo's Newton solve then aborts. Every
  condition the duty swap places is evaluated at once.
- **`fixedFluxPressure` refuses to evaluate until its gradient has been set**, and its
  `updateSnGrad` returns early when the condition is already flagged as updated. A freshly placed
  one is given a zero gradient and evaluated, which clears that flag; left set, the next step's
  `constrainPressure` returns without refreshing the time index the condition guards itself with
  and the second non-orthogonal corrector aborts.
- **Closing the outlet leaves the pressure equation singular.** The case supplies `pRefCell` and
  `pRefValue` in the fluid region's `PIMPLE` dictionary, and the solver refuses at start-up if it
  does not.
- **A macro-step over-draws a closed chamber unless the chamber bounds it.** The rate law is
  convex in the supersaturation, so extrapolating the head-of-step rate over the whole step removes
  more calcium than the true integral. With the fouling step bounded only by the deposit, the
  off-phase laid 1.200 of the closed-parcel maximum. The step bound `parcelStepFraction`, which
  caps a macro-step at that share of the chamber's remaining dissolved calcium, brings it to 0.906
  at 0.005. The case runs the solver's default of 0.005.
- **The whole 100 mm slice sits inside the laminar entrance length of the gap** (0.45 m at
  Re 1494), so the wall shear falls along the plate rather than reaching the fully developed
  0.32 Pa. The declared reference is 0.55 Pa, near the middle of the plate's own measured range.
