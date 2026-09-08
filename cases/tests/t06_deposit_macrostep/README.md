# T-06: the deposit macro-step

Unit case for `foulingAcceleration` (ADR-033) after the repair of 5 September 2026.
Specification: the research repository in the PhdResearch repository.
Evidence: the research repository.

## What it runs

One coarse conjugate case, built from `base/` by `Allrun`: a 200 mm heated plate, 19 mm of water
over 2 mm of AISI 316L, twenty axial cells over the anchor family's own wall-normal grading, so
the first cell is 17.08 µm, the reactive depth is 114 µm, and the surface-area density is the one
every calibrated number was measured on. 1,700 cells, 100 chemistry cells, 20 kinetic wall cells.
The deposit carries the porous basis (ε 0.93, λ_eff 0.97 W/(m K)) and the interface is
`scaleResistanceCoupledMixed` on both sides.

The flow and heat are developed once, to 5 s, and the result is then run four ways:

| leg | binary | window | acceleration |
|---|---|---|---|
| `off_master` | the build of this worktree before any change to it | 5 to 45 s | off |
| `off_accel` | the current build | 5 to 45 s | off |
| `unaccel` | the current build | 5 to 405 s | off, the reference history |
| `accel` | the current build | 5 to 405 s | on from 45 s, landings every 40 s |

## The four graded checks

`check_macrostep.py` writes `results.csv` and returns non-zero if any check fails.

- **G1** `off_master` and `off_accel` write byte-identical fields. With acceleration disabled the
  repair changes nothing.
- **G2** The deposit ledger closes: the moles this run laid on the wall equal the moles booked on
  the flow clock by `fluid/scaleAccumulation.H` plus the moles booked by the macro-steps, globally
  and on the worst single face, to round-off.
- **G3** The plate-mean wall-row calcium at each macro-step landing is within 0.5 % of the
  unaccelerated value at the same fouling time. This is the quantity the defect destroyed: before
  the repair it fell 17 % in four macro-steps on the diagnostic case `pm_accel/d01_repro`.
- **G4** The thickness a macro-step adds equals (V_m/(1−ε)) ṅ Δt_foul with ṅ = R Δy₁ the molar
  rate per unit area, and the thermal resistance it adds is that thickness over the layer
  conductivity. The rate used is the one written at the landing the step starts from, because a
  report and a write are taken at the end of an equilibration window and nothing touches the rate
  between then and the macro-step that follows. The case is set so that exactly one macro-step
  lands on each write, and the check asserts that before comparing.

The wall row is found geometrically from the cell-centre field written in `warmup`, so no cell
ordering is assumed.

## Running it

```
source ~/scaleFoam-wt/pm-accel/env-pm-accel.sh
./Allrun                       # about ten minutes at two threads
./Allclean                     # removes the four legs and the warmup
```

`BINDIR` (default `~/scaleFoam-wt/bin-pm-accel`), `ACCEL_BIN` and `MASTER_BIN` select the
binaries. The pre-change build is kept beside the current one as `scaleFoam.master`.

## Construction guards

`Allrun` sources `cases/scripts/caseGuards.sh`, the shared construction guards. They close two
traps that let a case run to completion and produce numbers that test nothing, both found by
`t08_onset_macrostep_feedback` on 5 September 2026.

- **`setFields` carries no `-time` option in OpenFOAM v2312, and no `-latestTime` either.** It
  reads and writes the time the **case's** `controlDict` starts from, so a later time is seeded by
  setting `startFrom latestTime` (or `startFrom startTime` with `startTime` set to that value)
  before the call, or by copying the time directory, and never by a command-line switch. Its
  failure is silent to a script that does not read its return code. `sfg_setfields` runs it,
  checks the return code, checks the log reached its own `End`, checks the target field's checksum
  changed, and checks the seeded value is in the field afterwards.
- **`writeControl adjustableRunTime` counts write times from the start time of the stage.** A
  stage shorter than one write interval writes nothing at all, and the stage after it restarts
  from the state before it. `sfg_stage_window` checks each stage before it runs; `sfg_wrote`
  checks the time directory afterwards.

## The substrate guard on this case

The solver now refuses to enter macro-stepping with an interface heat flux that is still drifting
(the research repository). The accelerated leg starts its fouling clock at
45 s, and at that moment the plate-integrated interface flux is still about $4\times10^{-4}$ short
of its steady value and moving by $9.61\times10^{-4}$ over fifty flow steps. The 2 mm plate's own
thermal transient is over in about a second; what is still converging is the water-side field
above it, which reaches $10^{-4}$ at about 85 s.

The leg is kept at 45 s, because its unaccelerated twin starts there too and the two are compared
landing by landing, and because this case measures the macro-step's arithmetic rather than a
thermal history. The tolerance the guard judges this leg against is therefore declared in its
`foulingAcceleration` entry as `settleTolerance 2e-3`, so the drift is reported and the guard
passes, rather than the guard being switched off.
