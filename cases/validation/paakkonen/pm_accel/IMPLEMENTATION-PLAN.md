# pm_accel: implementation plan

Committed before any run. Track of the Pääkkönen match programme; worktree `~/scaleFoam-wt/pm-accel`,
branch `pm-accel` from `master` at `06170bb`, binary `~/scaleFoam-wt/bin-pm-accel/scaleFoam`.

## 1. Purpose

Repair and validate the deposit macro-step (`foulingAcceleration`, ADR-033) so that a multi-hour
fouling-resistance history costs minutes instead of hours, and diagnose the defect the
3 September re-run of W-04 recorded and left open (`PROPOSAL-FOLLOWUP` row F42): on the
transported-excess basis the wall-row calcium fell from 3.34 to 2.03 mol/m³ after the first
macro-step and the rate fell 23-fold, although the macro-step adds thickness only.

## 2. The physics the macro-step is allowed to assume

Stated in `the deposit macro-step specification`. In the production phase the flow is
frozen, the water reaches a quasi-steady concentration and temperature field within a few hundred
seconds, and the deposit is the only slowly evolving state. Acceleration therefore converges the
fast fields, reads the settled deposition rate per wall face, advances only the deposit by a
macro-step chosen by the existing pseudo-CFL criteria, updates the wall thermal resistance, and
re-equilibrates. The species sink stays at the physical rate throughout. The fouling clock and the
flow clock are reported separately.

## 3. Diagnosis, by the smallest failing case

`d01_repro` is a restart of the finished twin `pm_rf/rf147_v027_q576` at its 3,605 s snapshot:
the same mesh, the same dictionaries, the same water and the same deposit, 20 s of flow clock and
then macro-steps of at most 300 s to 4,805 s. It costs about 80 s of wall clock and it reproduces
the collapse. Hypotheses, cheapest first:

1. the equilibration window does not solve species transport at all;
2. the equilibration window re-applies the species increment of the whole macro-step;
3. the ADR-018 drift reset interacts with the phase change;
4. the macro-step re-seeds the PhreeqcRM cells;
5. the wall-row concentration is overwritten from PhreeqcRM's stale state;
6. the interface's face temperature jump drives a speciation transient.

Hypothesis 1 is tested by counting `Solving for C_Ca` lines in the log inside and outside the
equilibration windows, which costs nothing beyond the run already made.

## 4. What is changed in the solver

Recorded in the specification. In outline: the splitting scheme is the case's choice in every
fouling phase; the flow clock is tracked and reported beside the fouling clock; the equilibration
window may end on a settled-rate test rather than only on a step count; the macro-step books its
moles and its gross deposition so the deposit ledger and the U-7 invariant hold; the macro-step
write grid takes an offset so landings fall on an unaccelerated run's own write times.

## 5. Acceptance

Graded, in `cases/tests/t06_deposit_macrostep/`:

- **G1** with acceleration disabled the solver is byte-identical to `master`;
- **G2** the deposit ledger closes, globally and on the worst face;
- **G3** the wall-row calcium at each equilibration window's end is within 0.5 % of the
  unaccelerated value at the same fouling time;
- **G4** the thermal resistance added by a macro-step equals
  (V_m/(1−ε)) ṅ Δt_foul / λ_eff, with ṅ the molar rate per unit area.

Then `a01_rf54_accel`: the `rf54_v027_q576` configuration restarted from its own 605 s snapshot
with acceleration on, against that run's unaccelerated 18,005 s history. Fouling resistance within
2 % at the end and at every macro-step landing, rate within 1 %, wall-clock ratio reported.

## 6. Cost and where things run

This laptop is at its five-process solver limit and carries the unaccelerated 18,005 s reference,
so only short diagnostics run here; `pgrep -c -x scaleFoam` before every launch. `johwsl` has one
free slot and takes the diagnostics and the acceptance run, detached in tmux with a log, PIDs and
session names recorded in `PROGRESS.md`. `d01_repro` and `d02_fixed` cost about 80 and 150 s each;
`a01_rf54_accel` is expected to cost minutes against the reference's six hours.

## 7. Products

`the deposit macro-step specification`, this plan, `PROGRESS.md`, `README.md`, the unit
case `cases/tests/t06_deposit_macrostep/`, the figure
`writing/figures/scripts/pm10_accel_vs_unaccel.py` with its PDF and PNG, and the evidence note
the research repository with every number carrying its case, run directory,
machine, commit, window and basis.
