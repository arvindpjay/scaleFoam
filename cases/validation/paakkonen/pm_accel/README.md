# pm_accel: deposit macro-stepping

Track of the Pääkkönen match programme that makes a multi-hour fouling-resistance history cost
minutes instead of hours, and that diagnoses why the previous attempt at it failed.

Worktree `~/scaleFoam-wt/pm-accel`, branch `pm-accel` from `master` at `06170bb`. Binary
`~/scaleFoam-wt/bin-pm-accel/scaleFoam`; the build of the same worktree before any change,
`scaleFoam.master`, is kept beside it as the reference for the byte-identity check.

Specification: `the deposit macro-step specification` in the PhdResearch repository.
Evidence: the research repository.

## What acceleration means here

The flow is frozen and the water reaches a quasi-steady concentration and temperature field
within a few hundred seconds. The only state that still moves is the deposit. The solver
therefore converges the fast fields, reads the settled deposition rate per wall face, advances
**only** the deposit by a macro-step chosen by the pseudo-CFL criteria of ADR-033, updates the
wall's thermal resistance from the new thickness, re-equilibrates the fast fields, and repeats.
The dissolved-species sink runs at the physical rate throughout and is never multiplied by the
macro-step. The fouling clock and the flow clock are reported as separate columns and are never
added.

## The runs

| run | what it is | binary | machine |
|---|---|---|---|
| `d01_repro` | the smallest case that shows the 3 September defect: a restart of the finished twin `pm_rf/rf147_v027_q576` at 3,605 s, 20 s of flow clock, then macro-steps of at most 300 s to 4,805 s | `scaleFoam.master` | johwsl |
| `d02_fixed` | the same case, the same dictionaries, the corrected solver | `scaleFoam` | johwsl |
| `a01_rf54_accel` | the acceptance run: the `pm_rf/rf54_v027_q576` configuration restarted from its own 605 s snapshot, acceleration from 625 s, macro-step landings on that run's own write grid, to 18,005 s | `scaleFoam` | johwsl |

The unaccelerated references are `pm_rf/rf147_v027_q576` (finished, 5,004 s) and
`pm_rf/rf54_v027_q576` (18,005 s). Neither is touched by anything in this folder.

## Reading a run

`foulingAcceleration.dat` carries one line per macro-step: the fouling clock, the flow clock, the
macro-step, the maximum and plate-mean deposit thickness, the maximum precipitation rate, the
plate-mean interface temperature on the water side and on the metal side, the plate-mean
wall-row calcium, and the length and the drift of the equilibration window that preceded the
step. `foulingLedger.dat` carries the deposit ledger: the moles this run laid on the wall
against the moles booked on the flow clock plus the moles booked by the macro-steps.
