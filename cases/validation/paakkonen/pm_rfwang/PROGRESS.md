# pm_rfwang: run-by-run record

Track M1b of the Pääkkönen match programme. Work order: `IMPLEMENTATION-PLAN.md`. Every entry
carries its machine, run directory, commit, window and basis.

Branch `pm-rfwang` from `pm-rf` at `86a4545`. Solver built into `~/scaleFoam-wt/bin-pm-rfwang`;
`git diff master --stat -- src applications` is empty on both branches, so the binary is the
shipped solver of `master` at `7f805d3` and the johwsl master binary is the same code.

## Build

| item | result |
|---|---|
| `wmake` into `~/scaleFoam-wt/bin-pm-rfwang` | clean, 2026-09-05 |
| shipped `Alltest` | 4 of 4 PASS (T1 kinetics, T3 Kern-Seaton 7 of 7, T2 coupling, wmake) |

## Cases generated, 2026-09-05

`python3 pm_generate.py --all`. Each generated case was checked by grepping its own dictionaries
rather than trusting the generator's printed table.

| run | precursor in `Allrun` | `profile_U.csv` against the precursor's | `q` in `system/solid/changeDictionaryDict` | `-parms` in `w03_fouling.pqi` | `endTime` | interface |
|---|---|---|---|---|---|---|
| `rf54_v020_q592` | `oneside_v200` | identical | `uniform 59200.0` | `1.366 54000 2 58539.8` | 21605.0 | `scaleResistanceCoupledMixed` both sides |
| `rf54_v027_q592` | `oneside_v270` | identical | `uniform 59200.0` | `1.366 54000 2 58539.8` | 21605.0 | the same |
| `rf54_v033_q592` | `oneside_v330` | identical | `uniform 59200.0` | `1.366 54000 2 58539.8` | 21605.0 | the same |
| `rf54_v040_q592` | `oneside_v400` | identical | `uniform 59200.0` | `1.366 54000 2 58539.8` | 21605.0 | the same |
| `rf54_v027_q530` | `oneside_v270` | identical | `uniform 53000.0` | `1.366 54000 2 58539.8` | 21605.0 | the same |
| `rf54_v027_q620` | `oneside_v270` | identical | `uniform 62000.0` | `1.366 54000 2 58539.8` | 21605.0 | the same |

The `-parms` line reads A_r, E_a, reaction order and a_v in that order, so every leg carries the
declared calibration and the mesh's own a_v = 1/Δy₁.

Diffed against the template `../pm_rf/rf54_v027_q576`, the 0.27 m/s, 59.2 kW/m² leg differs in
the heat flux and in the flux quoted in the mesh dictionary's header comment, and in nothing
else. The velocity legs differ from it additionally in the inlet profile files, the inlet
turbulence values (k and ω) and the initial velocity field.

## Launches

| run | machine | pid | launched | endTime |
|---|---|---|---|---|
| `rf54_v020_q592` | johwsl, tmux `wang_rf54_v020_q592` | 15887 | 2026-09-05 16:29 | 21605 s |
| `rf54_v027_q592` | johwsl, tmux `wang_rf54_v027_q592` | 15915 | 2026-09-05 16:29 | 21605 s |
| `rf54_v033_q592` | this laptop | 1720375 | 2026-09-05 16:32 | 21605 s |
| `rf54_v040_q592` | this laptop | 1720377 | 2026-09-05 16:32 | 21605 s |
| `rf54_v027_q530` | this laptop | 1720371 | 2026-09-05 16:32 | 21605 s |
| `rf54_v027_q620` | this laptop | pending a free slot | | 21605 s |

The laptop's ceiling is five solver processes at four threads each and johwsl's is three; both
were counted before each launch.

## Results

*(filled as the runs land)*

## Change of plan, 2026-09-05 evening: the deposit macro-step

The deposit macro-step was repaired and validated on scaleFoam `master` at `d58cf2b` (specification
`the deposit macro-step specification`, evidence the research repository),
so the six curves are run accelerated instead. The equilibration windows had solved no species
transport at all, which is what collapsed the earlier accelerated runs; with that repaired the
acceptance leg reproduces an unaccelerated 18,005 s history within 1.63 % on the fouling resistance
at its worst landing and 0.004 % at its last, for a wall-clock factor of 32.

**The three unaccelerated runs on this laptop were stopped by their own process identifiers.** Each
was stopped by the identifier of the solver process running in that case's own directory, checked
against the directory before the signal was sent. The identifiers recorded at launch were the
phase 1 processes; phase 2 runs under its own identifier, and those are the ones below.

| run | machine | pid stopped | last time reached, s | of |
|---|---|---|---|---|
| `rf54_v033_q592` | this laptop | 1720596 | 4252.9 | 21605 |
| `rf54_v040_q592` | this laptop | 1720579 | 4019.1 | 21605 |
| `rf54_v027_q530` | this laptop | 1721054 | 4348.8 | 21605 |
| `rf54_v027_q620` | this laptop | never launched, its queued driver was stopped | — | 21605 |

**The two runs on johwsl continue to the end.** `rf54_v020_q592` and `rf54_v027_q592` stay
unaccelerated on the shipped solver at `7f805d3` and become the unaccelerated cross-check for two of
the six curves: an accelerated and an unaccelerated history of the same condition, landing by
landing.

## The accelerated construction, 2026-09-05 evening

Every curve is two runs: `s_<leg>`, the leg run unaccelerated to 605 s, which is the flow,
temperature and concentration development and the clean wall the resistance is referenced to;
and `a_<leg>`, a restart from that 605 s snapshot with the deposit macro-step from 625 s and
landings on a 900 s grid to 21,605 s of fouling clock. A settle is reused across legs only where
velocity, flux and water are identical, and the six legs are six distinct conditions, so each has
its own. `make_accel.py` builds both halves; `drive_leg.sh` drives one leg end to end and holds a
single solver process while it does, so a machine's lane count is its solver count for this family.

### The three settles that did not survive the change of plan

The settles launched on this laptop for `rf54_v027_q530`, `rf54_v033_q592` and `rf54_v040_q592`
stopped at 140.0, 151.5 and 144.3 s of 605 s, with their logs ending inside a time step and no
solver process left in their directories. They were relaunched from the start.

### Verification of the build on both machines

| item | result |
|---|---|
| this laptop, worktree `pm-rfwang` at `d0646eb` | `git diff d58cf2b HEAD -- src applications` is empty, so the binary at `~/scaleFoam-wt/bin-pm-rfwang` is the repaired macro-step build of `d58cf2b` |
| the work machine, worktree `pm-rfwang` at `d58cf2b` | built into `~/scaleFoam-wt/bin-pm-rfwang`, `~/runs/buildwang.log` `EXIT_RC=0` |
| the work machine, unit case `cases/tests/t06_deposit_macrostep` | all four graded checks pass, `~/runs/testwang.log`: byte identity with acceleration off, ledger residual 5.618e-16, wall-row calcium 0.0004 % at the worst of 9 landings, macro-step resistance 4.574e-14 |

### Lanes

| lane | machine | legs, in order |
|---|---|---|
| `lanes/rf54_v020_q592.lane.log` then `lanes/laptop_chain.log` | this laptop | `rf54_v020_q592`, `rf54_v033_q592`, `rf54_v040_q592` |
| `~/runs/wanglane.log` | the work machine, tmux `wanglane` | `a_rf54_v027_q620` from the settle already landed there, then `rf54_v027_q592`, then `rf54_v027_q530` |

The two unaccelerated runs on the work machine, `rf54_v020_q592` and `rf54_v027_q592` in its
master clone under tmux `wang_rf54_v020_q592` and `wang_rf54_v027_q592`, continue untouched and
are the cross-check.

### Landed

| leg | machine | basis | wall clock, s | landings | fouling clock, s | flow clock, s |
|---|---|---|---|---|---|---|
| `s_rf54_v027_q620` | work machine | unaccelerated settle | 735 | — | 605 | 605 |
| `a_rf54_v027_q620` | work machine | accelerated | 771 | 33 | 21,605 | 628 |

**One settle was restarted by an edit to the script that was driving it.** `drive_leg.sh` was
edited twice while a copy of it was executing, and a shell reads a script by byte offset, so the
running copy re-entered its settle section and `Allrun` cleaned and restarted `s_rf54_v020_q592`
at 19:55. The leg ran through cleanly from that restart. The rule that follows: a lane script is
final before the first lane starts.

### The six curves, as they landed

| leg | machine | settle wall clock, s | accelerated wall clock, s | landings | flow clock, s | speed-up |
|---|---|---|---|---|---|---|
| `rf54_v020_q592` | this laptop | 1,311 | 1,355 | 33 | 657 | 32.9 |
| `rf54_v027_q592` | work machine | 742 | 766 | 33 | 624 | 34.6 |
| `rf54_v033_q592` | work machine | 748 | 767 | 33 | 602 | 35.9 |
| `rf54_v040_q592` | this laptop | 1,419 | 1,190 | 30 | 523 | 41.3 |
| `rf54_v027_q530` | work machine | 733 | 745 | 33 | 610 | 35.4 |
| `rf54_v027_q620` | work machine | 735 | 771 | 33 | 628 | 34.4 |

The speed-up is the fouling clock over the flow clock, 21,605 s divided by the flow time the
accelerated leg actually integrated.

**What is committed.** The six settles and the six accelerated legs go in whole, dictionaries,
`foulingAcceleration.dat`, `wallclock.txt`, `allrun.out` and their conservation traces. The five
unaccelerated cross-check runs go in as their dictionaries, `allrun.out` and resistance history
only: two of them are still running on the work machine and the other three were stopped, so their
per-step conservation traces are 3 to 13 MB of a run this track did not produce, and the cross-check
itself reads their function-object output, which the repository does not carry for any case.
