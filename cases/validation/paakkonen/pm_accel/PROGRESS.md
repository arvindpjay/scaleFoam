# pm_accel: run-by-run record

Track of the Pääkkönen match programme that repairs and validates the deposit macro-step. Plan:
`IMPLEMENTATION-PLAN.md`. Worktree `~/scaleFoam-wt/pm-accel`, branch `pm-accel` from `master` at
`06170bb`, private binary `~/scaleFoam-wt/bin-pm-accel/scaleFoam`.

---

## 5 September 2026, setup

**Two binaries in one folder.** `~/scaleFoam-wt/bin-pm-accel/scaleFoam.master` is the build of
this worktree taken before any change was made to it, so it is `master` at `06170bb`;
`scaleFoam` is the current build. Both were copied to `johwsl` under `~/bin-pm-accel/`. The
byte-identity check of the unit case compares the two with acceleration disabled.

**The smallest failing case.** `d01_repro` is the finished twin `pm_rf/rf147_v027_q576` restarted
from its own 3,605 s snapshot: the same mesh, the same dictionaries, the same water, the same
deposit. Twenty seconds of flow clock, then macro-steps of at most 300 s to 4,805 s. It costs
81 s of wall clock on `johwsl` at four threads. `d02_fixed` is the identical case on the corrected
solver.

---

## 5 September 2026, `d01_repro`: the defect reproduced

`johwsl`, tmux session `d01repro`, log `~/runs/d01repro.log`, binary `scaleFoam.master`, four
threads, wall clock 81 s, exit 0.

| macro-step | fouling time (s) | Δt_foul (s) | maximum deposit (µm) | maximum rate (mol/m³ s) |
|---|---|---|---|---|
| 1 | 3,900 | 274.9 | 3.3713 | 0.09631 |
| 2 | 4,200 | 300 | 3.3905 | 0.007081 |
| 3 | 4,500 | 300 | 3.4003 | 0.003644 |
| 4 | 4,800 | 300 | 3.4069 | 0.002433 |
| 5 | 4,805 | 5 | 3.4070 | 0.001814 |

The rate falls 13.6-fold across the first macro-step and keeps falling, and the deposit stops
growing: the same signature the 3 September W-04 run showed at 23-fold. **The diagnosis is in the
log's solver counts.** `Solving for C_Ca` appears 402 times, and every one of them lies between
3,605.1 s and 3,625 s, the twenty seconds of flow clock taken before macro-stepping began (two
half-steps of Strang on each of two hundred time steps, plus the two of the restart step). After
macro-stepping began there is not one species solve. The equilibration windows ran the geochemical
sink on a wall row that received no advective or diffusive resupply.

The cause is in `src/scaleFoam/scaleFoam.C`: `skipSpeciesInPIMPLE` was formed from
`strangSplitting && isChemStep`, while the chemistry block forced SNIA whenever the phase was
`EQUILIBRATING`. With the production setting of ADR-072 — Strang at `chemistryInterval 1` —
`isChemStep` is true on every time step, so the PIMPLE loop left the species to a branch that was
not taken and `fluid/cEqn.H` ran nowhere. The ADR-018 drift reset had hidden it by re-supplying
the wall row after every chemistry call; the transported-excess basis of ADR-086 removed the reset
and the depletion persisted and compounded.

---

## 5 September 2026, `d02_fixed`: the repair

`johwsl`, tmux session `d02fixed`, log `~/runs/d02fixed.log`, binary `scaleFoam`, four threads,
wall clock 144 s, exit 0. The same case and the same dictionaries as `d01_repro`.

| macro-step | fouling time (s) | flow clock (s) | maximum deposit (µm) | maximum rate (mol/m³ s) | wall-row Ca (mol/m³) |
|---|---|---|---|---|---|
| 1 | 3,900 | 20.1 | 3.3713 | 0.096311 | 3.3207179 |
| 2 | 4,200 | 40.1 | 3.6317 | 0.096306 | 3.3207209 |
| 3 | 4,500 | 60.1 | 3.8921 | 0.096304 | 3.3207218 |
| 4 | 4,800 | 80.1 | 4.1524 | 0.096303 | 3.3207223 |
| 5 | 4,805 | 100.1 | 4.1568 | 0.096302 | 3.3207227 |

The rate is constant to five significant figures over four macro-steps where it had fallen 53-fold,
the plate-mean wall-row calcium moves by 1.4 parts in a million, and the deposit grows linearly at
0.2604 µm per 300 s macro-step. `Solving for C_Ca` appears 2,402 times, in every window.

**The deposit ledger closes.** `foulingLedger.dat`: this run laid 2.8821731×10⁻⁷ mol on the wall,
of which 4.9175886×10⁻⁹ mol were booked on the flow clock by `fluid/scaleAccumulation.H` and
2.8329972×10⁻⁷ mol by the macro-steps. The residual is 2.1×10⁻²² mol, 7.3×10⁻¹⁶ of the total, and
the worst single face is 4.7×10⁻¹⁵ of its own.

**The interface behaves as ADR-071 says it should.** The plate-mean water-side interface
temperature is flat at 335.421 K while the metal side rises 335.5569 → 335.6008 K over the
1,200 s of fouling clock: the deposit's resistance appears on the metal, and the water-side
surface temperature, which is what the rate law reads, does not move.

---

## 5 September 2026, `a01_rf54_accel`: the acceptance run

`johwsl`, tmux session `a01accel`, log `~/runs/a01accel.log`, binary `scaleFoam` at
scaleFoam `c1a2394`, four threads. The `pm_rf/rf54_v027_q576` configuration restarted from its own
605 s snapshot, acceleration from 625 s, macro-step landings on the write grid of that run
(`writeOffset` 5 s, `writeInterval` 900 s), equilibration windows closing on a settled-rate test
at a tolerance of 10⁻⁵ with a floor of 100 steps and a cap of 200, to 18,005 s.
**Wall clock 661 s, exit 0, 29 macro-steps.**

| quantity | accelerated | unaccelerated | agreement |
|---|---|---|---|
| fouling resistance, metal side, worst landing (853 s, the first) | 7.766e-7 | 7.896e-7 m²K/W | 1.63 % |
| fouling resistance at the last compared landing (15,305 s) | 1.232439e-5 | 1.232391e-5 m²K/W | 0.004 % |
| plate-mean deposit, worst landing | — | — | 0.229 % |
| deposition rate, 853 to 15,305 s | 7.765449e-10 | 7.747029e-10 m/s | 0.238 % |

Twenty-six of the twenty-nine landings are compared; the unaccelerated reference is still running
and its function-object series reaches 15,305 s, so the last three landings are closed when it
lands. The deposit ledger closes over the whole run: 5.1224109e-6 mol laid down, 6.0582478e-9 mol
of it on the flow clock and 5.1163527e-6 mol by the macro-steps, residual 1.3e-15 of the total and
5.9e-16 on the worst face.

Cost: 17,400 s of fouling clock on 539 s of flow clock, a ratio of 33.4. At the 0.123 s per time
step this run measured on `johwsl`, the unaccelerated integration of the same window is about
21,400 s against the 661 s it took: a wall-clock factor of 32.

Post-processing: `collect.py` writes `results_unaccel.csv`, `results_accel.csv`, `results_diag.csv`
and `acceptance.txt`; the figure is `writing/figures/scripts/pm10_accel_vs_unaccel.py` in the
PhdResearch repository.

---

## 5 September 2026, `a02_rf147_accel`: the same on the twin with a complete reference

`johwsl`, tmux session `a02`, log `~/runs/a02.log`, binary `scaleFoam`, four threads. The
`pm_rf/rf147_v027_q576` configuration restarted from its own 605 s snapshot to 4,505 s, everything
else as `a01_rf54_accel`. That twin finished its 4.98 h unaccelerated history, so every landing
has a reference. **Wall clock 303 s, exit 0, 13 macro-steps, all 13 landings compared.**

| quantity | accelerated | unaccelerated | agreement |
|---|---|---|---|
| fouling resistance, metal side, worst landing | — | — | 0.545 % |
| fouling resistance at the end, 4,505 s | 3.050677e-6 | 3.054184e-6 m²K/W | 0.115 % |
| deposition rate, 855 to 4,505 s | 6.333298e-10 | 6.328479e-10 m/s | 0.076 % |

Deposit ledger: 9.3645713e-7 mol laid down, 4.8935263e-9 on the flow clock and 9.3156361e-7 by the
macro-steps, residual 3.4e-16 of the total and 6.3e-16 on the worst face. Fouling clock 4,505 s on
256 s of flow clock, a ratio of 17.6.

---

## 5 September 2026, `cases/tests/t06_deposit_macrostep`: the unit case

`johwsl`, tmux session `t06`, log `~/runs/t06.log`, staged under `~/runs/t06/` with the repository's
relative layout so the chemistry database resolves. One coarse conjugate case (20 axial cells over
the anchor family's wall-normal grading, 1,700 cells, 100 chemistry cells, 20 kinetic wall cells)
developed once and run four ways (12, 9, 116 and 61 s of wall clock at two threads), then graded
by `check_macrostep.py`. **All four checks pass.**

| check | measured | verdict |
|---|---|---|
| G1, byte identity with `master` when acceleration is off | 0 of 30 files differ | PASS |
| G2, the deposit ledger closes | global 5.62e-16, worst face 5.10e-16 | PASS |
| G3, wall-row calcium at each landing | 9 landings, worst 0.0004 % (tolerance 0.5 %) | PASS |
| G4, the resistance a macro-step adds | 160 face-steps, worst 4.57e-14 (tolerance 1e-9) | PASS |

The case writes fifteen significant digits so that those residuals are round-off rather than the
precision of the output. Its own speed-up is 1.9-fold, because it lands every 40 s on a 20 s
window: it is built to make each landing exactly comparable, not to be fast.
