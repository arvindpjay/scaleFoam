# Track M3: the wall-temperature onset, its shear term, and the combined check

Work order for the onset track of the Pääkkönen match programme
(`project/goals/PAAKKONEN-MATCH-EXECUTION.md`, ADR-094), brought forward by the researcher on
5 September 2026. Specification: `the onset-shear specification` in the PhdResearch
repository. Branch `pm-onset` from scaleFoam `master` at `d58cf2b`, merged from `pm-ceiling` at
`a136992` so that the growth-rate residence-time factor and its unit case travel with this work.
Binary `~/scaleFoam-wt/bin-pm-onset/scaleFoam`.

## 1. Why the track exists

The transport-ceiling finding (the research repository) closed six
questions and left one open. The test section switches from a tenth of the model's diffusion ceiling to
nine tenths of it over about three kelvin of wall temperature, which no Arrhenius law can do, and
Pääkkönen's own held-wall-temperature series says a hot wall alone is not the trigger: at 85 °C
and 0.40 m/s the rate is still about a tenth of the ceiling. The missing term therefore depends on
wall temperature with a threshold character and on shear together. scaleFoam already carries the
threshold half, as the induction gate; this track adds the shear half to it and asks whether the
pair reproduces the test section's measured induction times.

## 2. What is built, in the order it is built

| step | what | where | state |
|---|---|---|---|
| 1 | Specification, including the two candidate forms, the sources, the assumption register and the calibration design | `the onset-shear specification` | done, PhdResearch `59ca3af` |
| 2 | Form (a) in the gate, the shared wall-shear field, the keys and their guards | `src/scaleFoam/fluid/inductionGate.H`, `wallShearField.H`, `shearFactor.H`, `createSpeciesFields.H`, `createPhreeqcRM.H`, `phreeqcStep.H` | done, `8c2f84d` |
| 3 | Unit case, four graded checks | `cases/tests/t07_onset_shear/` | built, `8c2f84d` |
| 4 | Regression of the refactor against the growth-rate factor's own family | `cases/tests/t05_shear_factor/` | queued |
| 5 | Combined check: gate, deposit resistance and macro-step together | `cases/tests/t08_onset_macrostep_feedback/` | built, `8c2f84d` |
| 6 | Calibration of `inductionA`, `inductionB` and the exponent on the test section's measured induction times | `calibrate_onset.py` beside this file | script done; the fit re-runs when the corrected digitisation lands |
| 7 | Onset legs on the rebuilt anchor, 20 mm substrate | `pmo_generate.py` beside this file | generator done; legs pending compute |

## 3. The graded checks, and what each one would catch

**T-07, the unit case.** Twelve sub-cases on the plane-Couette fixture the T-05 family uses, where
the wall shear is the closed form $\mu U_{lid}/H$ on every face and the term's value is known
before the solver runs.

| check | claim | what it would catch |
|---|---|---|
| G1 | with `inductionShearExponent 0` every written field is byte-identical to a run with the keys absent, and at a lid whose own shear is the reference the fields agree to $10^{-8}$ | a term that is not truly off when it is declared off |
| G2 | the stored `inductionTime` on a bare face equals the prescribed value times $(\tau_w/\tau_{ref})^p$ to nine figures, at factors 1, 2 and 4 | a wrong exponent, a wrong reference, or a factor applied to the clock instead of the time |
| G3 | `shearFactorSource frozen` writes byte-identical fields to the recomputing source under frozen flow | a capture that happens at the wrong step, or a held field that is not held |
| G4 | a run at $t_{ind}$ 30 s with the term doubling it reproduces a run at $t_{ind}$ 60 s with no term, over an accelerated window, in every field and in the first macro-step's $\Delta t_{foul}$ | a macro-step criterion reading the unmodified induction time, or a $\Psi$ advance that ignores the term |
| guards | four messages, three aborts and one warning | a silently ignored key, in particular the exponent set while the gate is off |

**T-08, the combined check.** ADR-095 decision 4 refuses to run the onset model with the deposit
macro-step until a graded check of its own exists; this is it. The rebuilt anchor's mesh style at
20 axial cells over the 200 mm plate, 19 mm of water above the test section's own 20 mm block, the
deposit-resistance interface on both sides, the gate running its own law, macro-stepping on, and
the upstream half of the plate given an earlier onset by seeding its nucleation clock at 0.999 of
its threshold. Nothing else differs between the halves.

| check | claim |
|---|---|
| G1 | the interface heat flux falls on the scaled half and rises on the bare half, and the diverted fraction is reported against the scale $q'' R_{layer} h$ |
| G2 | the bare half's clock runs faster after the diversion, measured both as its own stored $t_{ind}$ and as $\mathrm{d}\Psi/\mathrm{d}t$, so the second reading assumes nothing about the law |
| G3 | the deposit ledger closes across the flow clock and the macro-steps |
| G4 | the thickness difference between the halves shrinks once both are open |

## 4. The calibration design

Section 8 of the specification. Three unknowns, $A$, $B$ and $p$, on a model that is linear in all
three, so the fit is a least-squares solve with no starting guess. The conditions ($T_s$,
$\Omega_w$, $\tau_w$) come from named solver legs of `pm_anchor`, `pm_matrix` and `pm_ceiling` on
the declared calibration; the induction times come from the digitised test section curves. Four fits are
reported side by side with their held-out residuals, because the dataset's own scatter is large
enough that no single fit deserves to stand alone.

## 5. Compute

Every run detached, with the laptop held at four or fewer solver processes because the other
tracks of the programme hold the rest. `PROGRESS.md` beside this file records each run with its
PID, its window and its outcome.
