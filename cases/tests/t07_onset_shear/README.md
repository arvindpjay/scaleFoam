# T-07: the wall-shear term on the induction time

Unit case for `inductionShearExponent` and `inductionShearTauRef`.
Specification: the research repository in the PhdResearch repository.
Evidence: the research repository.

## The fixture, and why it is this one

The T-05 family's plane-Couette channel: 2 mm of water under a moving lid over a heated solid, one
cell in span, the chemistry running the anchor's own CaCO₃ rate law. Its wall shear is the closed
form $\tau_w = \mu U_{lid}/H$ on every face, so the term's value is known before the solver runs
and every check compares against arithmetic rather than against another run of the same code.

The gate runs on a prescribed `inductionTimeUniform` in every sub-case but the last pair. A
prescribed induction time is the law bypassed, which is what makes the check exact: the stored
`inductionTime` must be that number times the shear term and nothing else. Nine figures is
therefore a fair tolerance.

## The twelve sub-cases

| sub-case | lid, m/s | $\tau_w$, Pa | $p$ | $t_{ind}$, s | what it is for |
|---|---|---|---|---|---|
| `a0_ref` | 0.05 | 0.02 | keys absent | 10⁶ | the reference every off-path claim is made against |
| `a1_p0` | 0.05 | 0.02 | 0 | 10⁶ | the option declared off |
| `a2_matched` | 0.05 | 0.02 | 1 | 10⁶ | the term at a lid whose own shear is the reference |
| `b_v005` | 0.05 | 0.02 | 1 | 10⁶ | factor 1 |
| `b_v010_p1` | 0.10 | 0.04 | 1 | 10⁶ | factor 2 |
| `b_v010_p2` | 0.10 | 0.04 | 2 | 10⁶ | factor 4 |
| `c_frozen` | 0.10 | 0.04 | 1, source `frozen` | 10⁶ | the captured shear against the recomputed one |
| `d_macro` | 0.10 | 0.04 | 1 | 30 | macro-stepping, the term lengthening 30 s to 60 s |
| `d_macro_ref` | 0.10 | 0.04 | keys absent | 60 | macro-stepping, 60 s prescribed directly |
| `g1_tauref_missing` | 0.05 | — | 1, no reference | — | must abort |
| `g2_gate_off` | 0.05 | — | 1, gate off | — | must abort |
| `g3_negative_exponent` | 0.05 | 0.02 | −1 | 10⁶ | must warn and continue |

## The four graded checks

`post.py` writes `results.csv` and returns non-zero if any check fails.

- **G1** With the exponent at zero every written field is byte-identical to a run with the keys
  absent, and at a lid whose own wall shear is the declared reference the fields agree to
  $10^{-8}$. The first is the claim that the option off is the solver without it; the second is
  the claim that the term is one at its reference to the accuracy of the computed shear rather
  than by construction.
- **G2** The wall shear the gate reports matches $\mu U_{lid}/H$ to $10^{-6}$; the factor it
  applies matches $(\tau_w/\tau_{ref})^p$ to nine figures; and the stored `inductionTime` equals
  the prescribed value times that factor to nine figures, at factors 1, 2 and 4. The last is the
  one that matters, because `inductionTime` is what the Scheil clock, the stochastic threshold and
  the macro-step criterion all read.
- **G3** `shearFactorSource frozen` writes byte-identical fields to the recomputing source. The
  flow is frozen through the whole production phase, so capturing the shear once must give what
  re-forming it every chemistry step gives.
- **G4** A run at $t_{ind}$ 30 s with the term doubling it reproduces a run at $t_{ind}$ 60 s with
  no term, over an accelerated window, in every field and in the first macro-step's
  $\Delta t_{foul}$. Everything else about the two runs is identical, so this one comparison tests
  the criterion in `foulingPseudoCFL.H`, the $\Psi$ advance across a macro-step in `scaleFoam.C`
  and the instant the face opens, all at once. It is not exact to the bit, because the solver's own
  wall shear is $0.04$ Pa only to the accuracy of the stress tensor, so the tolerance is $10^{-6}$
  relative.

The guards are graded on their own messages: each must appear, and each must abort or not abort as
the specification says. `g2_gate_off` is the one the specification did not ask for. The key is read
inside the gate's own block, so with `inductionGate false` it would be read by nobody and the run
would quietly carry no shear term at all.

## Running it

```
source /usr/lib/openfoam/openfoam2312/etc/bashrc
export PHREEQCRM_DIR=$HOME/scaleFoam/deps/PhreeqcRM/install
export FOAM_USER_APPBIN=$HOME/scaleFoam-wt/bin-pm-onset
export PATH=$FOAM_USER_APPBIN:$PATH
./Allrun          # generates, runs the twelve sub-cases in sequence, grades them
./Allclean
```

The sub-cases run one at a time on purpose: two OpenFOAM cases started together from one script
were seen to lose the region fields `splitMeshRegions` writes.

## Results

`results.csv` and `results.txt`, run 5 September 2026 on branch `pm-onset` at `dac4b3d`, binary
`~/scaleFoam-wt/bin-pm-onset/scaleFoam`. **22 of 22 graded checks pass.**

| check | number |
|---|---|
| G1, exponent zero against the keys absent | 154 of 154 written fields byte-identical |
| G1, the term at its own reference shear | largest relative field difference $1.205\times10^{-9}$ |
| G2, stored `inductionTime` against the factor the gate applied | agrees to better than $10^{-9}$ at factors 1, 2 and 4 |
| G2, the same against $\mu U_{lid}/H$ | agrees to better than $5\times10^{-9}$ |
| G3, frozen shear source against the recomputing one | 154 of 154 written fields byte-identical |
| G4, the whole macro-step sequence | 4 steps, worst $\Delta t_{foul}$ difference $5.273\times10^{-9}$ |
| G4, the instant the last face opens | 125 s in both runs |
| G4, fields with the nucleation clock excluded | largest relative difference $3.758\times10^{-9}$ |
| G4, the frozen nucleation clock | one chemistry increment, $1.639\times10^{-2}$ |
| guards | three of three, two aborting and one warning, each on its own message |

**Two things the first grading got wrong, and what they taught.**

*The nine-figure claim has to be made against the shear the solver read.* The fixture's own wall
shear departs from $\mu U_{lid}/H$ by about $1.2\times10^{-9}$, which the T-05 family measures
independently, so a check written against the closed form cannot be tighter than that however
exact the term's arithmetic is. G2 now makes both comparisons: the exact one against the solver's
own reported shear at $10^{-9}$, and the fixture one against the closed form at
$5\times10^{-9}$ with the fixture's accuracy quoted beside it.

*The frozen nucleation clock is knife-edged, and the reason is worth keeping.* The clock stops
being advanced the moment a face opens, so its frozen value records which step the crossing landed
on. Criterion 3 of `foulingPseudoCFL.H` sizes the last macro-step so that the clock lands **on**
the threshold, and whether that sum lands one unit in the last place below the threshold or on it
decides whether the face opens on that step or on the next. The twins differ by exactly one
chemistry increment for that reason and for no other: their macro-step sequences agree to
$5\times10^{-9}$ and they open at the same instant, 125 s. The comparison is therefore graded on
the sequence and the onset instant, with the clock reported separately and bounded at one
increment.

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
