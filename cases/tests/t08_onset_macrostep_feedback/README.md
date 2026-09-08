# T-08: the onset gate, the deposit resistance and the macro-step together

ADR-095 decision 4 refuses to combine the onset model with the fouling macro-step until a graded
check of its own exists. This is that check.
Specification: the research repository.
Evidence: the research repository.

## What it runs

One conjugate case built from `base/` by `Allrun`: the rebuilt anchor's mesh style at 20 axial
cells over a 200 mm plate, 19 mm of water above **the test section's own 20 mm block of AISI 316L**, the
wall-normal grading and reactive depth every calibrated number was measured on, the
`scaleResistanceCoupledMixed` interface on both sides, and the induction gate running its own law.

The flow and heat develop once, to 5 s, with the gate off. The production leg then restarts from
that state with the gate on and macro-stepping on, and runs to a fouling clock of 18,005 s with
landings every 400 s.

**The upstream half of the plate is given an earlier onset.** Its nucleation clock is seeded at
0.999 of its threshold through `setFields`, so it opens within a second while the downstream half
waits for its own induction time, which the gate's shipped constants put near 800 s at this
plate's wall temperature and saturation ratio. Nothing else differs between the two halves, so
every difference that develops between them is the model's own feedback.

**Why 20 mm and not the anchor's 2 mm.** A face that scales first diverts its heat sideways through
the metal towards its bare neighbour, and the lateral conduction path that diversion travels is
what the block thickness sets; at 2 mm the case would measure the mesh rather than the physics.
Section 10 of the specification carries the other three reasons, and the ceiling ladder already
priced the change at 0.9962 of the clean-plate rate.

## The four graded checks

`check_onset_feedback.py` writes `results.csv` and returns non-zero if any check fails.

- **G1** The interface heat flux falls on the scaled half and rises on the bare half over the run.
  The two halves moving in opposite senses is only possible if the block carries flux sideways, so
  this one comparison tests the diversion rather than a general drift. The diverted fraction is
  reported beside the scale it should be judged on, $q'' R_{layer}$ as a temperature drop against
  the fluid-side drop $q''/h$.
- **G2** The bare half's clock runs faster after the diversion than before, read two ways: as its
  own stored `inductionTime`, which must fall, and as $\mathrm{d}\Psi/\mathrm{d}t$ measured on the
  nucleation progress the gate stores, which must rise. The second reading assumes nothing about
  the law.
- **G3** The deposit ledger closes: the moles laid on the wall equal the moles booked on the flow
  clock plus the moles booked by the macro-steps, globally and on the worst single face.
- **G4** The thickness difference between the halves shrinks once both are open, rather than
  growing. The bare half is hotter after the diversion and grows faster, so the deposit levels
  itself; a difference that grows would mean the feedback runs the other way.

## Running it

```
source /usr/lib/openfoam/openfoam2312/etc/bashrc
export PHREEQCRM_DIR=$HOME/scaleFoam/deps/PhreeqcRM/install
export FOAM_USER_APPBIN=$HOME/scaleFoam-wt/bin-pm-onset
export PATH=$FOAM_USER_APPBIN:$PATH
./Allrun
./Allclean
```

## Results

`results.csv`, run 5 September 2026 on branch `pm-onset`, binary
`~/scaleFoam-wt/bin-pm-onset/scaleFoam`. **11 of 11 graded checks pass**, with two rows reported
and not graded because they carry findings the checks were not written to look for.

| check | number |
|---|---|
| the flux estimator against the applied $q''$ | 57,501.9 against 57,600 W/m², 0.17 % |
| **G1** flux on the scaled half | 57,720.10 → 57,680.69 W/m², **−0.0683 %** |
| **G1** flux on the bare half | 57,474.67 → 57,482.80 W/m², **+0.0142 %** |
| **G1** the diversion against $q'' R_{layer}$ | 0.0684 % of the plate mean, against a layer that carries 1.296 µm, $R_{layer} = 1.336\times10^{-6}$ m²K/W and $q'' R_{layer} = 0.077$ K of extra drop |
| **G2** stored $t_{ind}$ on the bare half while the upstream deposit grows | 3440.92 → 3439.42 s, **−0.0436 %**: the clock runs faster |
| **G3** deposit ledger | global residual $3.62\times10^{-16}$, worst face $4.97\times10^{-16}$ |
| **G4** the seeded half's lead, from its peak | $1.367\times10^{-6}$ m at 4405 s → $-2.994\times10^{-6}$ m at 18,005 s, crossing zero at 6805 s |

**The window matters, and finding it was most of the work.** The two halves are compared over the
landings on which only the seeded half carries a deposit. The bare half is ten cells at ten
different temperatures, so its hottest cell opens before its coolest and its mean clock is still
under one when the first of them has begun to deposit; the window is therefore set by the bare
half's own thickness rather than by its clock.

### Two findings the checks were not written to look for

**The upstream half's chemistry retards the downstream onset, and it does so fifty times harder
than the thermal diversion advances it.** Across the landing on which the upstream half lays its
first deposit, the downstream half's induction time rises from 3362.05 to 3440.92 s, **+2.35 %**,
which is 53 times the −0.0436 % the diversion then delivers and of the opposite sign. The upstream
reaction takes calcium out of the water reaching the downstream half, its saturation ratio falls,
and its induction lengthens. On this plate the model therefore **retards the onset front
downstream through depletion**, and the thermal diversion is a second-order correction to that.
Any reading of a modelled onset front on a plate that scales from one end has to carry this.

**Self-levelling erases the head start; it does not make a plate uniform.** The seeded half's lead
peaks at 1.367 µm, is erased at 6805 s and reverses; by 18,005 s the downstream half carries
10.75 µm against the upstream half's 7.76 µm. The cause after the crossing is the plate's own
axial temperature rise rather than the deposit feedback: the downstream half sits at the end of a
developing thermal layer and is the hotter of the two, so it outgrows the upstream half once it
has opened.

### Three defects this case found in itself, and how they were fixed

1. **The macro-step advances the deposit clock and not the substrate's.** The substrate's thermal
   transient runs on the flow clock, which barely moves during acceleration: ten seconds of flow
   per four hundred seconds of fouling on this case. A 20 mm block entering acceleration at 5 s of
   development never reaches steady state inside the run, and the interface flux climbed from 318
   to 57,555 W/m² over the whole 18,005 s while it warmed. Every flux the checks read would have
   been a warming block rather than a deposit. The case now settles the block on the flow clock
   first, with the chemistry switched off, and the flux estimator against the applied $q''$ is the
   check that it worked.
2. **`setFields` has no `-time` option in v2312 and its failure was swallowed.** The seed was
   never applied on the first two runs, the two halves then differed only by the thermal entry
   length, and the case ran to completion testing nothing. `Allrun` now reads the dictionary from
   `system/fluid/`, checks `setFields` reached its own `End`, and checks the seed value is in the
   field before the leg starts.
3. **`writeControl adjustableRunTime` counts write times from the start time.** A settling stage
   ending at 800 s from a start at 5 s wrote nothing at all, so the leg restarted from the
   development state. The stage now ends one whole interval after its start.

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

## The settle is now a solver phase

The thermal settling stage this case added to its own `Allrun` on 5 September 2026 is now a phase
of the solver, `foulingAcceleration.settleSubstrate`, with a guard that refuses acceleration on a
block whose interface flux is still drifting. Specification:
the research repository; unit case `cases/tests/t09_substrate_settle`.

This case keeps its hand-built settling stage, so that the eleven numbers recorded above stand on
the run that produced them. Its production leg passes through the new guard on the deferred path
(the leg restarts at exactly its own `startTime`, so the drift is formed at the end of the first
equilibration window instead of at the entry to it) and the measured drift there is
$3.96\times10^{-6}$, against the default tolerance of $10^{-4}$: the hand-built stage did settle
the block.
