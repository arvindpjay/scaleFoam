# T-09: the substrate settle phase and its guard

Specification: the research repository.
Evidence: the research repository.

## The problem this case closes

The fouling macro-step advances the **deposit** clock and leaves the substrate's own thermal
transient on the **flow** clock, which advances by one equilibration window per landing. A thick
block that enters acceleration part-way through its warm-up therefore never reaches steady state
inside the run. The combined check `t08_onset_macrostep_feedback` measured the consequence: the
plate-integrated interface heat flux climbed from 318 to 57,555 W/m² across an accelerated run of
18,005 s on the test section's 20 mm block, so every flux that check read carried a warming block rather
than a deposit.

That case was repaired by hand, with a settling stage added to its `Allrun`. A repair that lives
in a shell script can be left out by the next hand, and the run still finishes and still produces
numbers. The solver now carries the settle as a phase with a guard, and this case is its check.

## What it runs

The t08 fixture exactly: 20 axial cells over a 200 mm plate, 19 mm of water above the test section's own
20 mm block of AISI 316L heated at 57.6 kW/m² over its whole outer face, the deposit-resistance
interface on both sides. One development stage to 5 s is shared by every leg.

| leg | what it is for |
|---|---|
| `off_master` | the build before the settle phase existed, 5 to 25 s |
| `off_settle` | this build, the same dictionaries, no `foulingAcceleration` entry |
| `off_flag` | this build with the dictionary present and both switches false |
| `clocks` | a settle asked for a tolerance it can never reach, so it runs the whole 60 s stage on its cap and the chemistry never runs at all |
| `noguard` | acceleration turned on at 15 s on a block that is still warming |
| `settle_default` | the settle alone at the shipped tolerance of $10^{-4}$, reported and not graded |
| `settle` | the settle at $10^{-5}$, then chemistry, then acceleration to a fouling clock of 3,025 s |

## The six graded checks

`check_settle.py` writes `results.csv` and returns non-zero if any fails.

- **G1** Byte identity with the feature off, twice: against the build before the phase existed,
  and with the dictionary present and both switches false. The default of `settleSubstrate false`
  is what makes every case in the repository unchanged on this build.
- **G2** The settle ends on the settled flux rather than on its cap, and the exit flux equals the
  applied 57,600 W/m² within 0.1 %. At steady state every watt entering the outer face of the
  block leaves through the interface, so this one number checks the block and the measure at once.
- **G3** A run that enters acceleration on this block without the settle is refused, and the
  message names the drift it measured and the option that fixes it.
- **G4** With the settle on, the first macro-step's landing flux equals the settled exit flux
  within 0.1 %. The settle is what the production phase inherits, and this is the check that it
  inherits it.
- **G5** The settle advances neither the deposit clock nor the induction clock. The `clocks` leg
  seeds the nucleation progress at a quarter of its threshold and runs a settle over the whole
  stage, so "unchanged" is measured against a value the settle could plausibly have moved.
- **G6** The deposit ledger closes on the accelerated leg that follows a settle.

## Construction guards

`Allrun` sources `cases/scripts/caseGuards.sh` and uses all three of its checks. They close two
traps that let a case run to completion and produce numbers that test nothing, both found by t08
on 5 September 2026.

- **`setFields` carries no `-time` option in v2312, and no `-latestTime` either.** It reads and
  writes the time the **case's** `controlDict` starts from. A later time is therefore seeded by
  setting `startFrom latestTime` (or `startFrom startTime` with `startTime` set to that value)
  before the call, or by copying the time directory, and never by a command-line switch. Its
  failure is silent to a script that does not read its return code. `sfg_setfields` runs it,
  checks the return code, checks the log reached its own `End`, checks the target field's checksum
  changed, and checks the seeded value is in the field afterwards.
- **`writeControl adjustableRunTime` counts write times from the start time of the stage.** A
  stage shorter than one write interval writes nothing at all and the stage after it restarts from
  the state before it. `sfg_stage_window` checks each stage before it runs and `sfg_wrote` checks
  the time directory afterwards.

## Running it

```
source /home/andam/scaleFoam-wt/pm-settle/env-pm-settle.sh
./Allrun
./Allclean
```

`SETTLE_BIN` and `MASTER_BIN` may be set in the environment; they default to
`~/scaleFoam-wt/bin-pm-settle/scaleFoam` and `~/scaleFoam-wt/bin-pm-onset/scaleFoam`, the latter
being the build of `master` before this branch.

## Results

`results.csv`, run 5 September 2026 on branch `pm-settle`, binary
`~/scaleFoam-wt/bin-pm-settle/scaleFoam`. **8 of 8 graded checks pass**, with one row reported and
not graded.

| check | measured | expected |
|---|---|---|
| **G1** byte identity, the dictionary absent | 31 files compared, 0 differ | 0 |
| **G1** byte identity, the dictionary present with both switches false | 31 files compared, 0 differ | 0 |
| **G2** how the settle ended | on the settled flux, after 710.0 s of flow clock and 7,100 steps, drift $9.33\times10^{-6}$ | on the settled flux |
| **G2** settled flux against the applied power | 57,590.28 W/m², 0.0169 % | within 0.1 % of 57,600 W/m² |
| **G3** acceleration on a warming block | refused, exit code 1, the message naming a drift of 181.03 % over the last fifty flow steps (1,095.48 to 3,078.67 W/m²) and `foulingAcceleration.settleSubstrate` | refused |
| **G4** the first macro-step's landing flux | 57,585.12 W/m² against the settled 57,590.28, 0.0089 % | within 0.1 % |
| **G5** the deposit and induction clocks across a settle | both change by exactly 0; the case enters carrying the nucleation seed thickness $1.26\times10^{-11}$ m and a nucleation progress of 0.25 and leaves carrying the same | 0 |
| **NOTE** the settle at the shipped tolerance $10^{-4}$ | 535.0 s of flow clock, 5,350 steps, exit 57,513.56 W/m², 0.1501 % from the applied power | reported, not graded |
| **G6** the deposit ledger after a settle | global $5.78\times10^{-16}$, worst face $7.01\times10^{-16}$ | $< 10^{-9}$ |

**What the tolerance buys.** The interface flux enters the settle at 65.70 W/m², a block
essentially cold, and approaches its steady value geometrically. The tolerance asked for therefore
sets how much of the approach is left on the table: the shipped $10^{-4}$ stops 0.150 % short of
the applied power in 535 s, and $10^{-5}$ stops 0.0169 % short in 710 s. The graded leg asks for
$10^{-5}$ and the reported leg measures the default beside it.

### Two defects found while writing the checks

1. **A mixed boundary condition writes `refValue` before `value`.** A patch-field reader that takes
   the first `List<scalar>` after the patch name returns the reference value rather than the face
   values, which put the first landing's interface flux at 71,026.90 W/m² instead of 57,585.12 on
   the first run: a 23.3 % error that looked like a physical result. Any reader of a
   `scaleResistanceCoupledMixed` patch has to match the lower-case keyword `value`.
2. **This family's cases start every wall face at a nucleation seed thickness of
   $1.26\times10^{-11}$ m.** A check written as "the deposit thickness is zero" fails on a case
   that never deposited. G5 therefore compares the field across the phase.
