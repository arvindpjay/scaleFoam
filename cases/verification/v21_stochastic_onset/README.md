# V-21: the stochastic nucleation and growth model

Verification of the random-onset model that gives each wall face its own random onset
threshold and a coverage fraction that rises after it nucleates.
Specification: `the stochastic-onset specification` (in the research
repository); the fixed-threshold onset it extends is
`the induction-gate specification`, verified by V-15.

## What the random-onset model changes, and therefore what has to be checked

Fixed-threshold onset opens every face at exactly its own induction time, so
faces at similar conditions open together and the rate steps from zero to full
in one instant. The random-onset model replaces that fixed threshold by a Weibull
threshold of **unit mean**, so the onset time becomes a distribution whose mean
is the fixed-threshold induction time, and multiplies the rate by the fraction of
the face that deposit has covered, which rises over a coverage time. Three
further terms follow the same pattern and are the researcher's extension of it:
a persistent per-face attachment efficiency of unit mean, a per-face deposit
porosity drawn from a range with the deposit MASS held as the conserved
quantity, and a lateral-growth kernel that spreads each face's deposition
increment over its wall-patch neighbourhood. The attachment efficiency was
then redefined as a sticking fraction: what does not stick becomes suspended
solid, carried by the flow out of the domain, and the species balance closes
across solution, wall and flow. Seven things therefore have to hold.

| Case | Question | Acceptance |
|---|---|---|
| **V-21a** `v21a_reduction` | Does a case that does not ask for the random-onset model still get exactly what it got before? | Every field V-15 writes is identical byte for byte with the random-onset model off and with the random-onset model at its fixed-threshold limits |
| **V-21b** `v21b_onset_statistics` | Is the onset time really drawn from the distribution the specification claims, with the fixed-threshold induction time as its mean? | Kolmogorov-Smirnov distance below the 95 % bound `1.36/sqrt(N)` for both `onsetSpread 1` and `onsetSpread 3`; sample mean within three standard errors of the prescribed induction time |
| **V-21c** `v21c_coverage` | Is the coverage fraction, and the step average of it that the rate is multiplied by, the Avrami form it claims to be? | Closed form against Simpson quadrature to 1e-9 of the coverage time; the written `coverage` field against the Avrami form of the written `nucleationTime` to 1e-8 |
| **V-21d** `v21d_mass_balance` | Does the deposit ledger stay closed when the rate factor is a fraction on hundreds of consecutive chemistry steps? | The deposit invariant closes exactly; the departure of `scaleDeposited/(calciteMoles - baseline)` from the geometric constant falls as the deposit grows and is smaller than the same statistic on the random-onset-model-off run; the random-onset-model-off run reproduces the binary predating it byte for byte |
| **V-21e** `v21e_lateral_growth` | Does lateral growth move deposit sideways without creating or losing any, and does it smooth the profile? | The total deposited moles match the unsmoothed run to round-off; the jaggedness index falls once the kernel is wide enough to reach a neighbour; `lateralGrowth 0` is one of the limits V-21a holds bit for bit against the binary predating it |
| **V-21f** `v21f_suspended_balance` | With only part of the reaction sticking, does the mass that does not stick end up somewhere, and does the balance across solution, wall and flow close? | The species balance closes to 1e-6 relative at every step; what the wall handed to the flow equals what is in the domain plus what has left it; the wall mass survives rescaling `A_r` by `1/p_a`; `attachmentProbability 1` with no spread reproduces the run without the random-onset model field for field |
| **V-21g** `v21g_attachment_and_porosity` | Do the two properties a face keeps for the whole run, its attachment efficiency and its deposit porosity, reach the arithmetic they are supposed to reach? | The efficiency has unit mean over the plate and a face keeps exactly its own efficiency of the reaction extent; the porosity lies in its range, the conductivity follows the mixing rule at that porosity, and the thickness per mole follows `V_m/(1 - phi_f)` face by face |

## Running them

Each directory has its own `Allrun`. The first three and V-21g take minutes;
V-21d and V-21e each run the Paakkonen anchor case three times.

```bash
source /usr/lib/openfoam/openfoam2312/etc/bashrc
export PHREEQCRM_DIR=$HOME/scaleFoam/deps/PhreeqcRM/install

cd v21a_reduction        && ./Allrun     # about 4 minutes
cd ../v21b_onset_statistics && ./Allrun  # about 3 minutes
cd ../v21c_coverage      && ./Allrun     # about 1 minute
cd ../v21d_mass_balance  && ./Allrun     # about an hour, three anchor runs
cd ../v21e_lateral_growth && ./Allrun    # about half an hour, three anchor runs
cd ../v21f_suspended_balance && ./Allrun # about twenty minutes, three anchor runs
cd ../v21g_attachment_and_porosity && ./Allrun   # under a minute
```

Two of them can compare against the binary built before the random-onset model existed,
which is the strongest form of the regression. Build it once and point the
runs at it:

```bash
git -C ~/scaleFoam worktree add /tmp/socref --detach <commit this branch was cut from>
( cd /tmp/socref/src/scaleFoam \
  && source /usr/lib/openfoam/openfoam2312/etc/bashrc \
  && PHREEQCRM_DIR=$HOME/scaleFoam/deps/PhreeqcRM/install \
     FOAM_USER_APPBIN=/tmp/socrefbin wmake )

export REF_BIN_DIR=/tmp/socrefbin
export SOC_BIN_DIR=$FOAM_USER_APPBIN
```

Without `REF_BIN_DIR` both cases still run: V-21a still compares the random-onset model at
its limits against the random-onset model off, and V-21d still checks the ledger. That is
the pair of comparisons that stays meaningful once this branch is merged and
the binary predating it is history.

## What each case is made of

**V-21a** copies V-15 three times and runs its four passes in each copy: with
the random-onset model off, with the random-onset model on at its fixed-threshold limits, and with
the binary predating it. Every file in every saved pass is checksummed. The fields
the random-onset model adds of its own (`onsetThreshold`, `nucleationTime`, `coverage`,
`attachmentEfficiency`, and with a porosity range also `depositPorosity` and
`depositKappaEffField`) are reported separately and left out of the identity,
since a reference run could not have written them.

**V-21b** takes V-15's geometry, refines the wall to 400 faces and bypasses the
induction law with a prescribed uniform induction time. Every face then sees
identical conditions, so the only thing separating their onset times is the
threshold each was given, and the sample is a clean draw from the threshold
distribution with nothing fitted. The Kolmogorov-Smirnov statistic is the same
number for `onsetSpread 1` and `onsetSpread 3` because the two draws share the
same uniform variates and the statistic is invariant under the monotone
transform between them; that is a property of the test, and a sign that the
shape parameter is entering where it should.

**V-21c** has two halves. `t_coverage` compiles the shipped header
`src/scaleFoam/fluid/stochasticOnset.H` itself, so what it checks is the code
the solver runs, and compares the closed form and its step average against
composite Simpson quadrature of the definition, checks that the fixed-threshold
limits return an exact one and an exact open fraction, and checks that the
threshold draw has unit mean and is reproducible by seed. The solver half then
runs a case with a coverage time set and compares the written `coverage` field
against the Avrami form of the written `nucleationTime`, face by face and write
by write.

**V-21d** runs the Paakkonen anchor short case with a prescribed induction time
of 60 s and a coverage time of 600 s, so that the faces nucleate early and
spend most of the run inside their coverage window, which is the state that
puts a fractional factor on hundreds of consecutive chemistry steps. The
consistency test is that `scaleDeposited` divided by the increment in
`calciteMoles` since the write before onset is the same geometric constant on
every face and at every written time: the deposit accumulates
`precipRate * chemDt` each step and the reported inventory accumulates the same
allowed extent, so a drift in the discard bookkeeping would separate them and
nothing else in the case would show it. The baseline write is subtracted
because `calciteMoles` reports the kinetic reactant PhreeqcRM holds, which
starts at the case's own `m0`. The ledger has a precision of its own in this
case that owes nothing to a fractional factor, so the random-onset-model-off run is
carried as the control: the departure with the random-onset model on must be smaller than
the control at every write, and must fall as the deposit grows, which is the
opposite of what a drift would do.

**V-21e** runs the anchor short case three times on one seed with the onset
scatter on, differing only in the lateral-growth kernel width: zero, the value
of order one the specification proposes, and the width at which the kernel
spans about one wall cell on that mesh, computed from the reference run's own
final thickness and spacing. The third run exists because of a scale argument
that the second run measures: the kernel width is `c_s` times the local deposit
thickness, and on every mesh in this base a wall cell is a fraction of a
millimetre across while a short run's deposit is a fraction of a micrometre
thick, so at `c_s` of order one the kernel is narrower than a cell by four or
five orders of magnitude and moves nothing. Both numbers are reported.

**V-21f** runs the anchor short case three times: without the random-onset model, with
the random-onset model at a sticking fraction of one, and with half the product sticking,
a spread of 0.3 on it and `A_r` doubled. The doubling is the calibration
argument: the anchor was fitted on measured deposit mass, so the fitted `A_r`
is the product of the gross rate and the mean sticking, and rescaling it by
`1/p_a` should leave the wall mass alone and put the whole difference in the
outlet flux. Every number comes from the balance trace
`suspendedBalance_fluid.dat` the solver writes each step, which carries, in
moles, the reaction extent the gate allowed, what the wall holds, what is in
suspension, what has left the domain and what a clip of a negative transport
undershoot removed. The counters run from the start of a solver invocation, so
the balance is read within one invocation; a restart begins them again.

**V-21g** runs V-15 twice, with the efficiency spread and the porosity range
off and then on, and stops one chemistry step after the gate opens. The stop
is the point of the case. The deposit draws calcium out of the wall row, so a
face that keeps more of the reaction extent leaves less calcium behind it and
reacts more slowly on the step after, and two runs that differ in the
efficiency have already parted company by the second step. On the first
depositing step the two passes hold identical solutions, so the extent
PhreeqcRM returns is the same number face by face and the ratio of what the
faces kept is the efficiency alone. The induction time of 101 s against a 2 s
step opens the gate part way through a step, which puts a fraction on the
factor as well. The baseline inventory is read from the write before the gate
opened, so the kinetic reactant the case starts with never enters the
arithmetic as an assumed number.

## Ensembles

`cases/tests/soc_ensemble.py` turns a set of runs that differ only in
`onsetSeed` into the band the random-onset model predicts: per axial station the mean
deposit thickness, its standard deviation and its 5 to 95 per cent range; the
front position as a distribution over the runs; and the jaggedness index
`J = sum |delta_(i+1) - delta_i| / max delta` of each profile against the
fixed-threshold run.

```bash
python3 ../../tests/soc_ensemble.py --runs run_seed*/ --patch heater \
    --region fluid --front-fraction 0.1 --deterministic run_det/ \
    --out d02_ensemble
```
