# T-05 progress log

Track M4 of the Pääkkönen match programme. Worktree `~/scaleFoam-wt/pm-ceiling`,
branch `pm-ceiling` from `master` at `31b4c8f`.
Specification: the research repository.

Every entry carries the date, what was run, and what it returned.

## 2026-09-05

**Worktree and baseline.** `pm-ceiling` cut from `master` at `31b4c8f`, solver built
into the worktree's own `bin/`. `Alltest` 4 of 4 and the U-7 deposit-balance unit test
`cases/tests/t03_kern_seaton_unit` 7 of 7 on the unchanged sources.

**Specification written** and approved for implementation:
the research repository. Its two load-bearing readings are recorded
there: the test section's own Fig. 9 (Pääkkönen 2012) falls 7.5 times over the velocity set at a
held initial wall temperature with the flux rising, and the rebuilt anchor reproduces
the test section's surface temperatures to 1.3 K, so a 15 K span cannot carry the measured
collapse through any activation energy.

**Implementation** (`207f0ba`). The factor acts at the PhreeqcRM unpack by multiplying
into the induction gate's own `gateFactor`, so one number scales the moles booked as
calcite and the increment applied to the transported totals. Off by default. Guards
refuse `depositionModel thermal`, `kineticsWallOnly false`, a non-positive `tau_ref`, a
malformed clip and an unrecognised source word, and warn on a negative exponent.
`Alltest` 4 of 4 and U-7 7 of 7 after the change.

**Fixture, first attempt: a closed box with a moving lid.** The wall shear came out
between 0.0012 and 1.79 Pa against the 0.2 Pa a plane Couette flow would give. A box
closed at both streamwise ends is a lid-driven cavity: the lid drives a net flux the end
walls block, a pressure gradient builds and the flow recirculates. Recorded here because
the shape of the failure is the check that the fixture is doing what it claims.

**Fixture, second form: streamwise-cyclic plane Couette.** The two streamwise ends of the
fluid are a cyclic pair. The domain stays closed to mass, the fields are uniform in the
flow direction and the steady solution is the linear Couette profile. The solver's wall
shear then reads 0.0199999999759 to 0.0200000000147 Pa against the closed form
$\mu U_{lid}/H = 0.02$ Pa at $U_{lid} = 0.05$ m/s, a relative departure of $7\times10^{-10}$
over the plate.

**Lid velocities lowered to 0.05 and 0.10 m/s.** The first pair, 0.5 and 1.0 m/s, put the
Courant number at 10 and 20 on the 1 mm axial spacing and the 1.0 m/s development phase
aborted on a negative temperature. The development timestep is now 0.005 s and the
Courant number 0.25 and 0.50. The shear ratio between the two legs is still exactly two,
which is the quantity the test reads.

**A pre-existing conservation drift, found by the closed domain.** The first conservation
runs missed by 83 % of the calcite laid down. The cause lies outside the shear factor: the
sodium and chloride of this water enter no reaction, and both grow by
$1.09\times10^{-5}$ per chemistry call in the run with the factor off, by
$1.10\times10^{-5}$ in the run with it on, and by the same number again at a different lid
velocity. A round trip through PhreeqcRM inflates every mapped species in the chemistry
zone by that amount, and on a closed domain it accumulates linearly in the number of
chemistry calls: 0.11 % over a hundred calls, 0.98 % over a thousand. No anchor case has
shown it because an open channel flushes the domain.

Test (c) now uses that measurement as its ruler. The two conservation
sub-cases put the chemistry zone over the whole channel, so one call multiplies every
species' domain total by the same number and the sodium ratio is exactly the factor the
calcium would have followed with no reaction; they call the chemistry a hundred times less
often, so the drift is a tenth of what it was; and their prefactor is ten times larger, so
the calcite laid down is ten times larger. The balance is then read against the tracer and
the uncorrected number is reported beside it. The drift itself is a finding for the
orchestrator and belongs with whoever owns the PhreeqcRM pack and unpack.

**A guard ordering defect, found by the guard sub-cases** (`d65e8c5`). The composition check
that refuses `shearFactor` beside `depositionModel thermal` sat in the shear factor's own
block, which is read after the thermal model's guards. A case that set both aborted on the
thermal model's PHREEQC KINETICS guard instead, so the message named the wrong thing. The
check moved to sit beside the induction gate's equivalent.

**The factor scales the round-trip drift too, and that is measurable.** The 0.10 m/s pair
disagreed with the exact first-step ratio by 2.5 % over the production window. The cause is
the same drift: the factor scales everything the PhreeqcRM call did to a wall cell, and the
drift is part of that, so the wall row of the run with the factor drifts by $f$ times the
other run's. With the chemistry zone five rows deep and the reacting row one of them, the
predicted gap in the inert sodium is $\left(1-f\right)/5$ of the off run's drift, which is
$1.0986\times10^{-4}$; the measured gap is $1.0963\times10^{-4}$, agreeing to 0.2 %. The
prediction is now its own graded check, the running ratio is graded at 5 %, and the
first-step ratio at $10^{-8}$ is what tests the factor's own arithmetic.

**`a2_matched` moved to the production phase only.** With the factor carried through the flow
development the wall shear had not yet reached $\mu U_{lid}/H$, the factor was up to its clip
early on, and the run departed from the off run by 14.5 %. The reference shear is the developed
one, so the sub-case now carries the factor where the flow has developed.

**Results.** All eighteen graded checks pass. Regression against the shipped solver at
`master` `31b4c8f`: 283 written files byte-identical, none differing, at the factor off;
`Alltest` 4 of 4 and U-7 7 of 7. See `README.md` and `results.csv`.
