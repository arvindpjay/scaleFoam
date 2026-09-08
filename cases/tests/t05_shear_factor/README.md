# T-05: the wall-shear residence-time factor on the deposition rate

**Status: PASS (18/18 graded checks)** | Spec: the research repository
| Track M4 of the Pääkkönen match programme.

## Purpose

Prove that the new `shearFactor` option does the four things its specification claims:
its off path is the solver as it was, its factor is the shear ratio it says it is, it
conserves calcium, and its guards fire.

The option multiplies the chemistry-path deposition rate on each wall face by

$$f = \mathrm{clip}\!\left[\left(\frac{\tau_{ref}}{\tau_w}\right)^{m},\ f_{min},\
f_{max}\right],$$

which at $m = 1$ is the residence-time factor $\mu_l/\left(\rho_l V^2\right) =
\mu_l/\tau_w$ that Pääkkönen 2015 Eq. (14), Pääkkönen 2016 Eq. (14) and Wang 2024
Eq. (9) all carry and scaleFoam's rate law does not. It acts at the PhreeqcRM unpack, in
the same place and by the same machinery as the induction gate, so one number scales the
moles booked as calcite and the increment applied to the transported totals.

## The fixture

One geometry serves the first three tests: **plane Couette flow, closed and isothermal**.

| | |
|---|---|
| Fluid | 20 mm long, 2 mm high, 20 by 20 uniform cells, $\Delta y = 100$ µm |
| Solid | 1 mm of AISI 316L, 20 by 3 cells, $\kappa = 16.3$ W/(m K) |
| Span | one cell, `empty` front and back |
| Streamwise ends | a `cyclic` pair on the fluid, so the domain is closed to mass and the fields are uniform in the flow direction |
| Top of the channel | a wall at $U_{lid}$ |
| Bottom | the coupled interface, and the only reacting surface |
| Heat flux | zero, so the whole domain sits at 303 K and no Arrhenius difference enters |
| Turbulence | laminar |
| Water | the anchor's own recipe, Ca 3.40, C(4) 5.95, Na 5.95, Cl 6.80 mmol/kgw, pH 8.0 by charge |
| Rate law | $A_r \exp\left(-E_a/RT\right)\left(\Omega-1\right)^2$, $E_a = 54$ kJ/mol, $a_v = 10^4$ 1/m |

Three properties make it the right fixture.

**The wall shear is uniform and known in closed form.** The fully developed laminar
Couette profile gives $\tau_w = \mu U_{lid}/H = 0.4\,U_{lid}$ Pa, the same at every
station, so the solver's computed shear has a number to be checked against.

**The two velocity legs differ in nothing else.** With the fields uniform in the flow
direction, the advection term of the species equation vanishes identically, so the
transport problem is one-dimensional in the wall-normal direction and is the same at
both lid speeds. Without the factor the two legs return the same deposition rate; with
it they differ by the shear ratio alone.

**The domain is closed**, so the calcium balance is a sum over cells with no flux term.

A closed box with a moving lid would be a lid-driven cavity instead, with a wall shear
varying along the plate by three orders of magnitude. That was the first form of this
fixture and `PROGRESS.md` records why it was replaced.

## The sub-cases

Generated from `template/` by `t05_generate.py`; each sub-case's `Allrun` header carries
the values it executes.

| sub-case | $U_{lid}$, m/s | $\tau_w$, Pa | $A_r$ | factor, phase 1 / 2 | $\tau_{ref}$, Pa | $m$ | window |
|---|---|---|---|---|---|---|---|
| `a0_off` | 0.05 | 0.02 | 1.366 | off / off | — | — | 40 to 140 s |
| `a1_m0` | 0.05 | 0.02 | 1.366 | on / on | 0.02 | 0 | 40 to 140 s |
| `a2_matched` | 0.05 | 0.02 | 1.366 | off / on | 0.02 | 1 | 40 to 140 s |
| `b_v005_off` | 0.05 | 0.02 | 0.01366 | off / off | — | — | 40 to 140 s |
| `b_v005_on` | 0.05 | 0.02 | 0.01366 | off / on | 0.02 | 1 | 40 to 140 s |
| `b_v010_off` | 0.10 | 0.04 | 0.01366 | off / off | — | — | 40 to 140 s |
| `b_v010_on` | 0.10 | 0.04 | 0.01366 | off / on | 0.02 | 1 | 40 to 140 s |
| `b_v010_frozen` | 0.10 | 0.04 | 0.01366 | off / on, source `frozen` | 0.02 | 1 | 40 to 140 s |
| `c_supp` | 0.05 | 0.02 | 13.66 | on / on | 0.01 | 1 | 40 to 1040 s |
| `c_extrap` | 0.05 | 0.02 | 13.66 | on / on | 0.04 | 1 | 40 to 1040 s |
| `g1_thermal_refused` | 0.05 | 0.02 | 1.366 | on, with `depositionModel thermal` | 0.02 | 1 | field construction only |
| `g2_tauref_zero` | 0.05 | 0.02 | 1.366 | on, `shearFactorTauRef 0` | 0 | 1 | field construction only |
| `g3_wallonly` | 0.05 | 0.02 | 1.366 | on, `kineticsWallOnly false` | 0.02 | 1 | field construction only |
| `g4_negative_exponent` | 0.05 | 0.02 | 1.366 | on, exponent $-1$ | 0.02 | $-1$ | field construction only |

Each run develops the flow for 40 s at $\Delta t = 0.005$ s, then restarts with the flow
frozen at $\Delta t = 0.1$ s and chemistry every ten steps. The two `c` sub-cases call the
chemistry every hundredth step instead and put the chemistry zone over the whole channel, for the
reason given under test (c) below. The `b` family carries the
factor only in the production phase, so its two members of a pair restart from an
identical state and their ratio is the factor and nothing else.

## What each test reads

**(a) Uniform shear at the reference reproduces the off path.** `a1_m0` sets the exponent
to zero, so the factor is exactly one on every face whatever the shear, the unpack takes
its untouched branch and every written field must be byte-identical to `a0_off`. It
therefore carries the factor through the development phase as well. `a2_matched` sets
$\tau_{ref}$ to the fixture's own wall shear and carries the factor in the production
phase only, where the flow has developed and $\tau_w$ has reached $\mu U_{lid}/H$; the
factor is then one to the accuracy of the computed shear, the unpack takes its blending
branch, and agreement to round-off is the claim. The solver's reported shear is checked
against $\mu U_{lid}/H$ in the same run.

**(b) The rate ratio follows the shear ratio.** For each velocity, the run with the
factor is divided by the run without it, which cancels the Arrhenius factor and the
saturation ratio exactly because the pair shares them. Two readings: the first chemistry
step of the production phase, from the identical restart state, which must return the
factor to nine figures; and the slope of the calcite integral over the production
window, which returns it to 5 %. The prefactor is reduced a hundredfold for this family
so that deposition removes about two parts in a hundred thousand of the domain's calcium
over the window. The cross-velocity ratio of the two on/off ratios is the shear ratio,
exactly two on this fixture. `b_v010_frozen` repeats the 0.10 m/s leg with the shear
captured once and held, which must reproduce the recomputing source byte for byte while
the flow is frozen.

The running ratio is graded at 5 % because it carries one effect the first-step ratio
does not, and that effect has its own test. The factor scales everything the PhreeqcRM
call did to a wall cell, and the round-trip drift of the previous paragraph is part of
that, so the wall row of the run with the factor drifts by $f$ times the other run's. The
chemistry zone here is five rows deep and the reacting row is one of them, so the wall row
carries a fifth of the domain's drift, and the two runs' inert sodium should differ by
$\left(1-f\right)$ of that fifth. Measured over the 0.10 m/s pair: sodium rises
$+0.10986$ % with the factor off and $+0.09890$ % with it on, a gap of
$1.0963\times10^{-4}$ against the $1.0986\times10^{-4}$ predicted, agreeing to 0.2 %. The
near-wall saturation ratio therefore diverges slowly between the two runs, and the running
ratio walks from 0.4951 over the first ten chemistry calls to 0.4834 over the last ten.
The first-step ratio, taken from the identical restart state, is exact.

**(c) Conservation, read against an inert tracer.** The domain is closed, so the calcium in
solution plus the calcium in calcite would be constant if the solver's arithmetic were exact.

It is not, and the reason is older than this option. A round trip through PhreeqcRM inflates
every mapped species in the chemistry zone by about $1.1\times10^{-5}$ per chemistry call. The
sodium and chloride of this water measure it directly, because neither enters the reaction; the
same number appears with the factor off and with it on, and the `drift` rows of `results.csv`
carry it. It never shows on the anchor family because an open channel flushes the domain.

The test therefore uses the tracer as its ruler. The chemistry zone covers the whole channel and
the chemistry is called a hundred times less often, so the drift is small and one call multiplies
every species' domain total by the same number. The sodium ratio is then the factor the calcium
would have followed with no reaction, and the balance read is

$$N_{Ca}\left(t\right) + \left[N_{cal}\left(t\right) - N_{cal}\left(t_0\right)\right]
- N_{Ca}\left(t_0\right)\frac{N_{Na}\left(t\right)}{N_{Na}\left(t_0\right)}.$$

The tolerance is 1 % of the calcite laid down, which separates a conserving implementation from
one that scaled the deposit alone: that failure mode would move the balance by $|f-1|$ of the
deposit, 50 % at $f = 0.5$ and 100 % at $f = 2$. Both branches are run: $\tau_{ref}$ below the
fixture's shear gives $f = 0.5$ and suppresses, above it gives $f = 2$ and extrapolates. The
uncorrected balance is reported beside the corrected one.

**(d) Guards.** Each sub-case makes one dictionary change and checks the process exit
status and the exact message text.

## How to run

```bash
source /usr/lib/openfoam/openfoam2312/etc/bashrc
export FOAM_USER_APPBIN=<this worktree>/bin
export PATH=$FOAM_USER_APPBIN:$PATH
./Allclean && ./Allrun         # generates, runs and post-processes
python3 post.py                # re-reads the results of an existing run
```

`regression_baseline.sh <bindir>` runs the `a0_off` sub-case a second time with a binary
built from another commit and byte-compares the two, which is the regression that says
the off path is the solver as it was.

## Results

All eighteen graded checks pass. The four rows marked REPORTED are measurements carried for
the record; they have no pass criterion.

| test | quantity | value | expected | tolerance | verdict |
|---|---|---|---|---|---|
| drift a0_off | inert sodium and chloride per chemistry call | +1.0877e-05 and +1.0879e-05 | - | reported | REPORTED |
| drift b_v005_off | inert sodium and chloride per chemistry call | +1.0980e-05 and +1.0982e-05 | - | reported | REPORTED |
| drift b_v005_on | inert sodium and chloride per chemistry call | +1.0980e-05 and +1.0982e-05 | - | reported | REPORTED |
| a1 a1_m0 | written fields byte-identical to a0_off | 264 of 264 | all | byte | PASS |
| a2 a2_matched | largest relative field difference against a0_off | 1.978e-09 | 0 | 1e-8 | PASS |
| a2 a2_matched | wall shear against mu U_lid / H | 0.01999999998 to 0.02000000001 Pa | 0.02 Pa | 1e-6 | PASS |
| a2 a2_matched | factor at the reference shear | 0.9999999993 to 1.000000001 | 1 | 1e-6 | PASS |
| b1 0.05 m/s | first-step rate ratio on/off | 1.00000000025 | 1 | 1e-8 | PASS |
| b2 0.05 m/s | running rate ratio on/off | 1 | 1 | 5 % | PASS |
| b1 0.10 m/s | first-step rate ratio on/off | 0.500000000178 | 0.5 | 1e-8 | PASS |
| b2 0.10 m/s | running rate ratio on/off | 0.48736877 | 0.5 | 5 % | PASS |
| b2 cross | ratio of the two on/off ratios | 2.0518344 | 2 | 5 % | PASS |
| b  drift scaling | the factor scales the round-trip drift in the wall row too | 0.000109626 | 0.000109858 | 1 % | PASS |
| b  source | frozen source byte-identical to wallShearStress | 274 of 274 | all | byte | PASS |
| b2 control | off-run rate at the two velocities | 1.3173094e-09 and 1.317303e-09 | equal | 0.1 % | PASS |
| c  c_supp | calcium in solution plus calcite, against the inert tracer, relative to the calcite laid down | 1.785e-03 | 0 | 1 % | PASS |
| c  c_supp | the same balance with no tracer correction | 2.092e-01 | - | reported | REPORTED |
| c  c_extrap | calcium in solution plus calcite, against the inert tracer, relative to the calcite laid down | 1.985e-03 | 0 | 1 % | PASS |
| c  c_extrap | the same balance with no tracer correction | 1.296e-01 | - | reported | REPORTED |
| d  g1_thermal_refused | exit status and message | exit 1, message found | abort with the guard's own message | exact | PASS |
| d  g2_tauref_zero | exit status and message | exit 1, message found | abort with the guard's own message | exact | PASS |
| d  g3_wallonly | exit status and message | exit 1, message found | abort with the guard's own message | exact | PASS |
| d  g4_negative_exponent | exit status and message | exit 0, message found | warn and complete | exact | PASS |

The regression against the shipped solver is separate: a binary built from `master` at
`31b4c8f` and this branch's binary, run on `a0_off` (the factor off), write **283 files that
are byte-identical, none differing** (`regression_baseline.sh`). `Alltest` is 4 of 4 and the
U-7 deposit-balance unit test is 7 of 7, before and after the change.

`results.csv` is the machine-readable form and `results.txt` the printed one.

## Limits of this case

1. **The fixture is laminar and isothermal.** It checks the factor's arithmetic, its
   conservation and its guards. It says nothing about what the factor does to a heated
   turbulent channel, which is track M4's own ladder.
2. **The exponent is not measured here.** $m$ is a fitted closure parameter, and the
   value this case runs is the literature's 1.
3. **A closed-domain balance here carries the solver's round-trip drift**, which this case
   measures and corrects for but does not fix. The fix belongs with whoever owns the PhreeqcRM
   pack and unpack.
4. **Removal is off in every sub-case.** Kern–Seaton reads the same wall shear with the
   opposite effect on the deposit, and the specification records that a case fitting both
   is not identifiable.
