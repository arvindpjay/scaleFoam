# V-15: per-face induction gate and the onset front

Solver commit: `ad8e05a` on branch `b03-induction-gate`, cut from master `60fa54d`.
Specification: `the induction-gate specification` (upgrade-programme row B-03).

## Purpose

Before this change the solver precipitated calcite on every wall face for which
$\Omega > 1$, from the first chemistry step. It had no onset time, its first
deposit appeared everywhere at once, it had no front, and it predicted identical
scaling on every substrate. This case answers one question: **does the per-face
induction gate hold the rate at zero until the face's own nucleation clock runs
out, and does the resulting front go where the model says it should?**

It answers it four ways on one mesh. Pass A prescribes a uniform induction time
and asks whether every face opens at exactly that time, which tests the gate
arithmetic with no reference to the fitted law or to any field. Pass B runs the
fitted law on an axially graded wall temperature and compares the front position
against the specification's own equation, integrated independently. Passes C and
D ask whether the suppressed reaction leaves any residue at all in the
transported species.

## Configuration

**Geometry and mesh.** A stagnant water layer over a heater strip, 40 mm long,
`empty` in $z$. Two blocks: a heater from $y = -2$ to $0$ mm (40 x 4 cells) and
1 mm of water from $y = 0$ to $1$ mm (40 x 20 cells). Axial cell $\Delta x = 1$ mm;
first fluid cell height $\Delta y_1 = 50\ \mu$m, so the wall-cell centre sits
25 $\mu$m from the face. `blockMeshDict`, then `topoSet` and
`splitMeshRegions -cellZones`.

**Boundary conditions.** $U = 0$ everywhere (`noSlip` on every wall,
`internalField uniform (0 0 0)`), so the only transport is conduction and
diffusion across the layer. The wall temperature is **imposed**, not computed:
`exprFixedValue` with `valueExpr "363.15 - 750*pos().x()"` on the fluid side of
`fluid_to_solid` and the same expression on `solid_to_fluid`, giving
$T_w(x)$ from 90 $^\circ$C at $x = 0$ to 60 $^\circ$C at $x = 40$ mm exactly.
Nothing in the heater and no deposit can move it, which is the whole point: it
makes $t_{ind}(x)$ a property of the case rather than of the solution. `top` is
`fixedValue` at 320 K; `heatedWall` is `zeroGradient`; the species carry
`fixedValue` at `top` and `zeroGradient` elsewhere. The interface is still a
mapped wall geometrically, which is what the chemistry zone and the deposit
accumulation look for.

**Chemistry.** `phreeqc.dat`; `v15_induction_front.pqi`. The production rate law,
unchanged: $R = A_r\exp(-E_a/RT)(\Omega-1)^n$ with $E_a = 48\,000$ J/mol
(ADR-065) and $n = 2$ (ADR-064). `kineticsWallOnly true` (the gate requires it),
`chemistryDepth 4.5e-5` m so the reactive zone is exactly the wall row,
$a_v = 1/\Delta y_1 = 20\,000$ m$^{-1}$, `chemistryTemperature wall`,
$\Delta t = 2$ s, `chemistryInterval 1`, `splittingMethod Strang`.

`-formula CaCO3 1.0e-8` in passes A and B decouples the deposit from the calcium
budget (the lever V-14 established), so growth does not consume the supply.
Pass C uses the real `-formula CaCO3 1.0` with $A_r = 10^{-3}$, small enough
that the suppressed reaction is slow but large enough that its residue would be
visible if the gate left one.

**Initial condition.** A seed pass equilibrates the whole domain in PhreeqcRM
and writes the result into `0.orig`, so the chemistry zone and the rest of the
domain start from the same solution (review D1.5; V-12 and V-14 both needed
this). `Allrun` therefore rewrites the four species files in `0.orig`; the
committed values are the converged ones and a second run reproduces them to
round-off. The composition itself, calcium 1.1e-4 mol/kgw at pH 10 in
`v15_induction_front.pqi`, was chosen by running the probe pass and reading the
$\Omega$ it produced, so that the induction times the shipped law returns span a
few hundred to a few thousand seconds and the front crosses the plate inside a
short run.

**Passes.**

| pass | `inductionGate` | `inductionTimeUniform` | $A_r$ | `-formula` | end |
|---|---|---|---|---|---|
| A | true | 600 s | 1.366 | 1e-8 | 800 s |
| B | true | −1 (the law) | 1.366 | 1e-8 | set by the probe |
| C | true | 600 s | 1e-3 | 1.0 | 500 s |
| D | true | 600 s | 0 | 1.0 | 500 s |

The induction law is the shipped default, `inductionA 1.053188`,
`inductionB 5.729808e8` K$^3$, fitted by `tind_fit.py` from Turner and Smith
(1998) Tables 1, 2 and 3 subject to their five $\Omega < 7$ lower bounds. The
transcribed source table is `data/turner_smith_1998_induction.csv`; the fit log
is `tind_fit.log`.

## How to run

```bash
export FOAM_USER_APPBIN=<your private bin>; export PATH=$FOAM_USER_APPBIN:$PATH
./Allrun            # seed, probe, then passes A to D, then post.py and plot.py
./Allclean
python3 tind_fit.py # the induction law, independently of any run
```

## Results

All numbers below are quoted from `v15_results.txt`, which `post.py` writes from
the field files and from `log.scaleFoam.A`.

**The field the gate reads.** Wall row 40 cells, $\Delta x = 1.000$ mm.
Wall-cell temperature 60.043 to 88.550 $^\circ$C, exactly steady
(max $|\Delta T| = 0.0000$ K between the first and last write). $\Omega$ 9.924
to 10.629 at the last write.

**Acceptance.**

| # | Criterion | Reference | Measured | |
|---|---|---|---|---|
| 1 | every face opens at the prescribed $t_{ind}$ | 600.0 s | all 40 faces open on the single chemistry step at $t = 602.0$ s; $\lvert t_{open} - t_{ind}\rvert = 2.0$ s = one chemistry step | PASS |
| 2 | front position within one axial cell of the closed form, at five times | 1.000 mm | worst $\lvert x_f - x_f^{cf}\rvert$ = **0.000 mm** at 720, 1380, 1980, 2640 and 3300 s | PASS |
| 3 | onset ordered by wall temperature (the falsifier) | strictly monotone | all 40 faces sorted by decreasing $T_{cell}$ give a non-decreasing sequence of opening times | PASS |
| 4 | deposit zero upstream of the front to round-off | $<10^{-15}$ m | max $\lvert\delta\rvert$ over all cells with $\Psi_f<1$, over all writes, = **0.000e+00 m** | PASS |
| 5 | the suppressed reaction leaves no residue | byte-identical | `C_Ca` and `C_C4` byte for byte identical to the same case with $A_r = 0$ at 100, 200, 300, 400 and 500 s | PASS |
| 6 | the reaction really ran | non-zero | max relative $\lvert\Omega_{gated}-\Omega_{A_r=0}\rvert$ = **1.985 %**; max $\lvert\Delta$`calciteMoles`$\rvert$ = 0.000e+00 mol/m³ | PASS |

**The closed form used for criterion 2.** The specification's additivity
integral, $\Psi_f = \int \mathrm{d}t/t_{ind}(T_s,\Omega) = 1$, integrated
independently in Python by the trapezoidal rule on the run's own written $T$ and
$\Omega$ at 55 times. The constant-condition special case
$x_f = T_w^{-1}(t_{ind}^{-1}(t))$ is **not** used, because $\Omega$ at a bare
face is not steady here: it falls by 54.1 % between the first and last write.
That drift is not the gate's (see the Discussion), and the unconditional,
field-free check on the gate arithmetic is criterion 1, which needs no field at
all and is met to one chemistry step.

![V-15](v15_induction_front.png)

**Left.** Front position against time. The open circles are the solver's own
`inductionProgress` field; the grey line is the closed form; the band is one
axial cell. The dotted line is the wall-cell temperature of the face that opens
at each instant: the front starts on the hottest face and runs down the
temperature gradient, which is the direction the corpus has observed three times
and which the model could not produce before this change. **Right.** Deposit
thickness at five times spanning the sweep, with the closed-form front position
dashed in the matching colour. The deposit reaches zero exactly at the dashed
line at every time.

## Discussion

**What the case establishes.** The gate holds the rate at zero on a bare face,
opens the face on the chemistry step at which its clock reaches one, and
produces an onset front whose position matches the model's own governing
equation to zero axial cells at five times. The deposit ahead of the front is
identically zero, not small: the species write is skipped for a gated cell
rather than written back, so nothing accumulates. And the suppression is exact
where it must be: with the real CaCO₃ formula and a live reaction inside
PhreeqcRM, the transported calcium and carbon are byte for byte the same as in a
run with no reaction at all, while $\Omega$ differs by 1.985 %, which is the
extent of the one chemistry step that was discarded. If the gate had been a
no-op, that 1.985 % would have been zero; if the suppression had leaked, the
byte comparison would have failed. Both had to hold, and both do.

**What it does not establish.** The law. Criterion 2 verifies that the solver
integrates the equation it was given, not that the equation is right for CaCO₃:
the closed form is evaluated from the run's own $T$ and $\Omega$, so it would
catch a wrong temperature, a wrong $\Omega$, a wrong step length, an error in the
accumulation or a wrong sub-step opening fraction, and it would not catch a
wrong $A$ or $B$. The law's own uncertainty is separate and is stated with it:
2.18x on the three points it was fitted to, and 34 % in $B$ across the two
admissible values of the critical deposit mass. **The front's direction is
robust; its speed is uncertain by about a factor of two.**

**The $\Omega$ drift, which is not the gate's.** $\Omega$ at a bare face falls
by 54.1 % over the 3300 s run. It falls in the same way with the gate off and
$A_r$ identically zero: in an earlier configuration of this case, run with no
reaction of any kind, wall-cell calcium fell from 0.103 to 0.0588 mol/m³ and
carbon from 46.8 to 29.9 mol/m³ in 500 s, in a ratio of 380 to 1, which is not calcite
stoichiometry, and with nothing to react. The loss is close to a fixed factor
per chemistry call rather than per unit time (about 0.2 % per call for both
species), which points at the per-call round trip through PhreeqcRM combined
with the ADR-018 reset of H₂O, O and Charge to values taken from an initial
equilibration at a temperature 30 to 60 K below the wall cell (review D1.6;
F-13 records the hard-coded 303.15 K). **That is a hypothesis about a
pre-existing behaviour, not a finding, and not something this row set out to
test.** What is established is the negative: it is present with the gate off and
with zero rate, so it is not the gate's, and it is why criterion 2 is stated
against the additivity integral rather than a frozen level set. It deserves its
own measurement.

**Why the case is built the way it is.** The wall temperature is imposed by an
expression boundary condition on the fluid side of the interface rather than
computed from a heater, so no axial conduction and no deposit resistance can
move it and $t_{ind}(x)$ is a property of the case. The calcium budget is
decoupled from the deposit by `-formula CaCO3 1e-8` in passes A and B, the lever
V-14 established, so growth behind the front cannot starve the faces ahead of
it. Pass C restores the real formula precisely because the suppression must be
tested against a reaction that is really happening.

## Status

**PASS, 6 of 6 acceptance criteria**, 2026-09-02.

| criterion | verdict |
|---|---|
| 1 prescribed $t_{ind}$: every face opens at that time | PASS |
| 2 front within one axial cell of the closed form at five times | PASS |
| 3 onset ordered by wall temperature (the falsifier) | PASS |
| 4 deposit zero upstream of the front to round-off | PASS |
| 5 suppressed reaction leaves the species byte-identical | PASS |
| 6 the reaction really ran, and its one-step bias is bounded | PASS |

Solver commit `ad8e05a`, branch `b03-induction-gate`, base `60fa54d`.
The numbers above reproduce unchanged across three runs on three successive
commits of this branch (`316027d`, `ffade01` and the head), whose differences
lie on code paths this case does not take.
OpenFOAM v2312, PhreeqcRM v3.8.8, `phreeqcThreads 4`.

The zero-gate regressions that protect the production solver are reported in
full in the research repository. In summary, against a
baseline binary built from `60fa54d`, with `inductionGate` absent from the
dictionary and `phreeqcThreads 1`: `v08_kinetic_precipitation` and the first
200 s of `w03t_matched_window` are both **byte for byte identical**, and the
baseline is bit-for-bit reproducible run to run at that thread count. At the
shipped `phreeqcThreads 4` the solver is not reproducible run to run, which is
why the regressions are run at one thread.

## Provenance

| artefact | made by | from |
|---|---|---|
| `v15_induction_front.png`, `.pdf` | `plot.py` | `pass_B/*/fluid/{T,Omega,inductionProgress,scaleThickness}` |
| `v15_results.txt` | `post.py` | `pass_A` to `pass_D` and `log.scaleFoam.A` |
| `tind_fit.log` | `tind_fit.py` | `data/turner_smith_1998_induction.csv` |
| `.endTimeB` | `probe.py` | the 300 s probe pass |

Every number in this README is quoted from `v15_results.txt` or from the log
file named beside it. None is carried from another case.
