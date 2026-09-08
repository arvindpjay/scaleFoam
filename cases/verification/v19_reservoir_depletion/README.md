# V-19: reservoir depletion balance

## Purpose

The solver's inlet composition has always been a fixed boundary value, so every
case has represented a once-through supply of unlimited extent. Three of the
systems this work must represent are not of that kind: Turner and Smith's
calibration test section recirculates through a 200 L tank, a stirred batch cell puts a
third of its dissolved salt on the probe in a single run, and a domestic tank
around an element is a reservoir by construction. Upgrade-programme row B-07
adds a zero-dimensional balance on the composition of the circuit outside the
simulated domain and applies it as a time-varying inlet condition. This case
answers two questions about that closure. Does the reservoir concentration
follow the exponential the balance predicts, with a time constant fixed by
quantities measured independently and not fitted to the transient? And does the
circuit inventory, reservoir plus domain plus deposit, stay constant to
round-off, which is the solver's first true species balance?

## Configuration

**Geometry.** A two-dimensional channel 20 mm long and 0.2 mm high over a
0.2 mm solid strip, 1 mm deep in the empty direction. Fluid mesh 20 by 10 cells,
uniform, first cell height $\Delta y_1 = 20$ µm; solid mesh 20 by 4. Fluid
domain volume $V_{dom} = 4.0\times10^{-9}$ m³; reacting wall row volume
$4.0\times10^{-10}$ m³.

The dimensions are chosen so the domain relaxes far faster than the reservoir
depletes, which is what makes the exponential exact rather than approximate:
residence time $L/U = 4.0$ s, wall-normal mixing time $H^2/\pi^2 D = 5.1$ s,
depletion time about 400 s. A uniform mesh is used because the wall cell is
deliberately not depletion-controlled here.

**Boundary conditions** (`system/fluid/changeDictionaryDict`,
`system/solid/changeDictionaryDict`). Fluid: `inlet` velocity `fixedValue`
(0.005 0 0), species `fixedValue` (the value the balance overwrites each
chemistry step), temperature `fixedValue` 300 K; `outlet` `zeroGradient` on
velocity, species and temperature with `fixedValue` 1e5 on `p_rgh`; `top`
`noSlip` and `zeroGradient`; `fluid_to_solid` `noSlip`, species `zeroGradient`,
temperature `scaleResistanceCoupledMixed`. Solid: `heatedWall`
`externalWallHeatFluxTemperature` with **q = 0**, so the case is isothermal at
300 K and no thermal effect enters; `solid_to_fluid`
`scaleResistanceCoupledMixed`; ends `zeroGradient`.

**Chemistry.** Database `chemistry/phreeqc.dat`. Input
`v19_reservoir_depletion.pqi`. `chemistryDepth 1.8e-05` m, which is
$0.9\,\Delta y_1$ and therefore the wall row only, 20 cells;
`kineticsWallOnly` not set, so the drift reset is off and four components are
transported. `chemistryTemperature` left at its default. The rate law is
**manufactured, not the production one**:

$$\text{moles} = -k\,\mathrm{TOT}(\text{"Ca"})\,\Delta t, \qquad k = 0.05\ \mathrm{s^{-1}}$$

first order in total calcium, with no supersaturation term and no temperature
term, so the whole transport-plus-reaction problem is linear in the inlet value.
The cell Damköhler number $k\,\Delta y_1^2/D = 0.025$, so the wall cell is not
depletion-controlled. Species convection is `Gauss upwind`, chosen because it is
a strictly linear discrete operator: a limiter would make the discrete problem
non-linear and the closed form only approximate.

Solution composition, inlet and initial: Ca 3.5, C(4) 5.88, Na 5.88, Cl 7.0
mol m⁻³ (3.5, 5.88, 5.88, 7.0 mmol/kgw), pH 8.0 by charge balance, 25 °C.

**Reservoir keys** (`constant/fluid/speciesProperties`, written from
`constant.orig/fluid/speciesProperties.master` by `Allrun`):
`reservoirVolume`, `reservoirInletPatches (inlet)`, `makeupFlowRate`,
`makeupComposition`. Pass P uses $V_{res} = 10^{6}$ m³, passes D and M use
$4.0\times10^{-9}$ m³; pass M sets $Q$ to the measured $K$ and the make-up
composition to the initial one.

**Time.** $\Delta t = 0.1$ s (Courant 0.5), `chemistryInterval 4` so the
chemistry step is 0.4 s and $k\,\Delta t_{chem} = 0.02$, `splittingMethod SNIA`,
`adjustTimeStep no`. Pass P runs 100 s; passes D and M run to two time constants
computed from pass P.

**Three passes.** P, the probe, runs with the balance enabled but with a
reservoir large enough that the inlet cannot move, and measures the two
constants the closed form needs; its converged fields seed the other two passes,
so neither has a charging transient. D depletes with no make-up. M depletes with
make-up at $Q = K$.

## How to run

```
./Allrun          # three passes, post-processing and the figure
./Allclean
```

`Allrun` needs `scaleFoam` on the path and `blockMesh`, `topoSet`,
`splitMeshRegions`, `changeDictionary` from OpenFOAM v2312. Runtime is a few
minutes on one core.

## Results

All numbers below are from `v19_results.txt`, which `post.py report` writes
from the three `conservationCheck_fluid.dat` files.

**Constants measured in pass P**, from the probe pass alone and used unchanged
as the prediction for passes D and M.

| Quantity | Symbol | Value | Unit |
|---|---|---|---|
| Deposition per unit concentration | $K$ | $1.917787\times10^{-11}$ | m³ s⁻¹ |
| Domain effective holdup, calcium | $V_{eff,Ca}$ | $3.954487\times10^{-9}$ | m³ |
| Domain effective holdup, carbon | $V_{eff,C4}$ | $3.972907\times10^{-9}$ | m³ |
| Reservoir volume, from the dictionary | $V_{res}$ | $4.000000\times10^{-9}$ | m³ |
| Depletion time constant | $\tau = (V_{res}+V_{eff})/K$ | $414.774$ | s |

$K$ is 4.1 % below the reaction-limited estimate $k\,V_{zone} = 2.0\times10^{-11}$
m³ s⁻¹, which is the wall row's own depletion at $Da = 0.025$ plus the
conversion between the solver's mol m⁻³ and PHREEQC's per-kilogram-of-water
basis; $V_{eff,Ca}$ is 1.1 % below the geometric domain volume
$4.0\times10^{-9}$ m³, which is the calcium missing from the boundary layer.
Neither was assumed.

**AC1, the closed form with no make-up** (pass D, 2075 chemistry steps to
$2\tau = 830$ s).

| Quantity | Value | Unit |
|---|---|---|
| $c_{res}(0)$ | 3.477749626 | mol m⁻³ |
| $c_{res}(2\tau)$ measured | 0.467520371 | mol m⁻³ |
| $c_{res}(2\tau)$, closed form | 0.470603862 | mol m⁻³ |
| maximum $\left|\text{measured}-\text{closed form}\right|/c_0$ | **0.2799 %** | |
| criterion | < 1 % | |

The largest departure is at $t = 4.4$ s, in the first few steps; by $2\tau$ it
is 0.088 % of $c_0$. Eighty-seven percent of the calcium inventory has left the
circuit and is on the wall by the end of the pass.

**AC1b, stoichiometry.** Calcite draws calcium and carbon one for one, and the
two cumulative solution-side sinks agree to $8.47\times10^{-5}$ relative:
$2.411134418\times10^{-8}$ mol of calcium against $2.411338679\times10^{-8}$ mol
of carbon, a difference of $2.043\times10^{-12}$ mol. That is **not** round-off,
and neither is it a stoichiometric error. The same diagnostic reports a
solution-side sink for sodium and chloride, which the chemistry consumes
nothing of: $5.03\times10^{-12}$ and $5.99\times10^{-12}$ mol, both
$2.14\times10^{-4}$ of the domain's dissolved inventory. The calcium-carbon
mismatch is 2.5 times smaller than that floor, so it sits below the level at
which PhreeqcRM returns the transported totals at all. See the discussion.

**AC2, the circuit ledger**, worst relative residual over all four species and
every chemistry step.

| Pass | Worst residual | Where |
|---|---|---|
| P | $1.863\times10^{-15}$ | C_Ca, $t = 94$ s |
| D | $1.418\times10^{-15}$ | C_Cl, $t = 704.8$ s |
| M | $2.959\times10^{-14}$ | C_Ca, $t = 414.8$ s |
| criterion | $< 10^{-10}$ | |

**AC3, make-up** (pass M, $Q = K$, make-up composition equal to the initial
one, 1038 chemistry steps to $2\tau' = 415$ s).

| Quantity | Value | Unit |
|---|---|---|
| $c_\infty = Q c_{mk}/(K+Q)$ | 1.750000000 | mol m⁻³ |
| $\tau' = (V_{res}+V_{eff})/(K+Q)$ | 207.387 | s |
| $c_{res}(2\tau')$ measured | 1.984016296 | mol m⁻³ |
| $c_{res}(2\tau')$, closed form | 1.984250751 | mol m⁻³ |
| maximum $\left|\text{measured}-\text{closed form}\right|/c_0$ | **0.2815 %** | |
| criterion | < 1 % | |

Sodium and chloride are consumed by nothing and are replaced at their own
concentration, so their reservoir values should not move. They drift by
$3.344\times10^{-4}$ and $3.345\times10^{-4}$ relative over the pass, for the
reason given in the discussion.

**Reservoir carbon.** The reservoir carbon is the calcium exponential
displaced, and each species is stored in its own effective holdup, so in the
quasi-steady limit
$c_{C4}(t) = c_{C4}(0) - f\bigl(c_{Ca}(0)-c_{Ca}(t)\bigr)$ with
$f = (V_{res}+V_{eff,Ca})/(V_{res}+V_{eff,C4}) = 0.997690$. Measured against
that form the largest departure is 0.3622 % of $c_0$; against the same form
with $f = 1$ it is 0.2017 %. The correction does not improve the comparison, so
the 0.2 % is not the holdup difference; it is the same early-transient error
that AC1 shows.

**AC4, the zero-parameter limit.** With `reservoirVolume` absent the written
fields are byte for byte those of the pre-change binary.

| Case | Time directories | Files compared | Files differing |
|---|---|---|---|
| `v08_kinetic_precipitation`, 15 s, `phreeqcThreads 1` | 0, 5, 10, 15 | 91 | **0** |
| calibration anchor `w03t_matched_window`, first 200 s of phase 2, `phreeqcThreads 1` | 0, 5, 55, 105, 155, 205 | 168 | **0** |

`conservationCheck_fluid.dat` is identical in both cases as well, so the
diagnostic file's columns are unchanged when the keys are absent.

![V-19](v19_reservoir_depletion.png)

Left: the depletion with no make-up against the exponential predicted from the
probe pass. Centre: the same with make-up at $Q = K$, approaching
$c_\infty = c_0/2$. Right: the circuit ledger residual for every species in
both passes, against the $10^{-10}$ acceptance.

## Discussion

**What the case establishes.** That the balance integrates its own equation
correctly, that the equation is coupled to the domain in the way the
specification says, and that the circuit conserves. The time constant is not
fitted: $K$ and $V_{eff}$ come from a steady probe pass at a fixed inlet, and
the depletion pass is then a prediction over two time constants, met to 0.28 %
of $c_0$. The make-up pass tests a different path through the same integrator,
the one with $Q > 0$ where the bleed inventory needs the analytic time integral,
and meets the same band.

**Where the 0.28 % comes from.** It is concentrated in the first few seconds,
not spread over the run. Passes D and M start from the probe pass's converged
fields, so the domain is at steady state at $t = 0$, but the flux field is
rebuilt and the reservoir starts fresh, and the first few chemistry steps see a
domain that has not quite settled to the new inlet. By $2\tau$ the discrepancy
is 0.088 %. The alternative reading, that the quasi-steady assumption behind
$N_{fluid} = V_{eff}c_{res}$ is the source, is not supported: the holdup
correction $f$ for carbon makes that comparison worse, not better.

**What the sodium and chloride numbers mean.** They are the most useful thing
this case surfaced, and they are not an error in the balance. The chemistry
consumes no sodium and no chloride, yet the diagnostic reports a solution-side
sink of $2.14\times10^{-4}$ of the domain inventory for both, the same relative
value to three figures. Over pass D the deposit removed $3.03$ mol m⁻³ of
CaCO₃, which is $0.303$ kg m⁻³, or $3.0\times10^{-4}$ of the solution's mass.
The two numbers are the same order and the effect is identical on both
conservative species, which points at PhreeqcRM's conversion between the
solver's mol m⁻³ of solution and its own per-kilogram-of-water basis as the
dissolved mass changes, rather than at random round-off. The consequence for
this closure is that a conservative species' reservoir concentration drifts by
about $10^{-4}$ relative over a run of this depletion depth. That is a genuine
limitation, and it is visible only because the new diagnostic tracks a
per-species solution-side sink; the pre-existing domain inventory could not see
it, and neither could a balance driven from the kinetic calcite field.

**What the case does not establish.** It does not test the closure against a
measurement, and it cannot: the rate law is manufactured. It does not exercise
the production rate law, under which $K$ falls as the reservoir depletes and the
decay is slower than exponential. It does not test a restart, a parallel run, or
Strang splitting, and it does not exercise the fouling-acceleration or
`chemThreshold` refusals beyond their being coded. The ledger closes by
construction, so AC2 tests the accounting and not the transport discretisation:
what it would catch is a transported field changed outside the transport
equation and the chemistry step, a wrong species index or cell volume, a missed
chemistry step, or a restart that lost state.

## Status

| Criterion | Result |
|---|---|
| AC1, reservoir calcium within 1 % of $c_0$ of the closed form over $2\tau$ | **PASS** (0.2799 %) |
| AC1b, calcium and carbon drawn one for one, at or below the conservative-species floor | **PASS** ($2.04\times10^{-12}$ against $5.99\times10^{-12}$ mol) |
| AC2, circuit ledger below $10^{-10}$ relative at every chemistry step | **PASS** (worst $2.96\times10^{-14}$) |
| AC3, make-up closed form within 1 % of $c_0$ over $2\tau'$ | **PASS** (0.2815 %) |
| AC4, zero-key limit byte for byte on v08 and the anchor's first 200 s | **PASS** (0 of 91 and 0 of 168 files differ) |

Date 2026-09-02. Branch `b07-reservoir-balance`, base `0779932`. Solver built
into the branch's private bin from the branch head; the baseline binary for AC4
was built from `0779932` before the change.

## Provenance

- `v19_results.txt` is written by `post.py report`, which reads only
  `pass_P/conservationCheck_fluid.dat`, `pass_D/conservationCheck_fluid.dat`
  and `pass_M/conservationCheck_fluid.dat`. Those files are written by the
  solver at every chemistry step; no number in this README comes from a field
  file or from a log.
- `.probe` holds $K$, $V_{eff}$ and $\tau$ as measured by `post.py probe` from
  `pass_P/conservationCheck_fluid.dat`.
- `v19_reservoir_depletion.png` and `.pdf` are written by `plot.py` from the
  same three files and from `.probe` and `.params`.
- Specification: `the reservoir-balance specification`.
