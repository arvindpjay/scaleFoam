# pm_rf: the fouling-resistance measurand, with the deposit's own thermal resistance

Track M1 of the Pääkkönen match programme (ADR-094,
`project/goals/PAAKKONEN-MATCH-EXECUTION.md`). Worktree `~/scaleFoam-wt/pm-rf`, branch `pm-rf`
from `master` at `8e294ab`. Solver built into this worktree's own `bin/`.

Template: `../pm_anchor` and its generator `pm_generate.py`, which track M0 built and which this
track extends. Specification of the geometry, mesh, water and numerics:
`the rebuilt-anchor specification` in the PhdResearch repository.

---

## 1. Purpose

Every anchor number the record carries is a **deposition rate** read over a 600 s window on a
clean plate. Pääkkönen's test section never measures that. It measures a **fouling resistance** against
time, over hours, from a thermocouple in the steel block, and every rate the papers quote is
derived from that curve through a declared layer conductivity. The two quantities have never been
compared on the same axes.

This track builds the measurand. It runs the 2015 worked example — the one condition for which
the test section publishes a resistance curve, a replicate, a linear fit and 95 % bounds — with the
deposit's own thermal resistance switched on, and it forms $R_f(t)$ three independent ways from
the run so that the routes check each other:

1. from the **fluid-side** interface temperature, $R_f = \left(T_f(t) - T_f(t_0)\right)/q''$;
2. from the **solid-side** interface temperature, $R_f = \left(T_s(t) - T_s(t_0)\right)/q''$;
3. from the **deposit thickness**, $R_f = \delta_{wet}/\lambda_f$.

Routes 2 and 1 differ by exactly the deposit's own temperature drop, so route 2 minus route 1 is
route 3 if the interface is conserving. That difference is the check, and it is the same check
V-14 makes in one dimension against a closed form.

## 2. What the test section reports, and what it is compared against

The 2015 worked example and 2012 Fig. 6 are the same run.

| quantity | value | source |
|---|---|---|
| inlet velocity | 0.267 m/s (test section label $Re$ 6721) | P2012 Fig. 6 caption |
| heat flux | 57.6 kW/m² | P2012 Fig. 6 caption; P2015 §4.1.2 |
| bulk inlet temperature | 30 °C | P2012 §2.3 |
| induction period, excluded | 35 min | P2012 §3.1 |
| linear growth after it | 267 min | P2012 §3.1 |
| $dR_f/dt$ | $5.24\times10^{-9} \pm 7.06\times10^{-10}$ m²K/(W s) ($\pm13.5$ %, 95 %) | P2015 §4.1.2 |
| $R_f$ at 17,880 s of growth | $9.38\times10^{-5}$ m²K/W | the same, $dR_f/dt \times t$ |
| mass rate, wet layer | $5.6\times10^{-6} \pm 1.0\times10^{-6}$ kg/(m² s) | P2015 §4.1.2 |
| layer porosity, density, conductivity | 0.93, 1100 kg/m³, 0.97 W/(m K) | P2015 §4.1.1 |

The CaCO₃ basis is $1/5.48$ of the wet-layer value (ADR-067), so the target on the solver's own
basis is $1.02\times10^{-6}$ kg/(m² s).

Digitised curves, all in the PhdResearch repository under `writing/figures/data/`:
`paakkonen2012_fig6_rf.csv` (measured, replicate, predicted, and the two 95 % precision bounds,
the worked example itself), `paakkonen2012_fig8_rf.csv` and `paakkonen2016_fig7_rf.csv` for
context.

**Velocity.** The runs are generated at **0.27 m/s**, which is P2012's own listed set point and
the velocity every leg of the M0 and M2 families carries at the test section's 8000 label. The worked
example's 0.267 m/s is 1.1 % below it, inside the test section's own $\pm10$ % velocity uncertainty, and
running at 0.27 is what makes the cross-check against `pm_matrix/d54_v027_q576` meaningful. The
1.1 % is recorded as assumption A-1 below.

## 3. The two runs

Both at 0.27 m/s, 57,600 W/m², base water, one heated wall, deposit feedback on, everything else
as `pm_anchor`'s velocity legs.

| run | $E_a$, J/mol | $A_r$, mol/(m² s) | endTime, s | growth, s | purpose |
|---|---|---|---|---|---|
| `rf54_v027_q576` | 54000 | 1.366 | 18005 | 18000 | the declared calibration over the paper's own 4.98 h |
| `rf147_v027_q576` | 147700 | 3.6914e14 | 5004 | 4999 | the anchor-fitted calibration to 1.39 h, the 2016 Fig. 7 window |

$A_r = 3.6914\times10^{14}$ is M0's landed value at 147.7 kJ/mol (`pm_anchor/PROGRESS.md`,
`8e294ab`), landed on the 0.20 m/s rate of the declared set at 49.3 kW/m².

Both are launched detached, at most two at once, four PhreeqcRM threads each, with the process
identifier recorded in the run folder and progress read by polling the log.

## 4. The deposit's thermal resistance

This is the one mechanical change against `pm_anchor`, and it is the point of the track: the
measurand is a temperature difference the deposit produces, so a run without the deposit's
resistance has nothing to report.

**Interface.** `scaleResistanceCoupledMixed` on both sides of the conjugate patch, the corrected
condition of ADR-081 and programme row A-12, whose verification case is
`cases/verification/v14_thermal_feedback` (7/7 PASS, two-sided patch heat rates agreeing to
$6\times10^{-5}$ %). The deposit's resistance is placed on the neighbour conductance of each
side, so both sides see $R_{own} + R_{scale} + R_{nbr}$ and the deposit is counted once.

**Basis.** The porous basis of ADR-081, at the layer properties the 2015 paper measured:

| key, in `constant/fluid/speciesProperties` | value | why |
|---|---|---|
| `depositPorosity` | 0.93 | P2015 §4.1.1, the measured void fraction |
| `kappaWater` | 0.66 | pore water at the layer temperature, ADR-081 |
| `kappaScale` | 5.0885714286 | the solid-phase conductivity the parallel law needs |
| `molarVolume` | 36.93e-6 | calcite, `phreeqc.dat`, unchanged |

The parallel law of ADR-081 Decision 1 gives
$\lambda_{eff} = \varepsilon\lambda_w + \left(1-\varepsilon\right)\lambda_s
= 0.93\times0.66 + 0.07\times5.0885714286 = 0.9700$ W/(m K), which is the 2015 paper's own
layer conductivity to four figures. The layer volume per mole of calcite is
$V_m/\left(1-\varepsilon\right) = 5.2757\times10^{-4}$ m³/mol, so `scaleThickness` is the
thickness of the **wet layer**, which is what the paper's $R_f$ is built on.

`kappaScale` is repeated in both patch dictionaries because the boundary condition warns when the
two disagree and uses the `speciesProperties` value; the two are set from one number in the
generator so they cannot drift.

The dry CaCO₃ content the basis implies is
$\left(1-\varepsilon\right)M/V_m = 0.07\times2710.2 = 189.7$ kg/m³, against the 201 kg/m³ the
paper's 1100 kg/m³ wet layer implies at the same porosity. The 5.6 % difference is the calcite
density `phreeqc.dat`'s molar volume carries against the paper's 2870 kg/m³, and it is recorded
as assumption A-2 rather than tuned away.

**What stays.** Frozen flow after the 5 s development phase, zero gravity, base water,
`chemistryTemperature wall`, `chemistryDepth` 114 µm, Strang splitting with chemistry every flow
step, transported excess hydrogen and oxygen, `temperatureDependentD true`, four-term calcite
line, reaction order 2, $\Delta t = 0.1$ s.

**What the deposit does not do.** It does not change the flow, the roughness or the channel
cross-section, and V-14 establishes that under a fixed flux with fixed hydrodynamics it does not
change the temperature the rate law reads either: the deposit's resistance raises the *metal*
temperature and leaves the deposit-water surface where the fluid resistance and the flux put it.
The deposition rate is therefore expected to be the same as the no-feedback leg at the same
condition, and criterion 3 of section 7 tests exactly that.

## 5. Function objects

Written on the anchor family's own 50 s sampling interval, which is a multiple of neither window
endpoint, so `rf_history.py` interpolates linearly between samples and states that it does. The
run also writes full fields every 300 s, the anchor family's `writeInterval`.

| name | region | what it measures |
|---|---|---|
| `calciteIntegral` | fluid | total calcite moles in the domain — **kept unchanged so `pm_anchor/post.py` still reads this case** |
| `wallArea` | fluid | face-averaged temperature on the **fluid side** of the interface, and the plate area — **kept unchanged**, and it is route 1's input |
| `interfaceTsolid` | solid | face-averaged temperature on the **solid side** of the interface — route 2's input |
| `depositThickness` | fluid | plate-averaged `scaleThickness`, the wet-layer thickness — route 3's input |
| `interfaceQfluid` | fluid | heat flux integral through the interface, fluid side |
| `interfaceQsolid` | solid | heat flux integral through the interface, solid side |
| `heaterQ` | solid | heat flux integral through the heater face |

`scaleThickness` is registered with a `calculated` boundary by default, so its patch faces would
read zero. The generator writes `0.orig/scaleThickness` with `zeroGradient` on the interface, so
`correctBoundaryConditions()` carries the wall-row cell value onto the face and the patch average
is the plate average. The internal field is zero either way, and the boundary condition itself
reads `patchInternalField()`, so nothing the solver computes changes.

## 6. Post-processing and the figure

`rf_history.py`, in this case folder, forms from the function-object output:

- $R_f(t)$ by all three routes, with $t_0$ the end of the 5 s development phase (P2012 Eq. 5);
- $dR_f/dt$ by least squares over the window the paper fitted, 35 min to 302 min of growth;
- $R_f$ at 17,880 s of growth, the worked example's own end point;
- the CaCO₃ and wet-layer mass rates over 605 to 17,928 s (the 4.98 h window) and over 605 to
  1,205 s (the anchor family's own window, for the cross-check);
- the interface energy balance at every sample: heater in, interface out, both sides;
- the fraction of measured points falling inside 25 % of our curve after the induction period,
  which is Wang 2024's own benchmark on this dataset;
- conservation of every transported species over the whole run.

`writing/figures/scripts/pm01_rf_history.py` in the PhdResearch repository draws
`pm01_rf_history` on the paper's axes (time in hours against $R_f$), with the measured curve, its
replicate, the 95 % band and the paper's linear fit from `paakkonen2012_fig6_rf.csv`, our two
runs, and a second panel carrying the interface energy balance against time. It uses the shared
`sfplot` module, as `pm02_rate_vs_velocity.py` does.

## 7. Acceptance

| # | criterion | threshold |
|---|---|---|
| 1 | Energy through the interface conserved: the two sides' integrals agree, and both agree with the heater | within 2 % at every sample after the thermal transient |
| 2 | Route 2 minus route 1 equals route 3, which is the deposit's own temperature drop | within 1 % |
| 3 | The CaCO₃ rate over 605 to 1,205 s reproduces `pm_matrix/d54_v027_q576`, the same condition without feedback | within 0.5 %, or stated for M2 to check if that leg is not yet available |
| 4 | Conservation of every transported species over the whole run | within 0.1 % |
| 5 | Both runs reach `endTime` in a single execution with no restart | pass or fail per run |
| 6 | $dR_f/dt$, $R_f$ at 17,880 s and the mass rates are reported against the measured values with their bounds | reported, with basis and window on every number |

Criterion 2 replaces the plainer reading of "the two interface sides agree on $R_f$". They cannot
agree, and V-14 says why: under a fixed flux the deposit's resistance raises the metal side and
leaves the water side alone, so route 1 is expected to be near zero and route 2 to carry the
whole deposit drop. The test section's own thermocouple sits 2 mm inside the steel block, so **route 2 is
the route the measurement is compared on**, and route 1 is reported beside it as the measure of
how little the water-side surface moves.

## 8. Assumptions and limits

| # | item | basis | effect if wrong |
|---|---|---|---|
| A-1 | 0.27 m/s stands for the worked example's 0.267 m/s | P2012's own set point; 1.1 %, inside the test section's $\pm10$ % | a 1.1 % velocity error moves the rate by well under the run-to-run spread |
| A-2 | the deposit's dry calcite content is 189.7 kg/m³, against the paper's implied 201 | `phreeqc.dat`'s calcite molar volume | $R_f$ per deposited mole is 5.9 % high against the paper's own layer |
| A-3 | the pore water conducts at 0.66 W/(m K) | ADR-081; water at 60 to 80 °C | $\lambda_{eff}$ is held at the measured 0.97 by construction, so this only moves how $\lambda_s$ is stated |
| L-1 | no induction period is modelled | the solver grows from $t_0$; the test section's 35 min is excluded from its own fit | our curve starts at the origin where the test section's fit does after its own shift |
| L-2 | removal is off | P2016 Table 1 puts it near 1 % of deposition | growth is linear where the test section's own curve is |
| L-3 | the deposit occupies no volume and changes no flow | the solver's standing assumption | at 15 µm of wet layer this is 0.08 % of the 19 mm channel |
| L-4 | the test section's thermocouple is 2 mm inside a 20 mm block, ours is the interface face | P2015 §3.1 | the measured $R_f$ carries whatever the block's own conduction adds |

## 9. Cost

| item | count | each | total |
|---|---|---|---|
| smoke leg, 305 s, feedback on | 1 | about 8 min | 8 min |
| `rf54_v027_q576`, 18,005 s | 1 | about 6 to 7 h | 6 to 7 h |
| `rf147_v027_q576`, 5,004 s | 1 | about 2 h | 2 h |

The two production runs go together, two at once at four threads each, so the track's wall clock
is the longer of them.

## 10. Cross-links

- `../pm_anchor/` — the template, the generator, the water and the precursor profiles.
- `the rebuilt-anchor specification` — the geometry, mesh, water and numerics.
- the research repository — M0's results, and the rate this track cross-checks.
- `cases/verification/v14_thermal_feedback/` — the interface and the porous basis, verified.
- ADR-081 — the porosity basis and the corrected interface; ADR-067 — the 5.48 wet-layer factor.
- `../w03t_reanchor_c/` — the long-run pattern and the 4.98 h window.
