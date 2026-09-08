# W-05: the metal temperature held, with the deposit inside the thermal network

## Purpose

W-05 is the constant wall temperature member of the behaviour matrix, and its
job is to test the one mechanism that can stop a fouling curve without a fitted
removal coefficient: the deposit cools the surface the water touches, calcite
has retrograde solubility, so the driving force falls with the surface
temperature and, if the surface can be cooled far enough, growth stops on its
own. The case as first built could not test that. It held 323 K on the fluid
face of the interface and on both sides of it, so the substrate was isothermal,
the deposit sat outside the thermal network, and in the default chemistry
temperature mode it acted on nothing: 11.30 microns at 24 hours at every deposit
conductivity, growth exactly linear. This rebuild holds the temperature on the
outer face of the substrate and couples the two regions through the conserving
interface, so the deposit is a resistance in series between the metal and the
water and can act.

The case also answers the prior question, which is whether a plateau is
available to this water at all. It is not, and that is stated before the run
rather than discovered after it.

## Configuration

**Geometry and mesh.** Unchanged from the committed case, the Paakkonen
channel: fluid $0 < y < 19$ mm, solid $-2 < y < 0$ mm, $0 < x < 215$ mm. Solid
block $100 \times 5$; fluid block $100 \times 80$ with two-sided wall grading,
first cell height at the heated wall $\Delta y_1 = 17.08\ \mu\mathrm{m}$, which
is the value $a_v = 58\,548$ m$^{-1}$ in the rate law corresponds to. The
comment in `system/blockMeshDict` still says 47 microns and is stale.

**Flow and heat.** $u = 0.127$ m/s, $Re = 6000$, inlet water at 303 K,
`kOmegaSST` with low-Reynolds wall functions, frozen flow during the production
legs.

| Patch | Field | Condition |
|---|---|---|
| `heatedWall` (outer face of the substrate) | $T$ | `fixedValue` 323 K. **This is the change**; the committed case put 323 K on the fluid face instead |
| `fluid_to_solid` | $T$ | `scaleResistanceCoupledMixed`, `Tnbr T`, `kappaScale` per leg, `kappaMethod fluidThermo` |
| `solid_to_fluid` | $T$ | `scaleResistanceCoupledMixed`, `Tnbr T`, `kappaScale` per leg, `kappaMethod solidThermo` |
| `inlet` | $T$, species | `fixedValue` 303 K; Ca 3.40, C(4) 5.95, Na 5.95, Cl 6.80 mol/m$^3$ |
| `top`, `outlet` | $T$, species | `zeroGradient` |
| walls | species | `zeroGradient` |

**Chemistry.** Database `phreeqc.dat` as the repository carries it, which after
2026-09-02 is the four-term Plummer and Busenberg calcite line;
`w03_fouling.pqi` with `-parms 1.366 48000 2 58548`, that is
$A_r = 1.366$ mol/(m$^2$ s), $E_a = 48$ kJ/mol, $n = 2$,
$a_v = 58\,548$ m$^{-1}$; `kineticsWallOnly true`; `chemistryLayers 5`;
`temperatureDependentD true`; `phreeqcThreads 4`; `waterInventoryReset` at its
default `true`. $A_r = 1.366$ was fitted on the previous three-term solubility
line and has not been re-fitted, so the magnitudes here are provisional in the
same way every pre-re-anchoring number is; the comparisons the case is for are
between its own legs and against its own committed predecessor, which carry the
same $A_r$.

`chemistryTemperature` is **`wall` in every leg and is not swept.** On the
conserving interface the fluid face carries the deposit-surface temperature, so
the wall-adjacent cell value is already the water temperature next to the
deposit; the `surface` mode would subtract the deposit's temperature drop from
it a second time. The committed case swept the two modes and got 0.7 to 2.6 per
cent between them, which is the size of the double count, not a physical
difference. The reasoning from the source is in
the research repository section 2.5 in the project record.

**Time stepping.** Phase 1 develops the flow from 0 to 5 s at $\Delta t = 0.005$
s with no acceleration. Production legs run at $\Delta t = 0.1$ s with
`chemistryInterval 10`, `splittingMethod SNIA` and `foulingAcceleration`
enabled, as the committed case does, so that the 24 h and 30 day legs are
comparable with it.

**Legs.**

| Leg | `kappaScale` | $A_r$ | End time | What it is for |
|---|---|---|---|---|
| `reg` | 0.5 | 0 | 65 s | zero-deposit regression, run twice and compared byte for byte |
| `k2.19` | 2.19 W/(m K) | 1.366 | 86 405 s | the production deposit conductivity, directly comparable with the committed 11.30 microns |
| `k0.5` | 0.5 W/(m K) | 1.366 | 86 405 s | the low end of the porous range |
| `long` | 0.5 W/(m K) | 1.366 | 2 592 000 s requested, **1 987 200 s reached** | 30 days requested, 23.0 days run; far enough for the deceleration to be read |

## The existence condition, stated before the run

A plateau from driving-force extinction needs a temperature $T^\ast$ at which
the bulk water is exactly saturated, and it needs

$$T_b < T^\ast < T_s(0), \qquad \text{equivalently} \qquad \Omega\left(T_b\right) < 1 < \Omega\left(T_s\right).$$

The lower inequality is a statement about the water, not about the equipment.
`omega_check.py` evaluates it against the same database the solver runs, for the
water in `w03_fouling.pqi` (`data/omega_vs_T.csv`):

| $T$ (degC) | 0.5 | 10 | 20 | 25 | **30 (bulk)** | 40 | **50 (metal)** | 70 | 90 |
|---|---|---|---|---|---|---|---|---|---|
| $\Omega$ | 11.46 | 12.40 | 13.41 | 13.95 | **14.50** | 15.68 | **17.02** | 20.53 | 26.23 |

$\Omega$ is 14.50 at the bulk temperature and rises with temperature, because
calcite is retrograde. Cooling the surface toward the bulk therefore moves it
away from saturation, not toward it. There is no $T^\ast$ anywhere down to
0.5 degC, the condition fails by a factor of 14.5, and **no plateau from
thermodynamics alone is available to this water at any deposit thickness.**
The case must show deceleration and must not plateau; a plateau would falsify
the closed form of V-16.

## What the committed configuration reported, kept as dated history

Run 2026-03-25, six runs at 86 400 s over `kappaScale` 0.5, 1.0 and 2.0 crossed
with `chemistryTemperature` `wall` and `surface`, with `fixedValue` 323 K on the
fluid face:

| `kappaScale` | `wall` (microns) | `surface` (microns) | gap |
|---|---|---|---|
| 0.5 | 11.30 | 11.01 | 2.6 % |
| 1.0 | 11.30 | 11.15 | 1.3 % |
| 2.0 | 11.30 | 11.22 | 0.7 % |

The `wall` column is independent of the deposit conductivity because the deposit
was outside the thermal network, and the gap between the columns is the size of
the double count described above rather than a physical difference. The
conclusion drawn at the time, that the `surface` mode showed a plateau forming,
does not survive: a 0.7 to 2.6 per cent difference at 24 hours is not a plateau,
and the closed form says no plateau is available to this water at all. The six
figures made from those runs have been removed with this rebuild, along with
`Allrun_profiles` and `plot_profiles.py`, which swept the two chemistry
temperature modes; their numbers are the table above.

## How to run

```bash
source /usr/lib/openfoam/openfoam2312/etc/bashrc
export SCALEFOAM_REF=/path/to/the/reference/scaleFoam    # for the regression leg
./Allrun
python3 post.py
python3 plot.py
```

## Results

Solver commit `5edf796` on `master`, no source change, run on branch
`b04-v16-w05` on 2026-09-02. Phase 1 plus four legs; wall clock 16 s for the
regression leg, 282 s and 267 s for the two 24 h legs.

**The long leg was interrupted at 23.0 days of the 30 requested**, when the
process it was launched under was stopped externally. Every number below for
that leg is read from the writes up to $t = 1\,987\,200$ s and is labelled 23
days; nothing is extrapolated. The finding does not depend on the missing week,
because the quantity in question is whether the curve flattens, and at 23 days
it has not.

### Leg `reg`: the zero-deposit regression

The leg runs 60 s from the end of phase 1 with $A_r = 0$, so the deposit is
frozen at the 0.45 nm the 5 s development pass left and the interface still
takes its deposit branch. Run once with the branch's snapshot of the binary and
once with the reference binary at
`$FOAM_USER_APPBIN/scaleFoam`, every written field compared byte for byte:

**124 files, 0 differ. PASS.**

No solver source changed on this branch, so the result is a check on the case
and on the snapshot rather than on a code change.

### Legs `k2.19` and `k0.5`: 24 hours, comparable with the committed run

| | committed, deposit outside the network | rebuilt, $\lambda_s = 2.19$ | rebuilt, $\lambda_s = 0.5$ |
|---|---|---|---|
| $x_f$ maximum at 24 h | 11.30 microns at every $\lambda_s$ | **7.0603 microns** | **7.0040 microns** |
| $x_f$ plate mean at 24 h | not reported | 2.4317 microns | 2.4296 microns |
| $R_f = \bar{x}_f/\lambda_s$ at 24 h | not applicable | $1.1104\times10^{-6}$ m$^2$ K/W | $4.8592\times10^{-6}$ m$^2$ K/W |
| metal face temperature | 323 K imposed | 320.9750 to 320.9787 K | 320.9750 to 320.9866 K |
| water face temperature | 323 K imposed | 320.9750 to 320.9568 K | 320.9750 to 320.8915 K |
| deposit temperature drop at 24 h | zero by construction | 0.02191 K | 0.09507 K |
| reacting cell temperature | 323 K, fixed | 320.7464 to 320.7284 K | 320.7464 to 320.6641 K |
| growth rate, plate mean | constant | 0.10158 to 0.10127 microns/h, ratio **0.99696** | 0.10158 to 0.10109 microns/h, ratio **0.99520** |
| same ratio from the surface temperature alone | not applicable | 0.99869 | 0.99399 |

Three things follow.

**The deposit conductivity now changes the answer, and before it could not.**
The committed `wall` column was 11.30 microns at $\lambda_s = 0.5$, 1.0 and 2.0
alike, because the deposit was outside the network. The rebuilt legs differ, by
0.8 per cent on the maximum at 24 hours. That is small, and it is small for a
physical reason rather than a structural one: 7 microns of a 2.19 W/(m K)
deposit is $3.2\times10^{-6}$ m$^2$ K/W against a network of about
$1.4\times10^{-3}$.

**The two interface temperatures now separate, in the right directions.** The
metal face warms, from 320.9750 K toward the 323 K held outside it, because the
deposit reduces the flux the substrate carries; the water face cools. Under a
held flux they would both move the other way, with the water face not moving at
all, which is what V-14 measured.

**The temperature accounts for most of the deceleration but not all of it.**
The measured rate ratio at $\lambda_s = 0.5$ is 0.99520 against 0.99399 from the
surface temperature alone, so the temperature over-explains it slightly, and at
$\lambda_s = 2.19$ it under-explains it. The residual is what the composition
does, and at these thicknesses both effects are a fraction of a per cent, which
is the size of the numerical noise on a rate differenced from a 12-point series.

The rebuilt thickness is lower than the committed 11.30 microns, and two changes
separate them, neither of which is the interface. The reacting temperature is
now 320.75 K rather than the 323 K the committed case imposed, because the
substrate carries about 2 K of the drop; and the solubility line changed on
2026-09-02 under ADR-073, which cut the anchor's rate to 0.620 of its value on
the old line. The two together account for the ratio 7.06/11.30 = 0.625 without
anything else being invoked.

### Leg `long`: 23 days at $\lambda_s = 0.5$

| Quantity | At $t = 5$ s | At 23.0 days |
|---|---|---|
| $x_f$ plate mean | 0 | **54.7037 microns** |
| $x_f$ maximum | 0 | **138.0761 microns** |
| $R_f = \bar{x}_f/\lambda_s$ | 0 | **$1.0941\times10^{-4}$ m$^2$ K/W** |
| metal face temperature | 320.9750 K | 321.1598 K |
| water face temperature | 320.9750 K | 319.3512 K |
| deposit temperature drop | 0.00001 K | **1.80858 K** |
| reacting cell temperature | 320.7464 K | 319.1433 K, **$-1.6030$ K** |
| growth rate, plate mean | 0.10123 microns/h | **0.09730 microns/h, ratio 0.96112** |
| same ratio from the surface temperature alone | | 0.88874 |

**The rate falls by 3.9 per cent over 23 days and does not approach zero.** That
is the result the existence condition predicted: with $\Omega$ at the bulk
temperature equal to 14.50, the driving force cannot be extinguished by cooling
the surface, whatever the deposit does, so there is no plateau to reach.

### Against the measured constant wall temperature series

Ataki et al. (2020), Figure 10 panel (a), stainless steel, bulk 30 degC, Ca
3.5 mmol/L, channel $D_h = 39.1$ mm, which is close to this case in every
respect except the wall temperature:

| | measured, wall 60 degC | measured, wall 80 degC | this model, $\lambda_s = 0.5$, wall 50 degC |
|---|---|---|---|
| $R_f$ reached | $2.420\times10^{-4}$ m$^2$ K/W | $3.280\times10^{-4}$ m$^2$ K/W | $1.0941\times10^{-4}$ m$^2$ K/W |
| time to reach it | flat after **2.0 h** | flat after **6.0 h** | **552 h and still rising** |

The magnitudes are within a factor of two to three, which for a model carrying
an $A_r$ fitted on a superseded solubility line and a $\lambda_s$ that is an
assumption is closer than it needs to be. **The shapes are not comparable at
all.** The measurement rises fast and flattens inside a few hours; the model
rises slowly and does not flatten in 23 days. That difference is the finding.

### Figure

![W-05](w05_const_twall.png)

`w05_const_twall.png`. **(a)** the two 24 h legs against the committed 11.30
microns, which was the same number at every deposit conductivity. **(b)** the
23 day leg: the thickness climbs to 138 microns while the plate-mean rate falls
by 3.9 per cent and stays there. **(c)** fouling resistance against the measured
series on log axes spanning three decades in time, which is the only way to show
both. **(d)** why: the saturation ratio of this water never reaches one at any
temperature the deposit could cool the surface to.

## Discussion

**What the rebuild establishes.** The deposit is now inside the thermal network
and it acts: the metal face and the water face separate by
$q'' x_f/\lambda_s$, the deposit conductivity changes the answer, and the
growth rate falls. All three were structurally absent from the committed
configuration.

**What it establishes about the mechanism, which is the point.** For this water
there is no plateau, and the reason is a one-line criterion that was checked
before the case was run: a plateau from driving-force extinction needs the bulk
undersaturated at bulk temperature, and this water is supersaturated by 14.5
times at 30 degC. The model behaves exactly as the closed form of V-16 says it
must in that regime: it decelerates, and it does not stop. A run that had
plateaued would have falsified V-16.

**What that means for the asymptotic fouling resistance.** Design practice
tabulates an asymptotic $R_f^\ast$ and the tabulation presumes the curve
flattens. Ataki's curves do flatten, in hours. This model, which carries no
removal term, does not. The two together say that the flattening in that
measurement is **not** driving-force extinction, because driving-force
extinction is unavailable to that water for the same reason it is unavailable
here. Something else produces it: mechanical removal, surface coverage
saturating, ageing of the deposit, or supply. That is a sharper statement than
the case was built to make, and it is the statement Chapter 2 section 2.7.5
should carry in place of the plateau claim.

**What the case does not establish.** No magnitude. $A_r = 1.366$ was fitted on
the superseded solubility line, $\lambda_s$ is an assumption rather than a
measurement, the deposit at 23 days is eight times the first cell height so the
no-volume assumption is outside its range there, and no removal, roughness or
coverage physics is in the model at all. The comparison with Ataki is
qualitative, on the shape of the curve, and is offered as nothing more.

**One number that is not yet explained.** The plate mean is 2.43 microns where
the maximum is 7.06, a factor of 2.9, so the deposit is strongly non-uniform
along the plate. That is the axial structure W-04 shows and is not new here, but
it means the single number "11.30 microns" the committed case reported was a
maximum and every comparison against it has to say so.

## Status

| Criterion | Result |
|---|---|
| zero-deposit regression, byte for byte against the reference binary | **PASS**, 124 files, 0 differ |
| existence condition evaluated and stated before the run | **PASS**, $\Omega\left(T_b\right) = 14.50$, condition fails, no plateau available |
| the case does not plateau | **PASS**, rate ratio 0.96112 at 23 days and still positive |
| the deposit acts on the thermal network | **PASS**, deposit drop 1.80858 K, faces separate in the right directions |
| the deposit conductivity changes the answer | **PASS**, 7.0603 against 7.0040 microns at 24 h |
| qualitative comparison with the measured series | **reported**: magnitudes within a factor of 2 to 3, shapes not comparable |
| 30 days of simulated time | **PARTIAL**, 23.0 days; the run was stopped externally and was not restarted |

Date 2026-09-02. Solver commit `5edf796`, branch `b04-v16-w05`, no solver source
change.


## Provenance

- `w05_const_twall.png` and `.pdf` from `plot.py`, which reads
  `results/*_series.csv`, `results/*_dense.csv`, `data/omega_vs_T.csv` and
  `data/ataki2020_fig10a_Rf.csv`.
- `results/<leg>_series.csv` (write-time fields, plate-mean and maximum
  thickness, both interface face temperatures) and `results/<leg>_dense.csv`
  (maximum thickness at every chemistry step, parsed from the solver's own
  report line) written by `post.py`.
- `data/omega_vs_T.csv` written by `omega_check.py` against
  `chemistry/phreeqc.dat` with two keyword blocks removed that the bundled
  IPhreeqc cannot parse and that this calculation does not use.
- `data/ataki2020_fig10a_Rf.csv`: Ataki et al. (2020) Figure 10 panel (a),
  stainless steel curves at controlled wall temperatures of 60 and 80 degC,
  digitised points taken from the literature screen corpus with the read
  uncertainty recorded in the file header.
- Specification: the research repository in the project
  record.
