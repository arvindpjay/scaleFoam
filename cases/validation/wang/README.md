# W-06 — Wang et al. (2016), the transport-controlled laminar branch

Five cases, one per in-scope Reynolds number, built 3 September 2026 on branch
`run-w06wang`. **`ACCEPTANCE.md` was written and committed before any of them
was launched** and fixes the comparison, the band and the attribution.

| directory | $u$ [m/s] | Wang's $Re$ | $w$ measured [g/(m² h)] |
|---|---|---|---|
| `re0618` | 0.06 | 618  | 0.119 |
| `re1084` | 0.10 | 1084 | 0.207 |
| `re1390` | 0.13 | 1390 | 0.225 |
| `re1729` | 0.16 | 1729 | 0.272 |
| `re2104` | 0.20 | 2104 | 0.302 |

Source: Wang, Li, Wang, Cui, Zhang, Liu and Li (2016), *Relationships between
the characteristics of CaCO3 fouling and the flow velocity in smooth tube*,
Experimental Thermal and Fluid Science; corpus key `F5N9JBCJ` (duplicate record
`MXYHFA4Q`); adopted as W-06 by **ADR-065 Decision 3**. Scoped to $Re \le 2100$
by that decision: above the peak at $Re \approx 2100$ Wang attribute the fall to
removal, and this family carries no removal term.

Every number below carries its source. Where the paper does not supply a number,
or supplies numbers that cannot all be true at once, the item is marked **GAP**
in §6 and the stated assumption that replaced it is listed in §7.

---

## 1. Geometry

| quantity | value | source |
|---|---|---|
| tube | 316L stainless, inner wall polished | Wang §2.1 |
| outer diameter × wall | $8 \times 1 \pm 0.05$ mm | Wang §2.1, verbatim "The size of the test tube is O8x1 ± 0.05 mm" |
| **inner diameter** | **6.000 mm** | Wang §2.1, "the hydraulic diameter is 6 mm" |
| length | $1.000 \pm 0.001$ m | Wang §2.1 |
| orientation | horizontal | Wang §2.1 |
| surface roughness | 0.03 to 0.04 mm | Wang §2.1 — **not modelled**, see A7 |
| shell | annulus $32 \times 2.5$ mm, $D_h = 20.2$ mm, hot water | Wang §2.1 — **not modelled**, see §3 |

Mesh: a 5° axisymmetric wedge, one cell thick.

- fluid, $r = 0$ to 3 mm: 100 axial × 80 radial cells, axial `simpleGrading` 5
  (3.95 mm at the inlet to 19.7 mm at the outlet), radial grading 0.2449779 from
  the axis to the wall so that the **wall cell is 17.08 µm**, the same first-cell
  height as the calibration anchor, giving $a_v = 58\,548$ 1/m exactly.
- solid, $r = 3$ to 4 mm: 100 × 5 cells, the 1 mm tube wall, same axial grading
  (ADR-049 P1 requires matched axial grading across the interface).
- 8500 cells in total; 500 of them react (`chemistryLayers 5`, reactive depth
  88.5 µm).

### Why axisymmetric and not a plane channel — the curvature argument

A plane-channel reduction of a round tube is admissible only when curvature is a
small correction, that is when the transported layer is thin against the radius:
the gap-to-radius ratio must be small. Here the half-gap **is** the radius, so
$h/R = 1$ and curvature is order one across the whole section, not a correction.
It shows up in three places that matter to this case:

1. **The velocity profile.** Hagen–Poiseuille in a tube is $2\bar{u}(1 - r^2/R^2)$;
   plane Poiseuille is $1.5\bar{u}(1 - y^2/h^2)$. Matching the mean velocity
   leaves the wall shear rate different by $8\bar{u}/d$ against $3\bar{u}/h$, a
   factor 1.33 at equal $\bar{u}$ and equal $h = R$. The wall shear rate is what
   sets the Lévêque concentration boundary layer this case is built to test.
2. **The transport coefficient.** The fully developed Sherwood number is 3.66 in
   a tube against 7.54 for a plane channel with both walls active, and 4.86 for
   one active wall. There is no choice of channel half-height that makes both the
   velocity profile and the transport coefficient right.
3. **The area-to-volume ratio.** A tube gives $2/R = 667$ 1/m; a channel of
   half-height $R$ with one active wall gives $1/R = 333$ 1/m. Over a 1 m tube at
   0.06 m/s that is a factor of two in bulk depletion.

The wedge needs none of these corrections: it solves the axisymmetric equations
exactly and reproduces the $1/r$ area weighting. The price is that a body force
normal to the wedge plane cannot be carried, which is why gravity is zero; see A6.

---

## 2. Chemistry

| quantity | value as set | source |
|---|---|---|
| calcium | 3.792 mmol/kgw | Wang §4, $3.75\times10^{-3}$ mol/L, converted at $\rho_w = 0.989$ kg/L (47.5 °C) |
| total C(4) | 3.792 mmol/kgw as HCO₃⁻ | Wang §2.2, NaHCO₃ at a molar ratio of 1 to Ca(NO₃)₂ |
| sodium | 3.792 mmol/kgw | same, one Na per HCO₃ |
| chloride (for nitrate) | 7.584 mmol/kgw nominal, **charge-balancing** | Wang §2.2, Ca(NO₃)₂ gives 2 NO₃⁻ per Ca²⁺; substitution is A3 |
| pH | 7.55 | Wang §4, $7.55 \pm 0.005$ |
| bulk temperature | 47.5 °C | Wang §4 ("stabilized at 47.5 °C"); their $T = 320.5 \pm 0.1$ K prints as 47.35 °C, a 0.15 K internal discrepancy carried, not resolved |
| magnesium | none | Wang §2.2 — a charge-simple analysis PHREEQC can speciate without assumption |

Total mass is held constant in the experiment by continuous peristaltic make-up
of both salts (Wang §2.2), which is why a fixed-composition inlet is the right
boundary condition and no tank model is needed.

The project's own speciation check on this analysis returned $\Omega = 5.72$ at
47.5 °C (`project/VALIDATION.md`, W-06 note, 2026-09-01). Wang's printed
$S = 3.61$ is inconsistent with their own $\Delta G = 9.7$ kJ; $\Delta G =
2RT\ln\Omega$ on the PHREEQC value gives 9.29 kJ, agreeing to 4.4 %, so the
PHREEQC value is the one their own thermodynamics supports. **The runs report
$\Omega$ from the solver's own database and it must be read back against 5.72
before any verdict is taken** — the check of 1 September predates the adoption
of the four-term Plummer and Busenberg calcite line (ADR-073).

Kinetics, held identical to the calibration anchor
`cases/validation/paakkonen/w03t_reanchor_c` and **not refitted here**:

$$R_{wall} = A_r \exp\!\left(-\frac{E_a}{RT}\right)(\Omega - 1)^n$$

| parameter | value | source |
|---|---|---|
| $A_r$ | 1.366 mol/(m² s) | ADR-086 Decision 1, held; ADR-067 Decision 6 forbids refitting it |
| $E_a$ | 54 000 J/mol | ADR-065 Decision 2, the effective Turner and Smith value |
| $n$ | 2 | ADR-064, assumed on regime grounds; S-06 bounds it at $2.16\times$ |
| $a_v$ | 58 548 1/m | $1/\Delta y_1$ for this mesh, $\Delta y_1 = 17.08$ µm |
| calcite $K_{sp}$ | four-term Plummer and Busenberg line, database as loaded | ADR-073 Decisions 1 and 2 |

---

## 3. Thermal boundary condition, and the source's own inconsistency

**What is imposed.** A Dirichlet wall temperature, linear in $x$:

$$T_w(x) = 318.15 + 10.0\,x \quad [\mathrm{K}], \qquad 45\ ^\circ\mathrm{C}\ \text{at}\ x = 0
\ \to\ 55\ ^\circ\mathrm{C}\ \text{at}\ x = 1\ \mathrm{m},$$

on **both** sides of the fluid–solid interface, so neither axial conduction in
the tube wall nor the deposit can move it. The inlet water enters at 42.5 °C.
Wang §4.4: *"the change of wall temperature for every test tube is nearly same,
which ranges from 45 °C (inlet point) to 55 °C"*, and they draw the conclusion
that *"the effect of the wall temperature on fouling is same for each test
tube."* ADR-065 Decision 3 licenses imposing it: *"the wall profile can be
imposed directly rather than solving the shell-side conjugate problem."*

**GAP-1 — Wang's thermal numbers cannot all be true at once.** Three statements
are given and only two of them are mutually consistent.

- The twelve heat fluxes, 3.9 to 52.0 kW/m² (Wang §2.3), satisfy $q''/u = 65.0$
  kW·s/m³ to within 0.6 % at every point. On a tube energy balance,
  $\Delta T_{bulk} = 4q''L/(\rho d u c_p) = 4(65\,000)(1.0)/(989 \times 0.006
  \times 4180) = 10.5$ K, **independent of velocity**, which reproduces Wang's
  own statement that *"the temperature differences of the outlet and the inlet of
  four test tubes are controlled at about 10 °C"* (their §2.2). Those two agree.
- But a uniform flux with the laminar fully developed $Nu = 4.36$ gives
  $h = 4.36 \times 0.6405/0.006 = 465$ W/(m² K) and therefore a wall-to-bulk
  difference $q''/h$ of **8.4 K at $u = 0.06$ rising to 28 K at $u = 0.20$**. A
  wall running 20 K hotter at the fastest point than at the slowest is not the
  "nearly same" 45 to 55 °C range Wang state, and it is not compatible with a
  bulk held at 47.5 °C.

**What was done, and why.** The wall temperature is imposed and the heat flux
becomes an output. The reason is the purpose of the rung: with the wall profile
identical across the five runs, velocity is the only variable and W-06 tests the
transport closure, which is what ADR-065 adopted it for. Imposing the flux
instead would separate the five wall temperatures by roughly 20 K, an Arrhenius
factor of about 2.2 at $E_a = 54$ kJ/mol, so the comparison would be dominated by
the temperature dependence rather than by transport, and the acceptance band of
§3 of `ACCEPTANCE.md` could not attribute anything.

The weakness of this choice is stated rather than hidden: Wang's wall temperature
is `model-inferred`, back-calculated from their heat-transfer analysis, not read
from a surface thermocouple (`F5N9JBCJ` screen record, `wall_T_basis`). The
imposed profile therefore imports their inference. Two consequences follow and
both are to be checked after the runs:

1. **The computed heat flux is reported and compared with Wang's list.** An
   analytic estimate of what the imposed ramp will produce, from
   $T_b' = (T_w - T_b)\,hP/(\dot m c_p)$: at $Re = 618$ the bulk runs 42.5 to
   48.6 °C and $q''$ rises from 1.2 to 3.0 kW/m² (Wang: 3.9); at $Re = 2104$ the
   bulk runs 42.5 to 44.9 °C and $q''$ rises from 1.2 to 4.7 kW/m² (Wang: 13.0).
   The construction therefore **under-delivers the reported flux**, and
   increasingly so with velocity. That is a known, quantified deviation of this
   reduction, not a discovery to be made afterwards.
2. **The wall-to-bulk difference is not the 2.5 K the project record carries.**
   `project/VALIDATION.md` records $\approx 2.5$ K and $\Omega$ rising 5.72 to
   5.998. That holds at the inlet by construction; downstream the estimate above
   gives 6.4 K at $Re = 618$ and 10.1 K at $Re = 2104$. At about 1.9 % in
   $\Omega$ per kelvin that is a spread of roughly 7 % in $\Omega$ between the
   slowest and the fastest case — small enough that W-06 remains a
   single-variable test, large enough to state. **W-06 still does not test the
   conjugate coupling** and no claim about it may be taken from these runs.

---

## 4. Numerics

| setting | value | note |
|---|---|---|
| turbulence | `laminar` | $Re = 618$ to 2104 |
| water properties | $\rho = 989.0$ kg/m³, $\mu = 5.71\times10^{-4}$ Pa s, $c_p = 4180$ J/(kg K), $k = 0.6405$ W/(m K), $Pr = 3.726$ | liquid water at 47.5 °C, A2 |
| species | `C_Ca C_C4 C_Na C_Cl C_Hex C_Oex` | the excess H and O are mandatory at `chemistryInterval 1` (ADR-083 Decision 2) |
| $Sc_t$ | 0.7 | anchor setting; inert in laminar flow |
| `temperatureDependentD` | true | anchor setting |
| `chemistryLayers` | 5 | anchor setting; reactive depth 88.5 µm on this grading |
| species divergence | `Gauss limitedLinear 1` | TVD; `linearUpwind` is not, and produces a zebra pattern at these cell Péclet numbers |
| $p_{rgh}$ solver | `PCG`/`DIC` | **not GAMG**: GAMG diverges on this mesh (initial residual 1.0, final 3.8, 200 iterations at the first step); the wall-normal grading gives a maximum cell aspect ratio of 1180 |
| phase 1 | 0 to 10 s, $\Delta t = 0.002$ s, flow solved, SNIA, `chemistryInterval 50` | $\Delta t = 0.02$ diverges: Courant 0.3 → 3.5 → 19 → 3146 over six steps with continuity errors at $10^{-9}$, so it is a momentum–pressure coupling limit, not a mass-conservation failure. At 0.002 the maximum Courant number is 0.06. By $t = 2$ s the mid-tube radial profile matches Hagen–Poiseuille to 2 % at every radius |
| phase 2 | 10 to 3610 s, $\Delta t = 0.1$ s, `frozenFlow`, **Strang, `chemistryInterval 1`** | the production setting of ADR-072 as amended by ADR-083, identical to the anchor |
| `phreeqcThreads` | 1 | five cases in parallel inside a six-core budget |
| acceptance window | $t = 1210$ to 3610 s | production-phase 1200 to 3600 s, fixed in `ACCEPTANCE.md` §2 |

---

## 5. Runs

Launched 3 September 2026, detached, one core each:

```
setsid nohup ./Allrun > allrun.detached.out 2>&1 < /dev/null & disown
```

| case | `Allrun` shell PID | `scaleFoam` PID | log paths |
|---|---|---|---|
| `re0618` | 3832985 | 3833161 | `re0618/allrun.detached.out`, `re0618/log.scaleFoam.{seed,phase1,phase2}` |
| `re1084` | 3832988 | 3833349 | `re1084/allrun.detached.out`, `re1084/log.scaleFoam.{seed,phase1,phase2}` |
| `re1390` | 3832992 | 3833377 | `re1390/allrun.detached.out`, `re1390/log.scaleFoam.{seed,phase1,phase2}` |
| `re1729` | 3832995 | 3833395 | `re1729/allrun.detached.out`, `re1729/log.scaleFoam.{seed,phase1,phase2}` |
| `re2104` | 3833000 | 3833387 | `re2104/allrun.detached.out`, `re2104/log.scaleFoam.{seed,phase1,phase2}` |

The `scaleFoam` PID changes between phases; the shell PID is the one that owns
the whole run. **Only these PIDs are ours.** Seven other `scaleFoam` processes
were running on this machine when these were launched and must not be touched,
and nothing is ever killed by name.

All five verified running two minutes after launch, and all five measured on
the machine as it was loaded, at a load average of 21 on 20 cores with seven
other jobs of someone else's on it:

| phase | steps | measured rate | wall time |
|---|---|---|---|
| 1, flow development | 5 000 | 5.6 steps/s | 15 min |
| 2, production, chemistry every step | 36 000 | 2.82 steps/s | **3.6 h** |

so **about 3.9 hours per case**, one thread and one core each, five cores for
the family. Phase 2 is only twice as slow as phase 1 despite calling PhreeqcRM
on 500 cells at every step, because the flow is frozen and the momentum and
pressure equations are not solved.

The wall area the runs report is $2.61716\times10^{-4}$ m², against
$2\pi R L \times 5/360 = 2.618\times10^{-4}$ m² for the wedge, and the fluid
volume is $3.9220\times10^{-7}$ m³ against $\pi R^2 L \times 5/360 =
3.927\times10^{-7}$. The calcite inventory at the end of phase 1 is
$4.497\times10^{-8}$ mol, and Wang's own rate over the acceptance window would
add $2.1\times10^{-7}$ mol, so the quantity being differenced grows by several
times its own starting value across the window and the least-squares slope is
not a small difference of large numbers.

### Start-up failures found and fixed before these launches

Four were mechanical and one was physical. All five are recorded in the
dictionaries and scripts themselves rather than only here.

1. `GAMG` diverges on the pressure equation at a cell aspect ratio of 1180.
2. $\Delta t = 0.02$ s is past the momentum–pressure stability limit of this mesh.
3. `runApplication` is unusable under `set -u`.
4. `0/solid/p` is required by `heSolidThermo` and must not be deleted after
   `splitMeshRegions`.
5. **The one that matters.** An earlier launch of this family (shells 3811334,
   3811337, 3811338, 3811339, 3811340) was stopped 25 minutes in, by its recorded
   PIDs and no others, because its wall $\Omega$ was near 20. Only the excess H
   and O were seeded from PhreeqcRM; the four ionic species kept hand-written
   placeholders, and the chloride placeholder was 2.7 % below PhreeqcRM's own
   equilibrated value. PhreeqcRM re-imposes electroneutrality on the totals it is
   handed, so that deficit was paid for out of the carbonate system and lifted
   the wall pH from 7.55 to 8.07 — a factor of 3.3 in carbonate activity and
   therefore in $\Omega$. Every transported species is now seeded from the
   solver's own equilibration and every placeholder in `0.orig` is zero so that
   the value read back is unambiguously the upper bound of the printed range.

### The saturation state as the runs actually compute it

All five report, identically to six figures at the first chemistry step,
$SI_{calcite} = 0.8869$ and pH 7.5677 at the hottest wall cell (54.9 °C), that is
$\Omega = 7.71$. Correcting to the 47.5 °C bulk on the recorded retrograde slope
of 1.9 % per kelvin gives $\Omega \approx 6.7$, against the **5.72** the project
record carries from the speciation check of 1 September
(`project/VALIDATION.md`). The difference is a factor of 1.17 in $\Omega$ and
about 1.46 in $(\Omega-1)^2$, well inside the declared magnitude band, but it is
not nothing and it is **owed a reconciliation** before Chapter 6 quotes either
number. The candidates, in order of size: the four-term Plummer and Busenberg
calcite line was adopted on 2 September, one day after the check; the nitrate to
chloride substitution of A3; and the 0.15 K bulk-temperature discrepancy of
GAP-5. The runs use the solver's own database consistently, which is the right
basis for the comparison; the recorded 5.72 is what needs re-deriving, not the
runs.

That the five agree to six figures on $\Omega$, pH and wall temperature is the
check that the single-variable design of §3 actually holds: velocity is the only
thing that differs between them.

The solver binary is used **as installed**
(`~/OpenFOAM/andam-v2312/platforms/linux64GccDPInt32Opt/bin/scaleFoam`, master as
of 2 September). Nothing in this family rebuilds it.

---

## 6. GAPs

- **GAP-1 — the thermal boundary condition.** Wang's heat-flux list, their 10 K
  inlet-to-outlet difference and their 45 to 55 °C wall range cannot all hold;
  the arithmetic is in §3. Resolved by imposing the wall temperature and
  reporting the flux as an output, with the deviation quantified in advance.
- **GAP-2 — the unit of $w$.** Figure 9's printed ordinate is g/(m² h)
  (`F5N9JBCJ_fouling_growth_series.csv`; digitisation QA
  `handoff/QA-RECHECK-A65QMVXS-F5N9JBCJ.md`), while the paper's Nomenclature line
  prints kg/(h·m²). The printed axis is taken as authoritative on a
  plausibility check that does not depend on the run length; see `ACCEPTANCE.md`
  §1.
- **GAP-3 — the averaging window.** Wang's $\Delta t$ is "the time to reach
  asymptote", which is not reported per run and which for this apparatus is
  hundreds to thousands of hours. The window is matched in kind, not in length;
  see `ACCEPTANCE.md` §2, where the one-sided bias this leaves is stated.
- **GAP-4 — Wang's Reynolds numbers are not a single viscosity.** Their twelve
  $u/Re$ pairs span $9.23$ to $9.71 \times 10^{-5}$, a 5 % spread, so no one
  kinematic viscosity reproduces all of them at $d = 6$ mm. The cases are driven
  by the **measured velocity**, and Wang's $Re$ is used only as the label on the
  comparison axis. The solver's own $Re$ at 47.5 °C is 623, 1039, 1351, 1663,
  2078 against their 618, 1084, 1390, 1729, 2104.
- **GAP-5 — the bulk temperature.** Wang print both "47.5 °C" and
  "$T = 320.5 \pm 0.1$ K", which is 47.35 °C. The 0.15 K discrepancy is carried,
  not resolved; 47.5 °C is used because it is the value the project's speciation
  check used.

## 7. Assumptions

- **A1 — the wall temperature is imposed, not computed.** ADR-065 Decision 3.
  Consequences and the flux deviation are in §3.
- **A2 — water properties are those of liquid water at 47.5 °C**, held constant
  over the 42 to 55 °C range the cases span. Density varies 0.4 % and viscosity
  9 % over that range; the viscosity variation is the one that matters and it is
  not carried.
- **A3 — nitrate is represented by chloride** at the same normality, and chloride
  carries the charge balance. Both are monovalent, neither is redox-active in a
  PHREEQC sense at this composition, and both form only weak ion pairs with
  Ca²⁺. Nitrate was not transported as N because PhreeqcRM re-equilibrates a
  total-N component across redox states at every chemistry call, which would
  reduce nitrate to ammonium and change the alkalinity. The substitution changes
  the ionic strength not at all and the calcite saturation only through the
  difference between the CaNO₃⁺ and CaCl⁺ ion pairs.
- **A4 — the inlet temperature is 42.5 °C**, taken as the 47.5 °C tank
  temperature less half of Wang's controlled 10 K inlet-to-outlet difference. It
  is not stated in the paper.
- **A5 — the inlet velocity profile is fully developed Hagen–Poiseuille.** The
  hydrodynamic entry length $0.05\,Re\,d$ is 0.19 m at $Re = 618$ and 0.63 m at
  $Re = 2104$, so the real tube is developing over part of its length and this
  idealisation overstates the near-inlet transport slightly less than a uniform
  inlet would understate it.
- **A6 — gravity is zero and buoyancy is not carried.** The wedge cannot hold a
  body force normal to its own plane and the tube is horizontal. Forced
  convection dominates the momentum balance: with $\beta = 4.44\times10^{-4}$
  1/K and a 2.5 K wall-to-bulk difference, $Gr = g\beta\Delta T d^3/\nu^2 = 7040$,
  so $Gr/Re^2 = 0.018$ at $Re = 618$ and 0.0016 at $Re = 2104$. But
  $Ra = Gr\,Pr \approx 2.6\times10^4$, which is high enough that a heated
  horizontal tube can carry a buoyant secondary flow, and such a flow would
  enhance wall transport. **The omission therefore biases the model low**, and it
  strengthens with $Re$, so it is a candidate for part of a low fitted exponent;
  `ACCEPTANCE.md` §5 names it as the second suspect there.
- **A7 — the wall is hydrodynamically and geometrically smooth.** Wang measure
  0.03 to 0.04 mm of roughness and call it a standard smooth surface. The solver
  models neither roughness nor the deposit's feedback on the flow.
- **A8 — no removal term and no induction gate.** Both are off, by design:
  removal because $Re \le 2100$ is the branch on which Wang themselves say it is
  weakest, induction because ADR-074's law is provisional and would add a second
  uncertain calibration to a test of the first.
- **A9 — the deposit does not alter the thermal or hydraulic boundary.** With the
  wall temperature imposed, deposit thermal resistance cannot act; over the
  window the deposit is of order 0.1 µm, so the blockage is $3\times10^{-5}$ of
  the radius.
- **A10 — the diffusivity of the excess H and O bookkeeping components** is
  water's own self-diffusion coefficient, $2.3\times10^{-9}$ m²/s
  (ADR-079 Decision 1, spec A1).

---

## 8. Post-processing

    python3 post_w06.py            # the table and the two verdicts
    python3 post_w06.py --plot     # and w06_growth_rate.{png,pdf}

`post_w06.py` forms, for each case,

    areal deposit [kg/m2] = volIntegrate(calciteMoles) * M_CaCO3 / A_wall
    phi_d [kg/(m2 s)]     = d(areal)/dt by least squares over t = 1210 to 3610 s

reading the wall area from the run's own `wallArea` function object rather than
from a hard-coded number, and the calcite inventory from `calciteIntegral`. Both
are declared with `region fluid`; without that they are silently skipped in a
multi-region case. The result is a spatial average over the whole 1 m tube, which
is the basis of Wang's Eq. 7. The per-face `scaleThickness` range in the solver
log is a local peak and is **not** comparable.

It then applies the two criteria of `ACCEPTANCE.md` — the fitted exponent of
$w \propto Re^p$ against the band 0.58 to 0.93, and the magnitude ratio at each
point against a factor of three — and prints which of the two is met. It
recomputes Wang's own exponent from the digitised points as a check that the
declared 0.754 is reproduced.

**The figure** is a two-series log–log plot of $w$ against $Re$ in Wang's own
printed units, g/(m² h): Wang's five points as filled circles with their
digitisation and $Re$ error bars, the model's five as open squares on a dashed
line, and the declared factor-of-three band shaded around the measurement so that
the verdict is legible without reading the table. No title inside the figure; the
caption carries it.
