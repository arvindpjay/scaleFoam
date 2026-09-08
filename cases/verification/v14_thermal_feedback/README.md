# V-14: thermal feedback — the deposit, its own resistance, and the interface balance

## Purpose

Verify the feedback path end to end — `scaleThickness` → thermal resistance →
temperature → Arrhenius rate → `scaleThickness` — against a closed form, and in
doing so test whether the conjugate interface conserves energy once a deposit
exists. Nothing else in the suite tests either. Every other verification case is
isothermal, and V-12's deposit reached 0.33 nm, so the path from a growing
deposit back to the reaction rate had never been exercised against a known
answer.

The case was built for the first question and answered the second: on
2026-09-02 it measured a 37 % excess flux out of the water at 24 µm of deposit
with the solid at steady state, which located a defect in
`scaleResistanceCoupledMixed` (the research repository).
The results below are the re-run after that defect was corrected
(programme row A-12).

## Analytical reference

With a composition-independent Arrhenius rate law the thickness obeys one
ordinary differential equation and nothing else:

$$\frac{dx_f}{dt} = K\exp\left(-\frac{a}{T\left(x_f\right)}\right), \qquad K = V_m A_r, \qquad a = \frac{E_a}{R}$$

If the temperature the rate law is handed rises linearly with the deposit,
$T = T_0 + \beta x_f$, the equation separates exactly:

$$t = \frac{F\left(T_0 + \beta x_f\right) - F\left(T_0\right)}{K\beta}, \qquad F\left(\theta\right) = \theta e^{a/\theta} - a\,\mathrm{Ei}\left(a/\theta\right)$$

because $\frac{d}{d\theta}\left(\theta e^{a/\theta} - a\,\mathrm{Ei}(a/\theta)\right) = e^{a/\theta}$.
$\beta$ is the **measured** slope of the reacting cell's temperature against the
deposit thickness, of either sign, and the closed form holds for either sign
because $F$ is the antiderivative of $e^{a/\theta}$ and the substitution needs
only $\beta \ne 0$ and $\theta > 0$. Only $\beta = 0$ makes the growth exactly
linear. **The case measures $\beta$ rather than assuming it, and every outcome is
a result.**

The second closed form is the deposit's own temperature drop. Under a fixed heat
flux the drop across a planar deposit is

$$T_{metal} - T_{deposit} = \frac{q''\,x_f}{\lambda_{eff}},$$

independent of the mesh, and this is the quantity the corrected interface has to
reproduce. $\lambda_{eff}$ is the deposit's **effective** conductivity, which on
the porous basis of B-02 is $\varepsilon\lambda_w + \left(1-\varepsilon\right)\lambda_s$
and on the dense basis is $\lambda_s$.

`post.py` checks the growth closed form against a direct DOP853 integration of
the same ODE: they agree to $1.6\times10^{-13}$ relative on the default basis and
$1.5\times10^{-13}$ at $\varepsilon = 0.5$. The reference is not in doubt.

## Configuration

- **Geometry** one-dimensional, $\mathbf{U} = 0$, `frozenFlow`, four inert cells in $x$.
  Heater 2 mm with $\kappa_s = 16$ W/(m K); water 1 mm.
- **Mesh** `NY` at the top of `Allrun` sets the water rows and, through it,
  $\Delta y$, $a_v$ and `chemistryDepth`. Default `NY = 40`, first (and every)
  cell height 25 µm. `system/blockMeshDict` is generated from
  `system/blockMeshDict.master` and is committed at the default.
- **Boundary conditions** `heatedWall` (solid outer face)
  `externalWallHeatFluxTemperature`, `mode flux`, $q'' = 20{,}000$ W/m²;
  `top` (water) `fixedValue` 320 K, so the water is a conduction resistance of
  exactly known value, $R_f = 1.623\times10^{-3}$ m²K/W at
  $\kappa_f = 0.616133$ W/(m K); `fluid_to_solid` and `solid_to_fluid`
  `scaleResistanceCoupledMixed` with `kappaScale 0.02`;
  `inlet`, `outlet`, `solidInlet`, `solidOutlet` `zeroGradient`;
  `frontAndBack` `empty`.
- **Chemistry** database `phreeqc.dat`, input `v14_thermal_feedback.pqi`,
  `chemistryTemperature wall`, `kineticsWallOnly false`,
  `chemistryDepth` $0.9\,\Delta y$ = 22.5 µm, which selects one cell row
  (4 of 160 cells). Rate law $A_r = 3.25\times10^{4}$ mol/(m² s),
  $E_a = 60$ kJ/mol, **no $\Omega$ term**, $a_v = 1/\Delta y$.
  `-formula CaCO3 1.0e-8`, so the deposit is decoupled from the calcium budget.
- **Deposit basis** set by `EPS`, `KS` and `KW` at the top of `Allrun`, which are
  written into `constant/fluid/speciesProperties` as `depositPorosity`,
  `kappaScale` and `kappaWater` and are also written into the two patch
  dictionaries, because `speciesProperties` is the solver's one source of truth
  for the basis and it warns if a patch dictionary disagrees (B-02). The
  committed default is the dense basis, $\varepsilon = 0$,
  $\lambda_s = 0.02$ W/(m K), $\lambda_w = 0.6$ W/(m K), so
  $\lambda_{eff} = \lambda_s = 0.02$ and the layer volume per mole of calcite is
  $V_m$ itself. The 0.02 W/(m K) is manufactured, two orders below calcite, so
  25 µm of deposit gives a 25 K drop rather than 0.02 K. The case is also run at
  $\varepsilon = 0.5$, where the layer volume per mole doubles and
  $\lambda_{eff} = 0.31$ W/(m K), to check the closed form at a second
  $\left(\delta, \lambda\right)$ pair.
- **Time** Strang splitting on V-13's evidence, $\Delta t = 2$ s against a 6.8 s
  thermal relaxation time, `chemistryInterval 1`, 200 s of thermal development
  at zero rate before the deposit starts, then growth to 9200 s.

## How to run

```
./Allrun            # seed, thermal development, growth, then post.py and plot.py
python3 post.py
python3 plot.py     # v14_thermal_feedback.png and .pdf
```

Edit `NY` at the top of `Allrun` for a mesh study; everything downstream follows
from it. The deposit basis is taken from the environment, so the second
$\left(\delta, \lambda\right)$ pair is

```
EPS=0.5 KS=0.02 KW=0.6 ./Allrun
```

## Results

![V-14](v14_thermal_feedback.png)

All numbers below are from `run.out` (the `Allrun` transcript, which contains
`post.py`'s output) and from the written boundary fields of `9000/`.

| Quantity | Closed form | Measured | Ratio |
|---|---|---|---|
| Growth closed form against DOP853 integration of the same ODE | — | $1.623\times10^{-13}$ relative | — |
| Heat flux through the water at 9000 s | 20,000 W/m² imposed on the heater | 19,983.6 W/m² | 0.99918 |
| Temperature drop across the deposit at 9000 s, $x_f = 13.2000$ µm | $q''x_f/\lambda_{eff} = 13.1892$ K at the flux measured at that write, 19,983.6 W/m² | 13.1862 K | 0.99977 |
| Growth against the closed form, worst write time | — | 0.755 % in $t$ | — |
| Rise of the temperature the rate law sees, over 0 to 13.2 µm | $\beta = q''/\lambda_{eff} = 1.04\times10^{6}$ K/m if the rate law saw the metal | $-2.34\times10^{4}$ K/m | $-0.022$ |

### The same case at a second $\left(\delta, \lambda\right)$ pair

$\varepsilon = 0.5$, $\lambda_s = 0.02$, $\lambda_w = 0.6$, so the layer volume per
mole of calcite doubles to $7.386\times10^{-5}$ m³/mol and
$\lambda_{eff} = 0.31$ W/(m K). Nothing else changes. Numbers from
`_b02_v14_eps05/run.out` (the scratch copy named in Provenance).

| Quantity | $\varepsilon = 0$ | $\varepsilon = 0.5$ |
|---|---|---|
| $V_m/\left(1-\varepsilon\right)$ (m³/mol) | $3.693\times10^{-5}$ | $7.386\times10^{-5}$ |
| $\lambda_{eff}$ (W/(m K)) | 0.02 | 0.31 |
| $x_f$ at 9000 s (µm) | 13.2000 | 26.4494 |
| $T_{metal}-T_{deposit}$ (K) | 13.1862 | 1.7056 |
| $q''x_f/\lambda_{eff}$ at the same write (K) | 13.1892 | 1.7060 |
| ratio | 0.99977 | 0.99977 |
| growth against the closed form, worst write | 0.755 % | 0.780 % |
| closed form against DOP853 | $1.623\times10^{-13}$ | $1.460\times10^{-13}$ |
| flux through the water at 9000 s | $-0.082$ % | $-0.025$ % |

The thickness ratio is 2.00374 against the parameter-free $1/(1-\varepsilon) = 2$.
The 0.19 % excess is not numerical: the two runs have different $\beta$, so the
deposit's own feedback on the rate differs slightly between them, and the moles
deposited are not identical. The temperature drop lands on the closed form to
the same 0.023 % at both pairs, which is the point of the test: the closed form
accepts any declared basis, and the solver's thickness and conductivity move
together on it.

Mesh halving, `NY = 80`, $\Delta y = 12.5$ µm, everything else unchanged:

| Mesh | $x_f$ at 9000 s (µm) | $T_{metal}-T_{deposit}$ (K) | $q''x_f/\lambda_s$ (K) | Ratio |
|---|---|---|---|---|
| `NY = 40` | 13.2000 | 13.1862 | 13.2000 | 0.99896 |
| `NY = 80` | 13.3717 | 13.3576 | 13.3717 | 0.99895 |

The ratio moves by $1\times10^{-5}$ on a halved mesh. Flux through the water is
19,983.6 W/m² at `NY = 40` and 19,983.4 W/m² at `NY = 80`. These two rows were
measured on the A-12 binary and are carried unchanged, because the B-02 binary
reproduces this case's written fields byte for byte at the default basis: 583
files across 25 time directories, zero differing.

Two-sided patch heat rates with the deposit present, read from the boundary
condition's debug print at 5000 s ($x_f = 7.199$ µm), against the same case run
with the pre-A-12 binary:

| Binary | fluid-side $Q$ (W) | solid-side $Q$ (W) | $\lvert Q_f + Q_s\rvert/\lvert Q_f\rvert$ |
|---|---|---|---|
| pre-A-12 (`master` `60fa54d`) | 0.108956828754 | $-0.0799614474113$ | **26.61 %** |
| A-12 | 0.0799210689145 | $-0.0799210190951$ | **$6.2\times10^{-5}$ %** |

## Discussion

**The interface now conserves energy.** The flux leaving through the water
equals the flux imposed on the heater to 0.08 % at 9000 s, against a 37 % excess
before the correction, and the two patch heat rates agree to
$6\times10^{-5}$ %. The residual 0.08 % is storage: the metal is still warming
as the deposit thickens, at about 1.5 K per 1000 s at the end of the run.

**The deposit's temperature drop is the closed form, and it is mesh
independent.** $T_{metal}-T_{deposit}$ tracks $q''x_f/\lambda_s$ to 0.10 %, and
that agreement is unchanged when the first cell is halved. Before the
correction the error in this quantity scaled as $1/\Delta y_1$ and would have
been indistinguishable from mesh sensitivity in a convergence study.

**The temperature the rate law sees does not rise, and that is the physical
answer, not a failure.** Under a fixed heat flux with fixed hydrodynamics the
water-side surface temperature is set by the fluid resistance and the flux, both
of which the deposit leaves alone; the deposit's resistance raises the *metal*
temperature instead. The measured water-side face sits at 352.43 K from 0.6 µm
to 13.2 µm of deposit while the metal face climbs from 352.97 K to 365.62 K.
The rate law is handed the wall-adjacent cell temperature
(`chemistryTemperature wall`), which is the deposit-water interface. Growth is
therefore very nearly linear, and the closed form at the measured
$\beta = -2.34\times10^{4}$ K/m describes it to 0.755 %.

What the case therefore establishes: the resistance network across the interface
is right, the deposit is counted once, and the energy balance holds. What it
does **not** establish: that a deposit accelerates its own growth under a fixed
flux. On this configuration it does not, and the mechanism is stated above. Any
self-acceleration in a channel case has to come from somewhere else — a change
in the convective resistance through roughness or blockage, which the solver
does not model, or a reacting temperature taken at the metal rather than at the
deposit surface, which is a modelling choice and not a consequence of the
network.

**Two defects in this case's own post-processing, found by the porosity run.**
`t_exact` in `post.py` guarded the closed form with `beta <= 0` and sent every
*negative* $\beta$ down the zero-feedback branch, so a linear growth law was
being reported as the closed form. That was invisible at the default basis
because a 5 % threshold forced $\beta$ to zero there anyway; at
$\varepsilon = 0.5$ the threshold flipped and the closed form and the direct
integration disagreed by 1 %. Both are fixed: the guard is now `beta == 0` and
$\beta$ is always the measured slope. Separately, the acceptance expression still
required $dT/dx_f$ at the reacting cell to equal $q''/\lambda_{eff}$, the
criterion this README had already recorded as superseded by A-12; it was inert
only because the same threshold short-circuited it. The acceptance now uses the
deposit's own temperature drop, which is that physics at the node where it
occurs.

**One consequence for `chemistryTemperature surface`.** That option subtracts
$q''\delta/\lambda_s$ from the wall-cell temperature
(`fluid/phreeqcStep.H:182-217`), which was the right correction while the
condition placed the metal temperature at the fluid face. After A-12 the fluid
cell already carries the deposit-surface temperature, so the correction is
applied a second time. The option is used by `w05_const_twall` and `s07_long`
only; it is not touched by A-12 and it needs its own decision.

## Status

| # | Criterion | Pass condition | Result, $\varepsilon = 0$ | Result, $\varepsilon = 0.5$ | Status |
|---|---|---|---|---|---|
| 1 | Closed form against direct integration | below $10^{-10}$ | $1.623\times10^{-13}$ | $1.460\times10^{-13}$ | **PASS** |
| 2 | Interface conserves energy | flux through the water within 2 % of the imposed flux | $-0.082$ % at 9000 s | $-0.025$ % | **PASS** |
| 3 | Deposit temperature drop | $T_{metal}-T_{deposit}$ within 5 % of $q''x_f/\lambda_{eff}$ | $-0.023$ % | $-0.023$ % | **PASS** |
| 4 | Growth against the closed form | within 3 % in $t$ at every write time | 0.755 % worst | 0.780 % worst | **PASS** |
| 5 | Mesh independence of the drop | ratio unchanged on a halved first cell | $1\times10^{-5}$ change | not run | **PASS** |
| 6 | Two-sided patch heat rates | agree to better than 0.1 % with a deposit present | $6.2\times10^{-5}$ % | not run | **PASS** |
| 7 | Dense limit unchanged by B-02 | every written field byte for byte against the pre-B-02 binary | 583 files, 25 time directories, 0 differ | — | **PASS** |

**STATUS: 7/7 PASS.** Date 2026-09-02. Solver branch `b02-porosity-basis`,
built from `master` `eaa2f9e`; commit recorded in `run.out`. Criteria 5 and 6
are carried from the A-12 run, which criterion 7 shows is the same run field for
field at the default basis. Pre-A-12 comparisons were produced with the
`master` `60fa54d` binary.

Criterion 3 replaces the criterion this case carried before A-12, which asked
for $dT/dx_f$ at the *reacting cell* to equal $q''/\lambda_s$. That expectation
was inherited from the non-conserving condition, which placed the metal
temperature at the fluid face. The deposit's temperature drop is the same physics
stated at the node where it actually occurs, and it is what the closed form
bounds.

## Provenance

| Artefact | Made by | From |
|---|---|---|
| `v14_thermal_feedback.png`, `.pdf` | `plot.py` | the written time directories of this case |
| growth and closed-form table | `post.py` | the same, transcript in `run.out` |
| interface temperatures and flux table | `plot.py`, panels (b) and (c) | `9000/fluid/T`, `9000/solid/T` boundary fields |
| two-sided heat rates | boundary-condition debug print | `DebugSwitches { scaleResistanceCoupledMixed 1; }` in a scratch copy of this case, 5000 s |
| `NY = 80` row | this `Allrun` with `NY=80` | scratch copy, A-12 |
| $\varepsilon = 0.5$ table | this `Allrun` with `EPS=0.5 KS=0.02 KW=0.6` | scratch copy `cases/verification/_b02_v14_eps05`, transcript `run.out` in it |
| dense-limit byte comparison | this `Allrun` at the default basis, run once with a binary built from `master` `eaa2f9e` and once with the B-02 binary | scratch copies `cases/verification/_b02_v14_pre` and `_b02_v14_post` |

## Validation ID

V-14. Register entry in `project/VERIFICATION-CANDIDATES.md`.
