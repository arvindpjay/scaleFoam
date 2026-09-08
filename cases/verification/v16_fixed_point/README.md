# V-16: the constant wall temperature fixed point

## Purpose

A fouling curve that flattens can flatten for two different reasons, and the
two are not interchangeable. A removal balance stops growth where mechanical
detachment matches deposition, and its asymptote depends on a fitted removal
coefficient. Driving-force extinction stops growth where the deposit has cooled
the surface the water touches to the temperature at which the water is exactly
saturated, and its asymptote depends on no kinetic parameter at all. The second
mechanism can only act when the metal temperature is held: under a fixed heat
flux the water-side surface temperature does not move, as V-14 measured. This
case asks three questions about the second mechanism and answers each against a
closed form. Where is the plateau. When does one exist at all. And how is it
approached, since the approach law is what tells the two mechanisms apart in
data and, for driving-force extinction, also reads off the reaction order.

## Configuration

**Geometry and mesh.** The V-14 geometry, one-dimensional by construction:
2 mm of metal under 1 mm of quiescent water, four inert cells along the flow
direction, $U = 0$ everywhere, `frontAndBack` empty. The water block is
$N_y = 40$ uniform cells, so the first cell height is
$\Delta y_1 = 25\ \mu\mathrm{m}$; the metal block is 8 uniform cells. Generated
by `blockMesh` from `system/blockMeshDict.master` with `NY_VALUE` substituted,
then `topoSet` and `splitMeshRegions`.

**Boundary conditions.** The one change from V-14 is on the outer face of the
metal.

| Patch | Field | Condition |
|---|---|---|
| `heatedWall` (outer face of the metal) | $T$ | `fixedValue` 360 K. V-14 imposes a flux here; holding the temperature is what creates the fixed point |
| `top` (outer face of the water) | $T$ | `fixedValue` 320 K, so the water layer is a conduction resistance of known value and the bulk temperature is exactly imposed |
| `fluid_to_solid` | $T$ | `scaleResistanceCoupledMixed`, `Tnbr T`, `kappaScale 0.02`, `kappaMethod fluidThermo` |
| `solid_to_fluid` | $T$ | `scaleResistanceCoupledMixed`, `Tnbr T`, `kappaScale 0.02`, `kappaMethod solidThermo` |
| `inlet`, `outlet`, `solidInlet`, `solidOutlet` | $T$ | `zeroGradient` |
| `top` | species | fixed reservoir composition; `zeroGradient` elsewhere |

**Materials.** Water $\mu = 8.0\times10^{-4}$ Pa s, $C_p = 4182$ J/(kg K),
$Pr = 5.43$, so $\kappa_f = \mu C_p/Pr = 0.616133$ W/(m K); metal
$\kappa_s = 16.3$ W/(m K). Deposit conductivity `kappaScale` 0.02 W/(m K), a
manufactured value inherited from V-14, two orders below calcite, so that a
resolvable deposit gives a resolvable resistance.

**Chemistry.** Database `phreeqc.dat` as the repository carries it;
`chemistryDepth` $0.9\Delta y_1 = 22.5\ \mu\mathrm{m}$, so the reacting zone is
the wall-adjacent row alone; `kineticsWallOnly false`; `phreeqcThreads 4`;
`temperatureDependentD false`; `chemistryTemperature wall`.

`chemistryTemperature` is **`wall`, and this is a decision, not a default.** On
the conserving interface the fluid face carries the deposit-surface temperature,
so the wall-adjacent cell value is already the water temperature next to the
deposit; the `surface` mode subtracts the deposit's temperature drop from it a
second time and counts the deposit resistance twice. The reasoning from the
source is in the research repository section 2.5 in the
project record.

**Rate law.** Composition independent, as V-14's is, but with a driving force
that is manufactured as a known function of temperature alone
(`v16_fixed_point.pqi`):

```
50 k_eff = PARM(1) * EXP(-PARM(2) / (8.314 * TK))
60 om_m  = 1 + PARM(5) * (TK - PARM(6))
70 rate  = k_eff * (om_m - 1)^PARM(3)
90 moles = -rate * PARM(4) / 1000 * TIME
```

with the rate identically zero for `TK <= PARM(6)`. `-formula CaCO3 1.0e-8`
decouples the deposit from the calcium budget, so transport, supply and the
thermodynamic database play no part and the reference is exact. PARM(2)
$= E_a = 6.0\times10^4$ J/mol, PARM(4) $= a_v = 1/\Delta y_1 = 40\,000$
m$^{-1}$, PARM(5) $= b = 0.1$ K$^{-1}$.

**Legs.**

| Leg | PARM(6) $= T^\ast$ | PARM(3) $= n$ | PARM(1) $= A_r$ | End time |
|---|---|---|---|---|
| A | 345 K | 2 | $3.0\times10^{5}$ mol/(m$^2$ s) | 200 000 s |
| B | 345 K | 1 | $3.0\times10^{5}$ mol/(m$^2$ s) | 20 000 s |
| C | 310 K | 2 | $2.0\times10^{3}$ mol/(m$^2$ s) | 200 000 s |

**Time stepping.** $\Delta t = 2$ s fixed, `chemistryInterval 1` so the
chemistry step is 2 s, `splittingMethod Strang`, no fouling acceleration. The
water layer relaxes thermally in $H^2/\alpha = 6.8$ s, two orders below the
$10^3$ s the deposit takes to reach half its plateau. Each leg is preceded by a
PhreeqcRM seeding pass and a 200 s development pass at zero rate, both inherited
from V-14, so growth starts from a converged clean-wall thermal field.

## How to run

```bash
source /usr/lib/openfoam/openfoam2312/etc/bashrc
./Allrun          # three legs, about 50 min in total
python3 post.py   # re-print the acceptance tables from results/
python3 plot.py   # regenerate the figure
./Allclean
```

## Results

Solver commit `5edf796` on `master`, no source change, run on branch
`b04-v16-w05` on 2026-09-02. Wall clock 721 s (leg A), 74 s (leg B) and 683 s
(leg C).

### The network, common to the three legs

| Quantity | Value | Where from |
|---|---|---|
| $R_s = t_s/\kappa_s$ | $1.226994\times10^{-4}$ m$^2$ K/W | 2 mm at 16.3 W/(m K) |
| $R_f = H/\kappa_f$ | $1.623027\times10^{-3}$ m$^2$ K/W | 1 mm at 0.616133 W/(m K) |
| $R_{fc} = \left(H - \Delta y_1/2\right)/\kappa_f$ | $1.602739\times10^{-3}$ m$^2$ K/W | the node the chemistry reacts on |
| $G = \lambda_s\left(R_s + R_f\right)$ | 34.9145 microns | |
| $P_c = \Delta T\,\lambda_s R_{fc}$ | $1.282191535\times10^{-3}$ K m | |
| $T_c(0)$, the reacting temperature at zero deposit | 356.7237 K | |
| $T_d(0)$, the deposit-surface temperature at zero deposit | 357.1886 K | |
| $x_\infty$ for $T^\ast = 345$ K | **16.373128 microns** | $P_c/\left(T^\ast - T_b\right) - G$, kinetics-free |

### Leg A, $n = 2$, the plateau exists

| # | Criterion | Pass condition | Measured | Status |
|---|---|---|---|---|
| 1 | quadrature $t\left(x_f\right)$ against the integrated trajectory at $x_f = 14.735816$ microns | below $10^{-8}$ relative | 19 024.418750348 s against 19 024.418750378 s, $1.570\times10^{-12}$ | **PASS** |
| 2 | trajectory against the closed form at every write time | $\le 1$ % of $x_\infty$ | max **0.0032 %** | **PASS** |
| 3a | plateau reached | within 2 % of $x_\infty$ | 16.158756 microns, **98.6907 %** | **PASS** |
| 3b | $x_\infty$ fitted from the run alone | within 2 % | 16.370107 microns, **+0.0185 %** | **PASS** |
| 4a | $1/\left(x_\infty - x_f\right)$ against $t$: fitted $C$ | within 5 % of $2.166414\times10^{1}$ | $2.209568\times10^{1}$, ratio **1.01992** | **PASS** |
| 4b | linearity of that fit | $R^2 > 0.999$ | **0.99999734** | **PASS** |
| 4c | local $d\ln\left(x_\infty - x_f\right)/d\ln t$ over the last half decade | $-1.0 \pm 0.1$ | **$-0.9146$** | **PASS** |
| 7 | deposit temperature drop against $q'' x_f/\lambda_s$ | within 5 % | 12.643517 K against 12.643521 K, ratio **1.000000** | **PASS** |

Flux through the water 16 092.77 to 15 670.54 W/m$^2$ over the run, falling as
the deposit thickens, which is the behaviour a held metal temperature gives and
a held flux by definition does not.

### Leg B, $n = 1$, the same plateau by a different approach

| # | Criterion | Pass condition | Measured | Status |
|---|---|---|---|---|
| 1 | quadrature against trajectory at $x_f = 14.735816$ microns | below $10^{-8}$ | 3 710.125417310 s against 3 710.125417342 s, $8.502\times10^{-12}$ | **PASS** |
| 2 | trajectory against the closed form | $\le 1$ % | max **0.0398 %** | **PASS** |
| 3a | plateau reached | within 2 % | 16.371952 microns, **99.9928 %** | **PASS** |
| 3b | $x_\infty$ fitted from the run alone | within 2 % | 16.373108 microns, **+0.0001 %** | **PASS** |
| 4a | $\ln\left(x_\infty - x_f\right)$ against $t$: fitted rate constant | within 5 % of $4.444412\times10^{-4}$ s$^{-1}$ | $4.451460\times10^{-4}$, ratio **1.00159** | **PASS** |
| 4b | linearity of that fit | $R^2 > 0.999$ | **0.99999980** | **PASS** |
| 7 | deposit temperature drop | within 5 % | ratio **1.000000** | **PASS** |

Legs A and B reach the **same** plateau, 16.3731 microns, from two different
reaction orders and by two different approach laws. That is the point:
$x_\infty$ carries no kinetic parameter.

### Leg C, $T^\ast$ below $T_b$, no plateau

The existence condition $T_b < T^\ast < T_c(0)$ reads $320.0 < 310.0 < 356.72$
and fails on the first inequality. The formula returns
$x_\infty = -163.134$ microns, which is not a thickness.

| # | Criterion | Pass condition | Measured | Status |
|---|---|---|---|---|
| 1 | quadrature against trajectory at $x_f = 64.984851$ microns | below $10^{-8}$ | 199 800.000000025 s against 199 800.000000000 s, $1.251\times10^{-13}$ | **PASS** |
| 2 | trajectory against the closed form | $\le 1$ % | max **0.0020 %** | **PASS** |
| 6a | growth passes leg A's plateau and keeps going | $x_f > x_\infty$(leg A) | **64.9856** microns against 16.3731 | **PASS** |
| 6b | rate above the analytic floor and falling | $> 0.04269$ microns/h | fell 7.52822 to **0.53272** microns/h, a factor of 14.13, still **12.48** times the floor | **PASS** |
| 7 | deposit temperature drop | within 5 % | 25.585788 K against 25.586058 K, ratio **0.999989** | **PASS** |

Flux through the water 14 356.84 to 8 256.83 W/m$^2$: with 65 microns of a
0.02 W/(m K) deposit the layer carries most of the network resistance, and the
heat the metal delivers falls by 42 per cent, but the growth does not stop.

**All twenty acceptance criteria across the three legs PASS.**

### Figure

![V-16](v16_fixed_point.png)

`v16_fixed_point.png`. **(a)** legs A and B against the closed form, both
arriving at the same kinetics-free plateau. **(b)** the remaining thickness on
log-log axes: leg A tracks slope $-1$, leg B falls away from any fixed slope,
which is the signature that separates the two reaction orders and, more
importantly, separates driving-force extinction from a removal balance.
**(c)** leg C, where one parameter change switches the existence condition off
and the curve decelerates through leg A's plateau without stopping.
**(d)** the mechanism: the reacting temperature falls as $T_b + P_c/(G + x_f)$
and can never go below $T_b$, so a saturation temperature under $T_b$ is
unreachable.

## Discussion

**What the case establishes.** Three things, each against a closed form and none
of them previously checked in this project. First, the plateau thickness under a
held metal temperature is $P_c/\left(T^\ast - T_b\right) - G$, it contains no
kinetic parameter, and the solver reproduces it to 0.02 per cent from a fit to
its own trajectory with no knowledge of the formula. Second, a plateau exists
only when the bulk is undersaturated at bulk temperature, and switching that
condition off by moving $T^\ast$ alone turns the same case into unbounded
growth. Third, the approach is hyperbolic for $n = 2$ and exponential for
$n = 1$, measured as a log-log slope of $-0.9146$ against $-1$ and as two
straight-line fits with $R^2$ better than 0.9999.

**Why the approach law matters beyond this case.** A removal balance linearises
to $dx_f/dt = \phi_d - K_r\tau_w x_f$ whatever the reaction order, so it always
approaches its asymptote exponentially. Driving-force extinction with $n = 2$
does not. A measured fouling curve that flattens therefore carries, in its late
time behaviour, the evidence for which mechanism produced the flattening, and
that is a reading of published data this project can now make.

**What the case does not establish.** Nothing about real water. The saturation
ratio here is manufactured, linear in temperature and independent of
composition, precisely so that the reference is exact. Whether a real water can
satisfy the existence condition is a separate question, answered for the
Paakkonen water in the rebuilt W-05, where it cannot.

**Where the small residuals come from.** The 0.0032 per cent gap in leg A and
the 0.0398 per cent gap in leg B are the run running slightly ahead of the
reference, in the same direction in both. The reference assumes the thermal
field is quasi-steady at every instant; the run relaxes it with a finite time
constant of 6.8 s while the deposit grows, so the reacting cell spends the early
transient marginally hotter than the quasi-steady value. The gap is largest at
the first write and shrinks monotonically thereafter, which is the signature of
exactly that.

**Leg C and the no-volume assumption.** Leg C reaches 65 microns against a first
cell height of 25 microns, so the deposit is larger than the cell it is
accounted in. That is outside the range in which the deposit can be called a
physically thin layer. It does not affect the verification, because the closed
form and the solver make the same no-volume assumption and the comparison is
between them; it does mean leg C is a statement about the model and not about a
real deposit.

## Status

| Criterion | Leg A | Leg B | Leg C |
|---|---|---|---|
| 1 quadrature against trajectory | PASS | PASS | PASS |
| 2 trajectory against the closed form | PASS | PASS | PASS |
| 3 plateau and fitted $x_\infty$ | PASS | PASS | not applicable |
| 4 approach law | PASS | PASS | not applicable |
| 6 no plateau, rate above the floor | not applicable | not applicable | PASS |
| 7 deposit temperature drop | PASS | PASS | PASS |

**Overall: PASS, 20 of 20.** Date 2026-09-02. Solver commit `5edf796`, branch
`b04-v16-w05`, no solver source change.


## Provenance

- `v16_fixed_point.png` and `.pdf` from `plot.py`, which reads
  `results/{A,B,C}_dense.csv` and imports the closed form from `post.py`.
- `results/{A,B,C}.csv` (write-time fields) and `results/{A,B,C}_dense.csv`
  (thickness at every chemistry step, parsed from the solver's own
  `scaleThickness on fluid_to_solid` report line) written by `post.py`.
- `results/{A,B,C}.txt` is the acceptance output as printed, saved by `Allrun`.
- Specification: the research repository in the project
  record. Target definition: `project/NOVEL-VALIDATION-TARGETS.md` section 3.4.
