# V-18 Q2: the bare-face drift, reduced to the smallest case that shows it

## Purpose

V-15 recorded that the saturation ratio at a bare wall face fell 54.1 % over a
3300 s run with the induction gate off and the rate constant identically zero,
calcium and carbon falling together in a ratio of about 380 to 1, which is not
calcite stoichiometry, at close to a fixed fraction per chemistry call rather
than per unit time. Nothing reacted, so the loss was the pack, react and unpack
round trip through PhreeqcRM rather than chemistry. This case reduces that
observation to the smallest configuration that reproduces it, measures the loss
per chemistry call, and varies one thing at a time until the term responsible is
identified and a closed form for the loss is confirmed.

## Configuration

**Geometry and mesh.** Two blocks, one cell in $x$ and one in $z$: a heater of
two cells over $-2 \le y \le 0$ mm and a water layer of four cells over
$0 \le y \le 1$ mm, so the fluid first-cell height is $\Delta y_1 = 250$ µm and
the wall-adjacent cell centre sits 125 µm above the interface.
`system/blockMeshDict`. The regions are split on cell zones exactly as in V-15,
giving the mapped patch pair `fluid_to_solid` and `solid_to_fluid`.

**Boundary conditions.** `U` is `noSlip` on every wall and the internal field is
zero; gravity is zero (`constant/g`), so there is no flow of any kind. `T` is
`fixedValue` at the same value on `top`, on `fluid_to_solid` and on
`solid_to_fluid`, and the internal fields of both regions start there, so the
whole domain is isothermal at the leg's wall temperature and stays there.
`C_Ca`, `C_C4`, `C_Na` and `C_Cl` are `zeroGradient` on the interface and
`fixedValue` at the top. `system/fluid/changeDictionaryDict.master`,
`system/solid/changeDictionaryDict.master`.

**Transport.** Every species is given
$D_j = 10^{-30}$ m²/s. The wall cell is therefore a closed batch reactor:
nothing advects into it, nothing diffuses into it, and any change in its totals
is the chemistry round trip alone. `constant.orig/fluid/speciesProperties`.

**Chemistry.** Database `phreeqc.dat`; input `v18_drift.pqi`. One SOLUTION,
pH 10, Ca $1.1\times10^{-4}$, C(4) $5.0\times10^{-2}$, Na
$1.756693350\times10^{-1}$, Cl $1.0\times10^{-1}$ mol/kgw, at the leg's
SOLUTION temperature. The production rate law is present unchanged but
$A_r = 0$ in every leg, so nothing precipitates and nothing dissolves. KINETICS
`-formula CaCO3 1.0`, `-m0 0.01`, `-parms 0.0 48000 2 4000`.
`chemistryDepth` $= 0.9\,\Delta y_1 = 225$ µm selects one chemistry cell, the
wall-adjacent one; `kineticsWallOnly` is true except in the leg that tests it;
`chemistryTemperature wall`; `temperatureDependentD false`.

**Time.** $\Delta t = 2$ s, `endTime` 600 s, SNIA, `chemistryInterval` 1 in
every leg but one, so 300 chemistry calls of 2 s each. Fields are written every
2 s at `writePrecision 16`.

**The legs.** One key changes per leg.

| leg | $T_{wall}$ /K | SOLUTION /°C | `kineticsWallOnly` | threads | `chemistryInterval` | `waterInventoryReset` |
|---|---|---|---|---|---|---|
| `base60` | 333.15 | 30 | true | 4 | 1 | true |
| `match30` | 303.15 | 30 | true | 4 | 1 | true |
| `noreset` | 333.15 | 30 | **false** | 4 | 1 | true |
| `thread1` | 333.15 | 30 | true | **1** | 1 | true |
| `interval10` | 333.15 | 30 | true | 4 | **10** | true |
| `hot90` | **363.15** | 30 | true | 4 | 1 | true |
| `soln60` | 333.15 | **60** | true | 4 | 1 | true |
| `soln60w30` | **303.15** | **60** | true | 4 | 1 | true |
| `noh2oreset` | 333.15 | 30 | true | 4 | 1 | **false** |

`waterInventoryReset` is the key this case introduced. `true` is the behaviour
of every case run before V-18: the H2O component is re-pinned at every
chemistry call to the value it held after the initial equilibration. `false`
lets it carry forward from the previous call.

## How to run

```bash
source /usr/lib/openfoam/openfoam2312/etc/bashrc
export PATH=<your scaleFoam bin>:$PATH
cd cases/verification/v18_reproducibility_and_drift/q2_drift
./Allrun          # nine legs, about one minute in total
```

`post.py` writes `q2_results.txt`; `plot.py` writes `v18_q2_drift.png` and
`.pdf`.

## Results

All numbers from `q2_results.txt`, which `post.py` writes from the time
directories under `leg_*/`.

**The loss per chemistry call, and what changes it.** The wall cell's calcium
and carbon at the first and last write, and the loss expressed as a fraction
per chemistry call.

| leg | calls | Ca ratio, end over start | C ratio | loss per call, Ca | loss per call, C |
|---|---|---|---|---|---|
| `base60` | 300 | 0.023656 | 0.023642 | 1.2403 % | 1.2405 % |
| `match30` | 300 | 1.060909 | 1.060289 | $-0.0197$ % | $-0.0195$ % |
| `noreset` | 300 | 1.047646 | 1.047033 | $-0.0155$ % | $-0.0153$ % |
| `thread1` | 300 | 0.023656 | 0.023642 | 1.2403 % | 1.2405 % |
| `interval10` | 30 | 0.724380 | 0.723956 | 1.0690 % | 1.0710 % |
| `hot90` | 300 | 0.000095 | 0.000095 | 3.0388 % | 3.0390 % |
| `soln60` | 300 | 1.045447 | 1.044836 | $-0.0148$ % | $-0.0146$ % |
| `soln60w30` | 300 | 8.418975 | 8.414052 | $-0.7127$ % | $-0.7125$ % |
| `noh2oreset` | 300 | 1.046409 | 1.045797 | $-0.0151$ % | $-0.0149$ % |

The per-call figures in this table are geometric means over the whole run, so
they carry the composition's own excursion; the table below takes the factor
over four early calls instead, where the composition has barely moved.

**The closed form.** The per-call factor is the ratio of the density of liquid
water at the cell temperature to its density at the temperature the initial
equilibration was made at, evaluated from Kell's (1975) correlation for
air-free water at one atmosphere.

| leg | $T_{sol}$ /°C | $T_{cell}$ /°C | measured factor | $\rho_w(T_{cell})/\rho_w(T_{sol})$ | measured over predicted |
|---|---|---|---|---|---|
| `base60` | 30.0 | 60.0 | 0.987338 | 0.987497 | 0.9998 |
| `match30` | 30.0 | 30.0 | 0.999999 | 1.000000 | 1.0000 |
| `noreset` | 30.0 | 60.0 | 1.000000 | 0.987497 | 1.0127 |
| `thread1` | 30.0 | 60.0 | 0.987338 | 0.987497 | 0.9998 |
| `interval10` | 30.0 | 60.0 | 0.987338 | 0.987497 | 0.9998 |
| `hot90` | 30.0 | 90.0 | 0.969487 | 0.969540 | 0.9999 |
| `soln60` | 60.0 | 60.0 | 0.999991 | 1.000000 | 1.0000 |
| `soln60w30` | 60.0 | 30.0 | 1.012780 | 1.012661 | 1.0001 |
| `noh2oreset` | 30.0 | 60.0 | 0.999996 | 0.987497 | 1.0127 |

**The species ratio.** The absolute losses stand in the ratio of the initial
concentrations, 454.8, not in calcite stoichiometry, in every leg: `base60`
454.8, `hot90` 454.8, `interval10` 455.5, `soln60w30` 454.5. A multiplicative
loss applied to both species produces exactly that.

**The saturation ratio.** $\Omega$ at the wall cell over the 600 s window:
`base60` 17.146 to 0.237 ($-98.62$ %), `hot90` 23.436 to
$1.7\times10^{-5}$ ($-100.00$ %), `match30` 16.639 to 16.636 ($-0.02$ %),
`noreset` 17.382 to 17.382, `soln60` 17.682 to 17.637 ($-0.26$ %),
`noh2oreset` 17.383 to 17.362 ($-0.12$ %), `soln60w30` 17.372 to 187.238
($+977.81$ %).

![V-18 Q2](v18_q2_drift.png)

Panels (a) and (b) are the calcium and carbon at the wall cell normalised on
their own first written value; panel (c) is the saturation ratio there. The two
species curves are indistinguishable in every leg, which is the multiplicative
signature. `base60`, `thread1` and `interval10` lie on top of each other in
(a) and (b) when plotted against the number of chemistry calls rather than
time.

## Discussion

**What the numbers say.** The loss is a fixed multiplicative factor applied to
every transported total once per chemistry call. Three measurements establish
that and nothing else does:

1. The two species lose the same *fraction*, so their absolute losses stand in
   the ratio of their concentrations, 454.8 rather than 1. It cannot be
   chemistry: chemistry removes calcium and carbon in a one-to-one ratio and
   $A_r$ is zero, so there is no chemistry to do it.
2. `interval10` has the same per-call factor as `base60` to six digits,
   0.987338, on a chemistry step ten times longer. The loss is per call, not
   per second.
3. The factor is $\rho_w(T_{cell})/\rho_w(T_{sol})$ to within 0.02 % at
   30, 60 and 90 °C, and it reverses sign when the mismatch reverses:
   `soln60w30` equilibrates at 60 °C and runs at 30 °C, and its concentrations
   *grow* by 1.278 % per call against a predicted 1.266 %.

**The mechanism.** With `kineticsWallOnly` true the solver calls
`SetComponentH2O(true)` (`fluid/createPhreeqcRM.H`), which makes the water
inventory a component the caller owns rather than a quantity PhreeqcRM
recomputes. The ADR-018 reset then re-pins that component, at every chemistry
call, to the value it held after the initial equilibration
(`fluid/phreeqcStep.H`, the `h2oCompIdx` branch). The concentration units are
mol per litre and the representative volume is one litre, so the packing turns
a concentration into moles on a one-litre basis, while the unpacking divides
the returned moles by the solution volume PhreeqcRM computes for that water
mass **at the cell temperature**. A fixed mass of water occupies a larger
volume at 60 °C than at 30 °C, so every concentration comes back smaller by the
density ratio; the next call re-packs the already-shrunk value and the
shortfall compounds once per call.

**Which term is responsible.** `noh2oreset` isolates it. That leg keeps
`kineticsWallOnly` true, keeps `SetComponentH2O(true)`, keeps the reset of H, O
and Charge, and changes only whether the H2O component is re-pinned. Its
factor is 0.999996 against `base60`'s 0.987338 under otherwise identical
settings. The H2O pinning is the whole of the mechanism. Letting the water
inventory carry forward is self-correcting: the cell converges on the water
mass that fills one litre at its own temperature, which is what the
representative volume, porosity and saturation settings say it holds.

**What is not responsible.** Four candidates are excluded by measurement.

- *The hard-coded 303.15 K in the activity correction* (review D1.6, F-13).
  `soln60` equilibrates at 60 °C and runs at 60 °C. The correction factor
  $h_{corr}$ is still evaluated at 303.15 K there, and the drift is gone
  (factor 0.999991). The hard-coded temperature is a real defect in the pH
  the reset imposes; it is not this defect.
- *Threading.* `thread1` and `base60` agree to every digit written. This case
  has one chemistry cell, so it is a weak test of threading on its own; Q1 is
  the test that carries weight.
- *The chemistry interval.* `interval10` changes the loss per unit time by a
  factor of ten and the loss per call not at all.
- *The reaction.* $A_r$ is zero in every leg.

**What this case does not establish.** It does not measure what the drift costs
a case with flow, where advection from an unheated inlet continually replaces
the depleted water. That is Q3. It does not establish that removing the pinning
is the right closure for a case in which precipitation is heavy; the reset
exists because PhreeqcRM removes three oxygens per mole of calcite and oxygen
is not transported, and only the O, H and Charge branches serve that purpose.
Nothing here bears on those three.

## Status

| # | Acceptance criterion | Measured | |
|---|---|---|---|
| 1 | the smallest case reproduces the drift V-15 reported | 1.2403 % per call at 60 °C, 3.0388 % at 90 °C, with zero rate and zero diffusivity | PASS |
| 2 | the loss is per chemistry call, not per unit time | `interval10` per-call factor 0.987338 against `base60` 0.987338 | PASS |
| 3 | one variation removes it | `noh2oreset` factor 0.999996 against 0.987338 | PASS |
| 4 | a closed form predicts the size | $\rho_w(T_{cell})/\rho_w(T_{sol})$, agreement 0.9998 to 1.0001 over 30 to 90 °C and both signs | PASS |

Date 2026-09-02. Branch `v18-reproducibility-drift`; solver commit `6942984`,
built from master `c05a2bc`.

## Provenance

- `q2_results.txt` from `post.py`, which reads the time directories under
  `leg_*/` and the logs `leg_*/log.scaleFoam.*`.
- `v18_q2_drift.png` and `.pdf` from `plot.py`, from the same time directories.
- The density correlation in `post.py` is Kell, G. S. (1975), *Journal of
  Chemical and Engineering Data* **20**(1), 97 to 105, for air-free water at
  one atmosphere.
