# S-07: deposit thermal conductivity, swept on the conserving interface

## Purpose

Ask how much the deposition rate depends on the thermal conductivity assigned to
the deposit. The mechanism the case was built to measure is a loop: a deposit of
lower conductivity has more thermal resistance for the same thickness, so the
wall runs hotter, so the saturation state at the wall is higher, so the
precipitation rate is higher. If that loop is strong, the value chosen for
$\lambda_{scale}$ matters and its unresolved provenance (review D2.3, F-51) is a
first-order problem. If it is weak, the choice matters for the thermal
statement and not for where or when scale forms.

The case was run once before, in 2026, and reported a sensitivity ratio of
1.10× at 5,000 s. **That run was made through the non-conserving boundary
condition** that V-14 later measured as delivering a 37 % flux excess once a
deposit exists, and it varied $\lambda_{scale}$ only in the boundary-condition
patch dictionaries while `speciesProperties` carried its own copy. Both are
corrected here: the interface is the conserving one of ADR-071 (programme row
A-12) and the sweep is made in the one source of truth for the deposit basis
(programme row B-02). **The 1.10× is history and the re-run supersedes it.**

## Configuration

- **Base case** W-04 Pääkkönen channel with conjugate heat transfer,
  $Re = 6000$, $q'' = 49$ kW/m², $A_r = 1.366$ mol/(m² s).
- **Geometry and mesh** 215 mm channel, 19 mm high, solid 2 mm; fluid
  100 × 80, solid 100 × 5; two-sided wall grading with a first cell height of
  17.08 µm at the heated wall.
- **Boundary conditions** `heatedWall` on the solid outer face,
  `externalWallHeatFluxTemperature`, `mode flux`, $q'' = 49$ kW/m²;
  `fluid_to_solid` and `solid_to_fluid` `scaleResistanceCoupledMixed` with the
  swept `kappaScale`; inlet fixed velocity and species, outlet zeroGradient;
  `frontAndBack` empty.
- **Chemistry** database `phreeqc.dat`, input `w03_fouling.pqi`,
  `kineticsWallOnly true`, `chemistryLayers 5` (500 of 8,000 cells),
  `phreeqcThreads 4`, `chemistryTemperature wall` (the default; this case does
  **not** set `surface`), `temperatureDependentD true`, $Sc_t = 0.7$.
- **Deposit basis** `depositPorosity 0.0`, so the thickness is the dense-calcite
  volume of the precipitated moles and $\lambda_{eff} = \lambda_s$, which is the
  swept quantity. `Allrun` writes the swept value into
  `constant/fluid/speciesProperties` **and** into both patch dictionaries per
  leg, because `speciesProperties` is the solver's one source of truth for the
  basis and the run warns if a patch dictionary disagrees with it.
- **Time** Phase 1, flow and turbulence development, 0 to 5 s at
  $\Delta t = 0.005$ s, shared by all three legs. Phase 2, 5 to 5,005 s at
  $\Delta t = 0.1$ s with `frozenFlow`, `chemistryInterval 10`, 50,000 steps per
  leg.
- **Swept variable** $\lambda_s$ = 0.5, 1.0 and 2.0 W/(m K), spanning a porous
  or aragonite-rich deposit to near the 2.19 W/(m K) the solver defaults to.
  For context, the corpus solid endpoint spans 1.3, 2.08, 2.6 to 2.8, 4.1 and
  5.09 W/(m K), and a liquid-filled CaCO₃ deposit sits between about 0.6 and
  2.1 (review D2.3).

## How to run

```
./Allclean && ./Allrun
python3 post.py        # writes the table above and s07_scale_conductivity.png/.pdf
python3 plot.py        # same figure; the analysis and the figure are one pass
```

About 35 to 45 min of wall clock per leg on a loaded 20-core machine, three legs
sequential, plus phase 1.

## Results

![S-07](s07_scale_conductivity.png)

Steady-state values are the mean over the last 50 chemistry reports of each leg;
all numbers are from `results/kappa_*/log.scaleFoam.kappa_*`, which `Allrun`
archives together with the `speciesProperties` that declared each leg's basis.

| $\lambda_s$ (W/(m K)) | rate (mol/m³/s) | CV over the last 50 reports | growth (µm/day) | $SI_{calcite}$ at the wall | deposit at 5,005 s (µm) | $T_{wall,max}$ (°C) |
|---|---|---|---|---|---|---|
| 0.5 | 0.28018456 | 0.000 % | 15.2695 | 1.30803 | 0.88232 | 92.3496 |
| 1.0 | 0.28018554 | 0.000 % | 15.2696 | 1.30803 | 0.88232 | 92.3494 |
| 2.0 | 0.28018587 | 0.000 % | 15.2696 | 1.30803 | 0.88232 | 92.3493 |

**Sensitivity ratio, $\lambda_s = 0.5$ against $\lambda_s = 2.0$: 0.9999953**, that
is 1.0000 to five figures, against **1.10 reported before the interface was
corrected**. The maximum wall temperature spans 0.34 mK across the three legs.
The deposit reaches the same 0.88232 µm in all three.

| # | Criterion | Pass condition | Result | Status |
|---|---|---|---|---|
| 1 | Every leg reaches a steady rate | CV below 5 % over the last 50 reports | 0.000 % in all three | **PASS** |
| 2 | Growth rate rises as $\lambda_s$ falls | strictly monotonic | rate *falls* by $4.7\times10^{-6}$ relative from $\lambda_s = 2.0$ to 0.5 | **FAIL** |
| 3 | Every leg physically reasonable | no negative rate or saturation index | none | **PASS** |

**S-07: 2/3.** The FAIL is the finding and is not rounded away: on a conserving
interface the mechanism criterion 2 was written to detect does not act at this
deposit thickness, and the residual $5\times10^{-6}$ has the *opposite* sign to
the one the criterion expects, which is the size of the arithmetic noise between
three otherwise identical runs.

## Discussion

**The 1.10× was the interface defect, not the deposit's conductivity.** Before
A-12 the boundary condition entered the deposit resistance on its own-side
conductance while the finite-volume energy equation delivered the wall flux with
the patch's clean $\kappa\,\delta_c$, so the cell the rate law reads was handed a
temperature that rose with $R_{scale}/R_{base} = 2\kappa_f\delta/(\lambda_s\Delta y_1)$
and therefore with $1/\lambda_s$. A sweep in $\lambda_s$ swept that error
directly. With the interface conserving, the water-side face carries the
deposit-surface temperature, which under a fixed heat flux and with the
hydrodynamics the solver does not let the deposit change is $T_{bulk} + q''/h$;
the deposit alters neither term, so the reacting cell sees nothing and the three
legs precipitate at the same rate to five figures.

**Where the conductivity does act is the metal.** At 0.88232 µm the deposit's own
resistance is $1.765\times10^{-6}$, $8.82\times10^{-7}$ and
$4.41\times10^{-7}$ m²K/W at $\lambda_s$ = 0.5, 1.0 and 2.0, and under
49 kW/m² that is a temperature drop across the deposit of 0.086, 0.043 and
0.022 K. Those are real and they are a factor of four apart. They are borne by
the metal under the deposit, not by the water above it, so they do not enter the
rate law. That is the same statement V-14 makes against a closed form and W-04
makes over 24 h.

**What the case now establishes and what it does not.** It establishes that
$\lambda_{scale}$ uncertainty does not propagate into the deposition rate under a
fixed heat flux with a smooth, non-blocking deposit, over 5,000 s at about a
micrometre. It does **not** establish that $\lambda_{scale}$ is unimportant: it
sets the deposit's thermal resistance, therefore the metal temperature and the
time to any given fouling resistance, which is what an element's duty cycle and
service life depend on. And it does not test the long-time question, because at
0.88 µm the deposit's resistance is four orders below the convective resistance
whatever $\lambda_s$ is.

**A path from the deposit to the rate would have to come from somewhere the
solver does not model.** Roughness or blockage acting on the convective
coefficient would move $T_{bulk} + q''/h$; a reacting temperature taken at the
metal rather than at the deposit surface would too, but that is a physical claim
about where inside a porous deposit precipitation occurs and needs a source
rather than a code change (the research repository §5). Both
are outside this case.

**On the deposit basis.** This sweep is on the dense basis,
$\varepsilon = 0$, so `kappaScale` is both the solid-phase conductivity and the
deposit's effective conductivity. On a porous basis the same three values would
be solid endpoints and the deposit would conduct at
$\varepsilon\lambda_w + (1-\varepsilon)\lambda_s$, which for a deposit like the
calibration anchor's compresses a fourfold spread in $\lambda_s$ into about 1.4×
in $\lambda_{eff}$: at $\varepsilon = 0.93$ and $\lambda_w = 0.66$, endpoints of
0.5 and 2.0 give 0.649 and 0.754 W/(m K). **The porosity, not the polymorph,
is what moves a deposit's conductivity**, which is the corpus finding this sweep
predates.

**One number in the output is not evidence.** `post.py` prints a reference growth
rate of 29 µm/day and a ±47 % band around it. The project record could not locate
that figure in the source it was attributed to, and it is an experimental rate at
conditions that are not stated beside it. It is printed for orientation, it is
labelled as unresolved in the output, and no acceptance criterion uses it.

## Status

**2/3, and the FAIL is the result.** Date 2026-09-02. Solver branch
`b02-porosity-basis`, built from `master` `eaa2f9e`; deposit basis
$\varepsilon = 0$, declared in each leg's archived `speciesProperties`.

The pre-A-12 run of this case, its 1.10× ratio and the rates 0.3169, 0.2982 and
0.2891 mol/m³/s, are superseded and are not reproduced here; they were measured
through a boundary condition that did not conserve energy once a deposit
existed. `../s07_long/` has not been re-run and additionally carries two
conflicting deposit conductivities, recorded in its own README.

## Provenance

| Artefact | Made by | From |
|---|---|---|
| the results table and the acceptance criteria | `post.py` | `results/kappa_{0.5,1.0,2.0}/log.scaleFoam.kappa_*`; `post.py`'s own output is committed as `results/s07_summary.txt` because the logs themselves are excluded by `.gitignore` |
| `s07_scale_conductivity.png`, `.pdf` | `post.py`, wrapped by `plot.py` | the same three logs |
| $R_{scale}$ and the deposit temperature drops | arithmetic on the table's deposit thickness and the imposed 49 kW/m² | this README |
| each leg's declared basis | `Allrun` | `results/kappa_*/speciesProperties` |
| `w03_fouling.pqi`, `speciesProperties.base` | committed inputs | — |

The three legs were run on 2026-09-02. The $\lambda_s = 1.0$ and 2.0 legs were
each restarted after being stopped externally partway through; the logs archived
under `results/` are complete runs of 50,000 steps to 5,005 s, which
`grep -c '^Time = '` confirms.

## Validation ID

S-07. Register entry in `project/VALIDATION.md`.
