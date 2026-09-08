# F-18: the calcium sulphate case on Fahiminia's heated tube

## Purpose

This case answers one question: can the solver reproduce a deposition front
that walks along a heated surface against time, measured at ten axial stations,
using a chemistry it has never carried before. The parts under test are the
transport, the cell-by-cell speciation at the local temperature and pressure,
the conserving fluid-solid interface, the deposit basis and the fouling
macro-step, none of which know which salt they are carrying. The reason the
salt is calcium sulphate is that every position-resolved front in the fouling
literature is calcium sulphate, and there is no calcium carbonate equivalent
anywhere. The specification states in its Section 1.2 exactly what a sulphate
result transfers to calcium carbonate and what it does not; the short version
is that the machinery transfers and the rate constants, the reaction order, the
deposit properties and the onset behaviour do not.

## Configuration

**Geometry.** Fahiminia, Watkinson and Epstein (2007): a drawn T304 stainless
tube of 9.017 mm inside diameter and 0.254 mm wall, of which the middle
0.771 m is heated. The domain is that heated length as an axisymmetric wedge of
half-angle 2.5 degrees, water from the axis to r = 4.5085 mm and tube wall out
to 4.7625 mm. Flow upward, as in the experiment, where T1 is the bottom
thermocouple and T10 the top.

**Mesh.** 193 axial cells of 4 mm; 50 radial cells in the water graded so that
the finest cell, **9.909 um**, is at the wall; 4 uniform radial cells in the
tube wall. 10,422 cells. The first cell centre sits at y+ of about 0.7.
`checkMesh` reports no errors; maximum aspect ratio 322, maximum skewness 0.33,
non-orthogonality zero.

**Boundary conditions, named as in the dictionaries.**

| Patch | U | T | p_rgh | species |
|---|---|---|---|---|
| `inlet` | `fixedValue` (0 1.2 0) | `fixedValue` 323.15 K | `fixedFluxPressure` | `fixedValue`, the seeded composition |
| `outlet` | `zeroGradient` | `zeroGradient` | `fixedValue` 653 kPa | `zeroGradient` |
| `fluid_to_solid` | `noSlip` | `scaleResistanceCoupledMixed` | `fixedFluxPressure` | `zeroGradient` |
| `solid_to_fluid` | — | `scaleResistanceCoupledMixed` | — | — |
| `outerTube`, `solidInlet`, `solidOutlet` (solid) | — | `zeroGradient` | — | — |
| `front`, `back` | `wedge` | `wedge` | `wedge` | `wedge` |

Turbulence `kOmegaSST` with `kLowReWallFunction`, `omegaWallFunction`,
`nutLowReWallFunction` and `compressible::alphatWallFunction`. Gravity zero:
Gr/Re^2 = 6.6e-4.

**Heat.** The tube wall carries the alternating current, so the volumetric
generation is uniform and fixed; it enters as `scalarSemiImplicitSource` with
`volumeMode absolute` in the solid, 49.3444 W for the wedge, 3552.8 W for the
full tube, 162.7 kW/m2 over the heated bore for run 706 and 141.1 kW/m2 for
run 708. The flux is **not** a published number: Fahiminia states it was
adjusted run by run and does not tabulate it, and it is recovered here from each
run's own measured axial clean wall temperature slope, which under a uniform
flux equals the bulk slope. For run 706 that is 14.671 K/m, giving a bulk rise
of 11.31 K over the heated length against the paper's statement that the inlet
was typically 50 C and the outlet about 62 C.

**Chemistry.** Database `pitzer.dat` (Pitzer specific ion interaction), chosen
because the test water's ionic strength is 0.1498 mol/kgw; `phreeqc.dat` is the
sensitivity and agrees on the gypsum saturation ratio to 4 %. Input files
`fahiminia_gypsum.pqi` and `fahiminia_thermal.pqi`. Transported species
`C_Ca C_S C_Na C_Cl C_Hex C_Oex`, mapped to the library's `Ca`, `S`, `Na`,
`Cl`, `H`, `O`. Rate law

    R_wall = A_r exp(-Ea/(R T_s)) (Omega_gypsum - 1)^n     mol/(m2 s)

with Ea = 112 500 J/mol (Najibi, Muller-Steinhagen and Jamialahmadi 1997,
Chem. Eng. Sci. 52(8) 1265, Table 3, convective branch), n = 2 (Konak 1974,
the number of ion types in the reaction) and A_r the single calibration
constant. `chemistryTemperature wall`; `chemistryDepth` 1.982e-5 m, that is
2 dy1; `kineticsWallOnly true`; `Sct` 0.7; `temperatureDependentD true`;
`phreeqcMineral Gypsum`; `phreeqcRebalanceFraction 0`.

**Deposit.** `molarVolume` 74.7e-6 m3/mol, `molarMass` 0.17217 kg/mol,
`depositPorosity` 0.345 and `kappaScale` 1.698175 W/(m K), the solid-phase
value that returns Fahiminia's measured effective 1.34 W/(m K) under the
parallel law at his measured porosity of 34.5 %.

**Time step and chemistry interval.** Phase 1, flow, turbulence and energy to
steady state, `deltaT` 0.001 s, `chemistryInterval` 200, `frozenFlow false`, to
4 s. Phase 2, `deltaT` 0.002 s, `chemistryInterval` 1, `splittingMethod Strang`,
`frozenFlow true`, with `foulingAcceleration` on from 10 s
(`maxDeltaScale` 1 um, `maxDeltaT` 600 s, `deltaRef` 1e-7 m,
`equilibrationSteps` 40) to the run's own physical window: 17 500 s for run 706,
whose longest measured delay time is 4.71 h, and 5200 s for run 708, whose
longest is 1.28 h.

## How to run

    ./Allrun                       verification, then every sub-case, then post and plot
    ./Allrun verification          the three verification checks only
    ./Allrun routeGypsum/base      one sub-case
    ./Allclean

Solver commit and branch are in **Status** below. The private binary is built
with

    export FOAM_USER_APPBIN=~/scaleFoam-wt/f18g/bin
    (cd ~/scaleFoam-wt/f18g/src/scaleFoam && wmake)

## Results

### Verification

| Check | Measured | Criterion | Verdict | Source |
|---|---|---|---|---|
| gypsum and anhydrite log K against the database line, 1 atm, 25 to 90 C, both databases | worst residual **4.93e-10** | < 1e-6 | **PASS** | `verification/si_gypsum/si_gypsum_results.txt` |
| the same at the loop's 6.45 atm | +3.1e-3 to +4.7e-3, the `-Vm` volume correction | reported | reported | same |
| kinetic precipitation: rate positive where Omega > 1, never negative, extent monotone | min Omega 1.16154 | — | **PASS** | `verification/kinetics_and_mass/results.txt` |
| calcium balance, water of crystallisation accounted | **9.902e-07** (1.320e-05 without it) | < 1e-6 | **PASS** | same |
| sulphur balance, same basis | **8.640e-07** (1.308e-05 without it) | < 1e-6 | **PASS** | same |
| the water of crystallisation itself: predicted against observed inventory drift | +1.2211e-05 against +1.3201e-05, **8.1 %** | < 10 % | **PASS** | same |
| per mole of gypsum: calcium and sulphur out of solution | 0.999044 and 0.999053 | — | reported | same |

**The database decision.** The test water's ionic strength is **0.1498 mol/kgw**
on `pitzer.dat` and 0.0922 to 0.1220 on `phreeqc.dat`, the difference being that
the association model puts 23 to 52 % of the calcium into a neutral CaSO4 ion
pair. Above 0.1 mol/kgw either way, so `pitzer.dat` is the case database. The
two agree on the gypsum saturation index to 0.017 log units and on Omega to
4 %. Anhydrite becomes supersaturated at 42.3 C and overtakes gypsum in
saturation index at 56.1 C, so the model precipitates the metastable phase
deliberately, on Fahiminia's own identification of the deposit.

### The clean state, against run 706's measured wall temperatures

| station | x (mm) | model (C) | measured (C) | difference (K) | h (W/m2K) |
|---|---|---|---|---|---|
| T1 | 48 | 70.00 | 72.4 | -2.40 | 8431 |
| T2 | 125 | 72.22 | 73.7 | -1.48 | 7979 |
| T3 | 203 | 73.33 | 74.2 | -0.87 | 7994 |
| T4 | 286 | 74.23 | 76.4 | -2.17 | 8120 |
| T5 | 361 | 75.21 | 78.1 | -2.89 | 8169 |
| T6 | 443 | 76.40 | 78.5 | -2.10 | 8176 |
| T7 | 521 | 77.55 | 80.3 | -2.75 | 8173 |
| T8 | 600 | 78.71 | 81.1 | -2.39 | 8172 |
| T9 | 668 | 79.70 | 81.5 | -1.80 | 8174 |
| T10 | 716 | 80.41 | 82.2 | -1.79 | 8173 |

Modelled axial slope **14.629 K/m** against the measured **14.671 K/m**, 0.3 %.
Source `results/clean.csv`.

### The front, run 706

Threshold thickness, from Fahiminia's own 5 % criterion applied to the model's
deposit, 7.95 to 8.40 um across the ten stations. Delay times in hours; the
model is raw, at the prefactor the case was run with, because the linear
rescaling the specification assumed is invalid here (see Discussion).

| station | model, gypsum | model, temperature only | measured |
|---|---|---|---|
| T1 | 6.241 | 2.836 | 4.71 |
| T2 | 5.355 | 2.325 | 4.17 |
| T3 | 4.816 | 2.048 | 3.08 |
| T4 | 4.354 | 1.821 | 2.17 |
| T5 | 3.977 | 1.622 | 2.17 |
| T6 | 3.622 | 1.420 | 2.17 |
| T7 | 3.340 | 1.251 | 2.17 |
| T8 | 3.106 | 1.101 | 1.27 |
| T9 | 2.939 | 0.987 | 1.27 |
| T10 | 2.840 | 0.914 | 0.72 |
| **span T1/T10** | **2.198** | **3.102** | **6.542** |
| within a factor of 2 | 6 of 9 | 9 of 9 | — |

Sources `results/routeGypsum_base.csv`, `results/front.csv`.

### The front, run 708, on the same prefactor and no calibration of its own

| | model (h) | measured (h) | model/measured |
|---|---|---|---|
| T1 | 7.223 | 1.28 | 5.64 |
| T10 | 3.183 | 0.36 | 8.84 |
| span T1/T10 | **2.27** | 3.56 | factor 0.64 |

AC-5 passes for this run; AC-6 fails 0 of 9. The absolute level is confounded
by a known amount: Fahiminia adjusted the flux between runs to reach comparable
wall temperatures, so run 708 is at 141.1 kW/m2 against run 706's 162.7 while
its measured wall temperatures are almost the same. Given one inlet temperature
of 50 C for both, the model's run 708 wall comes out at **76.31 C against the
measured 81.7**, a 5.4 K deficit where run 706's is 1.9 K. Correcting that
3.5 K is a factor 1.80 on the Arrhenius term and 1.15 on the saturation term,
2.06 on the rate, which would put run 708 at 4.3 times slow against run 706's
3.94. **With that correction the two runs are equally slow, so the model shows
no concentration sensitivity where the measurement shows a factor of 2**, which
is the full simulation confirming the 0-D result below.

Source `results/routeGypsum_run708.csv`.

### The wall row depletes

| time (s) | wall calcium, min (mol/m3) | wall Omega, max | delta max (um) |
|---|---|---|---|
| 4 | 24.175 | 1.5261 | 0.0088 |
| 600 | 22.310 | 1.4271 | 0.932 |
| 5400 | 21.284 | 1.4029 | 5.196 |
| 17500 | 20.392 | 1.3858 | 12.181 |

The areal rate falls from 2.381 to 0.421 mol/(m3 s), a factor of 5.7, while the
fluid temperature is constant to five figures (354.366 K) and the saturation of
the non-reacting second chemistry layer is constant at SI = 0.187.

### The concentration sensitivity

| Cb (ppm) | Omega at 80 C | measured tau at T10 (h) | second-order growth (h) | classical nucleation (h) |
|---|---|---|---|---|
| 3128 | 1.4068 | 6.04 | 0.88 | 6.10 |
| 3291 | 1.4856 | 1.61 | 0.62 | 1.47 |
| 3400 | 1.5383 | 0.72 | 0.50 | 0.75 |
| 3600 | 1.6348 | 0.36 | 0.36 | 0.36 |

Span across the range: measured **16.78** at the outlet and 10.73 at the inlet;
the growth law gives **2.44**, that is 6.9 times too weak; classical nucleation
with Fahiminia's own K = 0.48 gives **16.95**, 1.0 % from the measurement.
Source `results/concentration_sensitivity.csv`.

### The induction-gate law against all forty delay times

Two constants fitted to two measurements, thirty-eight predicted:
**A = 1.885710, B = 1.377142e7 K3** against the solver's provisional calcite
constants A = 1.053188, B = 5.729808e8 K3. **32 of the 38 predicted points
within a factor of 2, 25 within a factor of 1.5**, geometric mean ratio 0.991,
geometric spread 1.645. Source `results/induction_gate.csv`.

### Figures

`fahiminia_tube.png` and `.pdf`: (a) the clean state against the measured wall
temperatures; (b) the onset time along the tube for both paths against run 706;
(c) the concentration sensitivity against both closures; (d) the front position
against time. `verification/si_gypsum/si_gypsum.png` and `.pdf`: (a) gypsum and
anhydrite saturation against temperature on both databases; (b) the ionic
strength that chooses the database; (c) the log K residual against the database
line.

### The sub-case that was generated and not run

`routeThermal/onset78` puts the onset temperature at 78 C, inside the range the
tube's surface spans, and is generated but was **not run**, on time. What it
would show can be stated exactly without it: the tube's flux is uniform and
fixed per unit length, so the deposit-water interface temperature is
$T_b + q''/h$ and does not change as the layer thickens, and the onset isotherm
therefore never moves. The edge is permanently stationary at the station where
the clean surface first reaches 78 C. That is the point worth recording about
this test section, and it is why the thermal-feedback mechanism of the front-migration
demonstration is unavailable in it: the conduction length in a 0.254 mm
stainless wall is sqrt(kappa_s t_s / h) = 0.71 mm against a 771 mm tube.

## Discussion

The case set out to test the parts of the solver that do not know which salt
they are carrying, against the only kind of data that resolve position along a
heated surface against time. It does that, and it returns three things that
were not expected.

**The delay time needs no induction gate to exist.** Fahiminia's delay is a 5 %
criterion on a heat transfer resistance, not a nucleation observation, so
applying the same criterion to the model's own deposit gives a modelled delay
time at every station with no extra law and no extra parameter. That is the
comparison reported above.

**The case is not reaction controlled, and the specification's calibration
argument fails with it.** The a priori mass transfer Damkohler number was about
0.04; the run depletes its wall row by 17 % and its rate falls 5.7-fold. The
consequence is that the growth is not linear in the prefactor, so the promised
one-run closed-form calibration cannot be applied, and the raw model is
reported instead. The wall cell is 9.909 um against a concentration sublayer of
order 4 um at Sc about 440, so part of that depletion is mesh dependence this
case did not measure. A wall-normal refinement is the first thing this case
needs next.

**With the chemistry on, the front is flatter, not steeper.** On a clean wall
the retrograde saturation term would steepen the front by 1.34; in the run it
flattens it by 0.708, because the hot end reacts fastest and so depletes most.
That is the same mechanism the annular case identified, upstream deposition
acting against the temperature ordering, and here it is measured rather than
argued. The chemistry-free control's better agreement with the measurement is
not evidence that it is the better model: its prefactor was set from the gypsum
path's clean-wall rate and it carries no supply limitation at all.

**And the discriminating test is the concentration sensitivity, which no growth
law of this form can carry.** At a common wall temperature, where the prefactor
and the activation energy cancel, the measured delay-time span across
Fahiminia's four concentrations is 16.78 and a second-order law in (Omega - 1)
gives 2.44. Classical nucleation with the author's own fitted constant gives
16.95. The solver's own induction-gate law has that form, and with two
constants fitted to two of the forty measurements it carries thirty-two of the
remaining thirty-eight to within a factor of two. The sulphate front is a front
of nucleation times, and the gate is the mechanism rather than a refinement.

None of that transfers to calcium carbonate. Hasson and colleagues (1968)
report that calcium carbonate nucleates on bare metal at a rate not
significantly different from its subsequent growth, which is exactly the
contrast that makes a sulphate front a front of onset times. What transfers is
the machinery: the transport, the speciation at temperature, the conserving
interface, the deposit basis and the macro-step, all of which this case
exercised on a mineral the solver had never carried, and two of which it found
defects in.

## Status

Solver commit `06a89bb` on branch `f18g-gypsum`, built from master `daee524`.
Documents on `f18g-docs` from PhdResearch master `119c178`. Date 2026-09-02.

| Criterion | Verdict | Number |
|---|---|---|
| AC-1 saturation index against the database line | **PASS** | worst residual 4.93e-10 against 1e-6 |
| AC-2 calcium, sulphur and the gypsum water | **PASS** | 9.90e-7 and 8.64e-7 against 1e-6; the water to 8.1 % |
| AC-3a clean wall temperature within 2 K per station | **FAIL** | worst 2.89 K |
| AC-3b clean axial slope within 10 % | **PASS** | 0.3 % |
| AC-4 modelled delay times monotone T1 to T10 | **PASS** | both paths |
| AC-5 span within a factor of 2 of the measured | **FAIL** for run 706 (2.198 against 6.542, a factor of 0.34); **PASS** for run 708 (2.27 against 3.56, a factor of 0.64) | — |
| AC-6 seven of nine stations within a factor of 2 | **FAIL** for the gypsum path on run 706 (6 of 9) and on run 708 (0 of 9); **PASS** for the temperature-only path (9 of 9) | — |
| AC-7 the two paths agree at the outlet station | **FAIL** | 67.8 %; the chemistry-free prefactor was set on the clean-wall saturation and the gypsum path's wall depletes |
| AC-8 the macro-step against an un-accelerated run | **NOT TESTED** | outside the compute budget; the macro-step code is unchanged and was verified to -0.050 % on a thermal deposit in the front-migration demonstration |
| AC-9 the default path unchanged, `Alltest` | **PASS** | 4 of 4; every heading string is character for character what it was with `phreeqcMineral` absent |

## Provenance

| Artefact | Made by | From |
|---|---|---|
| `verification/si_gypsum/si_gypsum_*.csv` | `verification/si_gypsum/si_batch` | `pitzer.dat`, `chemistry/phreeqc.dat` |
| `verification/si_gypsum/si_gypsum_residuals.csv`, `si_gypsum_results.txt` | `verification/si_gypsum/post.py` | those CSVs |
| `verification/si_gypsum/si_gypsum.png`, `.pdf` | `verification/si_gypsum/plot.py` | `si_gypsum_residuals.csv` |
| `verification/kinetics_and_mass/results.txt` | `verification/kinetics_and_mass/check.py` | that case's written time directories |
| `results/clean.csv` | `post.py` | `routeGypsum/clean` last written time |
| `results/routeGypsum_base.csv`, `routeGypsum_run708.csv`, `front.csv` | `post.py` | each sub-case's written `scaleThickness` in the wall-adjacent cell row |
| `results/concentration_sensitivity.csv` | `post.py` | `data/fahiminia2007_table2_delay_times.csv` and the 0-D saturations of `verification/si_gypsum` |
| `results/induction_gate.csv` | `induction_gate_check.py` | the same two sources |
| `fahiminia_tube.png`, `.pdf` | `plot.py` | the CSV files in `results/` and `data/` |
| `data/fahiminia2007_table*.csv` | transcription | Fahiminia, Watkinson and Epstein (2007), Tables 1, 2 and 3 |
