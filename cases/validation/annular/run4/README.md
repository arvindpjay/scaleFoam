# A-16: the annular test section (Run 4) as a case

## Purpose

The eighteen-hour annular experiment is the observation Chapter 1 opens with: a deposit that
appeared at the outlet end of a 460 mm heated sleeve and advanced upstream, reaching 0.857,
0.617 and 0.533 of the heated length from the inlet in three infrared frames whose times were
never recorded (A-15, ADR-075). This case asks the question programme row A-16 asks. Build the
test section as it actually ran, at fixed total electrical power in a conducting sleeve rather than at the
fixed wall flux every other case in the project imposes, and measure how far the model moves the
active zone with axial redistribution alone and how far it moves it once nucleation onset is
switched on. The prediction under test is that redistribution reaches only one conduction length
$L_r = \sqrt{\kappa_s t_s/h}$, which at this operating point is 7 to 27 mm, against an observed
front span of 149 mm, so that redistribution cannot be the mechanism and the front is left to
onset. The sleeve material of Run 4 was never recorded (gap G-3), so the case is built in three
variants and the answer is reported as a band.

Specification: the research repository. Nothing is
fitted to the annular record, and ADR-075 forbids taking any parameter from it.

## Configuration

**Geometry.** Axisymmetric wedge, half-angle 2.5 degrees, over the heated length only.

| Quantity | Value | Where it comes from |
|---|---|---|
| Sleeve outer radius $r_i$ | 30.000 mm | recorded: 60 mm outer diameter, 0.0866 m² over 460 mm |
| Sleeve wall $t_s$ | 3.9 mm | the design deck's 2 in schedule-40 pipe, 0.154 in wall |
| Heated length $\ell$ | 460 mm | recorded |
| Annular gap $g$ | **1.9642 mm** | **derived**: the one gap consistent with 0.2 gpm, $u=0.033$ m/s and $Re$ 120 to 125 together (spec §2.1) |
| Outer radius $r_o$ | 31.9642 mm | $= r_i + g$ |
| Hydraulic diameter $D_h$ | 3.9284 mm | $= 2g$ |
| Nominal flux $q''$ | 31 716 W/m² | 2750 W over $2\pi r_i\ell$ |

**Mesh.** One structured block per region. Fluid 184 axial by 32 radial, graded 10:1 toward the
heated wall, **first cell 15.50 µm**. Solid 184 axial by 6 radial, uniform. 5888 fluid cells,
1104 solid cells. `checkMesh`: max aspect ratio 161.5, max skewness 0.109, non-orthogonality 0,
Mesh OK. Block direction 1 is axial, direction 2 radial; axial profiles are built from the
written cell-centre fields, not from an assumed ordering.

**Boundary conditions**, named as in the dictionaries.

| Patch | Field | Condition |
|---|---|---|
| `inlet` (top) | `U` | `fixedValue (0 -0.033 0)` m/s, downward |
| | `T` | `fixedValue` 291.15 K (18.0 °C, derived in spec §2.1) |
| | species | `fixedValue` at the Run 4 composition |
| `outlet` (bottom) | `p_rgh` | `fixedValue` 342 000 Pa (35 psi gauge) |
| `outerTube` | `U`, `T` | `noSlip`, `zeroGradient` |
| `fluid_to_solid` | `T` | `scaleResistanceCoupledMixed`, `kappaMethod fluidThermo`, `kappaScale 2.19` |
| `solid_to_fluid` | `T` | `scaleResistanceCoupledMixed`, `kappaMethod solidThermo` |
| `sleeveInner`, `solidInlet`, `solidOutlet` | `T` | `zeroGradient`: the power arrives volumetrically |
| `front`, `back` | all | `wedge` |

**The heat source.** `constant/solid/fvOptions`, `scalarSemiImplicitSource`, `volumeMode
absolute`, `sources { h ( 38.194444 0 ); }`. The wedge meshes 5/360 of the annulus and
`volumeMode absolute` divides by the selected cell volume, so the entry is the wedge's share of
the test section's 2750 W. The full-annulus volumetric rate is $8.698\times10^{6}$ W/m³.

**Chemistry.** Database `chemistry/phreeqc.dat` as committed (the four-term Plummer and Busenberg
calcite line, ADR-073). Rate law $R = A_r\exp(-E_a/RT)(\Omega-1)^n$ with $A_r = 1.366$ mol/(m² s),
$E_a = 48\,000$ J/mol, $n = 2$, $a_v = 64\,516.6$ 1/m ($=1/\Delta y_1$).
`chemistryTemperature wall`, `chemistryDepth` $4.65\times10^{-5}$ m (three cell rows; 552 of 5888
cells reactive), `kineticsWallOnly true` (kinetics on the 184 wall-adjacent cells),
`phreeqcThreads 4` with `phreeqcRebalanceFraction 0` (ADR-078). Induction gate on with the
shipped provisional law, $A = 1.053188$, $B = 5.729808\times10^{8}$ K³, unchanged.

**The chemistry basis is the transported excess, not the water-inventory reset.** The species
list carries two further transported species, `C_Hex` and `C_Oex`, mapped to PhreeqcRM's own `H`
and `O` components with $D = 2.3\times10^{-9}$ m²/s, exactly as configuration c of
`cases/verification/v12_surface_reaction_90C` does (B-06). With them present
`waterInventoryReset` is not consulted. The reason is specific to this case: the ADR-018 reset
removes a fixed fraction of each cell's totals per chemistry call (ADR-078 Q2 and Q3), the
re-anchoring run at `chemistryInterval 1` finished with its wall row 76 per cent depleted in
calcium, and at $Re$ 120 this case's flow is slow enough that the artefact would set the deposit
at whatever chemistry step it ran.

**Chemistry step and call frequency.** Phase 1 runs $\Delta t = 0.05$ s with
`chemistryInterval 20`, so a chemistry call every **1.0 s**. Phase 2 runs $\Delta t = 0.1$ s with
`chemistryInterval 4`, so a chemistry call every **0.4 s**. At the 15.50 µm first cell and
$D = 1.2\times10^{-9}$ m²/s the cell diffusion number per chemistry call is 1.0 in phase 2.

**Initial and inlet composition come from a seed pass, not from the reconstruction.** PhreeqcRM
reports mol/L and the solver scales by 1000, so a hand-written mol/kgw value leaves a step at the
edge of the chemistry zone, and `C_Hex` and `C_Oex` have no hand-written value at all. `Allrun`
runs one pass with a zero rate coefficient and chemistry over the whole domain, and
`seed_extract.py` writes what the library produces into `seed.json`:

| Species | Seed (mol/m³) |
|---|---|
| `C_Ca` | 6.981934 |
| `C_C4` | 5.984543 |
| `C_Na` | 8.891561 |
| `C_Cl` | 16.870886 |
| `C_Hex` | 5.723838 |
| `C_Oex` | 17.823277 |

The four ions differ from the reconstruction above by 0.17 per cent, which is that scaling
factor.

**Run 4 water**, rebuilt from 700 ppm hardness and 300 ppm alkalinity as CaCO₃ and 1450 ppm total
dissolved solids, with the balance made up as sodium chloride and charge balanced by chloride
(the calcium was added as calcium chloride): Ca 6.9939, C(4) 5.9948, Na 8.9068, Cl 16.8998
mmol/kgw, exact charge balance at 22.895 meq/kgw each side, ionic strength 0.0299 mol/kgw. The pH
of Run 4 was not recorded and is left to PHREEQC's charge balance.

**Fluid properties**, constant at the mean bulk temperature of 44 °C, with a Boussinesq density
for buoyancy: $\rho_0 = 990.5$ kg/m³ at $T_0 = 317.15$ K, $\beta = 4.6\times10^{-4}$ 1/K,
$\mu = 6.096\times10^{-4}$ Pa s, $c_p = 4180$ J/(kg K), $Pr = 4.01$, hence
$k_f = 0.6355$ W/(m K). Laminar.

**Sub-cases.**

| Name | $\kappa_s$ | gravity | equation of state | gate | $A_r$ |
|---|---|---|---|---|---|
| `clean_graetz` | 16.3 | off | `rhoConst` | off | 0 |
| `steel` | 16.3 (316L) | on | `Boussinesq` | on | 1.366 |
| `al` | 170 (6061) | on | `Boussinesq` | on | 1.366 |
| `incoloy` | 11.5 (800) | on | `Boussinesq` | on | 1.366 |
| `steel_nogate` | 16.3 | on | `Boussinesq` | **off** | 1.366 | *(specified, not run)* |

**Time stepping.** `clean_graetz`: 30 s of flow development at $\Delta t = 0.02$ s, then frozen
flow at $\Delta t = 0.5$ s to 1230 s, chemistry every 20 steps. Production: 300 s of coupled
flow and thermal development at $\Delta t = 0.05$ s with chemistry every 20 steps, then frozen
flow at $\Delta t = 0.1$ s with chemistry every 4 steps (0.4 s per chemistry call) under fouling
acceleration from 300 s to 21 900 s, that is 6 h of fouling clock, a third of the test section's
eighteen; the six-species basis costs about 2.5 times the four-species one per step and three
variants at 18 h did not fit the compute budget. Acceleration settings:
`maxDeltaT 1800`, `maxDeltaScale 5e-6`, `deltaRef 1e-6`, `equilibrationSteps 150`,
`equilibrationTime 15`, `writeInterval 3600`. The reservoir balance is off, which is required:
the solver refuses acceleration and `reservoirVolume` together (ADR-076).
## How to run

```bash
export FOAM_USER_APPBIN=<your worktree>/bin      # never the shared bin
cd cases/validation/annular/run4
./Allrun                    # generates the sub-cases, runs all five, posts and plots
./Allrun clean_graetz       # one sub-case
python3 post.py             # reduction only
python3 plot.py             # figures
./Allclean
```

`generate.py` writes every sub-case from one template; the geometry, the water and the inlet
temperature are recomputed there, so the case is self-contained and no derived number is typed
in twice.
## Results

### The verification half: the laminar Graetz check

`clean_graetz`, gravity off, `rhoConst`, $A_r = 0$, steady at $t = 1230$ s. Numbers from
`results.txt` and `clean_graetz_profile.csv`, both produced by `post.py` from
`clean_graetz/1230/`.

| # | Quantity | Model | Closed form or reference | Departure | Criterion | Status |
|---|---|---|---|---|---|---|
| V1 | Energy balance, per wedge | 37.9185 W out | 38.1944 W in | $-0.722$ % | 1 % | **PASS** |
| V2 | Fully developed $Nu$, mean over the 51 stations with $x^{*}>0.1$ | 5.488 (5.339 to 7.809) | $Nu_{fd} = 5.385$, parallel-plate limit | $+1.91$ % | 6 % | **PASS** |
| V3 | $\mathrm{d}T_b/\mathrm{d}s$ over the developed region | 115.08 K/m | $P/(\dot m c_p \ell) = 114.63$ K/m | $+0.39$ % | 2 % | **PASS** |
| V4 | Entry-region $Nu$ at $s = 2.5$, 10, 40 mm | 16.99, 10.30, 7.18 | Lévêque $1.4905\,(x^{*})^{-1/3}$: 17.47, 10.36, 6.50 | $-2.7$, $-0.6$, $+10.5$ % | reported | reported |
| V5 | Species passivity at $A_r = 0$, the four ions, worst $\lvert\Delta C\rvert/C_0$ | $4.812\times10^{-6}$ | zero | n/a | $10^{-4}$ | **PASS** |

The case's own bulk temperature runs 18.345 °C at the inlet to 70.695 °C at the outlet, a rise of
52.349 K against the test section's measured $54.4\pm0.6$ K, that is 3.8 per cent low. The wedge carries
$1.7329\times10^{-4}$ kg/s, which is 0.012477 kg/s on the full annulus against the test section's 0.012618
kg/s; the 1.1 per cent difference is the constant density (990.5 kg/m³ at the mean bulk
temperature rather than 998.5 at the inlet) plus 0.2 per cent from the straight-edged wedge.

**The measured convective coefficient, and the redistribution length it sets.** Over the
thermally developed region $h = 887.7$ W/(m² K), so the clean-wall superheat is
$q''/h = 35.73$ K. That is the number every $L_r$ in this case is evaluated at:

| Sleeve | $\kappa_s$ (W/(m K)) | $L_r = \sqrt{\kappa_s t_s/h}$ | as a fraction of $\ell$ | $Bi = ht_s/\kappa_s$ |
|---|---|---|---|---|
| Aluminium 6061 | 170 | 27.33 mm | 5.94 % | 0.020 |
| Stainless 316L | 16.3 | 8.46 mm | 1.84 % | 0.212 |
| Incoloy 800 | 11.5 | 7.11 mm | 1.55 % | 0.301 |

D2.1 of the architecture review estimated 12 to 20 mm for steel or Incoloy and 47 to 66 mm for
aluminium from an assumed $h$ of 150 to 300 W/(m² K). The derived annular gap is thin, so the
measured $h$ is about three times larger and every $L_r$ about 1.7 times smaller than that
estimate. The A-15 front spans 0.324 of the heated length, which is **149 mm**.

The transported excess species are not passive and are not meant to be: `C_Hex` moves by 6.6 per
cent and `C_Oex` by 1.1 per cent across the sleeve, which is the water's own temperature-dependent
speciation and is what B-06 carries them for.

### A defect the verification half does not see: the production inlet flux

The inlet pairs a `fixedValue` velocity with a `zeroGradient` `p_rgh`. Without buoyancy that
pair delivers the nominal flux; with buoyancy the pressure equation cannot correct a boundary
flux whose normal gradient it is told is zero, and the case runs at whatever flow that leaves.
The solver's own inlet flux measures it:

| Sub-case | gravity | $-\sum\phi$ at the inlet | fraction of $\rho_0 u A = 1.7359\times10^{-4}$ kg/s |
|---|---|---|---|
| `clean_graetz` | off | $1.7329\times10^{-4}$ kg/s | **99.8 %** |
| `steel` | on | $1.5123\times10^{-4}$ kg/s | **87.1 %** |
| `al` | on | $1.2142\times10^{-4}$ kg/s | **69.9 %** |
| `incoloy` | on | $1.5365\times10^{-4}$ kg/s | **88.5 %** |

Energy is conserved on the flux actually carried: the stainless variant's 58.82 K bulk rise sits
2.7 per cent below $P/(\dot m_\phi c_p) = 60.42$ K. **The fix is `fixedFluxPressure` on the inlet
`p_rgh` whenever gravity is on.** It is deliberately not applied here, so that this case
reproduces the numbers below exactly; applying it and re-running is the first follow-up item, and
until then no absolute deposit thickness or wall temperature below is quotable.

### The production half

Three material variants, the induction gate on, 300 s of coupled development and then **6.00 h of
fouling clock** under the adaptive macro-step with the flow frozen. That is a third of the test section's
eighteen hours; the six-species basis costs about 2.5 times the four-species one per step and
three variants at 18 h did not fit the compute budget on a shared workstation. All three run the
same fraction so they stay comparable. Numbers from `results.txt`, reduced by `post.py`.

| | `steel` 316L | `al` 6061 | `incoloy` 800 |
|---|---|---|---|
| $\kappa_s$ (W/(m K)) | 16.3 | 170 | 11.5 |
| $L_r=\sqrt{\kappa_s t_s/h}$ | 8.46 mm | 27.33 mm | 7.11 mm |
| Bulk temperature | 18.08 to 76.90 °C | 18.31 to 103.25 °C | 18.04 to 237.02 °C |
| Bulk rise against $P/(\dot m_\phi c_p)$ | $-2.7$ % | $+12.9$ % | **$+268$ %** |
| Wall-cell temperature | 27.4 to 87.7 °C | 35.4 to 117.2 °C | 26.0 to 379.5 °C |
| Deposit maximum | 9.3822 µm at $s/L=0.894$ | 12.3309 µm at $s/L=0.802$ | 19.3415 µm at $s/L=0.943$ |
| Blockage $\delta_{max}/D_h$ | 0.239 % | 0.314 % | 0.492 % |
| Faces open at 6 h | 184/184 | 184/184 | 174/184 |
| Onset, first to last | 1.341 to 1.817 h | 1.111 to 5.847 h | 1.308 h to never |
| Onset spread | 0.476 h | 4.736 h | not closed |
| Leading edge of the opened region | 0.997 at 1.9 h | 0.834 to 0.997, 1.9 to 5.9 h | 0.943, fixed |
| $h/h_0$ after onset | 1.0600, flat to four places | 1.0248, flat to four places | 0.697 falling to 0.634 |

**The Incoloy variant is set aside.** Its bulk rise is 219 K against an energy balance of 59 K on
its own flux and its wall reaches 380 °C, so it fails acceptance criterion A0 and none of its
other numbers is read. It is the same failure the first campaign's Incoloy variant showed, and
the diagnosis is the frozen flow, below.

**The model's edge runs the wrong way.** On aluminium the first faces to open are near the inlet
and the last at the outlet: the leading edge of the opened region advances from 0.834 to 0.997 of
the heated length between 1.9 and 5.9 h. The test section's front moved the other way, from 0.857 to
0.533. The mechanism in the model is plain: once the upstream faces open they consume calcium,
the water arriving downstream is poorer, its saturation ratio falls and its induction time
lengthens, so a front driven by upstream depletion must move downstream.

**The frozen flow freezes an unstably stratified column.** Downward flow through a heated annulus
puts the lightest water at the bottom. Over the heated length $\beta\Delta T_b = 0.0242$, so the
buoyancy head $\beta\Delta T_b\rho g\ell = 108$ Pa stands against a laminar frictional pressure
drop of 19 Pa, a ratio of 5.6. The wedge can only overturn radially, and what the development
phase produces is a recirculation whose reconstructed axial velocity spans $+0.31$ to $-0.45$ m/s
against a bulk of 0.033 m/s. `frozenFlow` then holds that field for the whole clock. The Incoloy
runaway is its visible consequence; the aluminium wall being 29 K hotter than the stainless one at
the same total power is the same symptom in milder form.

#### The first campaign, on the superseded reset basis, kept as the record of the artefact

The runs in `resetON_artefact/` were made with `waterInventoryReset false` and no transported
excess, which was the basis before B-06. **Their deposit and onset numbers are superseded and are
not to be quoted.** They are kept because the change of basis is worth seeing: on stainless, at
the same 18 h clock, the reset basis gives a deposit maximum of 32.494 µm at the same station
$s/L = 0.894$, a factor of 3.46 larger than the B-06 basis reaches at 6 h, while the thermal
field, the onset time and the flatness of $h$ are unchanged to three figures. That is the
signature of a sink acting on the wall row's calcium rather than on the heat transfer.

## Discussion

The row asked whether the model can already move the active zone. It cannot, and the case
eliminates the two mechanisms it carries by measurement rather than by assertion.

Axial redistribution in the sleeve reaches one conduction length, and the clean-wall verification
fixes that length: at $h = 887.7$ W/(m² K) it is 7.11 mm on Incoloy, 8.46 mm on stainless and
27.33 mm on aluminium, against a recorded front span of 149 mm. That is a factor of 5.5 to 21,
and no reading of the geometry closes it.

Nucleation onset does not close it either, and the way it fails is the more useful result. The
Scheil sum before any face opens is nearly flat along a sleeve whose wall heats by 40 K, so on
stainless every face opens inside half an hour. Where onset does spread, on aluminium, its
leading edge runs downstream because upstream deposition depletes the water arriving downstream.
An upstream-moving front needs a mechanism with a sharper threshold in space than an induction
time has, or one whose driver strengthens downstream faster than depletion weakens it. Neither is
in the model.

The heat-transfer step is a separate matter and the case closes it negatively. Under the
conserving interface at fixed power the deposit moves the metal temperature, not the water-side
driving force: 9.4 µm at $\kappa_{scale} = 2.19$ W/(m K) adds $4.3\times10^{-6}$ m² K/W, which at
31.7 kW/m² is 0.14 K of extra metal temperature. The model's length-averaged $h$ is flat to four
decimal places from onset to the end of the run. A one-hour 23.6 per cent loss needs a path from
the deposit to the convective resistance, or an event such as a section detaching or the flow
regulator responding to blockage, and the model has none of them.

Two defects of the case's own turned up on the way, both caught by its acceptance criteria rather
than by inspection, and both are recorded above with their fixes.

## Status

| Criterion | What it required | Result |
|---|---|---|
| A0 | Every production variant's bulk rise within 15 % of $P/(\dot m c_p)$ | **FAIL** for `incoloy` ($+268$ %); PASS for `steel` ($-2.7$ %) and `al` ($+12.9$ %) on the solver's own flux, and PASS for `steel` ($+11.7$ %) but FAIL for `al` ($+61$ %) against the nominal flux |
| A1 | V1 to V3 of the verification pass | **PASS**: $-0.722$ %, $+1.91$ %, $+0.39$ % |
| A2 | Energy balance better than 1 % in every production variant | **FAIL**, for the reason A0 records |
| A3 | Without the gate, the deposition peak sits in the downstream half in all three materials | **NOT TESTED**: the gate-off control was not run. With the gate on the peak is at $s/L$ 0.894, 0.802 and 0.943, all downstream |
| A4 | Without the gate, the peak position differs between materials by no more than the larger $L_r$ | **NOT TESTED** as specified. With the gate on, `steel` and `al` differ by 42.3 mm against $L_r = 27.33$ mm, so the prediction does not hold |
| A5 | $\delta_{max}/D_h < 1.6$ % at the end of the run | **PASS**: 0.239, 0.314 and 0.492 % |
| A6 | Onset monotone in $s$, no face opening before a face downstream of it | **FAIL**, and informatively: on `al` the inlet end opens first and the outlet end last |
| A7 | The front's direction is upstream, reported against A-15 as ordering and span | **FAIL** on direction: the model's leading edge moves downstream, 0.834 to 0.997 on `al`, against the record's upstream 0.857 to 0.533. Span 0.163 against 0.324 |
| A8 | Whether the 7.23 to 8.18 h step has a counterpart is reported | **PASS**, reported negative: $h/h_0$ flat to four decimal places on both variants that conserve energy |

## Provenance

- Specification, derivations and assumption register: the research repository, branch `a16-docs`.
- Evidence note with the numbers and the draft decision record:
  the research repository, same branch.
- Solver: scaleFoam branch `a16-annular-case`, built into the branch's own `bin/`, with master
  `eeb8b75` merged for the B-06 transported excess. No solver source file changed.
- Case: this directory. `generate.py` writes every sub-case from one template; `Allrun` runs the
  seed pass, the clean-wall verification and the three variants; `post.py` reduces; `plot.py`
  draws `annular_run4.png` and `annular_run4.pdf`.
- Reduced data: `results.txt`, `clean_graetz_profile.csv`, `steel_profile.csv`,
  `al_profile.csv`, `incoloy_profile.csv`. The first campaign's reduction is in
  `resetON_artefact/`.
- Recorded test section inputs and the front positions: the research repository
  and ADR-075. Nothing is fitted to the annular record and no parameter is taken from it.

---

# Front migration, part C: the test section on the declared porous deposit basis

Programme row F-17, track C. Specification:
the research repository.
Solver: branch `f17c-annular-porous`, built into the branch's own `bin/` from
scaleFoam master `1572588`. **No solver source file changed.**

## Purpose

The A-16 campaign above measured that the model's active zone runs downstream
while the test section's ran upstream, and closed two candidate mechanisms. It could not
test a third. Under a fixed **local** flux the deposit's water-side surface sits
at $T_b + q''/h$ whatever the deposit thickness, so a thickening layer moves the
metal temperature and nothing else; under a fixed **total power in a conducting
sleeve** a blanketed patch carries a larger wall-to-bulk resistance, draws less
flux, and the sleeve conducts the difference to whatever is within a conduction
length of it. That mechanism is linear in $R_d h$ while $R_d h \ll 1$, and the
A-16 runs sat at $R_d h = 0.0038$: their 6 h deposit maximum of 9.38 µm on the
dense-crystal basis at $\kappa_{scale} = 2.19$ W/(m K) is
$R_d = 4.28\times10^{-6}$ m² K/W. The redistribution available to them was four
parts in a thousand, so the test was never run; what A-16 reported was its
absence.

Part C runs the test section to its full eighteen hours with the deposit on a declared
porous basis, which is where $R_d h$ reaches the tenths, after fixing the two
defects A-16 found in itself: the inlet condition that loses the buoyancy term
from the boundary flux, and the frozen flow that holds an unstably stratified
column.

## Configuration

Everything not listed here is the A-16 configuration above: the same geometry,
mesh (184 axial by 32 radial, first cell 15.50 µm), Run 4 water from the same
seed pass, the same rate law and induction gate, `chemistryTemperature wall`,
`kineticsWallOnly true`, `chemistryDepth` $4.65\times10^{-5}$ m,
`phreeqcThreads 4` with `phreeqcRebalanceFraction 0`, the transported excess
species `C_Hex` and `C_Oex`, the reservoir off, and 2750 W as a volumetric
`fvOptions` source in the sleeve.

| | A-16 sub-cases | part-C sub-cases |
|---|---|---|
| `inlet` `p_rgh` | `zeroGradient` | **`fixedFluxPressure`** |
| `depositPorosity` | 0 (default) | **0.93** |
| `kappaScale` in `speciesProperties` ($\lambda_s$) | 2.19 W/(m K) | 2.19 W/(m K) |
| `kappaWater` ($\lambda_w$) | 0.66 (default, inert at $\varepsilon=0$) | 0.66 W/(m K) |
| $\lambda_{eff}=\varepsilon\lambda_w+(1-\varepsilon)\lambda_s$, on both interface patches and in `foulingAcceleration` | 2.19 W/(m K) | **0.7671 W/(m K)** |
| Thickness multiplier $1/(1-\varepsilon)$ | 1 | **14.286** |
| Fouling clock | 6.00 h | **18.00 h** |
| `writeInterval` | 3600 s | **1800 s**, the macro-step ceiling |

**Sub-cases.**

| Name | sleeve | $\kappa_s$ | flow in the fouling phase | macro-step | end time |
|---|---|---|---|---|---|
| `clean_graetz_ffp` | 316L | 16.3 | frozen, gravity **off**, $A_r=0$ | off | 1230 s |
| `al_freeflow` | 6061 | 170 | **solved every step**, gravity on | **off**, real time | 7500 s |
| `al_porous` | 6061 | 170 | frozen, gravity on | on | 65 100 s |
| `steel_porous` | 316L | 16.3 | frozen, gravity on | on | 65 100 s |

Incoloy is not run: its A-16 variant failed the energy-balance criterion and
nothing in part C repairs the reason.

**The deposit porosity is a stand-in and is named as one.** No deposit from the
annular test section was ever sectioned or weighed. 0.93 is the porosity of the
calibration experiment's deposit (Pääkkönen 2015, Table 1, four scraped
samples), used here because it is the one CaCO₃ porosity in the project's record
that comes with its own conductivity endpoints. $\lambda_s = 2.19$ W/(m K) is
carried unchanged from A-16 for comparability and is unsourced in the corpus.

**The test section-side anchor, from the test section's own energy balance.** Over the eighteen
hours the test section logged an electrical input steady near 3 kW, a convective heat
transfer rate falling from about 2.9 kW to about 2.8 kW, and surface
thermocouples rising 19 to 28 K depending on axial position. On the heated area
of 0.0866 m² that is $q''$ falling from 33 487 to 32 333 W/m², and at one
station

$$R_d = \frac{\Delta T_w}{q''_{late}}
      + \left(T_{w,early}-T_b\right)\left(\frac{1}{q''_{late}}-\frac{1}{q''_{early}}\right)
      = \left(8\pm2\right)\times10^{-4}\ \mathrm{m^2\,K/W},$$

that is $R_d h = 0.7\pm0.2$ at the case's own clean-wall $h = 887.7$ W/(m² K).
The derivation uses the **change** in the thermocouple reading, so it does not
depend on whether the sensors sat on the wetted surface or on the element sheath
inside the sleeve, which assumption A5 of the case specification leaves open. It
is an areal mean over a sleeve that was only partly blanketed, so it is a lower
bound on the local $R_d h$ the test section reached.

## How to run

```bash
export FOAM_USER_APPBIN=<your worktree>/bin      # never the shared bin
cd cases/validation/annular/run4
./Allrun clean_graetz_ffp        # C-V2, the fix with gravity off
FREEFLOW_END=7500 ./Allrun al_freeflow   # the confirmatory free-flow run
./Allrun al_porous               # 18 h, aluminium
./Allrun steel_porous            # 18 h, stainless
python3 post_c.py                # reduction only, writes results_frontC.txt
python3 plot_c.py                # reduction and figures
./run_partC_chain.sh             # the three above, one solver at a time
```

## Results

Numbers are from `results_frontC.txt`, produced by `post_c.py` from the written
fields, and from `al_porous_history.csv`, `steel_porous_history.csv`,
`al_freeflow_history.csv` and the matching `_profile.csv` files.

### The inlet fix, verified rather than asserted

| # | Test | Result | Status |
|---|---|---|---|
| C-V2 | Gravity off, `fixedFluxPressure` on the inlet `p_rgh` (`clean_graetz_ffp`) against A-16's `clean_graetz` | inlet flux 99.87 % of nominal; energy balance $-0.722$ %, $Nu_{fd}$ 5.488, $h$ 887.7 W/(m² K), bulk rise 52.349 K, every figure identical to A-16 | **PASS**, the fix is a null change without buoyancy |
| C-V1 | Gravity on, at the end of the development phase | $-\sum\phi = 1.754389\times10^{-4}$ kg/s; $\rho(T_{in})uA = 1.756617\times10^{-4}$ kg/s, so **99.873 %** | **PASS** |

**A correction to the reference the criterion is measured against.** The inlet
velocity is prescribed, so the mass flux the boundary carries is the **inlet**
density times $uA$. The solver's own `rho` on the inlet patch is 1002.3464
kg/m³, exactly $\rho_0\left(1-\beta\left(T_{in}-T_0\right)\right)$ for the
Boussinesq state at 18 °C, against the reference $\rho_0 = 990.5$ kg/m³ at
44 °C. The two references differ by 1.196 per cent, so the same measurement
reads 101.07 % against $\rho_0 uA$ and 99.873 % against $\rho(T_{in})uA$.
`inlet_flux.py` prints both. A-16's 87.1 % and 69.9 % were quoted against
$\rho_0 uA$ and read 86.1 % and 69.1 % against the inlet density; neither the
defect nor the fix is affected.

### The free-flow confirmatory run: the column overturns and does not settle

`al_freeflow`, 2.00 h of fouling clock with the flow solved every step and the
macro-step off, in 10 433 s of wall clock (1.45 times real time).

| Quantity | Result |
|---|---|
| Reconstructed axial velocity, final write | $-0.6847$ to $+0.5758$ m/s against a bulk of 0.033 m/s |
| The same across all 25 writes | between $-0.685$ and $+0.576$ m/s, no trend, no decay |
| Global enthalpy balance on the two open patches | $-27$ to $-73$ %, ending at $-45.55$ %; never closes |
| Position of the flux peak, successive writes | 0.003, 0.128, 0.003, 0.003, 0.003, 0.003, 0.992, 0.003, 0.671, 0.003, 0.003, 0.003, 0.003, 0.427, 0.997, 0.992, 0.095, 0.003, 0.139, 0.617, 0.084, 0.003, 0.764, 0.720 |
| $U/U_0$ | oscillates between 0.87 and 1.12 with no trend while the deposit grows |

Two hours of solved flow is 514 residence times at this geometry's 14 s
residence time, and the reversal is as strong at the end as at the beginning
while the inlet flux is correct throughout. The recirculation A-16 reported is
therefore **not** an artefact of freezing an unconverged field: it is what an
axisymmetric wedge does at this operating point with gravity on, and freezing it
holds one sample of it. The same reduction closes to $-0.02$ % on the
gravity-off verification case, which is what validates it.

**This is the limit statement on every absolute number from the annular
geometry.** No wall temperature, deposit-surface temperature, heat-transfer
coefficient or deposit thickness from any gravity-on annular run, frozen or
free, is the test section's. What survives is what does not depend on the absolute field:
positions, ordering, the separation between the flux peak and the deposit peak,
and ratios between stations within one run.

### The two eighteen-hour runs

| | `al_porous` 6061 | `steel_porous` 316L |
|---|---|---|
| $\kappa_s$ (W/(m K)) | 170 | 16.3 |
| $L_r=\sqrt{\kappa_s t_s/h}$ | 27.33 mm | 8.46 mm |
| Wall clock, phase 2 | 3090 s, 155 macro-steps | 2301 s, 138 macro-steps |
| Inlet flux against $\rho(T_{in})uA$ | 99.873 % | 99.873 % |
| Global enthalpy balance | $+2.92$ % | $-2.21$ % |
| Wall-face flux integrated over the sleeve against $P_{wedge}$ | $-0.01$ % | $+0.02$ % |
| Deposit maximum at 18 h | **457.47 µm** at $s/L = 0.9973$ | **292.57 µm** at $s/L = 0.7364$ |
| $R_d$ at the peak | $5.964\times10^{-4}$ m² K/W | $3.814\times10^{-4}$ m² K/W |
| $R_d h$ at the peak | **0.5294** | **0.3386** |
| Blockage $\delta_{max}/D_h$ | 11.65 % | 7.45 % |
| Deposit-surface temperature | 34.5 to 84.5 °C | 30.2 to **254.7 °C** |
| Metal temperature | 44.7 to 94.6 °C | 35.7 to 254.7 °C |
| Peak metal minus deposit surface | 16.41 K | 12.81 K |
| Faces open at 18 h | 184/184 | **163/184**, the 21 shut ones at $s/L$ 0.834 to 0.997 |
| Water-side $h/h_0$ at 18 h | 0.896, flat from onset | 0.645, flat from onset |
| Overall $U/U_0$ at 18 h | **0.550** | **0.498** |
| Deposit centroid, first deposit to 18 h | 0.6544 to 0.6426, that is $-5.42$ mm | 0.5371 to 0.4992, that is $-17.42$ mm |
| Growth-rate peak | fixed at $s/L = 0.9973$ | fixed at $s/L = 0.7364$ |

**$R_d h$ reaches the regime the mechanism needs, for the first time.** A-16's
6 h deposit carried $R_d h = 0.0038$. These runs pass 0.1 at 4.3 h (aluminium)
and 6.1 h (stainless) and end at 0.529 and 0.339, against the $0.7\pm0.2$ the
test section's own energy balance gives. **C-A2 PASS.**

**The flux does leave the blanketed surface, by about the predicted amount, on
aluminium.** At the deposit peak the flux into the water falls from 37.07 to
26.80 kW/m², a drop of 27.71 %, against the fixed-power closed form
$R_dh/\left(1+R_dh\right) = 34.61$ %. That is 19.9 % below the prediction, just
inside the 20 % the criterion allows, and the shortfall has a mechanism: the
closed form is for a uniformly blanketed patch long against $L_r$ with its
neighbours' flux unchanged, whereas the whole sleeve is blanketed here and the
displaced flux has to raise the neighbours. The largest gain is $+27.08$ kW/m²
at $s/L = 0.622$. **C-A3 PASS on aluminium, marginally and with its reason
stated.**

**On stainless the same test fails, and the reason is that the run left the
model's validity.** The flux at the stainless deposit peak *rose* by 6.38 %
(33.43 to 35.57 kW/m²) against a prediction of $+25.29$ %. Its deposit-surface
temperature reaches 254.7 °C at the outlet, with 12 stations above 100 °C and 9
above the 138.6 °C saturation temperature at the recorded 35 psi gauge, and the
21 hottest faces never open at all. The calcite solubility line in the database
is fitted to 90 °C. **C-A3 FAIL on stainless**, and no chemistry number from its
hot end is read.

**Neither run moves the active zone.** The deposit peak and the growth-rate peak
are fixed to the station from the first deposit to 18 h. The deposit centroid
moves 5.42 mm upstream on aluminium over eighteen hours, which is 0.20 of that
sleeve's conduction length and 1.2 % of the heated length, and 17.42 mm upstream
on stainless, which is 2.06 conduction lengths and 3.8 % of the heated length.
The recorded front moved 149 mm, which is 0.324 of the heated length.

| | A-15 record | `al_porous` | `steel_porous` |
|---|---|---|---|
| Direction | upstream, outlet toward inlet | upstream | upstream |
| Span of the moving zone | 0.324 of the heated length (149 mm) | 0.012 (5.4 mm) | 0.038 (17.4 mm) |
| Interval | unrecorded, multi-hour | 18 h | 18 h |
| Fresh surface ahead of it | yes, the photograph shows a clean inlet half | no: 184 of 184 faces open within 0.5 h | no: 163 of 184 open within 0.5 h, the rest never |

The deposit edge at the three thresholds fixed before the runs is at $s/L$
0.0027 from the first write on aluminium at $f = 0.05$ and 0.10, so the deposit
covers the sleeve from the moment it appears. At $f = 0.20$ the aluminium edge
reads 0.3342 falling to 0.0027, a span of 0.3315 that is arithmetically close to
the record's 0.324; **that agreement is spurious** and is recorded so that it
cannot be quoted. It is the relative profile filling in as the flux moves
upstream, not a front with bare surface ahead of it.

**The heat-transfer step (C-A7).** The test section's normalised trace fell from 0.903 to
0.690 between 7.23 and 8.18 h, a loss of 23.6 % inside one hour, and recovered
to 0.752 by 18.7 h. The model's overall coefficient over the same window moves
0.73082 to 0.71031 on aluminium, a loss of **2.81 %**, and over the whole run it
falls smoothly from 1.000 to 0.550, a loss of 45 %, with no step and no
recovery. The water-side coefficient is flat to three decimal places from onset
to the end of the run in both variants, at 0.896 and 0.645 of its bare value.
**C-A7 reported, negative on the step and positive on the magnitude**: the
porous basis produces a loss of overall heat transfer of the right size for the
first time, and it produces it as a ramp where the test section recorded a step.

### The macro-step, and what it costs

The fouling macro-step is limited by criterion 3 of `foulingPseudoCFL.H`,
$\left(1-\Psi_f\right)t_{ind}$ over bare faces, while the induction gate is
opening faces. On `al_porous` that phase ran from a fouling time of 4770 to
5137 s and took 42 macro-steps and 1023 s of wall clock, with steps as short as
0.12 s, and it ended the moment the log printed `Induction gate: 0 faces bare`.
Neither `maxDeltaScale` nor `deltaRef` was binding there: at the growth rate of
that moment they allowed 631 and 25 s. **The cost is a fixed number of
macro-steps of order the number of opening faces, not a rate**, so a case with
the gate on should expect it and should not respond by loosening the criterion,
which exists precisely so that a macro-step cannot step over an onset and smear
the front position that the case is measuring. After the sequence the step
recovered to 10 to 47 s, then to the 1000 s that criterion 1 allows, and the
full eighteen hours cost 3090 s (aluminium, 155 macro-steps) and 2301 s
(stainless, 138).

**A bound carried from the front-migration programme's track A.** The macro-step
takes its first step after a face's rate law switches on using the rate field
from before the switch, which for a gated face is a stale zero, so each opening
face can lose up to one macro-step of deposition. The loss is bounded by
`maxDeltaScale`, $5\times10^{-6}$ m on the declared basis, so **no face loses
more than 5 µm**: 1.1 % of the 457 µm aluminium maximum and 1.7 % of the 293 µm
stainless one. It does not accumulate and it does not move any position quoted
above, because a face that has just opened carries a thickness near zero. The
fix is a separate follow-up and no run here was repeated for it.

![Front migration part C](annular_run4_frontC.png)

**Figure.** (a) deposit thickness along the sleeve, faint to dark in time; the
jaggedness is the frozen recirculation's fingerprint, and the stainless trace
cuts off at $s/L = 0.81$ where its 21 hottest faces never open. (b) flux into
the water, bare against 18 h, raw faint and a 15-station running mean bold.
(c) deposit-surface, metal and bulk temperature at 18 h; the stainless outlet
reaches 255 °C. (d) the deposit peak, the growth-rate peak and the deposit
centroid against the clock, with the test section's three recorded front positions. (e)
$R_d h$ at the deposit peak against the clock, with the band the test section's own
energy balance gives and the value the earlier dense-basis runs reached. (f) the
overall coefficient and the water-side coefficient against the clock, with the
test section's one-hour step.

## Discussion

Part C answers the question it was set and closes it in the negative, but it
moves the argument on, because it eliminates the mechanism by measurement in the
regime where the mechanism can act rather than in a regime where it cannot.

**The mechanism is real and it is the size the closed form says.** At fixed
total power in a conducting sleeve, a blanketed patch does draw less flux, and
on aluminium at $R_d h = 0.53$ it drew 27.7 % less against a prediction of
34.6 %. The metal under the deposit runs 16.4 K hotter than the deposit's own
water-side surface, which is $q''R_d$ to three figures. This is the first run in
the project in which the deposit's thermal resistance is a sizeable fraction of
the water-side film, and the fixed-power redistribution is measurable rather
than in the fourth decimal place.

**It does not move a front, for a reason that has nothing to do with its size.**
A front needs bare surface ahead of it. The induction gate opens 184 of 184
faces within half an hour on aluminium and 163 of 184 within half an hour on
stainless, so by the time the deposit carries any resistance at all there is
nothing left to advance onto. The redistribution then flattens the relative
profile instead of moving it: over eighteen hours the deposit centroid moves
5.4 mm on aluminium, a fifth of a conduction length, against the 149 mm the test section
recorded. Raising $R_d h$ from 0.004 to 0.53 changed the flux by a factor of
seventy and the front position by nothing. **The barrier is the onset
description, not the thermal one.**

**The heat-transfer signature changes character on the porous basis, and that is
new.** A-16 reported the length-averaged coefficient flat to four decimal
places and concluded that the deposit moves the metal temperature and not the
water-side driving force. That remains exactly true of the **water-side**
coefficient here, flat to three decimals in both runs. What the porous basis
adds is the overall coefficient, which includes the deposit's own resistance and
which is what a wall thermocouple sees: it falls by 45 % on aluminium and 50 %
on stainless over eighteen hours. The test section lost 23.6 % of its performance and
recovered a third of it. So the magnitude is now of the right order and the
shape is still wrong: the model gives a smooth ramp where the record shows a
one-hour step followed by a partial recovery. Nothing in a monotone growth law
with no removal, no detachment and no flow-control response can produce a step
and a recovery, and this run makes that a measurement rather than an argument.

**Two limits are now load-bearing rather than decorative.** The deposit reaches
11.6 % of the hydraulic diameter and 30 near-wall cells thick, so the cell whose
temperature and calcium the rate law reads lies inside the volume the deposit
would occupy, and the flow does not see the layer at all. And the free-flow run
settles that no absolute field quantity from this geometry is the test section's. Both
were stated in the specification before the runs and both are confirmed by them.

## Status

| Criterion | What it required | Result |
|---|---|---|
| C-V1 | Inlet flux within 1 % of $\rho(T_{in})uA$ with gravity on | **PASS**: 99.873 %, against A-16's 69.1 % on the same reference |
| C-V2 | The fix unchanged with gravity off | **PASS**: every reduced number identical to A-16's `clean_graetz` |
| C-A0 | Inlet flux within 1 % in both production variants | **PASS**: 99.873 % in both |
| C-A1 | Energy closes to better than 15 % | **PASS** on the global enthalpy balance: $+2.92$ % and $-2.21$ %. The station mixing-cup rise reads $+4.0$ % on aluminium and $+114$ % on stainless, which is not an energy error but the recirculation making a station's downward-flux-weighted mean not a through-flow quantity |
| C-A2 | $R_d h$ above 0.1 by the end of the run in at least one variant | **PASS**: 0.529 and 0.339, from 0.0038 in the dense-basis runs |
| C-A3 | The flux falls at the deposit peak by $R_dh/(1+R_dh)$ within 20 % | **PASS** on aluminium at 19.9 % below the prediction, marginally and with its reason; **FAIL** on stainless, which drew 6.4 % more flux, and whose 255 °C outlet puts it outside the solubility line's range |
| C-A4 | The flux-peak to deposit-peak separation reported against $L_r$ | **PASS**, reported: 457.5 mm against $L_r = 27.33$ mm on aluminium, where the flux peak is pinned at the inlet by the thermal entry region and is therefore not a front indicator; 97.5 mm against 8.46 mm on stainless |
| C-A5 | The direction and span of the deposit edge reported against the record | **PASS**, reported and negative: both move upstream, by 0.012 and 0.038 of the heated length against the record's 0.324, and neither has bare surface ahead of it |
| C-A6 | Blockage reported and any value above 1.6 % labelled | **PASS**, reported: 11.65 % and 7.45 %, both **outside the validity limit the case was specified under** |
| C-A7 | Whether the 7.23 to 8.18 h step has a counterpart, positive or negative | **PASS**, reported: $-2.81$ % over that window against the test section's $-23.6$ %; $-45$ % over the whole run against a test section that lost 23.6 % and recovered a third of it |
| C-A8 | The free-flow result reported whatever it says | **PASS**, reported: the column overturns, does not decay over 514 residence times, and its enthalpy balance never closes, so no absolute field quantity from this geometry is the test section's |

Date 2026-09-02. Solver commit: scaleFoam master `1572588`, branch
`f17c-annular-porous`, built into the branch's own `bin/`. No solver source file
changed.

## Provenance

- Specification: the research repository, research
  repository branch `f17c-docs`.
- Evidence note: the research repository, same branch.
- Run log, appended after every run: `PROGRESS.md` in this directory.
- Case: this directory. `generate.py` writes every sub-case from one template,
  with the inlet condition and the deposit basis as per-sub-case parameters;
  `Allrun` runs them; `run_partC_chain.sh` runs the part-C set one solver at a
  time; `inlet_flux.py` measures C-V1; `post_c.py` reduces; `plot_c.py` draws
  `annular_run4_frontC.png` and `.pdf` and writes `results_frontC.txt`.
- Reduced data: `results_frontC.txt`, `al_porous_profile.csv`,
  `al_porous_history.csv`, `steel_porous_profile.csv`,
  `steel_porous_history.csv`, `al_freeflow_profile.csv`,
  `al_freeflow_history.csv`.
- Solver logs the numbers come from: `al_porous/log.scaleFoam.phase{1,2}`,
  `steel_porous/log.scaleFoam.phase{1,2}`, `al_freeflow/log.scaleFoam.phase{1,2}`,
  `clean_graetz_ffp/log.scaleFoam.phase{1,2}`, and each sub-case's
  `foulingAcceleration.dat`.
- Recorded test section inputs, the three front positions and the heat-transfer step:
  the research repository and ADR-075. The test section-side
  deposit resistance is derived in the specification from the record's own power
  and thermocouple numbers. Nothing is fitted to the annular record.
