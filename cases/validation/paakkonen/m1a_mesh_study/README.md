# m1a_mesh_study

Wall-normal mesh study of the calibration anchor. Programme row B-01;
specification the research repository in the research
repository; decisions ADR-069, ADR-072, ADR-073, ADR-065.

## Purpose

The plate-averaged calcium carbonate deposition rate of the calibration anchor
(`../w03t_matched_window`) is the number Chapter 6 quotes, and nothing on
record establishes that it is independent of the wall-normal mesh. The earlier
attempt, S-04, is marked UNSOUND because it varied the wall-normal cell count
while holding the reactive zone at five cell **layers**, so the depth over
which PhreeqcRM speciates moved by a factor of 6.2 across the study, and
because its Richardson order came out at 5.45 against a formal order of at most
two. This case family answers the question S-04 could not: how much of the
anchor's rate is discretisation error, what that error implies for the fitted
pre-exponential $A_r$, and whether near-wall resolution explains any part of
the transport damping recorded in ADR-067. It also carries three controlled
side measurements the specification requires: an A/B on the species convection
scheme, a four-point line in the reactive-zone depth, and a repeat run that
measures run-to-run scatter directly rather than assuming it away.

## Configuration

Everything below is the anchor's configuration unless the entry says
otherwise.

**Geometry.** Two-dimensional conjugate channel: fluid 215 mm by 19 mm, solid
substrate 2 mm of stainless steel, heated over the whole 215 mm
plate, one cell in the span. Axial mesh 100 uniform cells in every run of the
family, and the solid 100 by 5.

**Mesh family.** The wall-normal distribution is the anchor's three-segment
`simpleGrading` with segment fractions 0.35 / 0.30 / 0.35 and segment expansion
ratios 50 / 1 / 0.02, held at every level; only the cell counts change, so the
stretching function is the same function at every level.

| Run | $N_y$ | Fluid cells | First cell $\Delta y_1$ | $a_v = 1/\Delta y_1$ | `chemistryDepth` | Zone cells per column | Zone outer face | Species scheme |
|---|---|---|---|---|---|---|---|---|
| `level1` | 40 | 4,000 | 32.9214 µm | 30375.4 1/m | 114 µm | 3 | 134.02 µm | `Gauss limitedLinear 1` |
| `level2` | 80 | 8,000 | 17.0824 µm | 58539.8 1/m | 114 µm | 5 | 113.91 µm | `Gauss limitedLinear 1` |
| `level3` | 160 | 16,000 | 8.6954 µm | 115003.7 1/m | 114 µm | 10 | 119.32 µm | `Gauss limitedLinear 1` |
| `level4b` | 240 | 24,000 | 5.8310 µm | 171495.9 1/m | 114 µm | 14 | 110.34 µm | attempted, does not run |
| `level4` | 315 | 31,500 | 4.4597 µm | 224228.4 1/m | 114 µm | 19 | 116.42 µm | attempted, does not run |
| `ab_linearUpwind` | 80 | 8,000 | 17.0824 µm | 58539.8 1/m | 114 µm | 5 | 113.91 µm | `Gauss linearUpwind default` |
| `depth_34um` | 80 | 8,000 | 17.0824 µm | 58539.8 1/m | 34.16 µm | 2 | 36.63 µm | `Gauss limitedLinear 1` |
| `depth_57um` | 80 | 8,000 | 17.0824 µm | 58539.8 1/m | 57 µm | 3 | 59.00 µm | `Gauss limitedLinear 1` |
| `depth_228um` | 80 | 8,000 | 17.0824 µm | 58539.8 1/m | 228 µm | 8 | 229.74 µm | `Gauss limitedLinear 1` |
| `repeat_level1` | 40 | 4,000 | 32.9214 µm | 30375.4 1/m | 114 µm | 3 | 134.02 µm | `Gauss limitedLinear 1` |

Refinement ratios in $\Delta y_1$ over the three levels that run: 1.9272 and 1.9645. The two finer
levels were attempted and cannot be run; the reason is in Results below and neither is a mesh
problem. `level2` reproduces the anchor's mesh, and its $a_v$ of 58539.8 differs
from the anchor's stated 58548 by 0.014 %, which is the anchor's own rounding.

**$a_v$ is rescaled at every level and this is not optional.** The surface rate
in mol/(m²s) enters the wall cell as a volumetric sink multiplied by
$a_v = 1/\Delta y_1$, so $a_v \Delta y_1 = 1$ is what makes the sink equivalent
to a surface flux. Holding $a_v$ fixed while refining would sweep the surface
rate under the name of a mesh study.

**Boundary conditions.** Inlet `fixedValue` 0.127 m/s ($Re = 6000$) and
`fixedValue` 303 K, inlet composition from `SOLUTION 0`. Outlet
`zeroGradient`. Channel top `noSlip` and adiabatic. Fluid-solid interface
`compressible::turbulentTemperatureCoupledBaffleMixed`, the plain coupled
condition with no deposit-feedback term, as the whole anchor family runs it.
Outer face of the solid, patch `heatedWall`, uniform $q'' = 49$ kW/m².
`frontAndBack` empty.

**Water inventory: the transported excess components.** Every run of the family declares
`C_Hex` and `C_Oex` alongside the four transported species, mapped to PhreeqcRM's own H and O
components with a diffusivity of $2.3\times10^{-9}$ m²/s, exactly as configuration c of
`../../../verification/v12_surface_reaction_90C` sets them up (B-06). With those present the
solver does not consult the ADR-018 water-inventory reset. Their initial and inlet values,
5.754175400000 and 17.857484000000 mol/m³, come from PhreeqcRM's own equilibration of this case's
`SOLUTION 1`, produced by `seed_excess.sh`; a hand-written value would leave a step at the edge of
the chemistry zone worth the water-mass-per-litre factor. **The family was first run with the
reset active and those results are kept, in `results_reset_on.csv`, `profiles_reset_on.csv` and
`post_reset_on.out`, as the record of an artefact rather than as the study's result**; Results
below gives both.

**Chemistry.** Database `constant/phreeqc.dat`, copied from the repository's
`chemistry/phreeqc.dat` at run time, whose Calcite `-analytic` line is the
four-term Plummer and Busenberg (1982) expression adopted by ADR-073. Rate law
`-parms A_r Ea n a_v` with $A_r = 1.366$ mol/(m²s), $E_a = 54{,}000$ J/mol (the
effective Turner and Smith value of ADR-065; the anchor itself ran 48,000),
$n = 2$, and $a_v$ per level from the table. `chemistryTemperature` not set, so
the `wall` default. `kineticsWallOnly true`, so kinetics act on 100 wall cells
at every level, and only the speciation zone grows with refinement.
`chemistryDepth` in metres replaces the legacy `chemistryLayers`; on the anchor
mesh 114 µm selects exactly the 500 cells `chemistryLayers 5` selects, which
the solver's own log line confirms. $Sc_t = 0.7$, `temperatureDependentD true`,
`phreeqcThreads 1`.

**Time step and splitting.** Phase 1, flow development 0 to 5 s at
$\Delta t = 0.005$ s with `chemistryInterval 1` and `splittingMethod SNIA`, as
the anchor runs it. Phase 2, production 5 s to 1205 s at $\Delta t = 0.1$ s with
`splittingMethod Strang` and `chemistryInterval 1`, the setting ADR-072 adopted.
At this flow step `chemistryInterval 1` calls PhreeqcRM every 0.1 s, ten times
as often as the anchor's former `chemistryInterval 10`; V-13 measured true
Strang at that chemistry step at $-1.06$ % on the wall value, against $-0.73$ %
at a 1 s chemistry step and $-4.78$ % at the anchor's own former setting. The
$-1.06$ % is common to every run of the family and therefore shifts the family
without entering the differences between levels.

**`phreeqcThreads 1`, and why.** ADR-074 recorded that at four threads the
solver is not reproducible run to run. A study whose tolerance is 2 % must not
sit under an unquantified nondeterminism, so the thread count is held at one
across the family and `repeat_level1` measures the residual scatter directly.
On this machine, under its load on the day, one thread cost nothing in
throughput: the anchor mesh ran at 3.54 steps per second at four threads and
about the same at one.

**Window.** The metric window is 605 s to 1205 s of simulated time for every
run. This is shorter than the source's own 4.98 h averaging window and the
shortening is deliberate: the plate-averaged rate at these settings is constant
in time from 305 s onward, so the slope over a shorter window is the same
slope. The evidence is the re-anchoring run of ADR-073 on this same mesh, whose
instantaneous rate is $2.05\times10^{-9}$ kg/(m²s) over each of the intervals
305 to 605, 605 to 905, 905 to 1205 and 1205 to 1505 s, against
$3.40\times10^{-9}$ over the first interval 5 to 305 s. The start at 605 s is
two sampling intervals clear of the only unsettled one, and each run's own
linearity statistic is reported so that a run which is not linear is reported
rather than averaged.

**The rate is a slope, not an integral divided by elapsed time.** The
`calciteMoles` field carries the kinetic reactant's initial charge,
$m_0 = 0.01$ mol per litre of solution in the wall cell row, so it starts at
$m_0 V_{\mathrm{wall\,row}}$, an offset proportional to $\Delta y_1$ that
changes by a factor of seven across this family. The anchor's own
`post_matched_window.py` divides the integral by the elapsed time, which adds
that offset to the rate; on its 18,000 s window the offset is 0.22 % of the
accumulated deposit and does not matter, but on a 600 s window it is several
times the signal. `post.py` takes the slope between the window endpoints, which
removes the offset exactly and agrees with the anchor's definition whenever the
offset is negligible.

## How to run

    export FOAM_USER_APPBIN=$HOME/OpenFOAM/andam-v2312/platforms/linux64GccDPInt32Opt/bin
    export PATH=$FOAM_USER_APPBIN:$PATH

    python3 ./seed_excess.sh                            # the two seed values
    python3 m1a_generate.py --endtime 1205 --threads 1 \
        --excess --hex-seed 5.754175400000 --oex-seed 17.857484000000
    ./Allrun                                            # every run, in order
    ./Allrun level3                                     # or one run
    python3 post.py                                     # metrics, results.csv
    python3 plot.py                                     # png and pdf

`run_chain.sh <run> ...` runs a subset one after another with a smoke test of
10 s of simulated time before each full run, one retry per stage, and a dated
line appended to `PROGRESS.md`. Two chains were used for this family, which is
the two concurrent solver cases the shared machine allows.

Each run's own `Allrun` begins with `./Allclean`, so a run reproduces from
scratch: OpenFOAM's `runApplication` skips a step whose log already exists, and
without the clean a partial previous run would be carried silently into the
next.

## Results

All rates are the slope of the plate-averaged areal deposit between the window
endpoints, 605 and 1205 s, from `post.py` reading each run's
`postProcessing/fluid/calciteIntegral` output; the table is `results.csv` and
the printed form is `post.out`.

### The mesh family, on the transported-excess basis

| Run | $\Delta y_1$ | Rate (kg/m²s) | µm/day | Linearity max/min | Peak position | $\Omega_{max}$ at the wall | Sherwood | Reacting cells | Wall $y^+$ mean, max |
|---|---|---|---|---|---|---|---|---|---|
| `level1` | 32.9214 µm | 3.096876e-07 | 9.8734 | 1.000110 | 173.08 mm | 16.495 | 696.1 | 100 | 0.397, 1.187 |
| `level2` | 17.0824 µm | 2.876368e-07 | 9.1704 | 1.000030 | 138.67 mm | 16.128 | 655.5 | 100 | 0.207, 0.622 |
| `level3` | 8.6954 µm | 2.839627e-07 | 9.0533 | 1.000007 | 142.97 mm | 15.827 | 639.2 | 100 | 0.105, 0.318 |

| Pair | Ratio in $\Delta y_1$ | Rate change | On $A_r$ (x4.6) | Profile relative $L_2$ | Peak shift |
|---|---|---|---|---|---|
| level1 to level2 | 1.9272 | -7.120 % | -32.81 % | 8.751 % | -34.400 mm |
| level2 to level3 | 1.9645 | **-1.277 %** | -5.89 % | **2.056 %** | +4.300 mm |

Observed order on the one available triplet, by the unequal-ratio formula:
**p = 2.7468**. That lies outside 1 to 2, so no Richardson extrapolation and no
Grid Convergence Index is quoted, which is the rule the specification fixed
before the numbers existed.

### The Reynolds pair, and AC5

The same two mesh levels at $Re = 12000$, differing from their $Re = 6000$
counterparts only in the inlet $U$, $k$ and $\omega$ of `changeDictionaryDict`.
`re12000_level3` was run twice: the first run finished on 2 September and its
outputs were lost with the worktree that held them before `post.py` had read
them, so it was re-run from the committed case on 3 September. The
`re12000_level2` rate below is carried at the five figures ADR-085 records,
which is all that survived of that run.

| Run | $\Delta y_1$ | Rate (kg/m²s) | µm/day | Linearity max/min | Peak position | $\Omega_{max}$ at the wall | Sherwood | Wall $T$ mean, max |
|---|---|---|---|---|---|---|---|---|
| `re12000_level2` | 17.0824 µm | 1.0396e-07 | 3.3141 | — | — | — | — | — |
| `re12000_level3` | 8.6954 µm | 9.983202e-08 | 3.1828 | 1.000498 | 213.93 mm | 15.789 | 773.6 | 60.347, 64.258 °C |

| Quantity | level2 | level3 | Change |
|---|---|---|---|
| Rate at $Re = 12000$ | 1.0396e-07 | 9.983202e-08 | **-3.971 %** |
| Rate at $Re = 6000$ | 2.876368e-07 | 2.839627e-07 | -1.277 % |
| Reynolds ratio $\dot m(12000)/\dot m(6000)$ | 0.36143 | 0.35157 | **-2.728 %** |

**AC5 passes.** The Reynolds ratio moves 2.73 % between the two finest levels,
inside the 5 % tolerance. The pure-Arrhenius factor is the same at both levels
because the wall temperatures are set by the flow and the fixed heat flux and
not by the mesh, so it cancels in the level-to-level comparison and the number
above is the mesh sensitivity of the transport damping itself.

The $Re = 12000$ rate is three times more mesh-sensitive than the $Re = 6000$
rate, 3.97 % against 1.28 %. The thinner thermal and concentration layers of the
faster flow are resolved by fewer cells at a given wall-normal distribution, so
the coarser level is further from its own asymptote there. The band this study
reports for the anchor, 1.3 % on the rate, is therefore a band for the anchor's
own operating point and not for the whole $Re$ sweep.

### Scheme A/B, depth line, repeat

| Comparison | Result |
|---|---|
| `Gauss limitedLinear 1` against `Gauss linearUpwind default` at level2 | 2.876368e-07 against 2.872693e-07, **-0.128 %** |
| `chemistryDepth` 34.16 / 57 / 114 / 228 µm at level2 | 2.876351e-07 / 2.876352e-07 / 2.876368e-07 / 2.876384e-07, a spread of **11 parts per million** across a factor of 6.7 |
| `repeat_level1` against `level1`, nothing changed | 3.09687594e-07 against 3.09687594e-07, **0.000000 %** |

### The two bases

The family was run first with the ADR-018 water-inventory reset active and then
on the transported-excess formulation. The reset-on numbers are in
`results_reset_on.csv` and `post_reset_on.out` and are the record of an
artefact, not a result.

| | Reset on | Transported excess |
|---|---|---|
| `level1` rate | 2.417312e-09 kg/m²s | 3.096876e-07 kg/m²s |
| `level1` in µm/day | 0.0771 | 9.8734 |
| Reacting wall cells | 21 of 100 | 100 of 100 |
| Deposit peak | 5.4 mm | 173.1 mm |
| level1 to level2 | -13.208 % | -7.120 % |
| Scheme A/B | -2.294 % | -0.128 % |
| Depth line, $2\Delta y_1$ against 114 µm | +47.25 % | -0.0006 % |

### The two levels that do not run

`level4b` at 5.83 µm and `level4` at 4.46 µm both fail in the flow-development
phase, on either basis. At 4.46 µm the GAMG solve on `p_rgh` reaches its shipped
iteration limit of 200 and stops at a residual of 0.057, the time-step
continuity error reaches 0.18, and PhreeqcRM then cannot speciate cell 699 at
t = 0.35 s ("Activity of water has not converged", residual 0.359). Setting
$A_r$ = 0 through development fails identically, so the reaction is not the
cause. Raising the limit to 2000 is not enough; PCG with DIC gives a floating
point exception at t = 0.37 s; a development step of 5e-4 s does fix the
pressure solve, with zero hits of the limit, but costs ten hours. At 5.83 µm the
run reaches t = 0.825 s and then takes a floating point exception. level3, at
8.70 µm, reaches the shipped limit on 609 occasions and still recovers to a
final continuity error of 1.5e-11. The boundary therefore lies between 8.70 and
5.83 µm, and the mechanism is the impulsive start from a zero velocity field on
cells of aspect ratio 247, 369 and 482. Phase 2 runs `frozenFlow` and solves no
pressure equation at all, so none of this touches the production phase.

![M1a mesh study](m1a_mesh_study.png)

*Figure. (a) the plate-averaged rate against the first cell height, (b) the
wall-row deposit profile at each level, (c) the reactive-zone depth line at
level2. Made by `plot.py` from `results.csv` and `profiles.csv`.*

## Discussion

**What the study establishes.** Halving the anchor's own first cell changes its
plate-averaged deposition rate by 1.28 % and its wall-row deposit profile by
2.1 %. Through the sensitivity $\partial \ln \dot m_d / \partial \ln A_r$ = 0.217
that is 5.9 % on $A_r$. This is the numerical uncertainty band the study exists
to produce, and it is a band, not a convergence index: the observed order is
2.75, outside the range in which an index means anything, because the coarsest
level is not a refinement of the same problem. Its reactive zone holds three
cells against ten at the finest, its zone outer face is 17.7 % deeper than the
fixed depth intends, its wall $y^+$ reaches 1.19, and its deposit peak sits 34 mm
downstream of the other two.

**What it does not establish.** It bounds wall-normal discretisation error only.
The axial mesh is held at 100 cells over 215 mm throughout, which makes the
wall-row comparison exact and leaves axial error unmeasured. It says nothing
about whether the closure is right; a mesh-independent answer can still be the
wrong answer, and ADR-067's 0.315 agreement against the source is not something
this study can move.

**The peak-shift criterion cannot be met by this axial mesh.** The 4.30 mm shift
between level2 and level3 is two axial cells, on a broad maximum in the last
third of a plate where the profile is nearly flat, and the 2 mm tolerance is
finer than the 2.15 mm cell. The criterion needs restating against the axial
resolution before it can be applied.

**Two findings of the first run were artefacts of the water inventory.** On the
reset basis this family measured a 2.3 % convection-scheme bias and a 47 %
sensitivity to the reactive-zone depth. On the transported-excess basis the same
two comparisons give 0.13 % and 11 parts per million. The reset removes a fixed
fraction of each cell's totals per chemistry call, so it acts on every cell of
the speciation zone and its effect scales with the number of those cells, which
is exactly what a depth line varies and what a mesh study varies. The depth
sensitivity ADR-056 recorded and could not explain is that sink, not the mesh.

**The anchor's own rate definition is safe only on long windows.**
`calciteMoles` starts at the kinetic reactant's initial charge,
$m_0 V_{wall row}$ = 3.676e-08 mol on the anchor mesh, which is proportional to
$\Delta y_1$. Forming the rate as the integral divided by elapsed time, as
`post_matched_window.py` does, adds that offset; it is 0.22 % of the anchor's own
18,000 s accumulation and would have been several times the signal on this
study's 600 s window. Every rate here is a slope between window endpoints.

## Status

Date 2026-09-02, AC5 added 2026-09-03. Branch `b01-m1a-mesh-study`, scaleFoam
master merged at `4e21150`; last commit touching `src/` at that point `16093ec`.
The `re12000_level3` re-run of 3 September was made on branch `ea147t-pair` with
the shared master build of 2 September 22:24, from master `6215c78`, whose
`src/` is unchanged from the build the rest of the family used.

| Criterion | Result | Verdict |
|---|---|---|
| AC1, plate-averaged rate, finest pair, within 2 % | -1.277 % | **PASS** |
| AC2, the same on $A_r$, reported | -5.89 % | Reported |
| AC3, wall-row profile relative $L_2$ within 5 % | 2.056 % | **PASS** |
| AC3b, peak location shift under 2 mm | +4.300 mm, two axial cells | **FAIL**, on a tolerance finer than one axial cell |
| AC4, observed order between 1 and 2 | 2.7468 | **FAIL**, no Grid Convergence Index quoted |
| AC5, transport damping between levels within 5 % | -2.728 % on the Reynolds ratio, 0.36143 at level2 against 0.35157 at level3 | **PASS** |
| AC6, scheme A/B at one level | -0.128 % against a 7.1 % mesh signal | **PASS** |
| AC7, depth line, four points | 11 parts per million across a factor of 6.7 | **PASS** |
| ADR-069 falsifier, rate changing more than about twice between levels | largest change 1.077 | **Did not fire** |

Open items:

1. The mesh family cannot be extended past 8.70 µm without rebuilding the
   anchor's flow-development phase. A developed velocity field written once and
   mapped onto each level would remove the impulsive start, cost one run rather
   than one per level, and make the two finer levels reachable.
2. Closed 2026-09-03. `re12000_level3` was re-run from the committed case after
   its first run's outputs were lost, and AC5 passes at -2.73 %. The Reynolds
   pair's own $E_a$ dependence is a separate question, answered in
   `../ea147t_pair`.
3. The peak-shift tolerance of 2 mm is finer than the 2.15 mm axial cell and
   needs restating against the axial resolution.

## Provenance

- Case family generated by `m1a_generate.py` from `../w03t_matched_window`;
  every dictionary difference from the anchor is made by that script and is
  listed in its docstring.
- Metrics and the observed order: `post.py`, reading each run's
  `postProcessing/fluid/calciteIntegral` and `postProcessing/fluid/wallArea`
  function-object output and the fluid fields `calciteMoles`, `Omega`, `C_Ca`,
  `precipitationRate`, `Cx` and `Cy` at the window endpoints. Writes
  `results.csv`, `profiles.csv` and `post.out`.
- Figure `m1a_mesh_study.png` and `.pdf`: `plot.py`, from `results.csv` and
  `profiles.csv`.
- Wall-adjacent cells are identified from `Cx` and `Cy`, written by
  `postProcess -func writeCellCentres` at the end of each run, not from an
  assumed cell ordering.
- Solver: a private snapshot of the shared master build, refreshed after master
  was merged into this branch at `4e21150` so that B-06 is available. The last
  commit touching `src/` at that point was `16093ec`.
- The `re12000_level3` re-run of 3 September: `results_re12000_level3.csv`,
  written by the same `post.py` reader set. `post.py`'s `ALL_RUNS` had listed
  `re12000_level4`, which was never run, and omitted `re12000_level3`, which
  was; corrected in the same pass, so a full re-run of the family now reports
  the run.
- Reset-on results: `results_reset_on.csv`, `profiles_reset_on.csv`,
  `post_reset_on.out`, `m1a_mesh_study_reset_on.png` and `.pdf`, all written by
  the same `post.py` and `plot.py` before the basis change.
- Seed values for `C_Hex` and `C_Oex`: `seed_excess.sh`, which runs one 1e-6 s
  pass with chemistry over the whole domain and the rate coefficient set to
  zero and reads back what PhreeqcRM produces.
- Branch `b01-m1a-mesh-study`.
