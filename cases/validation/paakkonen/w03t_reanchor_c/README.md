# w03t_reanchor_c

## Purpose

This case is `w03t_reanchor` (the ADR-073 Decision 4 re-anchoring run) with
exactly one further change: the ADR-018 water-inventory reset is replaced
by two transported species, `C_Hex` and `C_Oex`, mapped to PhreeqcRM's own
H and O components (programme row B-06,
the research repository). It answers what the
reset costs at the anchor's own conditions (92 °C wall, the full 18005 s
window), to compare against V-18 Q3's lower bound of 1.52$\times$, measured
so far only at 90 °C in an isothermal verification case
(`cases/verification/v12_surface_reaction_90C` configuration c, the working
pattern this case follows).

## Configuration

Identical to `w03t_reanchor` except the one change:

- Geometry and mesh: 100$\times$80 cells, first fluid cell height
  $\Delta y_1 = 17.08$ µm, channel height 19 mm, heated length
  200-215 mm (unchanged).
- Flow: $Re = 6000$ (0.127 m/s), `kOmegaSST`, low-Re wall functions;
  `frozenFlow` after the 5 s flow-development phase (unchanged).
- Boundary conditions: `turbulentTemperatureCoupledBaffleMixed` at the
  fluid/solid interface (plain coupled, no deposit feedback term), $q'' =
  49\,000$ W/m² outer flux (unchanged).
- Chemistry: database `chemistry/phreeqc.dat` as loaded, four-term Calcite
  line (unchanged). Rate law: `-parms 1.366 54000 2 58548` ($A_r$ = 1.366
  mol/(m²s), $E_a$ = 54000 J/mol, $n$ = 2, $a_v$ = 58548 1/m), unchanged
  from `w03t_reanchor`. `chemistryLayers` 5; $Sc_t$ = 0.7;
  `temperatureDependentD true` (all unchanged).
- **Species: `(C_Ca C_C4 C_Na C_Cl C_Hex C_Oex)`**, the one addition.
  `C_Hex`/`C_Oex` map to PhreeqcRM's own `H`/`O` components
  (`phreeqcName H`/`O`), diffusivity $2.3\times10^{-9}$ m²/s (water
  self-diffusion at 298.15 K, an assumption, spec A1), scaled by the same
  `temperatureDependentD` factor as every other species.
  `phreeqcRebalanceFraction 0` stated explicitly (unchanged behaviour from
  `w03t_reanchor`'s default, stated here because B-06's spec calls for it
  explicitly). Declaring `C_Hex`/`C_Oex` makes `createPhreeqcRM.H` derive
  `transportedExcessHO = true` from the species list and skip the ADR-018
  reset entirely for this region, regardless of `kineticsWallOnly` (which
  keeps its unchanged meaning of selecting the KINETICS zone only,
  architecture review F-11).
- **Initial and inlet condition for `C_Hex`/`C_Oex`: 5.6838981 and
  17.649143 mol/m³**, PhreeqcRM's own initial equilibration of this case's
  `SOLUTION 0`/`SOLUTION 1` (identical composition, pH 8.0, Ca 3.40,
  C(4) 5.95, Na 5.95, Cl 6.80 mmol/kgw at 30 °C), read from the
  `C_Hex: initial range [...]`/`C_Oex: initial range [...]` upper bound
  `createPhreeqcRM.H` prints at solver start, from a short (20 s,
  mesh-and-chemistry-setup-only) diagnostic invocation of this case's own
  configuration, not carried from `v12_surface_reaction_90C`'s different
  water chemistry. `0.orig/C_Hex`, `0.orig/C_Oex` and the
  `changeDictionaryDict` inlet `fixedValue` both use this value; the
  reactive-zone (wall-row) cells are re-populated from the same
  equilibration at solver start regardless, by the existing, species-generic
  code path (`createPhreeqcRM.H:839-858`) that also seeds Ca/C(4)/Na/Cl.
- Time step and chemistry interval: phase 1 (flow development, 0-5 s) at
  $\Delta t = 0.005$ s, `chemistryInterval` 1, `splittingMethod` SNIA.
  Phase 2 (production, 5-18005 s) at $\Delta t = 0.1$ s, `chemistryInterval`
  1, `splittingMethod` Strang (all unchanged from `w03t_reanchor`).
- `endTime` 18005 s, `writeInterval` 300 s (unchanged).

## How to run

    export FOAM_USER_APPBIN=<worktree>/bin; export PATH=$FOAM_USER_APPBIN:$PATH
    ./Allrun                       # several hours: chemistry every flow step
    python3 post_matched_window.py # matched-window rates, reused from the anchor
    python3 plot.py                # w03t_reanchor_c.png / .pdf

`post_matched_window.py` is the anchor's own script, copied unmodified
(the `calciteMoles`/`volIntegrate` convention is unaffected by the extra
transported species). This case has not been run to completion as of this
commit; see Status.

## Results

The run completed to `endTime` 18005 s in a single, uninterrupted
execution (no restart: `postProcessing/fluid/calciteIntegral/` has only
the phase-1 `0/` folder and the phase-2 `5/` folder, so `calciteMoles`'s
restart-reset defect found in `w03t_reanchor` does not apply here and
`post_matched_window.py`'s raw output is directly valid).

| Window | Rate (kg/m²s) | µm/day | $t$ |
|---|---|---|---|
| 1.39 h (Fig. 7, $Re=6000$) | $2.899\times10^{-7}$ | 9.24 | 5105 s |
| 4.98 h (2015 worked example) | $2.881\times10^{-7}$ | 9.18 | 18005 s (= full run) |

Ratios: to the anchor's former rate ($4.244\times10^{-7}$ kg/m²s, ADR-067),
**0.679** (4.98 h) / **0.683** (1.39 h); to the corrected Pääkkönen target
stated to full precision ($1.3468\times10^{-6}$ kg/m²s, 42.9 µm/day,
ADR-067 Decision 1 unrounded, not a fitting target), **0.214** / **0.215**.
This is 50-94$\times$ **higher** than `w03t_reanchor`'s own rate at
identical $E_a$, database and splitting settings (0.10-0.18 µm/day); see
Discussion for why.

**Constancy.** The instantaneous rate varies by only 0.09% over the whole
run (`post_matched_window.py`'s own check: max/min instantaneous rate
1.0009, first-interval to final-interval ratio 0.9991$\times$): a
noticeably cleaner constant-rate run than `w03t_reanchor`'s (which took
several hundred seconds to settle out of an early transient). Pääkkönen's
constant-rate assumption holds essentially from the start here.

**Wall state at $t=18005$ s** (true single wall-row cells, 100 cells):

| Quantity | Inlet ($x=1.075$ mm) | Outlet ($x=213.925$ mm) |
|---|---|---|
| $\Omega$ | 16.161 | **12.303** |
| $C_{Ca}$ (mol/m³) | 3.399 | **3.090** |
| $T$ (°C) | 36.1 | 91.67 |
| $SI_{calcite}$ | 1.208 | 1.090 |
| $C_{Hex}$ (mol/m³) | 5.697 | 5.124 |
| $C_{Oex}$ (mol/m³) | 17.654 | 16.929 |

$C_{Ca}$ falls only 9% inlet to outlet (3.399 to 3.090 mol/m³), and
$\Omega$ **stays supersaturated across the whole plate** (16.16 to 12.30),
never crossing 1. Maximum wall temperature: 364.82 K = 91.67 °C, matching
`w03t_reanchor`'s own wall temperature (the thermal boundary condition is
unchanged).

**Conservation** (`conservationCheck_fluid.dat`, single continuous
execution, $t=5.1$ to 18005 s, 180001 rows, no restart truncation):

| Species | Change over the whole run |
|---|---|
| $C_{Ca}$ | $-0.0311\%$ |
| $C_{C4}$ | $-0.0108\%$ |
| $C_{Na}$ | $+0.0086\%$ |
| $C_{Cl}$ | $+0.0088\%$ |
| $C_{Hex}$ | $-0.0572\%$ |
| $C_{Oex}$ | $-0.0200\%$ |

All six species stay within 0.06% over the whole run, an order of
magnitude tighter than `w03t_reanchor`'s whole-run figures (0.16-0.25%,
itself dominated by an advective transient there): consistent with a
well-behaved, quickly-settled run.

**$A_r$ restatement (ADR-073 Decision 4).** Using the 4.98 h window rate
and the S-05 elasticity ($\partial\ln\dot m_d/\partial\ln A_r=0.217$):
ratio to the anchor's former rate is **1.473$\times$** (far smaller than
`w03t_reanchor`'s 138$\times$, since this run already sits close to the
anchor's own rate), giving

$$A_r' = 1.366\times1.473^{1/0.217} = 8.14\ \mathrm{mol/(m^2\,s)}.$$

**This is stated with a caveat, not adopted.** The S-05 slope was measured
on the *old*, reset-based solver (`w03t_matched_window`'s own family);
this run has no reset at all (transported $C_{Hex}$/$C_{Oex}$ in its
place), so applying that elasticity here mixes two different chemistry
bases. The elasticity needs to be re-measured on this basis (an $A_r$
sweep under `transportedExcessHO`) before any restatement is adopted.
**$A_r$ remains stated at 1.366 mol/(m²s)** pending that re-measurement.

## Discussion

**Why this run's rate is 50-94$\times$ `w03t_reanchor`'s.** The two cases
differ by exactly one change: the ADR-018 water-inventory reset (present
in `w03t_reanchor`, absent here). The mechanism is established directly by
ADR-078 Q2/Q3 (the research repository,
PhdResearch repository), from an independent case, not inferred here: the
reset re-pins each cell's H2O component to its initial-equilibration value
while PhreeqcRM returns totals on the solution volume at the *current*
cell temperature, so **every chemistry call** multiplies the cell's
totals by $\rho_w(T_{cell})/\rho_w(T_{sol})$. This is a per-call bias, not
a per-unit-time one, and ADR-078 Q3 measured it costing a 1.52$\times$
lower bound on deposition rate at the anchor's *original*
`chemistryInterval 10`. `w03t_reanchor` runs `chemistryInterval 1`
(ADR-072), calling chemistry **ten times as often** over the same
duration, so the same per-call bias lands roughly ten times as often.
Confirmation from `w03t_reanchor`'s own data (its README, corrected):
its wall-row $C_{Ca}$ profile is byte-identical from $t=305$ s to
$t=18005$ s, the signature of a quasi-steady per-call sink in balance with
transport resupply reached within the first 300 s, not a progressive
reservoir depletion that would keep evolving over the remaining 17700 s.
This run's own supersaturated, only-9%-depleted wall row is the
reset-free comparison that isolates the effect.

**This run is the valid re-anchoring run (ADR-079 Decision 2).** It has no
water-inventory reset to bias it; `w03t_reanchor`'s number carries the
now-quantified per-call, per-`chemistryInterval` artefact described above
and is not a basis for $A_r$. This run's rate (0.679-0.683$\times$ the
anchor's former rate) is the number the $A_r$ restatement below uses.

**What this does and does not establish.** It establishes that the reset's
cost at the anchor's own wall temperature is large, not the few percent
B-06's isothermal test measured at a much smaller mismatch, and that this
(not primarily the $E_a$/$K_{sp}$ changes) is the dominant reason
`w03t_reanchor` showed severe reservoir depletion. It does not establish a
validated $A_r$: the 8.14 mol/(m²s) figure rests on an elasticity measured
on a different chemistry basis and is not adopted (Results). Programme row
B-06's own remaining open item, re-running the reset-affected production
cases on the transported basis, is now motivated more strongly by this
result than by the isothermal 90 °C test alone.

## Status

The case was built and verified: mesh, region split,
`changeDictionary` and the chemistry configuration all complete without
error; a 20 s diagnostic invocation confirmed `PhreeqcRM` initialization
succeeds with `C_Hex`/`C_Oex` declared and printed the initial
equilibration values used above, with no error or warning about the
species mapping or the reset being skipped. The case was then returned to
a pristine, unrun state before the production run.

**Production run launched 2026-09-02, after `w03t_reanchor` completed and
was post-processed**, per the coordinator's sequencing. Launched fully
detached from the start (`setsid nohup ./Allrun > allrun.out 2>&1 < /dev/null
& disown`, from a plain, non-backgrounded shell command, so no harness task
ever holds a handle on it): the `Allrun` wrapper is PID **3003742**,
confirmed reparented to this WSL2 instance's own `/init` (`ps -o ppid= -p
3003742` reads `411`); its `scaleFoam` child (phase 1 at launch) is PID
3003767. Built on a fresh private binary (`bin_190c33d/`, from merged
master `190c33d`), not the `bin/` snapshot `w03t_reanchor` used, so
neither run's binary is disturbed by the other. Watch by polling the log
or `ps`, never by re-running the solver as a backgrounded harness task.

| Criterion | Result | Status |
|---|---|---|
| Case built as `w03t_reanchor` plus exactly the one B-06 change | species list, diffusivity, initial/inlet values all verified above | PASS |
| PhreeqcRM accepts the configuration and skips the reset | 20 s diagnostic run, no error | PASS |
| Run completes to `endTime` 18005 s | reached `Time = 18005`, `End` printed, single uninterrupted execution (no restart) | PASS |
| Plate-averaged rate reported on the same window as `w03t_reanchor` | 9.24 µm/day (1.39 h), 9.18 µm/day (4.98 h); see Results | PASS |
| $A_r$ restated for this run and compared to `w03t_reanchor`'s | 8.14 mol/(m²s) via the 0.217 elasticity, stated with the reset-basis-mismatch caveat; $A_r$ left at 1.366 pending re-measurement | PASS (restated with caveat, not adopted) |
| Wall Ca and $\Omega$ at the first cell reported for both runs | inlet $\Omega=16.16$, $C_{Ca}=3.399$; outlet $\Omega=12.30$, $C_{Ca}=3.090$; see Results | PASS |

Solver commit: `190c33d` (merged to this branch; binary built fresh into
`bin_190c33d/`, not the `bin/` snapshot `w03t_reanchor` uses, so neither
run's binary changes under the other). Branch: `reanchor-run`. Wall clock:
21943 s (`allrun.out`).

## Provenance

- `0.orig/C_Hex`, `0.orig/C_Oex`, `system/fluid/changeDictionaryDict`: the
  5.6838981/17.649143 mol/m³ values come from this case's own 20 s
  diagnostic run (`createPhreeqcRM.H`'s initial-equilibration log), not
  from `v12_surface_reaction_90C` (different water chemistry, different
  values, 24.747/150.09).
- `Allrun`, `speciesProperties.base`, `system/fluid/{fvSchemes,fvSolution}`:
  adapted from `w03t_reanchor` (this commit's parent case) plus the
  `v12_surface_reaction_90C` configuration c pattern for the species
  declaration, diffusivity and scheme/solver entries.
- Results table (rate, windows, constancy): `post_matched_window.py`,
  reading `postProcessing/fluid/calciteIntegral/5/volFieldValue.dat`
  directly (no stitching needed, single execution), this session.
- Wall Omega/C_Ca/T/SI/C_Hex/C_Oex table: a direct read of
  `18005/fluid/{Omega,C_Ca,T,SI_calcite,C_Hex,C_Oex}` and `Cx`/`Cy` (from
  `postProcess -func writeCellCentres -region fluid -time 18005`),
  restricted to the true single wall row (`Cy` at its minimum value, 100
  cells), this session.
- Conservation: `conservationCheck_fluid.dat` first and last row, this
  session (single execution, no restart truncation).
- $A_r$ restatement: computed from the Results rate above,
  `AR0=1.366`, `ELASTICITY=0.217`
  (the research repository), this session; not
  from a trial run or a re-measured elasticity.
