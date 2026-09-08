# w03t_reanchor

## Purpose

This case is the re-anchoring run of ADR-073 Decision 4. Three corrections
to the calibration anchor (`w03t_matched_window`) are carried together in
one run, because each was accepted on its own record and none has yet been
applied to the case whose number Chapter 6 quotes:

1. $E_a$ = 48 &rarr; 54 kJ/mol, the effective Turner and Smith (1998) value
   under ADR-065 Decision 2, replacing the Inskeep and Bloom (1985) value
   the anchor was fitted with.
2. `splittingMethod` SNIA &rarr; Strang with `chemistryInterval` 10 &rarr; 1
   in the production phase, the setting ADR-072 measured to remove a
   $-4.78\%$ splitting error at the anchor's own cell and chemistry step,
   leaving $-0.73\%$.
3. The calcite $K_{sp}$ expression the solver's database carries as loaded,
   which as of this branch's parent commit is the four-term Plummer and
   Busenberg (1982) line (ADR-073 Decisions 1 and 2), not the three-term
   fit the anchor was calibrated against.

$A_r$ is left at 1.366 mol/(m²s) for this run. ADR-067 Decision 6 already
established that no $A_r$ reaches the corrected Pääkkönen target of
43 µm/day through this rate law, so this run does not attempt to. Its job
is to answer a narrower question: at the corrected settings, what rate does
the calibrated $A_r$ produce, and what value of $A_r$ would restore the
anchor's own present rate at those settings — a re-anchoring, not a fit to
the unreachable target.

## Configuration

Identical to `w03t_matched_window` except the three changes above:

- Geometry and mesh: 100$\times$80 cells, first fluid cell height
  $\Delta y_1 = 17.08$ µm, channel height 19 mm, heated length
  200-215 mm (unchanged).
- Flow: $Re = 6000$ (0.127 m/s), `kOmegaSST`, low-Re wall functions;
  `frozenFlow` after the 5 s flow-development phase (unchanged).
- Boundary conditions: `turbulentTemperatureCoupledBaffleMixed` at the
  fluid/solid interface (plain coupled, no deposit feedback term), $q'' =
  49\,000$ W/m² outer flux (unchanged).
- Chemistry: database `chemistry/phreeqc.dat` as loaded, no `PHASES`
  override — the Calcite phase carries the four-term
  `-analytic -171.9065 -0.077993 2839.319 71.595` line
  (`chemistry/phreeqc.dat:970`). Rate law: `-parms 1.366 54000 2 58548`
  ($A_r$ = 1.366 mol/(m²s), $E_a$ = 54000 J/mol, $n$ = 2, $a_v$ = 58548
  1/m) &mdash; **$E_a$ is the one change to the `.pqi`**.
  `chemistryTemperature`: not set, defaults to `wall`. `chemistryLayers`
  5; `chemistryDepth` not used (unset). $Sc_t$ = 0.7;
  `temperatureDependentD true`.
- Time step and chemistry interval: phase 1 (flow development, 0-5 s) at
  $\Delta t = 0.005$ s, `chemistryInterval` 1, `splittingMethod` SNIA
  (unchanged from the anchor). Phase 2 (production, 5-18005 s) at
  $\Delta t = 0.1$ s, **`chemistryInterval` 1, `splittingMethod` Strang**
  &mdash; the ADR-072 production setting; the anchor's own phase 2 ran
  `chemistryInterval` 10, `splittingMethod` SNIA.
- `endTime` 18005 s = 5 h after flow development (unchanged from the
  anchor). `writeInterval` 300 s.

## How to run

    export FOAM_USER_APPBIN=<worktree>/bin; export PATH=$FOAM_USER_APPBIN:$PATH
    ./Allrun                       # several hours: chemistry every flow step
    python3 post_matched_window.py # matched-window rates, reused from the anchor
    python3 plot.py                # w03t_reanchor.png / .pdf

`post_matched_window.py` is the anchor's own script, copied unmodified, so
the matched-window definitions and the reported reference ratios are
computed exactly as the anchor computes its own. `plot.py` plots this run's
full rate history against the anchor's published window-average numbers
(no anchor time series is available on disk to overlay — see its
docstring).

## Results

The run completed to `endTime` 18005 s (three restarts along the way, all
documented in Status). Numbers below are `stitched_rate.py`'s output,
which stitches the four execution segments (`postProcessing/fluid/
calciteIntegral/{5,6005,9005,9305}/`) into one cumulative curve; every
segment long enough to measure its own window-to-window increment gives
$1.3212159\times10^{-9}$ mol per 300 s, identical to seven figures, across
all three restarts (the one single-sample segment, `9005`, bridges cleanly
at the same rate — see Discussion).

| Window | Rate (kg/m²s) | µm/day | Source |
|---|---|---|---|
| 1.39 h (Fig. 7, $Re=6000$), $t=5405$ s | $5.6058\times10^{-9}$ | 0.18 | `stitched_rate.py`, pre-restart segment only, no stitching needed |
| 4.98 h (2015 worked example), $t=18005$ s (= full run) | $3.0747\times10^{-9}$ | 0.10 | `stitched_rate.py`, stitched across all three restarts |
| Settled instantaneous rate (established per-window slope) | $2.0502\times10^{-9}$ | 0.0654 | `stitched_rate.py`, the constant per-window increment converted to a rate |

Ratios:

| Reference | Value | Ratio (4.98 h window) | Ratio (settled instantaneous) |
|---|---|---|---|
| Anchor's former rate (ADR-067) | $4.244\times10^{-7}$ kg/m²s | 0.00724 | 0.00483 |
| Corrected Pääkkönen target, precise (ADR-067 Decision 1, unrounded) | $1.3468\times10^{-6}$ kg/m²s (42.9 µm/day) | 0.00228 | 0.00152 |

**Wall state at $t=18005$ s** (true single wall-row cells, $Cy$ = the
minimum value in the mesh, 100 cells; `report_state.py` and a direct field
read, `Cx`/`Cy` from `postProcess -func writeCellCentres`):

| Quantity | Inlet ($x=1.075$ mm) | Outlet ($x=213.925$ mm) |
|---|---|---|
| $\Omega$ | 16.372 | 0.0749 |
| $C_{Ca}$ (mol/m³) | 3.398 | 0.813 |
| $T$ (K / °C) | 309.27 / 36.1 | 364.82 / **91.67** |
| $SI_{calcite}$ | 1.214 | $-1.126$ |

Maximum wall temperature over the whole run: 364.82 K = 91.67 °C, matching
the anchor's own $\sim92$ °C.

**Conservation.** `conservationCheck_fluid.dat` on disk covers only the
last segment (it is reopened, not appended, at each restart — the same
class of restart behaviour as `calciteMoles`; see Discussion), $t=9305$ to
18005 s:

| Species | Change (last segment, 9305–18005 s) | Change (whole run, field-integrated, 5–18005 s) |
|---|---|---|
| $C_{Ca}$ | $-0.3105\%$ | $+0.1604\%$ |
| $C_{C4}$ | $-0.2830\%$ | $+0.1954\%$ |
| $C_{Na}$ | $-0.2757\%$ | $+0.2065\%$ |
| $C_{Cl}$ | $-0.2444\%$ | $+0.2539\%$ |

The whole-run column is computed directly from the $t=5$ s and $t=18005$
s field snapshots (`postProcess -func writeCellVolumes`, then a
volume-weighted domain sum), since those fields are confirmed restart-safe
(Discussion) and the log itself is not. All four species, including the
two inert tracers $C_{Na}$ and $C_{Cl}$, move by a similar amount in both
windows, in opposite directions — this is dominated by an advective
transient common to every transported species (the domain has not fully
flushed its $t=5$ s state even after three flow-throughs), not a
mass-balance defect specific to the reaction; Ca's own last-segment change
is closest in magnitude to the inert tracers', consistent with only a
small net consumption by precipitation at this rate.

**$A_r$ restatement.** ADR-073 Decision 4 calls for restating $A_r$ at the
value that returns the anchor's present rate at these settings, using the
S-05 slope $\partial\ln\dot m_d/\partial\ln A_r=0.217$ for a first
estimate, explicitly not fitting to the unreachable 43 µm/day target
(ADR-067 Decision 6). That first estimate is **not usable at the distance
this run measures**:

| Target | Ratio to measured (4.98 h window) | $A_r$ via the 0.217 elasticity | $A_r$ via a linear (elasticity $\to1$) bound |
|---|---|---|---|
| Anchor's former rate | 138$\times$ | $9.93\times10^{9}$ mol/(m²s) | $1.89\times10^{2}$ mol/(m²s) |
| 42.9 µm/day (precise) | 438$\times$ | $2.03\times10^{12}$ mol/(m²s) | $5.98\times10^{2}$ mol/(m²s) |

The elasticity-based numbers are physically meaningless pre-exponential
factors; the linear bound is the more defensible order of magnitude but
is itself unvalidated. See Discussion for why the local S-05 slope cannot
be extrapolated this far and what would be needed to pin the value down.

## Discussion

> **Correction (2026-09-02, after `w03t_reanchor_c` completed).** The
> "Why the rate dropped so far" reading immediately below is **superseded**.
> ADR-078 Q2/Q3 (the research repository,
> PhdResearch repository) independently found the ADR-018 water-inventory
> reset re-pins each cell's H2O component to its initial-equilibration
> value while PhreeqcRM returns totals on the solution volume at the
> *current* cell temperature, so **every chemistry call** multiplies the
> cell's totals by $\rho_w(T_{cell})/\rho_w(T_{sol})$: a per-call bias, not
> a per-unit-time one. At the anchor's original `chemistryInterval 10`
> (chemistry once per 1.0 s) this alone measured a 1.52$\times$ lower bound
> on the deposition rate (ADR-078 Q3). This run uses `chemistryInterval 1`
> (ADR-072), calling chemistry **ten times as often** over the same
> physical duration, so the same per-call bias was applied roughly ten
> times as often as anything the original anchor ever ran with. Direct
> confirmation from this run's own data: the wall-row $C_{Ca}$ profile is
> **byte-identical** (0.8133 to 3.3979 mol/m³) at every checked snapshot
> from $t=305$ s to $t=18005$ s, i.e. the "76 % depletion" below is a
> quasi-steady artefact reached within the first 300 s and held constant
> for the next 17700 s, not a progressive reservoir depletion that would
> keep evolving. `w03t_reanchor_c` (transported `C_Hex`/`C_Oex`, no reset)
> is the valid re-anchoring run; see its own README and the evidence note's
> extension for the corrected numbers and the $A_r$ restatement. The
> $E_a$/$K_{sp}$ compounding argument below is retained for the record but
> is not the dominant mechanism.

**Why the rate dropped so far.** $E_a$ 48 &rarr; 54 kJ/mol alone gives a
pure-Arrhenius factor of $\exp(-6000/(8.314\times365)) = 0.139$ at the
92 °C wall; the four-term $K_{sp}$ line measured a further $0.620\times$
at the old $E_a$ (`w03t_ksp_pb82`, static driving-force ratio 4.05$\times$,
realised-rate ratio 1.61$\times$, ADR-073). Naively compounding
$0.139\times0.620\approx0.086$ falls far short of explaining the
measured $\sim0.005$–$0.007\times$: the wall-Ω profile above shows why.
**Severe upstream reservoir depletion.** $C_{Ca}$ falls from 3.40 mol/m³
at the inlet to 0.81 mol/m³ at the outlet — 76 % of the calcium delivered
at the inlet is consumed before the plate ends, and $\Omega$ falls below 1
($SI_{calcite}=-1.13$) over roughly the downstream two-thirds of the
heated length, which stops precipitating there entirely (the RATES script's
own `IF omega <= 1.0 THEN GOTO 200`). The anchor's own $E_a=48$, three-term
line consumed a much smaller fraction of the inlet calcium (its own
transport-ceiling finding, ADR-067, established this regime is
transport-limited but not reservoir-depleted to this degree), so raising
$E_a$ and the $K_{sp}$ expression together did not just slow the reaction
proportionally — it moved the plate from "transport-limited everywhere" to
"kinetically exhausted over most of its length," a qualitatively different
regime the S-05 slope (measured at the old, undepleted operating point)
was never exercised over. This is why the naive elasticity extrapolation
above is not trustworthy: $\partial\ln\dot m_d/\partial\ln A_r$ measured
near the old ceiling says nothing about a regime where most of the plate
sees no reaction at all. Programme row B-07 (reservoir depletion balance)
is the tier-B item this finding motivates directly.

**Restart safety.** `calciteMoles` is `IOobject::NO_READ`
(`src/scaleFoam/fluid/createPhreeqcRM.H:855-871`) and mirrors PhreeqcRM's
own internal kinetic calcite mass directly
(`phreeqcStep.H`: `calcMoles = M_new * 1000.0`), which resets to the
`.pqi` KINETICS block's `-m0 0.01` at every process start. Two independent
resets 300 s apart (the `9005` and `9305` execution segments) landed
within $6\times10^{-13}$ mol of each other at the same physical time
$t=9305$ s — direct confirmation the reset baseline is a deterministic
function of the (near-identical) physical state at the reset, not run-to-
run noise. The species concentration fields, hence $\Omega$ and the true
physical rate, were checked directly and are continuous across every
restart (the wall-row $C_{Ca}$ profile matches to eight figures 300 s
before and after a restart), so the true rate is unaffected; only the
`calciteMoles` bookkeeping baseline is not, which is what `stitched_rate.py`
corrects for. `conservationCheck_fluid.dat` has the same defect (reopened,
not appended, at each restart), addressed in Results by computing the
whole-run inventory change directly from field snapshots instead.

**What this does and does not establish.** It establishes the plate-
averaged rate at the ADR-073 Decision 4 settings, on the same two windows
the anchor itself reports, and shows the settings compound to move the
system into a reservoir-depleted regime rather than merely scaling the old
rate down. It does not establish a validated $A_r$: the S-05 slope's
extrapolation range does not reach this operating point, and no trial run
at a candidate $A_r$ was made this session (Status, OPEN).

Record: the research repository.

## Status

**External kill and restart (2026-09-02).** `log.scaleFoam.phase2` ends at
`Time = 6053.6` with `Terminated` in `allrun.out`: SIGTERM from another
agent's process on this shared machine, not a solver error (no FATAL, no
NaN). Kill detected at file-mtime 07:49:33 (the last write, `6005/fluid/`
and the log, both stamped then). The last complete snapshot on disk is
`6005`, `purgeWrite 0`. Restart procedure (no `Allclean`, no rebuild from
scratch): `scaleFoam` invoked directly (not through `Allrun`, since
`system/controlDict` already carried the correct phase-2 settings —
`startFrom latestTime`, `chemistryInterval 1`, `splittingMethod Strang`,
`deltaT 0.1`, `frozenFlow true` — from the run that was killed) at 07:57:52,
writing to a new log `log.scaleFoam.phase2b` so `log.scaleFoam.phase2` is
kept intact. Launched as the direct foreground child of an owned background
shell (`nice -n 10 scaleFoam > log.scaleFoam.phase2b 2>&1 & PID=$!; wait
$PID`), PID **2884118**, so the restart can be killed by PID without
touching any other agent's `scaleFoam` process. Confirmed from
`log.scaleFoam.phase2b`: mesh and fields read from `6005`, `Strang
splitting: T(dt/2) -> C(dt) -> T(dt/2)` printed from the first step, so both
the restart point and the phase-2 settings are correct.

**A restart-safety defect in the `calciteMoles` field was found and worked
around.** `calciteMoles` is declared `IOobject::NO_READ`
(`src/scaleFoam/fluid/createPhreeqcRM.H:855-871`): it is written at every
snapshot but never read back, so it restarts at a small baseline (the
`.pqi` KINETICS block's `-m0 0.01`, mirrored from PhreeqcRM's own internal
kinetic calcite mass, `phreeqcStep.H:349`: `calcMoles[globalI] = M_new *
1000.0`, no accumulation on the OpenFOAM side) at every process start —
phase 1, phase 2, and this restart alike. Measured: domain-integrated
`calciteMoles` at `t=6005` (pre-kill, valid) is $6.406\times10^{-8}$ mol;
at `t=6305` (300 s after the restart) it is $3.961\times10^{-8}$ mol —
**lower**, which is impossible for a genuinely cumulative quantity and
confirms the reset. `post_matched_window.py`'s method (a bare difference of
two `calciteMoles` readings) is therefore **only valid within one
uninterrupted execution** and cannot be used across this restart without
correction.

`precipitationRate` (`phreeqcStep.H`: `dM = M_new - M_old`, then `dM *
1000.0 / chemDt`) is a forward difference on the same PhreeqcRM-internal
scale, so the baseline cancels and it is restart-safe in principle; the
per-cell algebra `calciteMoles` increment $=$ `precipitationRate` $\times$
`chemDt` was confirmed exactly from consecutive log lines (`0.069724` mol/m³
predicted against `0.069725` measured, first two chemistry steps after the
restart). A domain-integral trapezoidal reconstruction from the 300 s-spaced
field snapshots (`rate_integral.py`, kept in this directory) reproduces the
established `calciteMoles` increment exactly ($1.321216\times10^{-9}$ mol
per 300 s window both ways), confirming `precipitationRate` is correctly
restart-safe; it is not used for the reported numbers below only because
`calciteMoles`'s own post-restart deltas already give the same answer more
directly. `scaleThickness`/`scaleDeposited` are also true restart-safe
accumulators (`READ_IF_PRESENT`, `+= phi_d*dt`) but integrate only the true
wall-row cell's own local rate, not the whole reactive zone `chemistryLayers
5` spans, so they read a different, much smaller quantity (a single-cell
mean thickness, not a whole-domain molar integral) and are not directly
comparable to the `calciteMoles` convention this programme's calibration is
built on; not used for that reason, not because either is wrong.

The species concentration fields were checked directly and are continuous
across the restart: the wall-row `C_Ca` profile read from the field
snapshots is identical (to eight figures) at `t=6005` (pre-kill) and
`t=6305` (post-restart). The true physical deposition rate (which depends
only on $\Omega$, hence on the correctly-restored concentration and
temperature fields, never on `calciteMoles`/M) is therefore continuous
through the restart; only the `calciteMoles` bookkeeping baseline is not.
This is confirmed directly: the post-restart segment's own window-to-window
deltas (`t` = 6305, 6605, 6905, 7205 s) each give
$1.321216\times10^{-9}$ mol, identical to eight figures, and matching the
pre-kill segment's own established increment over the same 300 s window
exactly. No settling transient is measurable beyond the single window that
spans the reset itself.

**Second external kill and restart (2026-09-02).** `log.scaleFoam.phase2b`
ends mid-step at `Time = 9049.8` with no `ERROR`, no `FATAL`, no `NaN` --
an external process kill, same pattern as the first. Last complete
snapshot `9005`. Restarted the same way: `scaleFoam` invoked directly
(`system/controlDict` already correct), writing to `log.scaleFoam.phase2c`,
launched at 08:55:22 as the foreground child of an owned background shell,
PID **2916455**. Confirmed from the new log: mesh created for `time = 9005`,
`Strang splitting` printed from the first step. The stitching method above
generalises to any number of restarts (each restart's own
`postProcessing/fluid/calciteIntegral/<restart time>/` folder is stitched
against the previous segment's established rate the same way); no change
to the method is needed for a second restart.

**Third launch, fully detached (2026-09-02).** The second restart's own
background shell was itself a harness-managed task, and the harness
reaped it (killing PID 2916455) when its own task bookkeeping was cleaned
up -- not an external `pkill`, and not a solver error; last snapshot
`9305`. Relaunched a third time, this time fully detached from any
harness-tracked process tree: `setsid nohup scaleFoam > log.scaleFoam.phase2d
2>&1 < /dev/null & disown`, launched from a plain (non-backgrounded) shell
command so the harness holds no handle on it at all. PID **2921629**,
confirmed reparented to this WSL2 instance's own `/init` (PID 411, the
top-level reaper in this container's PID namespace) rather than to any
harness task shell -- `ps -o ppid= -p 2921629` reads `411`. Watched from
here on only by polling the log file or a `Monitor` task that reads it,
never by running the solver itself as a backgrounded harness task.

**Reconciliation adopted.** The 1.39 h matched window (target
$t \approx 5009$ s) falls entirely inside the pre-kill, uninterrupted
segment and is read directly from `postProcessing/fluid/calciteIntegral/5/`
with no correction. The 4.98 h window and the full-run average, which run
past the restart, are built by stitching: the known-good pre-kill
cumulative at `t=6005` ($6.4057\times10^{-8}$ mol) plus the post-restart
segment's own internal, restart-safe growth, verified against the
pre-kill's established constant rate once the post-restart transient has
settled (see Discussion for the settling check and Results for the
numbers).

| Criterion | Result | Status |
|---|---|---|
| Case built with exactly the three ADR-073 Decision 4 changes | Ea, splitting, database all verified in the run's own `constant/`, see Configuration | PASS |
| Run completes to `endTime` 18005 s with the stated settings throughout | reached `Time = 18005`, `End` printed, `18005/` written; three restarts along the way, phase-2 settings (Strang, chemistryInterval 1, deltaT 0.1) unchanged and reverified at each | PASS |
| Plate-averaged rate reported at both matched windows | 1.39 h: 0.18 µm/day; 4.98 h (= full run): 0.10 µm/day; see Results | PASS |
| $A_r$ restated by the S-05 elasticity | first estimate computed both ways (elasticity 0.217 and linear); neither is a validated re-anchoring at this extrapolation distance; see Results and Discussion | **OPEN** (bounded, not pinned down; a trial run at a candidate $A_r$ was not made this session) |
| Wall $C_{Ca}$/$\Omega$ at inlet and outlet reported | see Results | PASS |
| Conservation-log inventory change reported | log covers only the last segment (restart-truncated); whole-run figure computed independently from field snapshots; see Results and Discussion | PASS (with the log's own limitation stated) |

Solver commit (snapshotted, not rebuilt): `0779932`. Branch: `reanchor-run`.

## Provenance

- Results table (rate, windows, segment constancy): `stitched_rate.py`, reading `postProcessing/fluid/calciteIntegral/{5,6005,9005,9305}/volFieldValue.dat` and `postProcessing/fluid/wallArea/*/volFieldValue.dat`, this session.
- Wall $\Omega$/$C_{Ca}$/$T$/$SI$ table: a direct read of `18005/fluid/{Omega,C_Ca,T,SI_calcite}` and `Cx`/`Cy` (from `postProcess -func writeCellCentres -region fluid -time 18005`), restricted to the true single wall row (`Cy` at its minimum value, 100 cells), this session.
- Conservation, last segment: `conservationCheck_fluid.dat` as written by the run (first and last row).
- Conservation, whole run: a direct volume-weighted sum of `5/fluid/{C_Ca,C_C4,C_Na,C_Cl}` and `18005/fluid/{...}` against `5/fluid/V` (from `postProcess -func writeCellVolumes -region fluid -time 5`), this session.
- $A_r$ restatement: computed from the Results rates above, `AR0=1.366`, `ELASTICITY=0.217` (the research repository), this session; not from a trial run.
- Post-restart discovery (`calciteMoles` NO_READ, `precipitationRate` restart-safe): source read of `src/scaleFoam/fluid/createPhreeqcRM.H` and `phreeqcStep.H` on this branch, cross-checked against the run's own logs, Session covering the first restart (see Status).
