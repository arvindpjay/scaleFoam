# w03t_ksp_pb82

## Purpose

Measures what the calcite $K_{sp}$ expression alone does to the
plate-averaged CaCO$_3$ deposition rate at the calibration anchor's own
conditions (programme row B-05). This case is `w03t_matched_window` with
exactly one change: the loaded database's three-term calcite `-analytic`
line (`chemistry/phreeqc.dat:970`) is overridden, through a `PHASES` block
in `w03_fouling.pqi`, with the four-term Plummer and Busenberg (1982)
expression that `project/EQUATIONS.md` §7 states. Every other setting —
$A_r$, $E_a$, $n$, the mesh, the turbulence model, the transport closure — is
byte-identical to the anchor, so the comparison isolates the $K_{sp}$
expression as the only difference. See
the research repository (dissertation
repository) for why the four-term line is the one the primary solubility
data supports, and `cases/sensitivity/s09_database_validation/` for that
residual analysis.

## Configuration

- Geometry and mesh: identical to `w03t_matched_window` — 100x80 cells,
  first fluid cell height $\Delta y_1 = 17.08$ µm, channel height 19 mm,
  heated length 200-215 mm.
- Flow: $Re = 6000$ (0.127 m/s), `kOmegaSST`, low-Re wall functions,
  `frozenFlow` after a 5 s flow-development phase.
- Boundary conditions: `turbulentTemperatureCoupledBaffleMixed` at the
  fluid/solid interface (plain coupled, no deposit feedback term), $q'' =
  49\,000$ W/m² outer flux.
- Chemistry: database `chemistry/phreeqc.dat` as loaded
  (`phreeqcDatabase "phreeqc.dat"`), but `w03_fouling.pqi` carries a
  `PHASES` block that redefines the Calcite phase with the four-term
  expression, `-analytic -171.9065 -0.077993 2839.319 71.595`; `RunFile()`
  processes the `.pqi` after `LoadDatabase()`
  (`fluid/createPhreeqcRM.H:448,474`), so this later definition is what
  every `SI("Calcite")`/`SR("Calcite")` call in the RATES block evaluates.
  Rate law: `-parms 1.366 48000 2 58548` (unchanged from the anchor).
  `chemistryTemperature`: not set, defaults to `wall`
  (`createPhreeqcRM.H:153`). `chemistryLayers 5`; `chemistryDepth` not used
  (unset). `Sct 0.7`; `temperatureDependentD true`.
- Time step and chemistry interval: phase 1 (flow development, 0-5 s) at
  $\Delta t = 0.005$ s, `chemistryInterval 1`; phase 2 (production) at
  $\Delta t = 0.1$ s, `chemistryInterval 10`.
- `endTime`: **5000 s**, shortened from the anchor's 18005 s to keep the
  comparison run under about 20 minutes; the anchor's own README records
  the plate-averaged rate as constant to four digits from $t = 605$ s
  onward, so 5000 s is well past transients. `writeInterval 250` s.

## How to run

```bash
cd cases/validation/paakkonen/w03t_ksp_pb82
export FOAM_USER_APPBIN=<worktree>/bin; export PATH=$FOAM_USER_APPBIN:$PATH
./Allrun          # ~10-16 min wall clock (5000 s / 18005 s x the anchor's ~36-57 min)
python3 post_matched_window.py
```

The comparison control run (the anchor's own unmodified physics, also
shortened to `endTime` 5000 s so the two runs are wall-clock comparable) was
run from a scratch copy outside this case folder, not committed — see
Provenance.

## Results

Both runs completed to $t=5000$ s; both write their last field/function-object
sample at $t=4755$ s (the run stops at 5000 s before the next scheduled write
at 5005 s, so no snapshot lands exactly at endTime in either run — the same
snapshot schedule in both, since `writeInterval` is identical). Numbers below
are `plot.py`'s console output, reading `postProcessing/fluid/calciteIntegral`
and `wallArea` from each run:

| Quantity | Four-term (this case) | Solver three-term (control) | Ratio | Source |
|---|---|---|---|---|
| Cumulative areal deposit at $t=4755$ s (kg/m$^2$) | $1.2584\times10^{-3}$ | $2.0294\times10^{-3}$ | 0.6201 (four-term/solver) | `plot.py` output |
| Plate-averaged rate, $t_0=5$ s to $t=4755$ s (kg/m$^2$s) | $2.6492\times10^{-7}$ | $4.2724\times10^{-7}$ | **0.6201** (four-term/solver), i.e. **1.6127** solver/four-term | `plot.py` output |
| $(\Omega_b-1)^2$ at 92 $^\circ$C, bulk, no depletion (static) | 780.3 | 3160.0 | 4.0498 solver/four-term | `s09b_ksp_expressions.py` |
| $A_r$ naive linear lower bound to match the solver-line rate under the four-term line | $\ge 2.203$ mol/(m$^2$s) | 1.366 (as run) | $\ge 1.6127\times$ | this run, linear scaling; see Discussion |

**Figure**, `w03t_ksp_pb82.png/pdf`: (a) cumulative areal CaCO$_3$ deposit vs
time, both runs; (b) plate-averaged rate vs time, both approaching a
near-constant asymptote by $t\sim3000$-4755 s, final ratio 0.620x.

## Discussion

The measured rate ratio (solver/four-term = **1.61x**) is markedly smaller
than the static driving-force ratio at the same wall temperature and bulk
composition (**4.05x**, no depletion, `s09b_ksp_expressions.py`) — an
attenuation of 0.40. This is not a discrepancy to explain away: it is direct
confirmation, from a real transient run, of what the transport-ceiling
reconciliation already argues from the analytic side — the anchor's
deposition is running close to its transport ceiling, so a large change in
the intrinsic driving force $(\Omega-1)^n$ does not translate one-for-one
into a change in the realised, depletion-limited plate-averaged rate. The
local $Ca^{2+}$ available to react self-limits the response once the
reaction becomes fast enough that transport, not surface kinetics, sets the
pace.

**Consequence for $A_r$.** Restoring the anchor's currently-calibrated
absolute rate under the four-term expression requires raising $A_r$. A naive
linear estimate (assume the rate scales proportionally with $A_r$ near the
current operating point) gives $A_r \ge 1.366 \times 1.6127 \approx 2.203$
mol/(m$^2$s). This is stated as a **lower bound, not the corrected value**:
raising $A_r$ pushes the system further toward the same transport ceiling
that already damped the $K_{sp}$-driven sensitivity from 4.05x to 1.61x, so
the same damping mechanism will act on a further increase in $A_r$, and the
true $A_r$ needed to fully restore the anchor's rate is expected to exceed
2.203 mol/(m$^2$s). An $A_r$ sweep run under the four-term line, analogous to
the sweep behind the transport-ceiling reconciliation's own asymptote, was
not performed this session and is the next step to pin down the exact value.

**What this does and does not establish.** It establishes, from a real
transient run rather than a static estimate, that the $K_{sp}$ expression
matters to the anchor's absolute rate by a factor of 1.6, in the direction
expected (the solver's line, which understates $K_{sp}$, overpredicts the
rate). It does not establish the corrected $A_r$ exactly, and it does not
change the qualitative regime conclusion (transport-limited) that the
architecture review and the transport-ceiling reconciliation already
establish independently.

## Status

| Criterion | Result | Status |
|---|---|---|
| Case builds and runs to `endTime` 5000 s | both runs complete, no `ERROR` in either `allrun.out` | PASS |
| Plate-averaged rate extracted via `plot.py` (reuses `post_matched_window.py`'s method) | $2.6492\times10^{-7}$ vs $4.2724\times10^{-7}$ kg/m$^2$s | PASS |
| Comparison against the control run (same `endTime`, same binary) | ratio 0.6201 (four-term/solver), measured, not estimated | PASS |
| Exact corrected $A_r$ under the four-term line | not run this session | **OPEN** (lower bound only, $\ge 2.203$) |

Wall clock: this case 1655 s (phase 2), control 2127 s (phase 2) — both
exceeded the roughly-20-minute target stated in the Allrun header, because
the machine's load average reached 20-23 (several concurrent
`scaleFoam` runs) for a large part of the run; neither run was shortened or
interrupted to meet the estimate, since a truncated run would have
invalidated the comparison.

Date: 2026-09-02. Solver commit (snapshotted, not rebuilt): `60fa54d`.
Branch: `b05-ksp-comparison`.

## Provenance

- This case's `Allrun`, `w03_fouling.pqi` (`PHASES` override, this session):
  numbers in Results come from `postProcessing/fluid/calciteIntegral` and
  `wallArea` in this directory.
- `control_reference/`: an unmodified copy of `w03t_matched_window`'s physics
  (no `PHASES` override; its `w03_fouling.pqi` archived here has no
  `PHASES` block), `endTime` and `writeInterval` shortened to match this
  case, run once from a scratch directory outside version control and
  archived here (`allrun.out`, `postProcessing/fluid/{calciteIntegral,
  wallArea}`) for a reproducible comparison — it is not a runnable case (no
  `Allrun` of its own), only the reference data `plot.py` reads by default.
- `plot.py` (this session): reads both `postProcessing` trees, computes the
  areal deposit and plate-averaged rate exactly as `post_matched_window.py`
  does, and produces `w03t_ksp_pb82.png/pdf`. Console output is the source
  of every number in Results above; re-running it reproduces them exactly
  (confirmed this session).
