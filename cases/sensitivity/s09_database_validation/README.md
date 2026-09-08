# S-09 / S-09b: calcite $K_{sp}$ database comparison (programme row B-05)

## Purpose

Two related, purely analytical studies (no OpenFOAM mesh or solver run) of how
PHREEQC databases represent calcite solubility as a function of temperature.

**S-09** (`s09_database_validation.py`, original) compares five databases'
**closed-form fits** — `phreeqc.dat`, `stimela.dat`, `llnl.dat`,
`diagenesis.dat`, `geothermal.dat` — against the Plummer and Busenberg (1982)
**closed-form fit**, over 5-200 $^\circ$C. This is a fit-vs-fit
self-consistency check: it establishes that `phreeqc.dat`'s three-term line
diverges from the P&B fit above 50 $^\circ$C, but it cannot say which fit is
closer to reality.

**S-09b** (`s09b_ksp_expressions.py`, this session, programme row B-05)
answers that question directly: it reads Plummer and Busenberg (1982)'s own
**primary experimental data** (Table 14, the temperature-averaged values with
stated standard deviation that their regression was fitted to) and computes
residuals of the solver's line, the four-term line, and `llnl.dat` against
that measured data, restricted to 50-90 $^\circ$C — the exact question the
architecture review (D1.11a) and programme row B-05 pose. It also propagates
the answer through to the anchor's own water and wall temperature (92
$^\circ$C): the ratio in $K_{sp}$, in $\Omega_b$, and in the rate law's
driving force $(\Omega_b-1)^2$.

See the research repository (PhdResearch repo)
for the full specification, assumption register and draft decision record.

**Database change, 2026-09-02 (branch `b05-adopt-pb82`).** Following this
case's own recommendation, `chemistry/phreeqc.dat`'s Calcite `-analytic`
line now carries the four-term Plummer and Busenberg (1982) expression
(see `cases/verification/v01_phreeqc_si/README.md` for the re-verification).
Every `s09_logKsp_*` figure and number in this README predates that change
and was computed from `s09_database_validation.py`'s own hardcoded
closed-form functions, not from the live database file; wherever those
figures or this file label a curve `phreeqc.dat`, that label means the
**previous** three-term Ellis (1959) line, `17.118 -0.046528 -3496`, not
the line the database carries as of this date. `s09b_ksp_expressions.py`'s
`solver3()` function is, likewise, the previous line, kept as a named
historical comparison point, not a description of what the solver runs
today.

## Configuration

No mesh, no solver, no OpenFOAM case. Both scripts are pure Python
(numpy/matplotlib, S-09b also `phreeqpython`). S-09b's PHREEQC speciation
uses the anchor's own water and rate-law reference:

- Water: `SOLUTION 0/1` of `cases/validation/paakkonen/w03t_matched_window/w03_fouling.pqi`
  (temp 30 $^\circ$C, pH 8.0 charge, Ca 3.40, C(4) 5.95 as HCO3, Na 5.95,
  Cl 6.80 mmol/kgw).
- Three `-analytic` lines compared, each imposed on phreeqpython's bundled
  `phreeqc.dat` through a `PHASES` override (the same mechanism
  `createPhreeqcRM.H` uses: `LoadDatabase()` then `RunFile()` on the `.pqi`,
  where a later `PHASES` block overrides the database's phase entry):
  - four-term, Plummer and Busenberg (1982): `-171.9065 -0.077993 2839.319 71.595`
  - solver three-term: `chemistry/phreeqc.dat:970`, `17.118 -0.046528 -3496`
  - `llnl.dat` self-consistent: `llnl.dat:10876` ($K_{H^+}$) plus `llnl.dat:2097`
    (its own $K_{a2}$)
- Anchor wall temperature: 92 $^\circ$C (architecture review D1.11a).

## How to run

```bash
cd ~/scaleFoam/cases/sensitivity/s09_database_validation
python3 s09_database_validation.py    # S-09: five databases vs P&B fit, 5-200 C
python3 s09b_ksp_expressions.py       # S-09b: three lines vs P&B PRIMARY DATA, 50-90/96 C
```

`s09b_ksp_expressions.py` requires `phreeqpython` (`pip install --user
phreeqpython`; already installed in this environment).

## Results

**S-09b residuals against Plummer and Busenberg (1982) Table 14 (their own
average log $K_c$ and standard deviation, 20 points, 51.1-89.7 $^\circ$C —
console output of `s09b_ksp_expressions.py`, this session):**

| Expression | RMS residual (log units) | mean bias | max\|residual\| | mean \|residual / std dev\| |
|---|---|---|---|---|
| P&B (1982) four-term, fit to this same data | 0.0146 | +0.0055 | 0.0284 | 0.72 |
| Solver three-term (`phreeqc.dat:970`) | 0.1841 | +0.1736 | 0.2717 (at 88.5 $^\circ$C) | **10.37** |
| `llnl.dat` self-consistent | 0.0620 | +0.0586 | 0.0875 | 3.71 |

**$K_{sp}$ and $\Omega_b$ ratio on the anchor's own water (`s09b_ksp_expressions.py`):**

| $T_w$ ($^\circ$C) | $\Omega_b$, four-term | $\Omega_b$, solver | $K_{sp}$ ratio (solver/four-term) | $\Omega_b$ ratio (solver/four-term) |
|---|---|---|---|---|
| 50 | 16.452 | 19.476 | 0.8448 | 1.1838 |
| 70 | 20.521 | 30.249 | 0.6784 | 1.4740 |
| 90 | 27.890 | 53.612 | 0.5202 | 1.9222 |
| **92 (anchor wall)** | **28.934** | **57.214** | **0.5057** | **1.9774** |
| 96 | 31.254 | 65.449 | 0.4775 | 2.0941 |

**Driving force at the anchor wall, 92 $^\circ$C:** $(\Omega_b-1)^2$ = 780.3
(four-term) vs 3160.0 (solver), ratio **4.05x**. At fixed $A_r$, the solver's
line runs the rate law 4.05x faster than the four-term expression would.

**Figure**, `s09b_ksp_expressions.pdf/png` (three panels): (a) the three
`-analytic` lines against the primary data with error bars, 50-96 $^\circ$C,
with the 90-96 $^\circ$C band marked as extrapolated (assumption A2 of the
spec); (b) the $K_{sp}$ and $\Omega_b$ ratio (solver/four-term) against wall
temperature, with the anchor's 92 $^\circ$C marked; (c) the driving-force bar
chart at 92 $^\circ$C.

S-09's original five-database, fit-vs-fit figures (`s09_logKsp_vs_T`,
`s09_logKsp_deviation`, `s09_logKsp_selfconsistent`,
`s09_logKsp_selfcon_deviation`) are unchanged; see the file headers of
`s09_database_validation.py` for that comparison's own numbers, which this
README does not restate.

## Discussion

The residual table establishes, against measurement rather than against
another fit, that the four-term Plummer and Busenberg (1982) expression is
the one the primary data supports in the 50-90 $^\circ$C range that matters
for this project: its own residual (0.72 standard deviations on average) is
exactly what is expected of a fit to its own data. The solver's three-term
line is not a comparably defensible alternative — its residual runs ten
standard deviations from the measurements on average, one-sided (it always
predicts a lower $K_{sp}$, hence a higher $\Omega$, than measured), and grows
with temperature. `llnl.dat` sits between the two but is not a candidate for
this water and temperature range, which lies inside P&B's own stated domain.

The consequence for the anchor is direct: the solver's line inflates the
rate-law driving force by a factor of 4.05 at the anchor's own 92 $^\circ$C
wall relative to what the measured solubility supports. This is not a small
correction — it is larger than most of the sensitivities examined elsewhere
in the upgrade programme, and it enters multiplicatively into $A_r$'s
apparent calibration. What this finding does **not** establish is a
corrected $A_r$ on its own: $A_r$ was fitted to a deposition rate target, not
to $\Omega$ directly, and the two lines' effect on the transient/asymptotic
rate had to be measured by running the anchor, not inferred from the driving
force alone. The companion case `../../validation/paakkonen/w03t_ksp_pb82/`
did that measurement: the realised plate-averaged rate ratio is **1.61x**
(solver/four-term), not 4.05x — the anchor's transport-limited, depletion-
damped behaviour (the same mechanism the transport-ceiling reconciliation
argues from the analytic side) more than halves the naive driving-force
prediction. See that case's README for the full result and the implied
$A_r$ lower bound.

**What this does not establish.** The 90-96 $^\circ$C band is an
extrapolation of P&B's own stated 90 $^\circ$C ceiling (assumption A2 of the
spec); the ranking is not expected to reverse over 2-6 $^\circ$C given both
curves are smooth and monotonic there, but no primary data confirms this
directly. `llnl.dat` is carried only as the third comparison point the
programme row names; it is not proposed as a production alternative.

## Status

| Criterion | Result | Status |
|---|---|---|
| Closed-form transcription check (25/50/70/90 $^\circ$C reproduce D1.11a) | reproduced to rounding | PASS |
| Four-term residual inside P&B's own stated uncertainty (50-90 $^\circ$C) | 0.72 std dev mean | PASS |
| Solver three-term residual inside stated uncertainty | 10.37 std dev mean | **FAIL** |
| Database comparison the proposal's §8.2 item 6 promises | delivered with a decision attached | PASS |

Date: 2026-09-02. Solver commit at time of this analysis: `60fa54d` (master,
snapshotted; this script makes no solver call). Branch: `b05-ksp-comparison`.

## Provenance

- `s09_database_validation.py` (pre-existing): figures `s09_logKsp_*` —
  unchanged this session.
- `s09b_ksp_expressions.py` (this session): figure `s09b_ksp_expressions.pdf/png`
  and all numbers in the Results tables above, from its own console output
  (branch `b05-ksp-comparison`, see `git log -- cases/sensitivity/
  s09_database_validation/s09b_ksp_expressions.py` for the commit history).
- Primary data: `data/plummer_busenberg_1982_table14.csv` (Table 14, used by
  the script) and `data/plummer_busenberg_1982_table11.csv` (Table 11
  individual runs, the cross-check); both transcribed from Plummer and
  Busenberg (1982), zotero key `HTNWZVU3`, via two independent OCR readings
  that agree to 0.001-0.006 log units at every shared temperature (see each
  CSV's header and the spec, §1).
- `llnl.dat` coefficients: `~/scaleFoam/deps/PhreeqcRM/install/share/doc/PhreeqcRM/database/llnl.dat:10876,2097`.
- Solver line: `chemistry/phreeqc.dat:970`, confirmed against the case-local
  copy `cases/validation/paakkonen/w03t_matched_window/constant/phreeqc.dat`.

## References

- Plummer, L.N. & Busenberg, E. (1982). The solubilities of calcite, aragonite
  and vaterite in CO2-H2O solutions between 0 and 90°C. Geochim. Cosmochim.
  Acta 46(6):1011–1040.
- Ellis, A.J. (1959). The solubility of calcite in carbon dioxide solutions.
  American Journal of Science 257(5):354–365.
- Zhang, G., Lu, P., Zhang, Y., Tu, K. & Zhu, C. (2021). SUPPHREEQC.
  Computers & Geosciences 149:104554.
- Haase, C. et al. (2021). Comparison of thermodynamic data files for PHREEQC.
  Earth-Science Reviews 224:103843.

## Related

- V-01: verifies PhreeqcRM implements `phreeqc.dat`'s calcite expression
  correctly; re-verified 2026-09-02 against the four-term line adopted
  that date (see the database-change note above).
- ADR-022, ADR-029, ADR-030: prior database validity/selection decisions
  (Stage 6, $T>100$ $^\circ$C — not the question this session answers).
- the research repository D1.11a — the finding
  that motivated this case.
- the research repository — the specification
  and draft decision record.
- `../../validation/paakkonen/w03t_ksp_pb82/` — the anchor re-run under the
  four-term line.
