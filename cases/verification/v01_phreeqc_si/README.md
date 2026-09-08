# V-01: PHREEQC Database Verification, Calcite SI vs Temperature

## Purpose

Verify that PhreeqcRM correctly evaluates the thermodynamic expression
encoded in `phreeqc.dat` for calcite saturation as a function of
temperature. This is the entry point of the verification set: it tests the
library interface, not the CFD solver. It also contextualises the database
accuracy relative to Plummer and Busenberg's (1982) own primary
experimental data.

**The database carries the four-term Plummer and Busenberg (1982)
expression** (adopted 2026-09-02, programme row B-05, `chemistry/phreeqc.dat:970`),
replacing the three-term Ellis (1959) fit it carried before that date. Any
`s09_logKsp_*` figure made before 2026-09-02 shows the previous line under
the label `phreeqc.dat` (see `cases/sensitivity/s09_database_validation/README.md`).

## Configuration

### Test Description

Compute $SI_{\mathrm{calcite}}$ for synthetic hard water at four
temperatures: 25, 50, 70, 90 $^\circ$C using PhreeqcRM with `phreeqc.dat`.
The solution composition is held fixed (no precipitation allowed) to
isolate the equilibrium thermodynamics.

### Water Chemistry

| Species | Value | Units |
|---|---|---|
| Ca | 3.5 | mmol/L |
| C(4) | 5.88 | mmol/L (as $\mathrm{HCO_3^-}$) |
| Cl | 7.0 | mmol/L |
| Na | charge balance | (n/a) |
| pH | 8.0 | (n/a) |

### Database expression under test

`chemistry/phreeqc.dat:970`, Calcite phase, `-analytic` line:

$$\log_{10}K_{sp} = -171.9065 - 0.077993\,T_K + \dfrac{2839.319}{T_K} + 71.595\log_{10}T_K$$

Plummer and Busenberg (1982), Table 15 regression (their eq. 57); `log_k
-8.48`, `-delta_h -2.297 kcal` and `-Vm 36.9 cm3/mol` unchanged from before
the 2026-09-02 change. `v01_si_batch.cpp`'s `calcite_logKsp()` carries an
independent, hand-transcribed copy of this same expression as the Tier-1
reference (see Results).

## How to run

```bash
make            # compile
make run        # compile + run (writes v01_results.csv)
python3 plot.py # regenerate figure from v01_results.csv and Table 14
python3 post.py # RMS residual against Table 14, 50-90 C, to stdout and v01_pb82_residual.csv
make clean      # remove binary and results
```

## Results

$SI_{\mathrm{calcite}}$, $\log K_{sp}$ and $\Omega$ from PhreeqcRM
(`v01_results.csv`, this run):

| $T$ ($^\circ$C) | $SI_{calcite}$ | $\log K_{sp}$ (PhreeqcRM) | $\log \mathrm{IAP}$ | $\Omega$ |
|---|---|---|---|---|
| 25 | 1.183 | $-8.4798$ | $-7.2964$ | 15.3 |
| 50 | 1.471 | $-8.6628$ | $-7.1917$ | 29.6 |
| 70 | 1.654 | $-8.8675$ | $-7.2140$ | 45.0 |
| 90 | 1.808 | $-9.1217$ | $-7.3137$ | 64.3 |

**Tier 1, implementation check** (`v01_results.csv`, `Ksp_error` column):
PhreeqcRM's $\log K_{sp}$ agrees with the independently-coded four-term
expression to machine precision at all four temperatures:

| $T$ ($^\circ$C) | $\lvert\log K_{sp}(\text{PhreeqcRM}) - \log K_{sp}(\text{analytic})\rvert$ |
|---|---|
| 25 | $1.73\times10^{-10}$ |
| 50 | $3.55\times10^{-15}$ |
| 70 | $3.22\times10^{-12}$ |
| 90 | $2.54\times10^{-10}$ |

This is the same order of agreement V-01 has always required; only the
expression being checked changed (the database's own `-analytic` line, now
the four-term Plummer and Busenberg 1982 fit rather than the three-term
Ellis 1959 fit).

**Tier 2, database accuracy check** (`post.py` console output and
`v01_pb82_residual.csv`, reading
`cases/sensitivity/s09_database_validation/data/plummer_busenberg_1982_table14.csv`):
residual of the database's four-term expression against Plummer and
Busenberg's own Table 14 primary data, $n=20$ points, 51.1–89.7 $^\circ$C:

| Quantity | Value |
|---|---|
| RMS residual | 0.0146 log units |
| mean bias | $+0.0055$ log units |
| max $\lvert$residual$\rvert$ | 0.0284 log units |
| mean $\lvert$residual / std dev$\rvert$ | 0.72 |

This reproduces the research repository's residual table
for the four-term expression exactly (RMS 0.0146), computed independently
here from the same vendored CSV.

### Figure

`v01_si_verification.png/pdf`: left panel, $SI_{calcite}$ vs temperature
(retrograde solubility, $\Omega$ annotated); right panel, $\log K_{sp}$ vs
temperature showing the database's four-term curve (solid black), the
PhreeqcRM output (open circles, sitting on the curve to machine precision),
Plummer and Busenberg's (1982) Table 14 primary data (grey squares with
their own std-dev error bars), and the superseded three-term Ellis (1959)
line (dotted red, context only, not used in any acceptance criterion).

## Discussion

**What changed.** Before 2026-09-02, `phreeqc.dat`'s Calcite line was the
three-term Ellis (1959) fit, and V-01's Tier-2 panel showed that line
diverging from a separately-computed four-term reference curve by 0.21 log
units at 90 $^\circ$C. Programme row B-05
(the research repository) found that three-term line
missed Plummer and Busenberg's own primary data by 0.18 log units RMS,
one-sided, over 50-90 $^\circ$C, ten standard deviations on average, while
the four-term expression, being the fit to that same data, missed it by
only 0.015 log units RMS (0.72 standard deviations, exactly what is
expected of a fit checked against its own data). The database now carries
the four-term expression, so Tier 1 and Tier 2 have changed roles: Tier 1
(implementation check) is now trivially satisfied by construction between
the database line and the hand-coded reference; the substantive check is
Tier 2, the residual against the primary data, which this case now reports
directly instead of via a second closed-form curve.

**What this does and does not establish.** It establishes that PhreeqcRM
loads and evaluates the new database line correctly, and that the line
itself is the best fit available to the primary solubility data in this
temperature range. It does not, by itself, correct the calibration: the
kinetic pre-factor $A_r = 1.366$ mol/(m$^2$s) (ADR-065) was fitted with the
three-term line loaded, and running the same $A_r$ under the four-term line
changes the calibration anchor's driving force by a factor of 4.05 at its
92 $^\circ$C wall (static) and its realised plate-averaged rate by a factor
of 1.61 (transient, transport-damped); see
`cases/validation/paakkonen/w03t_ksp_pb82/README.md` and the B-05 evidence
note. Re-fitting $A_r$ under the new line is out of scope for this case.

## Status

| Criterion | Result | Status |
|---|---|---|
| PhreeqcRM loads `phreeqc.dat` without errors | no errors, `RunCells completed` | PASS |
| $SI_{calcite}$ increases monotonically with temperature | 1.183 → 1.471 → 1.654 → 1.808 | PASS |
| PhreeqcRM $\log K_{sp}$ matches the database's own four-term expression | max error $2.54\times10^{-10}$, machine precision | PASS |
| RMS residual vs Plummer and Busenberg (1982) Table 14, 50-90 $^\circ$C, reported | 0.0146 log units (`post.py`) | PASS (reported, not a pass/fail threshold) |

Date: 2026-09-02. Solver commit (database change only, no solver source
touched; binary snapshotted from master, not rebuilt for this case):
`eaa2f9e`. Branch: `b05-adopt-pb82`.

## Provenance

| File | Description |
|---|---|
| `v01_si_batch.cpp` | Test program (C++, links PhreeqcRM); `calcite_logKsp()` carries the four-term expression as of this commit |
| `Makefile` | Build instructions |
| `v01_results.csv` | Machine-readable results, this run |
| `plot.py` | Generates `v01_si_verification.png/pdf`; reads `v01_results.csv` and the vendored Table 14 CSV directly |
| `post.py` | Computes the RMS residual against Table 14, 50-90 $^\circ$C; writes `v01_pb82_residual.csv` |
| `v01_pb82_residual.csv` | Per-point residual, this run |
| `v01_si_verification.pdf/png` | Output figure |
| `../../sensitivity/s09_database_validation/data/plummer_busenberg_1982_table14.csv` | Plummer and Busenberg (1982) Table 14 primary data (vendored in that case's `data/`, referenced here, not duplicated) |

### Related

- `cases/sensitivity/s09_database_validation/`: extends the database
  comparison to five databases and adds the anchor-water $\Omega_b$ and
  driving-force analysis (programme row B-05).
- `cases/validation/paakkonen/w03t_ksp_pb82/`: measures what the database
  change does to the calibration anchor's plate-averaged deposition rate.
- the research repository (dissertation repository):
  full residual analysis and the recommendation this case's database
  change implements.
