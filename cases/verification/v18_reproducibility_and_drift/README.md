# V-18: reproducibility above one PhreeqcRM thread, and the bare-face drift

## Purpose

Two behaviours that the induction-gate work surfaced but did not chase, each
reduced to the smallest case that shows it, localised, and fixed where the fix
is small and regressable.

1. **Reproducibility.** The B-03 note recorded `v08_kinetic_precipitation` as
   not reproducible run to run at the shipped `phreeqcThreads 4` while bit for
   bit at one thread, and noted that nothing in the record said so. The record
   says the opposite: `sensitivity/s05_phreeqcrm_threading` is carried in the
   architecture review as "1/4/8/16 threads bit-identical".
2. **The drift.** V-15 recorded the saturation ratio at a bare face falling
   54.1 % over a run with the gate off and the rate constant identically zero,
   calcium and carbon falling together in a ratio of about 380 to 1, which is
   not calcite stoichiometry, at close to a fixed fraction per chemistry call.

The three parts are separate cases with their own `Allrun`, `README.md` and
figure.

| part | question | folder |
|---|---|---|
| Q1 | is V-08 reproducible at one and at four threads, and where does the non-determinism come from | `q1_threading/` |
| Q2 | what is the drift, per call, and which term produces it | `q2_drift/` |
| Q3 | what does the drift cost the calibration anchor | `q3_anchor/` |

## Configuration

Each part states its own. In outline: Q1 runs `v08_kinetic_precipitation`
unmodified except for `phreeqcThreads`, ten times from one prepared mesh; Q2 is
a new one-column conjugate case with no flow, species diffusivity
$10^{-30}$ m²/s and $A_r = 0$, so the wall cell is a closed batch reactor; Q3
restarts `cases/validation/paakkonen/w03t_matched_window` from its own last
written state for a further 100 s with one dictionary key changed.

## How to run

```bash
source /usr/lib/openfoam/openfoam2312/etc/bashrc
cd cases/verification/v18_reproducibility_and_drift
SOLVER_PRE=<binary before this branch> \
SOLVER_POST=<binary after this branch> ./Allrun
```

Q3 needs `q3_anchor/base`, a copy of the anchor case's `constant/`, `system/`
and latest time directory; it is skipped if that is absent. `./Allclean`
removes everything the runs produce.

## Results

### Q1: reproducibility

From `q1_threading/q1_results.txt`. Seventy-three field files per pair, every
written field of every written time.

| set | pairs | result |
|---|---|---|
| 1 thread, PhreeqcRM's default rebalancing | 3 | 73 of 73 byte-identical in every pair |
| 4 threads, same binary | 3 | 19 to 20 of 73 differ; largest $7.4\times10^{-4}$ of the field range in `SI_calcite`, $3.2\times10^{-4}$ in $\Omega$, $2.0\times10^{-4}$ in `precipitationRate` |
| 4 threads, `phreeqcRebalanceFraction 0` | 3 | 73 of 73 byte-identical in every pair, **and byte-identical to the one-thread run** |
| 1 thread, the two binaries | 1 | 73 of 73 byte-identical |

The cause is PhreeqcRM's load rebalancing, which redistributes cells between
workers from measured wall-clock run times and therefore partitions differently
on every run. Freezing the partition costs about 26 % more CPU on this case and
recovers the serial answer exactly.

### Q2: the drift

From `q2_drift/q2_results.txt`. Nine legs, one key changed per leg, 300
chemistry calls each.

| leg | what changes | per-call factor | $\rho_w(T_{cell})/\rho_w(T_{sol})$ |
|---|---|---|---|
| `base60` | reference: SOLUTION 30 °C, cell 60 °C | 0.987338 | 0.987497 |
| `hot90` | cell 90 °C | 0.969487 | 0.969540 |
| `match30` | cell 30 °C | 0.999999 | 1.000000 |
| `soln60` | SOLUTION 60 °C, cell 60 °C | 0.999991 | 1.000000 |
| `soln60w30` | SOLUTION 60 °C, cell 30 °C | 1.012780 | 1.012661 |
| `thread1` | one PhreeqcRM thread | 0.987338 | 0.987497 |
| `interval10` | `chemistryInterval` 10 | 0.987338 | 0.987497 |
| `noreset` | `kineticsWallOnly false` | 1.000000 | (0.987497) |
| `noh2oreset` | `waterInventoryReset false` | 0.999996 | (0.987497) |

The loss is a fixed multiplicative factor per **chemistry call**, equal to the
ratio of the density of liquid water at the cell temperature to its density at
the temperature the initial equilibration was made at, to within 0.02 % over 30
to 90 °C and in both directions. It is produced entirely by the ADR-018 reset
re-pinning the H2O component to its initial-equilibration value while PhreeqcRM
returns the totals on the solution volume at the cell temperature.

### Q3: the anchor

From `q3_anchor/q3_results.txt`, 100 chemistry calls from the anchor's own last
written state.

| quantity | reset on | reset off | on over off |
|---|---|---|---|
| wall-row `C_Ca` /mol m⁻³ | 2.4481583 | 2.5872819 | $-5.38$ % |
| wall-row $\Omega$ | 5.6109571 | 6.0785782 | $-7.69$ % |
| wall-row `precipitationRate` /mol m⁻³ s⁻¹ | 0.24820511 | 0.39418446 | $-37.03$ % |
| deposition rate /µm day⁻¹ | 14.4578 | 22.0246 | factor 1.5234 |

The anchor's own inventory is stationary ($+3.0\times10^{-8}$ % per call in
calcium over 18 000 calls) and cannot see this: a whole-domain sum in a
flow-through case is stationary for any distributed sink. Two runs of the
anchor at four threads on the old binary are byte-identical, so S-05's
conclusion holds for its own case even though its method could not have
established it.

Figures: `q1_threading/v18_q1_threading.png`, `q2_drift/v18_q2_drift.png`,
`q3_anchor/v18_q3_anchor.png`.

## Discussion

The two behaviours are unrelated in mechanism and both are pre-existing. The
first is a numerical-reliability defect with no physical content: two runs of
the same case gave different answers, and after the fix four threads give the
serial answer exactly. The second is a modelling defect with a closed form: the
solver held a cell's water mass at a value equilibrated at one temperature
while asking PhreeqcRM to report concentrations at another, and paid the
density ratio once per chemistry call.

What is fixed and what is not: both fixes are opt-out keys. The threading fix
is on by default because it changes nothing at one thread and makes multi-thread
runs reproducible. The drift fix is **off** by default, because switching it on
changes the calibration anchor, and by more than a third in the deposition rate.
That is a decision to be recorded, not one to be taken inside a verification
case.

## Status

| # | Criterion | Result | |
|---|---|---|---|
| 1 | both B-03 claims about V-08 reproduced | 1 thread byte-identical, 4 threads not | PASS |
| 2 | what S-05's evidence supports, stated | four log maxima, one time, one run per thread count | PASS |
| 3 | non-determinism localised | PhreeqcRM's wall-clock-driven rebalance | PASS |
| 4 | fixed, with no change at one thread | `t1_a` against `r1_a` byte-identical; 4 threads reproducible and equal to serial | PASS |
| 5 | drift reproduced in the smallest case | 1.2403 % per call at 60 °C with zero rate and zero diffusivity | PASS |
| 6 | drift localised to one term | `waterInventoryReset false` removes it | PASS |
| 7 | closed form for the drift | $\rho_w(T_{cell})/\rho_w(T_{sol})$, 0.9998 to 1.0001 | PASS |
| 8 | consequence for the anchor measured | factor 1.5234 in deposition rate, a lower bound | PASS |
| 9 | `Alltest` | 4 of 4 PASS | PASS |

Date 2026-09-02. Branch `v18-reproducibility-drift`; solver commit `6942984`,
built from master `c05a2bc`.

## Provenance

- `q1_threading/q1_results.txt` from `q1_threading/compare.py`.
- `q2_drift/q2_results.txt` from `q2_drift/post.py`.
- `q3_anchor/q3_results.txt` from `q3_anchor/post.py`.
- Figures from the `plot.py` beside each result file; the top-level `plot.py`
  regenerates all three.
