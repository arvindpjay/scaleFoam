# V-18 Q1: run-to-run reproducibility at more than one PhreeqcRM thread

## Purpose

The B-03 note recorded that `v08_kinetic_precipitation` at the shipped
`phreeqcThreads 4` is not reproducible run to run, while at one thread it is
bit for bit, and that nothing in the record noted it. The record says the
opposite: the architecture review's case table (D1.12a) carries
`sensitivity/s05_phreeqcrm_threading` with the note "1/4/8/16 threads
bit-identical". This case establishes which is true, on what evidence, locates
the source of the non-determinism, and tests a fix.

## Configuration

**The case.** `cases/verification/v08_kinetic_precipitation`, unmodified except
for `phreeqcThreads`. A 50 by 20 conjugate mesh split into a fluid and a solid
region, first cell 1.017 mm (the first grading segment's ratio is 0.25, so the
wall cell is the coarsest in its block, D1.12b); species `C_Ca`, `C_C4`,
`C_Na`, `C_Cl` with `Gauss linear` divergence; the interface carries
`scaleResistanceCoupledMixed`. Chemistry: `phreeqc.dat`, `v08_kinetics.pqi`,
`-parms 1e7 0.6`, `-m0 0.01`, kinetics in every cell (no `kineticsWallOnly`,
no `chemistryDepth`, no `chemistryLayers`, so all 1000 fluid cells are
chemistry cells). $\Delta t = 0.02$ s, `chemistryInterval` 1, SNIA, `endTime`
15 s, writes at 5, 10 and 15 s, `writePrecision 8`.

**The runs.** One mesh is prepared once and copied, so every run starts from
byte-identical input. Ten runs in four sets.

| set | threads | binary |
|---|---|---|
| `t1_a`, `t1_b`, `t1_c` | 1 | before the change, PhreeqcRM's default rebalance fraction 0.5 |
| `t4_a`, `t4_b`, `t4_c` | 4 | same |
| `r4_a`, `r4_b`, `r4_c` | 4 | after the change, `phreeqcRebalanceFraction 0` |
| `r1_a` | 1 | after the change |

**The comparison.** `compare.py` compares every written field of every written
time directory of every pair of runs, twice: by MD5 of the file, and by the
largest absolute difference between the two internal fields normalised on the
reference run's own field range. The second measure is the one the B-03 note
quoted, so it is reported on the same basis. Seventy-three field files are
compared per pair.

## How to run

```bash
source /usr/lib/openfoam/openfoam2312/etc/bashrc
cd cases/verification/v18_reproducibility_and_drift/q1_threading
SOLVER_PRE=<binary before the change> \
SOLVER_POST=<binary after the change> ./Allrun
```

With only `SOLVER` set, every run uses that binary and the result is the
thread-count comparison alone. `compare.py` can also be run by hand on any two
run directories.

## Results

All numbers from `q1_results.txt`, written by `compare.py` from the run
directories under `runs/`.

**One thread, before the change.** Byte-identical.

| pair | files compared | byte-identical | differing |
|---|---|---|---|
| `t1_a` against `t1_b` | 73 | 73 | 0 |
| `t1_a` against `t1_c` | 73 | 73 | 0 |
| `t1_b` against `t1_c` | 73 | 73 | 0 |

**Four threads, before the change.** Not reproducible.

| pair | differing files | largest difference, as a fraction of the field range |
|---|---|---|
| `t4_a` against `t4_b` | 20 of 73 | $7.39\times10^{-4}$ `SI_calcite`, $3.16\times10^{-4}$ $\Omega$, $1.83\times10^{-4}$ `precipitationRate`, $5.84\times10^{-5}$ `C_Ca` |
| `t4_a` against `t4_c` | 19 of 73 | $2.84\times10^{-4}$ `SI_calcite`, $2.25\times10^{-4}$ $\Omega$, $2.04\times10^{-4}$ `precipitationRate`, $5.07\times10^{-5}$ `C_Ca` |
| `t4_b` against `t4_c` | 19 of 73 | $6.94\times10^{-4}$ `SI_calcite`, $3.16\times10^{-4}$ $\Omega$, $9.48\times10^{-5}$ `precipitationRate`, $5.14\times10^{-5}$ `C_Ca` |

**Four threads, with the partition frozen.** Byte-identical, and byte-identical
to the one-thread run.

| pair | files compared | byte-identical | differing |
|---|---|---|---|
| `r4_a` against `r4_b` | 73 | 73 | 0 |
| `r4_a` against `r4_c` | 73 | 73 | 0 |
| `r4_b` against `r4_c` | 73 | 73 | 0 |
| **`t1_a` against `r4_a`** | 73 | **73** | **0** |

For contrast, `t4_a` against `r4_a` differs in 18 of 73 files, the largest
being $2.84\times10^{-4}$ of the range in `SI_calcite`: each rebalanced
four-thread run departs from the serial answer by about as much as two of them
depart from each other.

**Cost.** Wall clock for the 15 s run, from the `ClockTime` of each log.

| set | wall clock /s | CPU time /s |
|---|---|---|
| 1 thread, rebalanced (`t1_a`, `t1_b`, `t1_c`) | 891, 1167, 1364 | 888, 1164, 1348 |
| 1 thread, frozen (`r1_a`) | 965 | 963 |
| 4 threads, rebalanced (`t4_a`, `t4_b`, `t4_c`) | 279, 277, 284 | 1013, 997, 1028 |
| 4 threads, frozen (`r4_a`, `r4_b`, `r4_c`) | 361, 350, 360 | 1281, 1263, 1278 |

The machine was shared and loaded throughout and the load rose between the two
four-thread sets, so the wall-clock ratio is indicative rather than clean. The
CPU time is the firmer comparison: freezing the partition costs about 26 % more
CPU on this case, because an equal-count static partition does not equalise the
work when cells differ in cost.

![V-18 Q1](v18_q1_threading.png)

## Discussion

**What S-05 established, and what it did not.** `s05_phreeqcrm_threading`
ran the anchor configuration once at each of 1, 4, 8 and 16 threads and its
`post.py` parsed, from each log, the last printed maximum of `scaleThickness`,
`precipitationRate` and `SI_calcite`, then asserted agreement within 0.1 %.
Those four maxima do agree to eight printed digits
(`threads_*/log.scaleFoam.phase2`: `scaleThickness` max
$1.0691243\times10^{-7}$ m and `precipitationRate` max 0.1706466 mol m⁻³ s⁻¹ in
all four). What was never done is a comparison of any field, at any time, cell
by cell, and no run was repeated at a fixed thread count, so the study contains
no measurement of run-to-run spread at all. Its own time directories were
cleaned and only `0` and `5` survive, so the comparison cannot be re-made from
what is on disk. "1/4/8/16 threads bit-identical" is a stronger claim than the
evidence carries; what the evidence carries is that four log-printed maxima on
one case agree to eight digits.

The same summary check applied to V-08 would have caught this: the log maxima
of `precipitationRate` across the three rebalanced four-thread runs are
4.7335759, 4.7325442 and 4.7327633 mol m⁻³ s⁻¹, a spread of
$2.2\times10^{-4}$, twice S-05's threshold expressed as a fraction. The two
cases differ in how much of the mesh reacts: V-08 gives every one of its 1000
cells a KINETICS block, while the anchor gives one to 100 of its 8000
(`kineticsWallOnly true`).

**Where the non-determinism comes from.** Not from scaleFoam. Every loop in
`fluid/phreeqcStep.H` that packs, resets, unpacks or reduces runs serially over
`localI` in ascending order, and `chemCellMap` is built once from
`labelHashSet::sortedToc()` (`fluid/createPhreeqcRM.H`), so the order in which
cells are packed and unpacked is fixed by cell index and cannot vary between
runs. There is no OpenMP directive and no floating-point reduction over threads
anywhere in the solver.

It comes from PhreeqcRM's load balancing. `PhreeqcRM.h` documents that the
library "attempts to rebalance the load of each thread or process such that
each thread or process takes the same amount of time to run its part of a
`RunCells` calculation", using individual cell run **times**
(`SetRebalanceByCell`, default true) and transferring a fraction of the
computed optimum number of cells at each call (`SetRebalanceFraction`, default
0.5). Those times are wall-clock measurements on a shared machine, so the
partition is a function of the machine's load and differs between runs of the
same case. A worker carries the state of the cell it ran last, and a cell that
changes worker is therefore entered from a different starting estimate, which
lands the iteration on a slightly different answer within its tolerance. The
documentation states that "a value of zero eliminates load rebalancing".

**The test that settles it.** Setting the rebalance fraction to zero makes the
partition a fixed set of contiguous equal blocks. Three four-thread runs are
then byte-identical to each other and byte-identical to the one-thread run,
across every field of every written time. Nothing else in the solver was
changed and one-thread results are unaffected (`t1_a` against `r1_a`,
byte-identical), so the partition is the whole of it.

**What was fixed.** `phreeqcRebalanceFraction` in `speciesProperties`, read in
`fluid/createPhreeqcRM.H` and passed to `SetRebalanceFraction`, default
**zero**. That default changes multi-thread results, which were never
reproducible, and leaves single-thread results untouched. Setting the key to
0.5 restores PhreeqcRM's own default and with it the old behaviour. The
dependency is not patched.

**What this does not establish.** The spread measured here is V-08's, at 15 s,
with kinetics in every cell. It is not a bound on the spread of the anchor
family or of any long run: an error at the tolerance level entering a rate law
of the form $(\Omega-1)^2$ each chemistry call can grow or damp, and 750 steps
is not a long run. Q3 measures the anchor family's own spread at four threads
over 600 s. Nor does it establish why moving a cell between workers changes its
answer; that is inside PhreeqcRM and was not chased, because the fix does not
depend on it.

## Status

| # | Acceptance criterion | Measured | |
|---|---|---|---|
| 1 | reproduce the B-03 claim: V-08 at 1 thread is bit for bit | three runs, 73 of 73 files byte-identical in every pair | PASS |
| 2 | reproduce the B-03 claim: V-08 at 4 threads is not | 19 to 20 of 73 files differ in every pair, up to $7.4\times10^{-4}$ of the field range | PASS |
| 3 | say what S-05's evidence supports | four log-printed maxima, one time, one run per thread count; no field comparison, no repeat | PASS |
| 4 | localise the non-determinism | PhreeqcRM's wall-clock-driven rebalance of the cell-to-worker partition | PASS |
| 5 | the fix is deterministic ordering with no change at one thread | `t1_a` against `r1_a` byte-identical | PASS |
| 6 | the fix makes four threads reproducible | three runs byte-identical, and byte-identical to one thread | PASS |
| 7 | `Alltest` | 4 of 4 PASS | PASS |

Date 2026-09-02. Branch `v18-reproducibility-drift`; solver commit `6942984`,
built from master `c05a2bc`.

## Provenance

- `q1_results.txt` from `compare.py`, from the run directories under `runs/`.
- `v18_q1_threading.png` and `.pdf` from `plot.py`, which calls `compare.py`.
- The wall-clock and CPU figures are the `ClockTime` and `ExecutionTime` of the
  last line of each `runs/*/log.scaleFoam`.
- The S-05 figures are from
  `cases/sensitivity/s05_phreeqcrm_threading/threads_*/log.scaleFoam.phase2`,
  `post.py` and `README.md` in that case.
- The threading contract is `deps/PhreeqcRM/install/include/PhreeqcRM.h`,
  the documentation blocks for `GetRebalanceByCell`, `GetRebalanceFraction`,
  `SetRebalanceByCell` and `SetRebalanceFraction`.
