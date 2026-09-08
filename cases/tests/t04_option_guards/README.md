# T-04: option guards (SOW upgrade-programme row A-29)

**Status: PASS (4/4)** | Spec: the research repository

## Purpose

Prove that each of the four guards added by row A-29 fires the way its
specification says it must, and does not disturb any accepted case. The
architecture review found four dictionary combinations that the solver
accepts without complaint and then either silently drops physics or
silently does nothing: `foulingAcceleration` composed with
`kernSeatonKr > 0` (F-6), three independent readings of `kappaScale` never
reconciled (F-7, F-31), `kineticsRegion` parsed and never applied (F-18,
F-57), and `chemThreshold` defeated by its own unpack (F-22). No accepted
case sets any of these, so a guard is a diagnostic net, not a fix: this
case answers "does the net catch what it is supposed to catch," not "is
the underlying feature correct."

## Configuration

Four independent sub-cases, one per guard, each a Pääkkönen 2D channel
(`H = 19` mm, `L = 215` mm, 2 mm SS316L substrate, 8500 cells: 100x5 solid
+ 100x80 fluid) built the same way as `cases/validation/paakkonen/`:

| Sub-case | Base geometry/BC | Guard-triggering change | Must |
|---|---|---|---|
| `g1_fouling_kernseaton` | `ea147_re6000` (stock coupled BC) | `speciesProperties.kernSeatonKr 1e-4`, `controlDict.foulingAcceleration.enabled true` | abort |
| `g2_kappascale_disagree` | `w04_cht` (`scaleResistanceCoupledMixed` at its default `kappaScale 2.19` on both interface sides) | `speciesProperties.kappaScale 1.5`, `foulingAcceleration.kappaScale 3.0` (enabled true) | warn, complete |
| `g3_kineticsregion` | `ea147_re6000` | `speciesProperties.kineticsRegion ((0 0 -1)(1 1 1))` | abort |
| `g4_chemthreshold` | `ea147_re6000` | `controlDict.chemThreshold 1e-6` | warn, complete |

Chemistry: `phreeqc.dat`, `w03_fouling.pqi` (`-parms 5.9721e14 147700 2
58548`), `kineticsWallOnly true`, `chemistryLayers 5`, `phreeqcThreads 4`.
`chemistryTemperature` is left at its `wall` default throughout.

**Every sub-case runs the smallest reach that exercises its guard.**
Guards 1, 2 and 3 are evaluated once, in `scaleFoam.C`, before the time
loop starts, so those three sub-cases set `startTime = endTime = 0`: zero
PIMPLE iterations, one PhreeqcRM initial-equilibration call. Guard 4 is
evaluated inside the per-chemistry-step include, so `g4_chemthreshold`
runs two short timesteps (`deltaT 0.005`, `endTime 0.01`,
`chemistryInterval 1`) to reach one chemistry call.

## How to run

```bash
./Allrun            # runs the four sub-cases in sequence, writes results.csv
python3 plot.py      # t04_option_guards.png and .pdf
```

Each sub-case's own `Allrun` builds its mesh, applies its boundary
conditions, makes the one guard-triggering dictionary change named above,
runs `scaleFoam`, and checks both the process exit status and the exact
message text against the research repository §7. The
top-level `Allrun` only sequences the four (never in parallel) and
collects the verdicts.

## Results

| Guard | Expect | Exit code | Message checked | Verdict |
|---|---|---|---|---|
| G1 `foulingAcceleration` + `kernSeatonKr` | abort | 1 | `"foulingAcceleration.enabled is true and"`, `"do not compose"` | **PASS** |
| G2 `kappaScale` disagreement | warn, complete | 0 | `"kappaScale disagreement on patch"` (2 occurrences), naming `1.5` and `3` | **PASS** |
| G3 `kineticsRegion` | abort | 1 | `"'kineticsRegion' is set in speciesProperties but is"`, `"not implemented"` | **PASS** |
| G4 `chemThreshold` | warn, complete | 0 | `"'chemThreshold' is deprecated"`, `"does not preserve"` | **PASS** |

Numbers are `results.csv`, written by `Allrun` from each sub-case's own
`log.scaleFoam.g{1,3}` / `log.scaleFoam.g{2,4}`.

![[t04_option_guards.png]]
*Pass/fail summary, one bar per guard, with each sub-case's exit code.
This is a procedural check, not a physical measurement: the figure
records outcomes, not a quantity with units. Script: `plot.py`.*

## Discussion

Guards 1 and 3 are `FatalError` because the alternative is silent: guard 1
protects a stated invariant (`thickness = deposited − removed`, U-7) that
the fouling macro-step would otherwise break without any message at all,
and guard 3 stops a case author from trusting an `Info` line
("`kineticsRegion: ... to ...`") that describes a filter the source never
applies. Guards 2 and 4 are `Warning` because the run can still complete
correctly under the disagreement (guard 2: the BC and the chemistry
correction act on different physical quantities, and forcing them equal
is a physics decision the SOW places in tier B, not this row) or under
the mistake (guard 4: `chemThreshold` still saves some PhreeqcRM
convergence work, it just does not preserve a sub-threshold cell the way
its name implies). None of the four guards implements the feature it
warns or aborts on; that is out of scope for "guards, not fixes" (SOW
§7).

The four conditions are each false for every case in `cases/` today
(§7 of the spec records the provenance grep), so no guard changes any
accepted case's behaviour. That claim is checked directly, not only
argued, by the regression in `../../validation/paakkonen/w03t_matched_window`
(phase-1, first 5 s) and `../../validation/paakkonen/ks_regression`: see
their own READMEs for the bit-for-bit comparison against the master
binary.

## Status

PASS, 4/4, 2026-09-02. Solver commit `0779932` (the master commit this
branch's private binary was built from), branch `a29-guards`.

## Provenance

- `results.csv`: written by `Allrun` from `g{1,2,3,4}_*/log.scaleFoam.*`
  and each sub-case's own exit code.
- `t04_option_guards.png` / `.pdf`: `plot.py`, reading `results.csv`.
- Guard source: `src/scaleFoam/scaleFoam.C` (guards 1, 2),
  `src/scaleFoam/fluid/createPhreeqcRM.H` (guard 3),
  `src/scaleFoam/fluid/phreeqcStep.H` (guard 4).
