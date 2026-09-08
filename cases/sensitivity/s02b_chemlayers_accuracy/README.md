# S-02b: chemistryLayers Accuracy Study

## Purpose

Quantify the accuracy cost of using `chemistryLayers N` to restrict PhreeqcRM
to near-wall cells only, trading speedup against solution accuracy.

## Configuration

`chemistryLayers N` (ADR-019, v0.9.0) limits PhreeqcRM to the first N cell
layers from mapped (coupled) patches; bulk cells use transport only, no
speciation. This reduces PhreeqcRM cost from 8000 cells to about 500 (N=5)
or 200 (N=2). This case has no OpenFOAM case tree of its own (architecture
review D1.12a: "scripts with no case tree"); it is a comparison across the
logs of other cases, run in earlier sessions:

- N=0 baseline: `../../validation/paakkonen/w03t_baseline/` (Session 19;
  this case's directory was named `w03t_paakkonen_turbulent/` at the time,
  corrected here 2026-09-02, it has since been renamed)
- N=5: `../../validation/paakkonen/w03t_chemlayers_n5/` (Session 19; was
  named `w03t_chemlayers/`, corrected here 2026-09-02)
- N=2: `../../validation/paakkonen/w03t_chemlayers_n2/` (Session 19)
- N=0 with D(T): `../s03_sct_sensitivity/` control leg (Session 25)

## How to run

```bash
python3 compare_chemlayers.py
```

This parses the Phase 2 logs of the cases listed above. The Session 19/25
logs it originally read are not on disk in this repository (only each
case's own summary data is); the figure and tables below were produced when
those logs were available and have not been regenerated.

## Results

### Without D(T) (Session 19)

| Case | Chem Cells | Time/step [s] | Speedup | Rate [mol/m³/s] | Scale [μm] | Scale Error |
|------|-----------|--------------|---------|-----------------|-----------|-------------|
| N=0 (baseline) | 8000 | 0.214 | 1.0x | 9.18e-2 | 0.208 | -- |
| N=5 | 500 | 0.060 | **3.6x** | 8.88e-2 | 0.201 | **3%** |
| N=2 | 200 | 0.047 | **4.6x** | 1.18e-1 | 0.267 | **28%** |

### With D(T) enabled (Session 25, v0.10.0)

| Case | Chem Cells | Rate [mol/m³/s] | SI_max | Scale [m] | Rate Error |
|------|-----------|-----------------|--------|-----------|------------|
| N=0 | 8000 | 0.2745 | 1.455 | 3.333e-8 | -- |
| N=5 | 500 | 0.2802 | 1.308 | 3.393e-8 | **2%** |

`chemlayers_comparison.png`: 4-panel figure (timing, SI, rate, scale),
produced by `compare_chemlayers.py` in Session 19/25.

## Discussion

N=5 is the sweet spot: 3.6x speedup with about 2-3% scale/rate error. N=2 is
too aggressive (28% error): concentration gradients at the chemistry/transport
boundary are not resolved. D(T) does not worsen the N=5 error (2% with D(T)
vs 3% without). N=5 is the value production cases use
(`constant/fluid/speciesProperties chemistryLayers 5`).

## Status

Not a pass/fail acceptance test; a parameter-accuracy study whose conclusion
(N=5) is load-bearing for every production case's `chemistryLayers` setting.
Not re-run this pass; the source logs predate this repository's current
directory names (see Configuration) and are not on disk to re-parse.
Path references corrected 2026-09-02, branch `case-hygiene`.

## Provenance

- `compare_chemlayers.py`: parses Phase 2 logs, generates the comparison
  figure; not re-run this pass (source logs not on disk).
- `chemlayers_comparison.png`: Session 19/25, not regenerated.
- Results tables: as recorded in this README before 2026-09-02; not
  independently re-derived this pass.
