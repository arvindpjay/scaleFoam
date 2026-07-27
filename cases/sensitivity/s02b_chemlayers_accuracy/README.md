# S-02b: chemistryLayers Accuracy Study

## Purpose

Quantify the accuracy cost of using `chemistryLayers N` to restrict PhreeqcRM
to near-wall cells only. Trades off speedup vs. solution accuracy.

## Background

`chemistryLayers N` (ADR-019, v0.9.0) limits PhreeqcRM to the first N cell
layers from mapped (coupled) patches. Bulk cells use transport-only (no
speciation). This reduces PhreeqcRM cost from 8000 cells to ~500 (N=5) or
~200 (N=2).

## Results

### Without D(T) (Session 19)

| Case | Chem Cells | Time/step [s] | Speedup | Rate [mol/m³/s] | Scale [μm] | Scale Error |
|------|-----------|--------------|---------|-----------------|-----------|-------------|
| N=0 (baseline) | 8000 | 0.214 | 1.0× | 9.18e-2 | 0.208 | — |
| N=5 | 500 | 0.060 | **3.6×** | 8.88e-2 | 0.201 | **3%** |
| N=2 | 200 | 0.047 | **4.6×** | 1.18e-1 | 0.267 | **28%** |

### With D(T) enabled (Session 25, v0.10.0)

| Case | Chem Cells | Rate [mol/m³/s] | SI_max | Scale [m] | Rate Error |
|------|-----------|-----------------|--------|-----------|------------|
| N=0 | 8000 | 0.2745 | 1.455 | 3.333e-8 | — |
| N=5 | 500 | 0.2802 | 1.308 | 3.393e-8 | **2%** |

## Conclusion

- **N=5 is the sweet spot:** 3.6× speedup with ~2–3% scale/rate error
- N=2 is too aggressive (28% error) — concentration gradients at the
  chemistry/transport boundary are not resolved
- D(T) does not worsen the N=5 error (2% with D(T) vs 3% without)
- N=5 confirmed safe for all subsequent transport analysis runs

## Data Sources

- `w03t_paakkonen_turbulent/` — N=0 baseline (Session 19)
- `w03t_chemlayers/` — N=5 speedup test (Session 19)
- `w03t_chemlayers_n2/` — N=2 speedup test (Session 19)
- `s03_sct_sensitivity/results/sct_0.7_N0/` — N=0 with D(T) control (Session 25)

## Files

- `compare_chemlayers.py` — parses Phase 2 logs, generates comparison plot
- `chemlayers_comparison.png` — 4-panel figure (timing, SI, rate, scale)
