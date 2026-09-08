# T-01: Kinetic Precipitation Unit Test


## Purpose


Standalone PhreeqcRM test (no OpenFOAM) to verify that the KINETICS block produces correct calcite precipitation rates using the Plummer et al. (1978) rate law from phreeqc.dat. This is the lowest-level test in the validation ladder — pure chemistry, no transport.

### What It Tests


- PhreeqcRM KINETICS integration with Plummer rate law
- Precipitation occurs in all supersaturated cells (SI > 0)
- Rate increases with temperature (retrograde solubility)
- Calcite moles grow after kinetic timesteps
- Mass balance: Ca removed from solution matches calcite precipitated

## Configuration


- 4 cells at T = 25, 50, 70, 90°C
- Supersaturated solution: Ca=3.5, C(4)=5.88, Na=charge, Cl=7.0 mmol/kgw, pH=8
- KINETICS: Calcite with PARM(1)=2e4, PARM(2)=0.6, m0=0.01 mol seed
- dt = 600 s (10 min), 5 timesteps
- SELECTED_OUTPUT: SI, Ca, C(4), Omega, pH, calcite moles

## How to run


```bash
cd ~/scaleFoam/cases/t01_kinetics_unit
make
./t01_kinetics_batch
```

Requires `PHREEQCRM_DIR` and `LD_LIBRARY_PATH` set (see Makefile).

## Results


Initial SI ranges from 1.18 (25°C) to 2.09 (90°C), confirming retrograde solubility. After 5 timesteps, calcite moles increase at all temperatures with rate proportional to temperature. Ca is consumed from solution, and Ca-Calcite mass balance holds within 5%.

### Acceptance Criteria


| # | Criterion | Result |
|---|-----------|--------|
| 1 | Precipitation occurs in all supersaturated cells | PASS |
| 2 | Precipitation rate increases with temperature | PASS |
| 3 | Ca consumed from solution | PASS |
| 4 | Ca-Calcite mass balance within 5% | PASS |

**T-01: 4/4 CHECKS PASSED**

![T-01 calcite growth and SI](t01_kinetics_unit.png)

Figure: calcite growth and $SI_{calcite}$ vs step at each of the 4 test
temperatures, from `t01_results.csv` via `plot.py` (added this pass; the
case previously had no plot).

## Status

T-01 in project/VALIDATION.md. **PASS**, 4/4 acceptance criteria. Re-run
2026-09-02 (branch `case-hygiene`) using the existing compiled binary
(not rebuilt); output was bit-identical to the committed `t01_results.csv`
(`git diff` empty after the run).

## Provenance

- `t01_kinetics_batch.cpp` — standalone C++ test (links PhreeqcRM, no OpenFOAM)
- `Makefile` — build against PhreeqcRM
- `t01_kinetics_batch` — compiled binary
- `t01_results.csv` — per-step results (SI, Ca, calcite moles, Omega),
  regenerated 2026-09-02, bit-identical to the prior committed version
- `plot.py` — added this pass; `t01_kinetics_unit.png`/`.pdf`
