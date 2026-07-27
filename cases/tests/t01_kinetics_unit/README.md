# T-01: Kinetic Precipitation Unit Test

## Purpose

Standalone PhreeqcRM test (no OpenFOAM) to verify that the KINETICS block produces correct calcite precipitation rates using the Plummer et al. (1978) rate law from phreeqc.dat. This is the lowest-level test in the validation ladder — pure chemistry, no transport.

## What It Tests

- PhreeqcRM KINETICS integration with Plummer rate law
- Precipitation occurs in all supersaturated cells (SI > 0)
- Rate increases with temperature (retrograde solubility)
- Calcite moles grow after kinetic timesteps
- Mass balance: Ca removed from solution matches calcite precipitated

## Case Setup

- 4 cells at T = 25, 50, 70, 90°C
- Supersaturated solution: Ca=3.5, C(4)=5.88, Na=charge, Cl=7.0 mmol/kgw, pH=8
- KINETICS: Calcite with PARM(1)=2e4, PARM(2)=0.6, m0=0.01 mol seed
- dt = 600 s (10 min), 5 timesteps
- SELECTED_OUTPUT: SI, Ca, C(4), Omega, pH, calcite moles

## Results

Initial SI ranges from 1.18 (25°C) to 2.09 (90°C), confirming retrograde solubility. After 5 timesteps, calcite moles increase at all temperatures with rate proportional to temperature. Ca is consumed from solution, and Ca-Calcite mass balance holds within 5%.

## Acceptance Criteria

| # | Criterion | Result |
|---|-----------|--------|
| 1 | Precipitation occurs in all supersaturated cells | PASS |
| 2 | Precipitation rate increases with temperature | PASS |
| 3 | Ca consumed from solution | PASS |
| 4 | Ca-Calcite mass balance within 5% | PASS |

**T-01: 4/4 CHECKS PASSED**

## How to Build and Run

```bash
cd ~/scaleFoam/cases/t01_kinetics_unit
make
./t01_kinetics_batch
```

Requires `PHREEQCRM_DIR` and `LD_LIBRARY_PATH` set (see Makefile).

## Files

- `t01_kinetics_batch.cpp` — standalone C++ test (links PhreeqcRM, no OpenFOAM)
- `Makefile` — build against PhreeqcRM
- `t01_kinetics_batch` — compiled binary
- `t01_results.csv` — per-step results (SI, Ca, calcite moles, Omega)

## Test ID

T-01 in project/VALIDATION.md
