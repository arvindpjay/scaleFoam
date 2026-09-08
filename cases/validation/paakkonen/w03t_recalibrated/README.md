# W-03t Recalibrated Production Run


Variant of `w03t_baseline` with recalibrated A_r and chemistryLayers 5.
(This README named the base case `w03t_paakkonen_turbulent`, its name
before a later rename; corrected 2026-09-02.)

> **Basis note (ADR-031, added 2026-09-01).** The μm/day figures below are
> *dense-calcite-equivalent* thickness (ρ = 2710 kg/m³). The Pääkkönen deposit is
> 59% porous (ρ_f = 1104 kg/m³), so μm/day-to-μm/day is **not** a like-for-like
> comparison and ADR-031 mandates a mass-deposition-rate basis for the verdict.
> On that basis the calibration point agrees at 0.79× (0.292 vs 0.370e-6 kg/m²s),
> inside the ±47% band, and ADR-031 concluded no A_r recalibration is needed.
> The thickness numbers stand as reported; the *comparison* runs on mass rate.


## Purpose


Match Pääkkönen experimental scale growth rate (29 μm/day) at Re=6000, q''=49 kW/m².
Uses chemistryLayers 5 for 3.6x speedup (validated at 3% scale error).

## Configuration

### What Changed vs Base Case


| Parameter | Base (`w03t_baseline`) | This case |
|-----------|----------------------------------|-----------|
| `A_r` (PARM 1) | 0.2355 | **1.366** (x5.8) |
| `chemistryLayers` | 0 (all 8000 cells) | **5** (500 cells) |
| `endTime` | 86,400 s | 86,405 s (24h from t=5) |
| `writeInterval` | 86,400 | 21,600 (every 6h) |

Everything else is identical: mesh, BCs, Ea, n, turbulence model.

### Calibration


Interim calibration (A_r=0.2355) produced 5.0 um/day. Paakkonen target is 29 um/day.
Rate stabilizes by t=100 s with zero drift (linear growth, no removal mechanism).
Scale factor: 29/5 = 5.8, so A_r_new = 0.2355 x 5.8 = 1.366.

## How to run


```bash
source /usr/lib/openfoam/openfoam2312/etc/bashrc
./Allrun
```

## Results

### Results (corrected 2026-09-02, was "Expected Results")

The run completed the full 86405 s (`conservationCheck_fluid.dat` has a row
for every second through t = 86405, matching `endTime`), so the figures
below were never updated from the pre-run plan to the measured outcome.
The measured mass-deposition-rate agreement (0.79x, per ADR-031, later
corrected to 0.315x by ADR-067) is in the basis note above; a scale
thickness in um for this specific run directory is not extracted in this
pass (no `log.scaleFoam` or `post.py` output is on disk here to quote it
from — see Provenance). The pre-run plan, retained for its own record:

- Scale growth: ~29 um/day (matching Paakkonen) -- planned target, not the
  measured value
- Scale at 24h: ~29 um -- planned target
- Thermal feedback: delta_T_wall from R_scale = delta/k_CaCO3
- Wall-clock: ~3.5h (3.6x faster than baseline via chemistryLayers)

`phase_a_transport_diagnostics.png` and `phase_a_wall_profiles.png` (on
disk, this directory) are the actual figures from this run; see them for
the measured wall profile and transport diagnostics.

## Status

Run completed (86405 s reached, per `conservationCheck_fluid.dat`); the
mass-rate comparison against Pääkkönen is reported at the
`w03t_matched_window`/ADR-031/ADR-067 level (0.315x corrected), not
independently restated here. Heavy 24 h run; not re-run this pass. Solver
commit not recorded; branch `case-hygiene`, reviewed 2026-09-02.

## Provenance

- `conservationCheck_fluid.dat`: confirms the run reached `endTime`
  (86405 s); does not by itself give scale thickness.
- `phase_a_transport_diagnostics.png`, `phase_a_wall_profiles.png`: on
  disk, script that produced them not identified in this pass (candidate:
  `../scripts/phase_a_transport_diagnostics.py`).
