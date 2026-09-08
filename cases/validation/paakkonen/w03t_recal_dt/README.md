# Case: w03t_recal_dt — $A_r$ Recalibration with $D\left(T\right)$


## Purpose


> **Basis note (ADR-031, added 2026-09-01).** The μm/day figures below are
> *dense-calcite-equivalent* thickness (ρ = 2710 kg/m³). The Pääkkönen deposit is
> 59% porous (ρ_f = 1104 kg/m³), so μm/day-to-μm/day is **not** a like-for-like
> comparison and ADR-031 mandates a mass-deposition-rate basis for the verdict.
> On that basis the calibration point agrees at 0.79× (0.292 vs 0.370e-6 kg/m²s),
> inside the ±47% band, and ADR-031 concluded no A_r recalibration is needed.
> The thickness numbers stand as reported; the *comparison* runs on mass rate.


Determine whether increasing the pre-exponential factor $A_r$ can close the gap between scaleFoam's predicted deposition rate (15.3 μm/day) and the Pääkkönen et al. experimental target (29 μm/day, ±47% uncertainty), with the transport model locked at $D\left(T\right)$ + $\mathrm{Sc}_t = 0.7$ + $N_y = 80$.

## Configuration


- **Base case:** s03_sct_sensitivity (same mesh/geometry as w03t_recalibrated)
- **Transport model:** $D\left(T\right)$ enabled (v0.10.0), $\mathrm{Sc}_t = 0.7$, chemistryLayers = 5, $N_y = 80$
- **Phase 1:** 5 s flow development (shared initial field)
- **Phase 2:** 500 s production per $A_r$ value (frozenFlow, chemistryInterval = 10)

### Fouling Kinetics


The surface reaction rate follows:

$$R = A_r \exp\left(\frac{-E_a}{RT}\right) \left(\Omega - 1\right)^n$$

where $A_r$ is the pre-exponential factor (mol/m²/s), $E_a = 48$ kJ/mol (provisional), $\Omega$ is the saturation index, and $n = 1$.

## How to run

```bash
source /usr/lib/openfoam/openfoam2312/etc/bashrc
./Allrun
python3 post.py
```

## Results


| $A_r$ \[mol/(m²·s)\] | ×baseline | Rate \[mol/m³/s\] | Growth \[μm/day\] | % of Pääkkönen |
|---|---|---|---|---|
| 1.366 | 1.0× | 0.2802 | 15.3 | 53% |
| 2.600 | 1.9× | 0.3300 | 18.0 | 62% |
| 5.000 | 3.7× | 0.3798 | 20.7 | 71% |
| 10.000 | 7.3× | 0.4302 | 23.4 | 81% |

All results fall within Pääkkönen's ±47% experimental uncertainty band (15–43 μm/day).

![A_r recalibration results](ar_recalibration.png)

### References


- ADR-016: Custom fouling RATES block
- ADR-017: $D\left(T\right)$ temperature-dependent diffusivity
- ADR-020: $A_r$ recalibration decision
- STAGE-5-TRANSPORT-ANALYSIS.md, Section 7, Step 5

## Discussion

### Key Finding: Transport Ceiling


A 7.3× increase in $A_r$ produces only a 1.53× increase in growth rate. The system is **deeply transport-limited** ($\mathrm{Da}_{mt} \gg 1$). Diffusion of $\mathrm{Ca}^{2+}$ through the viscous sublayer caps the achievable deposition rate regardless of how fast the surface reaction kinetics are driven.

This confirms that the deposition rate is governed by the mass-transfer resistance at the wall, not by the intrinsic reaction kinetics. Increasing $A_r$ further yields diminishing returns and, at $A_r = 10.0$, produces extensive "Negative moles" warnings from PhreeqcRM (the reaction consumes more $\mathrm{Ca}^{2+}$ than is available in wall cells per chemistry step).

### Decision


**Keep $A_r = 1.366$ as interim value. Do not force-fit.**

The remaining gap between simulation (15.3 μm/day) and the Pääkkönen central estimate (29 μm/day) is attributable to:

1. **Provisional $E_a = 48$ kJ/mol** — will be replaced by experimentally measured activation energy from EXP-POOL-01.
2. **No deposit porosity model** — solid CaCO$_3$ density assumed; real deposits are porous, so the apparent thickness growth would be larger.
3. **Experimental uncertainty** — the ±47% band already encompasses the simulation result.

Force-fitting $A_r$ to match the central experimental value would mask these physics gaps and produce a calibration that is not transferable to other conditions.

## Status

All four $A_r$ legs fall within Pääkkönen's +/-47% band (Results table
above); the transport-ceiling finding (7.3x in $A_r$ giving only 1.53x in
rate) is the substantive result, not a pass/fail criterion. Heavy multi-run
sweep; not re-run this pass, existing `ar_recalibration.png` and Results
table reviewed. Solver commit not recorded; branch `case-hygiene`, reviewed
2026-09-02.

## Provenance


| File | Description |
|---|---|
| `Allrun` | Run script |
| `w03_fouling.pqi` | PHREEQC input with RATES/KINETICS blocks |
| `speciesProperties.base` | Base species properties template |
| `post.py` | Post-processing script |
| `ar_recalibration.png` | Results plot |
| `run_ar_5.0/`, `run_ar_10.0/` | Per-leg case copies (each holds its own `conservationCheck_fluid.dat`) |

Corrected 2026-09-02: this table previously listed a `results/` directory
and `log.scaleFoam.ar_*` files that are not on disk; replaced with what
is actually present (`run_ar_5.0/`, `run_ar_10.0/`).
