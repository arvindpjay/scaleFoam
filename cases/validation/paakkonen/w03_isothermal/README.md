# W-03: Pääkkönen 2D Channel — Laminar Isothermal Scaling


## Purpose


First validation of scaleFoam's kinetic precipitation model against the Pääkkönen et al. (2016) experimental geometry. Laminar flow (Re=500) with low heat flux — tests whether the solver produces physically reasonable deposition at long duration (86,400 s = 24 h) with physical kinetic parameters.

### What It Tests


- Wall-only kinetics (ADR-014) with Plummer et al. (1978) rate law from phreeqc.dat
- Long-duration precipitation (86,400 s) at physical kinetic parameters (PARM(1)=2e4, m0=0.01)
- Frozen flow strategy: Phase 1 develops velocity, Phase 2 runs chemistry-only
- CHT coupling between fluid and solid regions
- SI > 0 at heated wall (retrograde solubility drives supersaturation)

## Configuration


| Parameter | Value |
|-----------|-------|
| Re | 500 (laminar) |
| q'' | 5 kW/m² |
| T_inlet | 303 K (30°C) |
| Channel length | 215 mm, heated over its whole length |
| Channel height | 19 mm (Pääkkönen thesis §3.4.1) |
| PARM(1) | 2e4 (physical Plummer rate law) |
| m0 | 0.01 mol (seed) |
| dt | 0.1 s |
| Phase 1 | 0–2 s (full PIMPLE, flow development) |
| Phase 2 | 2–86,400 s (frozen flow, energy + species only) |

## How to run


```bash
source /usr/lib/openfoam/openfoam2312/etc/bashrc
cd ~/scaleFoam/cases/w03_paakkonen_isothermal
./Allclean && ./Allrun
python3 post.py
```

## Results


From STAGE-CURRENT.md: 5/5 PASS at t=82,802 s.

- Rate: 5.07e-7 mol/m³/s
- Scale: 1.30 nm
- SI_wall: 1.28
- Wall-only kinetics with PARM(1)=20, PARM(2)=0

### Acceptance Criteria


| # | Criterion | Result |
|---|-----------|--------|
| 1 | Deposition occurs (scaleThickness > 0) | PASS |
| 2 | Wall temperature elevated (CHT working) | PASS |
| 3 | SI > 0 at wall (supersaturation) | PASS |
| 4 | Precipitation rate > 0 at wall | PASS |
| 5 | Ca consumed (outlet < inlet) | PASS |

**W-03: 5/5 CHECKS PASSED**

## Status


W-03 in project/VALIDATION.md. **PASS**, 5/5 acceptance criteria
(Results table above, t=82802 s). Not re-run this pass; existing data
reviewed (source: STAGE-CURRENT.md per the Results section). Solver commit
not recorded; branch `case-hygiene`, reviewed 2026-09-02.

## Provenance


- `Allrun` / `Allclean` — run/clean scripts (two-phase strategy)
- `post.py` — 5 acceptance criteria checks
- `system/controlDict` — endTime=86400, dt=0.1
- `constant/` — mesh, thermophysical, species, PHREEQC input
