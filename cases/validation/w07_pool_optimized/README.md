# W-07 Optimized: 4" Glass Tube Pool with Water Bath


## Purpose

### Overview

Optimized variant of W-07 with reduced tube diameter and water bath BC.
2D axisymmetric wedge, CHT (SS 316L coupon + water), Boussinesq buoyancy,
laminar natural convection.

**Purpose:** Verify that near-coupon physics (T_wall, h, flow pattern) are
preserved in a smaller, more practical apparatus. Water bath BC provides
stable bulk temperature.

## Configuration

### Geometry (vs Original)

| Parameter       | Optimized 4"   | Original 6"    |
|-----------------|----------------|----------------|
| Tube OD         | 4" (101.6 mm)  | —              |
| Tube ID         | 88.8 mm        | 139.7 mm       |
| r_tube          | 44.4 mm        | 69.85 mm       |
| Height          | 200 mm         | 335 mm         |
| Volume          | 1.24 L         | 5.13 L         |
| Annulus/coupon   | 7.8            | 20.7           |

### Mesh

- 10,800 cells total
- Near-wall: same resolution as original (dy1 ~ 6 um)
- Radial: inner 40 cells (0-3mm), outer 30 cells (3-15mm), annulus 20 cells
- Vertical: 120 cells (graded)

### Boundary Conditions

- Coupon bottom: fixedValue T = 343 K (70 C)
- **Tube wall: fixedValue T = 298 K (water bath)**
- **Top: fixedValue T = 298 K (water bath)**
- PTFE bottom: zeroGradient (adiabatic)

## How to run

```bash
source /usr/lib/openfoam/openfoam2312/etc/bashrc
./Allrun
```

## Results

### Phase 1 Results (t=300 s, flow development)


### Comparison vs Original (at t=300 s)
| Quantity              | Opt 4"  | Orig 6" | Delta |
|-----------------------|---------|---------|-------|
| T_wall stagnation     | 45.6 C  | 44.5 C  | +2.5% |
| T_wall mean           | 53.6 C  | 53.1 C  | +1.0% |
| Max velocity          | 206 mm/s| 223 mm/s| -7.5% |
| Bulk T (>50mm)        | 26.7 C  | 26.2 C  | +1.9% |

**Key finding:** Near-coupon physics preserved within 1-2%. Water bath
keeps bulk temperature stable (vs adiabatic walls causing continuous rise).

### Phase 2 (deposition)

Corrected 2026-09-02: this section previously read "Running: Phase 2
launched (300-1500 s)... ETA: ~5 hours from session start", left over from
Session 77 and never updated. `deposition_profiles.png`,
`deposition_timeline.png`, `deposition_topdown.png` and the
`phase2_progress_*.png` figures are on disk, so Phase 2 did complete at
some point after that session; no log or CSV with the final numeric
deposition rate is on disk (only `conservationCheck_fluid.dat`, a species
mass check, and the figures themselves), and no time directories remain to
regenerate one. The completion numbers are therefore not stated here
rather than read off a figure.

## Status

Phase 1: near-coupon physics preserved within 1-2% of the original W-07
geometry (Results table above). Phase 2: completed (see the correction in
Results above) but its final numbers are not recorded in this repository.
Heavy natural-convection run; not re-run this pass. Solver commit not
recorded at run time; branch `case-hygiene`, reviewed 2026-09-02.

## Provenance

### Post-Processing Scripts

- `plot_comparison.py` — 6-figure comparison vs original W-07
- `plot_deposition_comparison.py` — deposition overlay (rerun after Phase 2)

### Generated Figures

- `comparison_T_full.png` — side-by-side full domain T contours
- `comparison_nearwall.png` — near-wall T + velocity (2x2)
- `comparison_wall_profiles.png` — T_wall and h overlays
- `comparison_velocity.png` — full domain |U| + flow vectors
- `comparison_vertical.png` — vertical T, Uy, |U| profiles
- `comparison_topdown.png` — top-down h distribution
- `deposition_*.png` — deposition analysis (original only until Phase 2 completes)

## History

### Session History

- Session 77: Case created from w07_pool, geometry optimized, Phase 1 complete,
  comparison vs original, Phase 2 launched
