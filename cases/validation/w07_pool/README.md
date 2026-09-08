# W-07: EXP-POOL-01 Static Pool Natural Convection


## Purpose

### Overview

2D axisymmetric wedge simulation of natural convection in a sealed water pool
with a heated coupon at the bottom. CHT (conjugate heat transfer) coupling
between SS 316L coupon (solid) and water (fluid). Boussinesq buoyancy, laminar.

**Purpose:** Provide CFD-assisted mass transfer coefficient (km) for the pool
experiment, evaluate whether the pool is reaction-limited (Da_m << 1), and
test kinetic deposition under natural convection.

## Configuration

### Geometry

- Coupon: r = 0..15 mm, y = -4..0 mm (SS 316L, 30 mm diameter)
- Fluid:  r = 0..69.85 mm, y = 0..335 mm (6" OD tube, ID=139.7 mm)
- PTFE annular bottom: r = 15..69.85 mm, y = 0 (adiabatic, not meshed)
- Volume: 5.13 L

### Mesh

- 16,000 cells total (4,100 fluid + solid)
- Near-wall: dy1 ~ 6 um (10 cells in concentration BL, delta_c ~ 60 um)
- Radial: inner 40 cells (0-3mm), outer 30 cells (3-15mm), annulus 30 cells
- Vertical: 160 cells (graded, 3% height gets 50% cells)

### Boundary Conditions

- Coupon bottom: fixedValue T = 343 K (70 C)
- Tube wall + top: zeroGradient (adiabatic)
- PTFE bottom: zeroGradient (adiabatic)

### Two-Phase Run

- **Phase 1 (0-300 s):** Flow development, no chemistry (chemistryInterval=999999)
- **Phase 2 (300-1500 s):** Live flow + chemistry, chemistryInterval=1

## How to run

```bash
source /usr/lib/openfoam/openfoam2312/etc/bashrc
./Allrun
```

## Results

### Key Results


### Phase 1 (flow development)
- T_wall (coupon surface): 61.1 C +/- 2 C (oscillating, quasi-steady)
- Bulk T rising at 4.21 C/hr (adiabatic walls, no steady state)
- |U|_max: 54-59 mm/s (buoyant plume), return flow ~9 mm/s
- q'' = 35.9 kW/m2, h = 999 W/(m2K)

### Phase 2 (deposition)
- Scale: 0.087 um mean, 0.256 um max at t=1481 s
- Growth rate: 0.264 um/hr (linear, no Kern-Seaton)
- Ca depletion: ~21% (bulk)
- Omega at wall: 4.9-17.7 (bullseye pattern)

### Key Deliverable: km for Pool
- Nu_sim = 11.8 (77% of Lloyd-Moran correlation)
- Sh = Nu * (Sc/Pr)^(1/3) = 59.5
- **km = 9.5e-6 m/s**
- **Da_m = 0.002-0.018** (deep reaction-limited)
- Transport correction < 2% -> pool ideal for kinetic calibration

### Deposition Pattern

- Bullseye: peak at stagnation (r=0), dip at r=5-7mm (flow turning zone),
  secondary peak near coupon edge
- 9.7x max/min ratio across coupon
- Radial scale pattern tracks Omega, which tracks T_wall and Ca depletion

## Status

Not a pass/fail acceptance test; a CFD-assisted characterization run whose
deliverable is $k_m$ (Key Deliverable above): $Da_m$ = 0.002-0.018, deep
reaction-limited, transport correction under 2%. Superseded by
`w07_pool_optimized/` for the deposition comparison (see that case).
Heavy natural-convection run; not re-run this pass, existing data and
figures reviewed. Solver commit not recorded at run time; branch
`case-hygiene`, reviewed 2026-09-02.

## Provenance

- `Allrun` — two-phase run script
- `w07_pool_fouling.pqi` — PHREEQC kinetics input
- `speciesProperties.base` — species transport template
- `plot_*.py` — various post-processing scripts
- `*.png` — generated figures

## History

### Session History

- Session 76: Case created, Phase 1 + Phase 2 completed
- Session 77: Phase 2 extended to t=1481 s, deposition analysis
