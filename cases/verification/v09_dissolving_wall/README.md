# V-09: Dissolving Wall — Lévêque Mass Transfer Verification


## Purpose


Verify that scaleFoam's species transport equation (convection-diffusion)
correctly reproduces the analytical Lévêque solution for mass transfer from a
constant-concentration wall into laminar channel flow. This is a pure transport
verification — no chemistry, no thermal coupling.

### What It Tests


- Species advection-diffusion equation (`cEqn.H`)
- Bounded TVD scheme (`limitedLinear 1`) for species transport
- Wall boundary condition (fixedValue) for dissolved species
- Correct development of concentration boundary layer at high Sc

## Configuration


**Geometry:** 2D channel with solid substrate
- Fluid: 200 mm × 15 mm, 100 × 60 cells (graded toward wall, expansion ratio 5)
- Solid: 200 mm × 2 mm, 100 × 5 cells (uniform)
- First cell height: dy1 ≈ 100 μm

**Flow:**
- U_in = 0.01339 m/s (Re ≈ 500, laminar)
- Fully developing parabolic profile

**Species:**
- C_Ca = 0 at inlet (fresh fluid)
- C_Ca = 3.5 mol/m³ at wall (fixedValue — dissolving wall)
- D_Ca = 7.9 × 10⁻¹⁰ m²/s, Sc ≈ 1017
- C_C4, C_Na, C_Cl: uniform everywhere (no driving force)

**Chemistry:**
- chemistryInterval = 1,000,000 (effectively disabled)
- PhreeqcRM initialized for speciation only (v09_inert.pqi, no KINETICS)

**Numerics:**
- dt = 0.02 s, endTime = 120 s (6000 timesteps)
- Advection scheme: `Gauss limitedLinear 1` (TVD, bounded)
- Isothermal: T = 300 K throughout

## How to run


```
cd ~/scaleFoam/cases/v09_dissolving_wall
./Allclean && ./Allrun
```

Requires OpenFOAM v2312 environment and PhreeqcRM libraries.

## Results

### Analytical Reference


The Lévêque solution describes local mass transfer in the entry region
(Gz >> 1) of a channel with a constant-concentration wall:

$$Sh(x) = \frac{D_h}{\Gamma(4/3)} \left(\frac{\gamma_w}{9 D x}\right)^{1/3}$$

where $\gamma_w = 6 U_{mean}/h$ is the wall shear rate for fully developed
parabolic flow, and $\Gamma(4/3) = 0.893$.

For developing flow (Re = 500, entrance effects), the post-processing uses
the local $\gamma_w$ extracted from the simulation velocity field.

### Acceptance Criteria


| # | Criterion | Pass Condition | Result |
|---|-----------|---------------|--------|
| 1 | Ca diffuses from wall | Max C_Ca (wall cell) > 0.35 mol/m³ | 3.19 mol/m³ — **PASS** |
| 2 | Sh matches Lévêque | Mean \|error\| < 15% | 4.6% — **PASS** |
| 3 | Sh decreases with x | Sh(x < 50 mm) > Sh(x > 150 mm) | 161.7 > 54.3 — **PASS** |

**V-09: 3/3 CHECKS PASSED** (mean error 4.6%, max error 17.0%)

## Discussion


### Sherwood Number Comparison

The simulation Sh(x) matches the Lévêque analytical solution within 5% on
average across the channel (x > 5 mm). The error is largest near the inlet
(x < 20 mm) where:
1. Developing flow produces higher wall shear rates than fully-developed theory
2. The concentration BL is thinnest (1–2 cells), so discretization error is largest

Using the local γ_w from the simulation velocity field (rather than the
fully-developed theoretical value) accounts for the developing flow effect
and brings the comparison into close agreement.

### Wall Shear Rate

The simulation wall shear rate converges to the fully-developed theory
(γ_w = 5.36 /s) for x > 100 mm. Near the inlet, γ_w reaches 44.6 /s
due to the developing velocity boundary layer. This developing-flow effect
is physical and correctly captured.

### Concentration Profile

At x = 100 mm, the C_Ca profile shows the expected thin boundary layer
near the wall (δ_m ≈ 0.6 mm) with C_Ca → 0 in the bulk. The BL is well
resolved with ~4 cells inside it.

### Key Lessons from Development

1. **Initial condition matters:** Setting C_Ca = 3.5 everywhere (matching
   the wall BC) eliminates the driving force for mass transfer downstream.
   Must initialize C_Ca = 0 for the Lévêque comparison.

2. **Bounded schemes required:** Central differencing (`Gauss linear`)
   produces unphysical negative concentrations (C_Ca = −1.0). The TVD
   limiter (`limitedLinear 1`) eliminates this while maintaining
   second-order accuracy in smooth regions.

3. **Sufficient run time:** 30 s (2 flow-through times at U_mean) is
   insufficient — the near-wall fluid moves much slower than the bulk.
   120 s ensures the concentration BL reaches steady state at all
   x-locations (the BL-edge residence time at x = 200 mm is ~60 s).

## Status

V-09 in project/VALIDATION.md. **PASS**, 3/3 acceptance criteria (Results
table above). `0.orig/` is committed, so `./Allrun` is reproducible; not
re-run this pass. Mesh grading comment corrected 2026-09-02 (A-28, see
`system/blockMeshDict`); solver commit not recorded at run time; branch
`case-hygiene`.

## Provenance


- `Allrun` / `Allclean` — run/clean scripts
- `v09_inert.pqi` — inert PHREEQC input (speciation only, no kinetics)
- `constant.orig/` — physics files (thermophysicalProperties, speciesProperties)
- `post.py` — Lévêque comparison: computes Sh(x), 3 acceptance checks, 4-panel plot
- `v09_leveque_comparison.png` — Sh comparison, error, C(y) profile, γ_w(x)
