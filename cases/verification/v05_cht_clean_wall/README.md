# V-05: Conjugate Heat Transfer — Clean Wall


## Purpose


Verify the conjugate heat transfer (CHT) coupling between fluid and solid
regions in scaleFoam. A 2D channel flow with a heated stainless steel substrate
tests the full multi-region energy equation, wall coupling, and confirms that
species fields remain passive (no spurious source terms).

$$\rho c_p \left(\frac{\partial T}{\partial t} + \mathbf{u} \cdot \nabla T\right) = \nabla \cdot (k \nabla T)$$

This is the final Stage 1 verification case, testing the complete solver
(flow + energy + species) before chemistry coupling is added.

### What It Tests


- Multi-region CHT: fluid energy equation coupled to solid conduction
- Interface BC: `turbulentTemperatureCoupledBaffleMixed` (heat flux continuity)
- Wall heat flux BC: `externalWallHeatFluxTemperature` on heated wall
- Energy balance: bulk temperature rise matches $\Delta T_b = q'' L / (\rho U H c_p)$
- Species passivity: uniform $C_{Ca}$ remains uniform with no drift

## Configuration


| Parameter | Value |
|-----------|-------|
| **Geometry** | |
| Channel (fluid) | 200 mm x 15 mm (L x H) |
| Substrate (solid) | 200 mm x 2 mm (SS 316L) |
| Mesh (fluid) | 200 x 40 cells, two-segment grading, corrected 2026-09-02: wall-adjacent cell 0.515 mm (coarsest in its segment), not fine at the wall; see Notes |
| Mesh (solid) | 200 x 10 cells, uniform |
| **Flow** | |
| Re | 500 (laminar) |
| $U_{in}$ | 0.01339 m/s |
| $T_{in}$ | 300 K |
| **Fluid properties** | |
| $\rho$ | 996 kg/m$^3$ |
| $c_p$ | 4182 J/(kg K) |
| $\mu$ | $8 \times 10^{-4}$ Pa s |
| Pr | 5.43 |
| **Solid properties (SS 316L)** | |
| $k_s$ | 16.3 W/(m K) |
| $\rho_s$ | 8000 kg/m$^3$ |
| $c_{p,s}$ | 500 J/(kg K) |
| **Thermal BCs** | |
| Heated wall (bottom of solid) | $q'' = 6000$ W/m$^2$ (constant flux) |
| Fluid-solid interface | Coupled (flux/temperature continuity) |
| Top wall (fluid) | Adiabatic |
| **Species** | |
| $C_{Ca}$ | Uniform 2.5 mol/m$^3$ (should remain unchanged) |

## How to run


```bash
cd ~/scaleFoam/cases/v05_cht_clean_wall/
./Allrun
```

Or step by step:

```bash
blockMesh
topoSet                                          # define fluid/solid cellZones
restore0Dir                                       # copy 0.orig/ to 0/
splitMeshRegions -cellZones -overwrite            # create fluid/ and solid/ regions
rm -f 0/solid/{U,p_rgh,C_Ca,cellToRegion}        # remove fluid-only fields from solid
rm -f 0/fluid/cellToRegion
changeDictionary -region fluid                    # apply fluid-specific BCs
changeDictionary -region solid                    # apply solid-specific BCs
scaleFoam
python3 post.py                                   # prints pass/fail
python3 plot.py                                   # generates v05_*.pdf figures
```

## Results

### Analytical Reference


Bulk temperature rise from energy balance:

$$\Delta T_b = \frac{q'' L}{\rho U H c_p} = \frac{6000 \times 0.2}{996 \times 0.01339 \times 0.015 \times 4182} \approx 14.3 \text{ K}$$

For fully developed laminar flow in a channel with uniform wall heat flux,
the Nusselt number approaches:

$$Nu_{fd} = 5.385 \quad \text{(one wall heated, other adiabatic)}$$


| Check | Result | Criterion | Status |
|-------|--------|-----------|--------|
| Energy balance | Mean T error = 0.14 K | < 2 K | PASS |
| Species uniformity | Max $C_{Ca}$ deviation < $10^{-10}$ | < $10^{-6}$ | PASS |
| Fluid T range | 299.7 -- 307.4 K | Physically reasonable | PASS |
| Solid T range | 304.6 -- 309.2 K | $T_{solid} > T_{fluid}$ at wall | PASS |

## Discussion


### What the plots show

**Temperature contour (v05_temperature_contour.png):**

The 2D field shows the thermal boundary layer developing along the heated
wall (bottom). The solid substrate (below y = 0, marked "Solid") appears as
a thin bright band at nearly uniform temperature across its 2 mm thickness,
confirming that the SS 316L (k_s = 16.3 W/(mK)) offers low thermal
resistance. The fluid bulk (most of the domain above y ~ 2 mm) remains
near the inlet temperature of 300 K (dark), while a thin thermal boundary
layer grows along the fluid-solid interface. The boundary layer is thinnest
at the inlet (x = 0) and grows downstream, consistent with thermal
development in laminar channel flow.

**Left panel — Axial temperature profiles (v05_temperature_profiles.png):**

Two features are notable:

1. **Wall temperature (T_wall, red curve):** Rises sharply at the inlet from
   300 K to ~306 K within the first 25 mm, then levels off to ~307.5 K by
   mid-channel. This steep initial rise occurs in the thermal entrance region
   where the boundary layer is thin and the local heat transfer coefficient
   is highest. As the boundary layer grows, T_wall asymptotically approaches
   a constant offset above T_bulk — the thermally fully developed condition.

2. **Bulk temperature (T_bulk, blue curves):** The numerical T_bulk (solid
   blue) rises linearly, closely tracking the analytical energy balance
   prediction (dashed blue). The domain mean temperature error is 0.14 K,
   well within the 2 K acceptance limit. The slight offset between numerical
   and analytical reflects two approximations: (a) the numerical "bulk"
   temperature is an arithmetic mean across the channel height rather than a
   mass-flow-weighted average, and (b) the analytical expression assumes a
   fully developed velocity profile, whereas the numerical solution resolves
   the hydrodynamic entry length.

**Right panel — Outlet temperature profile (v05_temperature_profiles.png):**

The outlet T(y) profile at x = 200 mm shows the characteristic shape for
laminar channel flow with one heated wall: a steep gradient near the heated
surface (y ~ 0) transitioning to a nearly uniform core at the inlet
temperature (~300 K). The solid region (below y = 0) shows the temperature
dropping from the heated bottom boundary (~309 K) through the substrate to
the fluid interface (~307 K), with nearly linear variation across the thin
substrate — consistent with steady-state conduction.

### Thermal boundary layer thickness

The thermal boundary layer thickness can be estimated from the outlet
profile. The fluid temperature departs from the bulk value (300 K) at about
y ~ 3 mm, giving delta_T ~ 3 mm at x = 200 mm. The theoretical fully
developed thermal boundary layer for this geometry (Re = 500, Pr = 5.43)
fills about 20% of the channel height, consistent with this observation.

### Species passivity

The C_Ca field was initialized to a uniform 2.5 mol/m3 and remained uniform
to machine precision (max deviation < 1e-10 mol/m3) throughout the
simulation. This confirms that the species transport equation introduces no
spurious source terms, numerical drift, or coupling to the thermal field in
the absence of chemistry. The species field is completely decoupled from the
energy equation, as intended for Stage 1 (chemistry coupling is added in
Stage 2).

### Significance for later stages

This case establishes the baseline thermal field that V-07 (Stage 3) builds
upon. The same geometry, flow conditions, and mesh are reused in V-07 with
increased heat flux (50 kW/m2 instead of 6 kW/m2) to produce a wider
temperature range. The CHT coupling between fluid and solid regions is
verified here; V-07 adds the PhreeqcRM coupling to test temperature-dependent
chemistry.

### Notes


- **Mesh grading corrected 2026-09-02 (A-28).** This note previously claimed a
  first cell of "~0.1 mm, graded toward the heated wall" resolving the thermal
  boundary layer. `system/blockMeshDict:55` sets
  `simpleGrading (1 ((0.3 0.4 0.25)(0.7 0.6 4.0)) 1)` on the 200x40 fluid
  block: the first segment (30% of the 15 mm height, 16 of 40 cells) has
  ratio 0.25, so cells **shrink moving away from the wall** within that
  segment, which makes the wall-adjacent cell the coarsest cell in that
  segment, not the finest. Applying the grading law: wall cell (y = 0)
  = 0.515 mm; the cells then shrink to 0.129 mm at the end of the first
  segment, before the second segment (ratio 4.0) grows them back out to
  0.803 mm at the unheated top wall. The mesh is graded toward **both**
  channel walls, coarsest at 30% of the height from the bottom, not
  monotonically refined toward the heated wall. This does not overturn the
  case's PASS (the acceptance criteria do not depend on the resolution
  claim), but the boundary-layer-resolution rationale in this note was
  wrong. `v07_nonisothermal_equilibrium` and `v08_kinetic_precipitation` use
  the same two-segment grading law at a coarser 50x20 resolution (wall cell
  1.017 mm); `s01_splitting_comparison` and `s02_chemistry_interval` share
  that 50x20 `blockMeshDict`, not this case's 200x40 one — see those four
  READMEs for their own corrected mesh statements.
- `0.orig/` + `restore0Dir` pattern ensures clean reproducibility. The
  `splitMeshRegions` command creates per-region fields from the top-level `0/`
  directory, so a fresh `0/` is needed each time.
- Species fields are present but passive — no reaction source terms in Stage 1.
  Their uniformity confirms the solver does not introduce spurious sources.

## Status

**V-05** in the project validation matrix (VALIDATION.md). **PASS**, 4/4
checks (Results table above). Mesh grading claim corrected 2026-09-02
(A-28, see Notes above). Not re-run this pass; existing PASS results and
figures reviewed. Solver commit not recorded; branch `case-hygiene`,
reviewed 2026-09-02.

## Provenance

### Outputs


| File | Description |
|------|-------------|
| `v05_temperature_contour.pdf` | 2D temperature contour across fluid + solid |
| `v05_temperature_profiles.pdf` | Wall/bulk $T(x)$ and outlet $T(y)$ profiles |


| File | Description |
|------|-------------|
| `Allrun` | Automated run script (mesh, split, BCs, solve, post) |
| `Allclean` | Clean script |
| `post.py` | Verification script — checks energy balance and species uniformity |
| `plot.py` | Generates publication figures (contour + profiles) |
| `0.orig/` | Initial fields before region splitting |
| `system/blockMeshDict` | Combined fluid+solid mesh |
| `system/topoSetDict` | Defines fluid and solid cellZones |
| `system/fluid/` | Fluid-region fvSchemes, fvSolution, changeDictionaryDict |
| `system/solid/` | Solid-region fvSchemes, fvSolution, changeDictionaryDict |
| `constant/fluid/thermophysicalProperties` | Water: heRhoThermo + rhoConst |
| `constant/solid/thermophysicalProperties` | SS 316L: heSolidThermo + constIso |
| `constant/regionProperties` | Maps regions to fluid/solid types |
