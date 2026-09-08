# V-03: Species Advection Verification


## Purpose


Verify that scaleFoam transports a passive scalar (species concentration) at the
correct velocity with zero numerical diffusion artifacts. This confirms the
advection term in the species transport equation is implemented correctly:

$$\frac{\partial C}{\partial t} + \nabla \cdot (\mathbf{u} C) = 0$$

This is the first transport verification case in the validation ladder (Stage 1).

### What It Tests


- Passive scalar advection in a uniform flow field
- Species concentration field ($C_{Ca}$) translated at the correct speed
- Mass conservation of the species transport equation
- Correct use of volumetric flux $\phi_V = \phi / \rho$ for molar concentration transport

## Configuration


| Parameter | Value |
|-----------|-------|
| Domain | 1D channel, 1.0 m long |
| Mesh | 200 cells (dx = 0.005 m), single fluid region |
| Velocity | U = 0.1 m/s (uniform) |
| Diffusivity | D = 0 (pure advection) |
| Initial condition | Step function: $C_{Ca} = 1.0$ for $x \geq 0.2$, else 0 |
| End time | 5 s |
| Time step | dt = 0.01 s (Co = 0.2) |

## How to run


```bash
cd ~/scaleFoam/cases/v03_species_advection/
./Allrun
```

Or step by step:

```bash
blockMesh
mkdir -p constant/fluid
cp -r constant/polyMesh constant/fluid/polyMesh
setFields -region fluid
scaleFoam
python3 post.py       # prints pass/fail
python3 plot.py       # generates v03_advection.pdf
```

## Results

### Analytical Solution


After $t = 5$ s, the step front translates from $x_0 = 0.2$ m to:

$$x_{front} = x_0 + U \cdot t = 0.2 + 0.1 \times 5 = 0.7 \text{ m}$$

Mass integral is conserved exactly.


| Check | Result | Criterion | Status |
|-------|--------|-----------|--------|
| Step position | 0.6993 m (error = 0.14 cells) | < 1 cell (0.005 m) | PASS |
| Mass balance | Relative error = 1.83e-9 | < 1e-6 | PASS |

## Discussion


### What the plot shows

**v03_advection.png:**

The initial step (grey, t = 0) is a sharp discontinuity at x = 20 cm. After
5 s of advection at U = 0.1 m/s, the step has translated to x = 70 cm
(black curve). The red dashed line marks the analytical front position. The
numerical front aligns with the analytical position to within 0.14 cells
(0.7 mm), confirming the advection velocity is correct.

### Front smearing

The most visible feature is the smoothing of the sharp step into an S-shaped
transition spanning approximately 8-10 cells (~4-5 cm). This is numerical
diffusion introduced by the advection
scheme. Pure advection of a discontinuity is a severe test for any finite
volume method: the exact solution is a zero-width step, but discrete schemes
necessarily spread it over a few cells.

The degree of smearing depends on the advection scheme, mesh resolution, and
Courant number. With Co = 0.2 and 200 cells, the front remains well-resolved
— the transition from C = 0 to C = 1 occurs over about 2.5% of the domain
length, and no oscillations (Gibbs-type ringing) appear on either side of the
front. This is characteristic of limited schemes, which sacrifice sharpness to
maintain boundedness.

### Mass conservation

The domain integral of C_Ca is conserved to relative error 1.83e-9, which is
machine precision for double arithmetic accumulated over 500 timesteps. This
confirms that the volumetric flux formulation (phi_V = phi/rho) correctly
transports molar concentrations without spurious sources or sinks. The
volumetric flux correction is essential because OpenFOAM's chtMultiRegionFoam
stores mass flux (phi = rho * U * A_f) in the phi field, but species
concentrations in mol/m3 must be advected with the volumetric velocity.

### Implications for reactive transport

For the SNIA coupling (Stage 2+), numerical diffusion at sharp concentration
fronts means that the mixing zone is wider than physical diffusion alone
would produce. In the Engesgaard-Kipp benchmark (W-01), this manifests as a
slightly broader reactive front. The effect is controlled by mesh refinement
and scheme choice, and is documented rather than eliminated — it is an
inherent property of Eulerian transport on finite volume meshes.

## Status

**V-03** in the project validation matrix (VALIDATION.md). **PASS**, 2/2
acceptance criteria (Results table above), as recorded before this pass;
not re-run (see below).

**This case's `Allrun` cannot currently complete from a clean checkout.**
Attempting to re-run it 2026-09-02 (branch `case-hygiene`) failed:
`scaleFoam` exits with `FOAM FATAL ERROR: cannot find file
".../0/fluid/p"`. Neither `0/` nor `0.orig/` is present in this directory,
and `git log --diff-filter=D --all` shows none was ever committed or
deleted; the initial conditions this case needs were never added to the
repository. The existing `v03_advection.png`/`.pdf` and the Results table
above predate this gap and were not reproduced this pass; reconstructing
`0/fluid/{p,T,U,C_Ca}` from the Configuration table's stated values risks
producing a result that does not match the one plotted (boundary conditions
for `p` and `T` are not fully specified anywhere in this README), so no
attempt was made to invent them. This is a real defect in the case, not
merely a stale comment; it should be fixed by committing the actual
`0/fluid/` (or `0.orig/`) used for the recorded run, not by reconstructing
new files. V-04 has the same defect (see its README).

> **Correction, 2026-09-02.** This README attributed the front smearing to a TVD scheme. The case runs `div(phiV,C_Ca) Gauss linearUpwind grad(C_Ca)`, which is **not TVD** — it is an unlimited second-order upwind and can overshoot. The smearing observed here is therefore not the boundedness trade-off a TVD limiter makes. Every reactive case in porousMedia4Foam uses a bounded or TVD scheme (`Gauss upwind`, `bounded Gauss vanLeer`, `bounded Gauss SFCD`); `linearUpwind` appears nowhere in that suite.

## Provenance


| File | Description |
|------|-------------|
| `Allrun` | Automated run script |
| `Allclean` | Clean script (removes time dirs, logs, mesh) |
| `post.py` | Verification script — checks position error and mass balance |
| `plot.py` | Generates publication figure: $C_{Ca}(x)$ at $t = 0$ and $t = 5$ s |
| `system/blockMeshDict` | 200-cell 1D mesh |
| `system/setFieldsDict` | Step initial condition at $x = 0.2$ |
| `system/controlDict` | dt = 0.01 s, endTime = 5 s |
| `constant/fluid/speciesProperties` | Species list with $D_{Ca} = 0$ |
