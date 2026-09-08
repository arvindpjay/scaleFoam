# V-04: Species Diffusion Verification


## Purpose


Verify that scaleFoam correctly solves the diffusion equation for a species
concentration field. A Gaussian pulse spreads according to the analytical
solution, confirming the Laplacian term is implemented correctly:

$$\frac{\partial C}{\partial t} = D \nabla^2 C$$

This is the second transport verification case in the validation ladder (Stage 1).

### What It Tests


- Pure diffusion of a species concentration field ($C_{Ca}$) with no flow
- Gaussian spreading rate matches the analytical solution
- Mass conservation of the diffusion equation
- Correctness of the diffusion coefficient lookup from `speciesProperties`

## Configuration


| Parameter | Value |
|-----------|-------|
| Domain | 1D channel, 1.0 m long |
| Mesh | 400 cells (dx = 0.0025 m), single fluid region |
| Velocity | U = 0 (no flow) |
| Diffusivity | $D_{Ca} = 10^{-5}$ m$^2$/s |
| Initial condition | Gaussian: $C(x,0) = \exp\left(-\frac{(x - 0.5)^2}{2 \sigma_0^2}\right)$, $\sigma_0 = 0.02$ m |
| End time | 1 s |
| Time step | dt = 0.001 s |

## How to run


```bash
cd ~/scaleFoam/cases/v04_species_diffusion/
./Allrun
```

Or step by step:

```bash
blockMesh
mkdir -p constant/fluid
cp -r constant/polyMesh constant/fluid/polyMesh
python3 setGaussian.py    # writes Gaussian IC to 0/fluid/C_Ca
scaleFoam
python3 post.py           # prints pass/fail
python3 plot.py           # generates v04_diffusion.pdf
```

## Results

### Analytical Solution


The Gaussian evolves as:

$$C(x,t) = \frac{\sigma_0}{\sigma(t)} \exp\left(-\frac{(x - x_0)^2}{2\sigma(t)^2}\right)$$

where $\sigma(t) = \sqrt{\sigma_0^2 + 2Dt}$.

At $t = 1$ s: $\sigma(1) = \sqrt{0.02^2 + 2 \times 10^{-5} \times 1} = 0.004583$ m.

The peak decreases and the width increases, but the total mass (area under curve) is conserved.


| Check | Result | Criterion | Status |
|-------|--------|-----------|--------|
| $L_2$ error | 1.46e-5 | < $10^{-4}$ | PASS |
| Mass balance | Relative error = 1.56e-10 | < $10^{-6}$ | PASS |

## Discussion


### What the plots show

**Left panel — Concentration profiles (v04_diffusion.png):**

The initial Gaussian (grey, t = 0) has peak = 1.0 at x = 50 cm with
sigma_0 = 2 cm. After 1 s of diffusion at D = 1e-5 m2/s, the pulse has
broadened to sigma = 4.58 mm and the peak has decreased to ~0.97 (black
curve). The analytical solution (red dashed) is visually indistinguishable
from the numerical result. The L2 error of 1.46e-5 (normalized by peak)
is four orders of magnitude below the acceptance threshold of 1e-4.

**Right panel — Error distribution (v04_diffusion.png):**

The error (numerical minus analytical) reveals a characteristic antisymmetric
oscillating pattern centered on the Gaussian peak. The dominant feature is a
negative trough of about -0.06e-3 mol/m3 at x ~ 49 cm and a positive peak
of about +0.08e-3 mol/m3 at x ~ 51 cm, with smaller secondary lobes on
either side.

### Error pattern interpretation

The antisymmetric error signature arises from the second-order spatial
discretization (Gauss linear scheme for the Laplacian). The leading
truncation error for second-order central differencing of the Laplacian is
proportional to the fourth derivative of C, which for a Gaussian is an
oscillating function with sign changes near the inflection points. The
pattern indicates that the numerical solution slightly lags the analytical
diffusion rate — the peak is marginally higher and the tails marginally
lower than the exact solution.

The error amplitude (~0.06e-3 mol/m3) is roughly 6e-4 relative to the peak
concentration of ~0.97, consistent with second-order accuracy on a mesh with
dx = 2.5 mm resolving a Gaussian of width sigma = 4.58 mm (about 3.7 cells
per standard deviation at t = 1 s). Refining the mesh by a factor of 2
would reduce this error by approximately a factor of 4.

### Mass conservation

The total mass (integral of C over the domain) is conserved to relative
error 1.56e-10, which is machine precision. This confirms that the Laplacian
discretization is conservative — the diffusive flux leaving one cell enters
its neighbor exactly, with no net creation or destruction.

### Significance for reactive transport

This test verifies that the diffusion coefficient specified in
speciesProperties is correctly read and applied. In the coupled solver, the
diffusion coefficient D_Ca = 7.9e-10 m2/s (physical calcium diffusivity)
is four orders of magnitude smaller than the test value (1e-5 m2/s). At
physical diffusivities, Peclet numbers are high and advection dominates,
so diffusion errors contribute negligibly to the overall species transport.
The test uses a large D to make diffusion the sole transport mechanism and
produce measurable spreading within a short simulation time.

## Status

**V-04** in the project validation matrix (VALIDATION.md). **PASS**, 2/2
acceptance criteria (Results table above), as recorded before this pass;
not re-run.

**This case's `Allrun` cannot currently complete from a clean checkout**,
the same defect found in V-03 (see its README, corrected 2026-09-02, branch
`case-hygiene`): `git ls-files` shows no `0/` or `0.orig/` was ever
committed for this case, so `scaleFoam` cannot find `0/fluid/{p,T,U,C_Ca}`
at start-up. Not re-run this pass; the existing plots and Results table
predate this gap.

## Provenance


| File | Description |
|------|-------------|
| `Allrun` | Automated run script |
| `Allclean` | Clean script |
| `setGaussian.py` | Writes Gaussian initial condition to `0/fluid/C_Ca` |
| `post.py` | Verification script — checks $L_2$ error and mass balance |
| `plot.py` | Generates publication figure: initial, numerical, and analytical profiles + error |
| `system/blockMeshDict` | 400-cell 1D mesh |
| `system/controlDict` | dt = 0.001 s, endTime = 1 s |
| `constant/fluid/speciesProperties` | Species list with $D_{Ca} = 10^{-5}$ m$^2$/s |
