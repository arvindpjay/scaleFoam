# V-11: Damköhler Sweep — One Reacting Wall in a Laminar Channel

## Purpose

Trace the transition from reaction-limited to transport-limited wall chemistry
across four decades in Damköhler number, against an **exact** reference, and in
the geometry the calibration actually uses.

## Configuration

### The reference was changed, and why

V-11 was first specified against the series-resistance form
$J = k_m c_b\,Da/(1+Da)$ with a $Da$-independent $k_m$. That is exact only on a
uniformly accessible surface. In a channel the mass-transfer coefficient moves
with the wall condition: for one reacting wall the fully developed Sherwood
number falls from **5.385** at prescribed flux to **4.861** at prescribed
concentration. The series-resistance reference therefore carries a bias of up to
10.8 % across precisely the transition this case exists to trace.

The exact Robin-wall Graetz eigen-solution is used instead. For Poiseuille flow
between plates at $\eta = \pm 1$,

$$\phi'' + \lambda^2\,\tfrac{3}{2}\left(1-\eta^2\right)\phi = 0, \qquad \phi'\left(-1\right) = 0, \qquad \phi'\left(1\right) + Da\,\phi\left(1\right) = 0$$

with $Da = k_1 b/D$, solved by shooting in `eigen.py`. It recovers both tabulated
Shah and London limits without being told them.

### Setup

- Parallel plates, $b = 0.5$ mm half height, reacting wall at $y = 0$, inert wall
  at $y = 2b$ — the Pääkkönen configuration
- $u_m = 2$ mm/s, $Re = 4.98$; hydrodynamic entrance length 0.5 mm against a
  200 mm channel, and the developed profile is parabolic to 0.45 % of $u_m$ at
  every station
- $Pe_b = 1266$, so $\xi = x/(b\,Pe_b)$ reaches 0.316 at the outlet and the field
  is single-mode over the last third
- 60 × 40 cells, $\Delta y = 25$ µm, $a_v = 1/\Delta y$, `chemistryDepth` $= 0.9\Delta y$
- V-12's pH 10 chemistry unchanged, so $\Omega$ is linear in calcium to 0.0023 %
- $A_r = Da \times 1.045\times10^{-8}$ mol/m²/s; sweep $Da = 0.01, 0.1, 1, 10, 100$
- Steady problem: at a SNIA fixed point with an implicit transport step the
  splitting error cancels, which is why this case is posed as steady and V-12 as
  transient

### The acceptance is derived, not chosen

The discrete sink acts on the cell mean, which is the exact solution at
$\Delta y/2$ to $O(\Delta y^2)$, so the wall coefficient the scheme applies is
$k_1\left(1 + k_1\Delta y/2D\right)$, or in Damköhler terms

$$Da_{\rm eff} = Da\left(1 + \frac{Da\,\Delta y}{2b}\right), \qquad \frac{\Delta y}{2b} = 0.025 .$$

This is the same first-order wall-coupling error V-12 measured directly against a
closed form, in a completely different configuration. The case therefore has two
references: $\lambda_1^2(Da)$, which the scheme should **not** match, and
$\lambda_1^2(Da_{\rm eff})$, which it should.

## Results

![V-11](v11_damkohler_sweep.png)

$\lambda_1^2$ fitted over $x \in \left(0.17, 0.195\right)$ m, where the higher
modes have decayed:

| $Da$ | $\lambda_1^2$ sim | exact | error | vs $\lambda_1^2(Da_{\rm eff})$ | steady |
|---|---|---|---|---|---|
| 0.01 | 0.004874 | 0.004963 | $-1.79$ % | $-1.81$ % | $8\times10^{-7}$ |
| 0.1 | 0.046487 | 0.046520 | $\mathbf{-0.07}$ % | $-0.30$ % | $7\times10^{-5}$ |
| 1 | 0.304984 | 0.281469 | $+8.35$ % | $+6.90$ % | $1.6\times10^{-3}$ |
| 10 | 0.621146 | 0.547296 | $+13.49$ % | $+11.22$ % | $3.6\times10^{-2}$ |
| 100 | 0.680699 | 0.601042 | $+13.25$ % | $+12.38$ % | $6.3\times10^{-1}$ |

**Panel (a)** shows the axial decay against the single-mode exponential. The
low-$Da$ curves lie on it; the high-$Da$ curves decay faster than the exact
eigenvalue allows.

**Panel (b)**: the reaction-limited points sit on the exact curve. The
transport-limited points sit above it, and $Da_{\rm eff}$ accounts for only about
one and a half percentage points of the gap.

**Panel (c)** separates two effects. Moving the fitting window downstream drives
the $Da = 0.01$ and $0.1$ errors to zero, which identifies the residue at the
earlier windows as higher-mode contamination — a post-processing artefact, not a
solver error. It does **not** drive the $Da \ge 1$ errors to zero. That bias is
real.

## Discussion

### What the sweep established, and what it did not

**Established.** In the reaction-limited regime the coupled transport and wall
chemistry reproduce an exact eigen-solution to **0.07 %** at $Da = 0.1$. The
$Da = 0.01$ point is noise-limited rather than biased: the total decay across the
whole channel is 0.5 %, so the fit has almost no signal.

**Not established.** A positive bias of 8 to 13 % appears once the wall becomes
transport-limited, and it is not mode contamination and is only partly
$Da_{\rm eff}$. The `steady` column shows why the two largest are not even
trustworthy: at $Da = 10$ and $100$ the field is still moving, and the wall pH
drifts from 10.06 to **12.71** against an imposed 10. That drift is a direct
consequence of running with `kineticsWallOnly false`, which switches off the
ADR-018 reset of the non-transported components H, H₂O, O and Charge. The switch
was set false deliberately, so that PHREEQC computes its own charge balance and
the reference stays external. **At high $Da$ that choice is not available**, and
the b-variant exists to measure the cost of the alternative. Comparing the
two variants (see How to run) against the same exact eigenvalue is the
cleanest available test of what the drift reset does to an answer.

## How to run

```
./Allrun            # kineticsWallOnly false, the external-reference variant
./Allrun true       # kineticsWallOnly true, the ADR-018 reset active
```

## Status

V-11. Register entry in `project/VERIFICATION-CANDIDATES.md`. Established:
reaction-limited transport reproduces the exact eigen-solution to 0.07% at
$Da = 0.1$ (Results table above). Not established: the 8-13% transport-limited
bias, only partly $Da_{eff}$ (see Discussion). Not re-run this pass; existing
`eigen.py`/`plot.py` outputs and Results table reviewed, not regenerated.
Solver commit not recorded at run time; branch `case-hygiene`, reviewed
2026-09-02.

## Provenance

- Results table and figure: `eigen.py` (exact eigenvalues), `plot.py`
  (`v11_damkohler_sweep.png`), `post.py` (extraction from run output).
- Not regenerated this pass.
