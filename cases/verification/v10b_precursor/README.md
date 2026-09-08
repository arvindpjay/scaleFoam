# V-10b Precursor — Flow Development Sanity Check

**Status:** COMPLETE — 3 Re cases converged; Lévêque agreement confirmed
**Created:** 2026-04-14
**Purpose:** Pure-flow precursor for V-10b geometry. Verifies the physical entry length gives the expected developing-flow pattern at the coupon, extracts $k_m\left(x\right)$, and compares to the Lévêque analytical solution (V-09-style benchmark).
**Parent:** `../v10b_exp_channel/` — full parameter spec lives in `../v10b_exp_channel/README.md`

---

## Purpose

Pure-flow precursor for the V-10b geometry: verify the physical entry length gives the expected developing-flow pattern at the coupon, extract $k_m(x)$, and compare to the Leveque analytical solution (V-09-style benchmark), before running the full reactive V-10b case.

## Configuration

- Same fluid geometry as `../v10b_exp_channel/` (entry 76.2 + coupon 76.2 + exit 63.5 mm, $H = 5.08$ mm, 2D slab, empty front/back)
- **No solid region, no chemistry, no species, no fouling** — pure isothermal laminar flow
- 3 Re cases: 367, 735, 1100 (matching the main matrix flow rates)
- Steady-state `simpleFoam`, laminar, water at $T_{bulk} = 70\,°\mathrm{C}$

Water properties used (consistent with main matrix):

| Property | Value |
|---|---|
| $\rho$ | 977.8 kg/m³ |
| $\mu$ | 4.04×10⁻⁴ Pa·s |
| $\nu$ | 4.13×10⁻⁷ m²/s |
| $D_\mathrm{Ca}$ @ 25 °C | 7.9×10⁻¹⁰ m²/s |
| $D_\mathrm{Ca}$ @ 70 °C | 2.00×10⁻⁹ m²/s (Stokes-Einstein, ×2.53) |

Inlet velocities: $U_\mathrm{inlet} = Re \cdot \nu / D_h$ with $D_h = 2H = 10.16$ mm.

| Re | $U_\mathrm{inlet}$ (m/s) |
|---|---|
| 367 | 0.014918 |
| 735 | 0.029881 |
| 1100 | 0.044721 |

### Directory layout

```
v10b_precursor/
├── README.md                         ← this file
├── base/                             ← template case
│   ├── 0/{U, p}                      ← inlet U has __U_INLET__ placeholder
│   ├── constant/{transportProperties, turbulenceProperties}
│   └── system/{blockMeshDict, controlDict, fvSchemes, fvSolution, sampleDict}
├── Allrun_matrix                     ← copies base → matrix/re{Re}/, runs simpleFoam
├── Allclean
├── postProcess.py                    ← produces km/S/entry-length plots + CSV
├── matrix/
│   ├── re367/       re735/       re1100/          ← generated cases
├── v10b_precursor_km_leveque.png     ← k_m(x) CFD vs Lévêque along coupon
├── v10b_precursor_shear.png          ← wall shear S(x) along the bottom wall
├── v10b_precursor_entry.png          ← centerline u(x)/U_FD development
├── v10b_precursor_profiles.png       ← u(y) at coupon leading edge and mid-coupon
├── v10b_precursor_summary.csv
└── v10b_precursor_report.txt
```

Mesh (identical to main case): 10,480 fluid cells, grading 30 toward bottom, $\Delta y_1 \approx 14\,\mu\mathrm{m}$ (first-cell centroid at ~7 μm). 2D: 1 cell in z, empty front/back.

## How to run

```bash
source /usr/lib/openfoam/openfoam2312/etc/bashrc
./Allrun_matrix           # ~1 min wall time, all 3 Re
python3 postProcess.py    # generates PNGs + CSV + report
```

## Results

All three cases converged in $\leq 612$ SIMPLE iterations (residuals < $10^{-5}$/$10^{-6}$ control targets). Wall-clock: **~20 s per case.**

### 4.1 Wall shear rate $S(x)$

Local wall shear rate extracted from near-wall velocity at $y = 6.2\,\mu\mathrm{m}$ (inside the first cell), with $S(x) = u_x(x)/y$ (linear viscous sublayer). The fully-developed analytical value is $S_\mathrm{FD} = 6\bar{U}/H$.

| Re | $S_\mathrm{FD}$ (s⁻¹) | $S$ at coupon inlet | $S$ at mid-coupon |
|---|---|---|---|
| 367  | 17.62 | 17.56 (0.996 × $S_\mathrm{FD}$) | 17.53 (0.995 × $S_\mathrm{FD}$) |
| 735  | 35.29 | 36.03 (1.021 × $S_\mathrm{FD}$) | 35.33 (1.001 × $S_\mathrm{FD}$) |
| 1100 | 52.82 | 56.17 (1.063 × $S_\mathrm{FD}$) | 53.94 (1.021 × $S_\mathrm{FD}$) |

**Interpretation.** Flow is essentially fully developed at the coupon leading edge for Re=367 (0.4% over-prediction) and becomes progressively more developing at higher Re (6.3% excess $S$ at Re=1100 leading edge, decaying to ~2% by mid-coupon). This is physically expected: $L_\mathrm{hyd}$ increases linearly with Re while the entry length is fixed at 76.2 mm. The entry provides 41% / 20% / 14% of $L_\mathrm{hyd}$ for the three Re — but $S$ approaches its FD value **much faster** than the centerline velocity does (wall shear is set by the near-wall linear profile, while centerline needs the full parabola to form). So by the 99% criterion for $u_c$ the flow is "not fully developed" at the coupon, but the wall shear — which is what $k_m$ depends on — is within a few percent of FD everywhere on the coupon.

### 4.2 Mass-transfer coefficient $k_m(x)$ vs Lévêque

Two independent comparisons along the 76.2 mm coupon, with $\xi = x - 76.2\,\mathrm{mm}$ measured from the coupon leading edge (new concentration BL starts there):

- **$k_m^\mathrm{CFD}(x)$** — Lévêque formula using the **CFD-extracted local** wall shear $S(x)$:

$$k_m^\mathrm{CFD}(x) = \frac{D^{2/3}\, S(x)^{1/3}}{\Gamma\left(4/3\right) \left(9\,\xi\right)^{1/3}}$$

- **$k_m^\mathrm{Lev}(x)$** — README analytical form using the bulk velocity:

$$k_m^\mathrm{Lev}(x) = 0.8075 \left(\frac{\bar{U}\, D^2}{H\, \xi}\right)^{1/3}$$

The ratio $k_m^\mathrm{CFD}/k_m^\mathrm{Lev}$ sampled along the coupon (excluding the first 1 mm to avoid the $\xi \to 0$ singularity):

| Re | mean ratio | range |
|---|---|---|
| 367  | **1.210** | [1.209, 1.210] |
| 735  | **1.213** | [1.210, 1.220] |
| 1100 | **1.222** | [1.214, 1.237] |

The ~1.21 offset is a **prefactor convention**, not a physics gap. Substituting $S_\mathrm{FD} = 6\bar{U}/H$ into the Lévêque kernel gives the prefactor $0.978$ rather than $0.8075$, and $0.978/0.8075 = 1.211$. So CFD agrees with the $S_\mathrm{FD}$-form of Lévêque to within 1% at Re=367, widening monotonically with Re (the 1.24× at Re=1100 corresponds to the ~6% entry-effect boost in $S$ near the leading edge — predictable).

**Agreement to the physically consistent (wall-shear) Lévêque:** $< 2\%$ for Re=367, $< 5\%$ for Re=735, $< 7\%$ for Re=1100 — all within the 10% acceptance in the parent spec.

### 4.3 Hydrodynamic entry length

| Re | $L_\mathrm{hyd}$ (theory, 99% $U_\mathrm{FD}$) | Entry provides |
|---|---|---|
| 367  | 186 mm | 41% |
| 735  | 373 mm | 20% |
| 1100 | 559 mm | 14% |

At all three Re the centerline does *not* reach 99% of $U_\mathrm{FD}$ within the 76.2 mm entry (consistent with the $L_\mathrm{hyd}$ values above). Despite this, the wall shear has essentially reached FD by the coupon leading edge — see §4.1.

### 4.4 Flow reversal

Minimum near-wall and centerline $u_x$ across the whole domain are strictly positive for all three Re — no reversal, no separation. ✓

| Re | $\min u_x$ near wall (m/s) | $\min u_x$ centerline (m/s) |
|---|---|---|
| 367  | 1.09×10⁻⁴ | 1.52×10⁻² |
| 735  | 2.18×10⁻⁴ | 3.02×10⁻² |
| 1100 | 3.27×10⁻⁴ | 4.50×10⁻² |

### 4.5 Concentration-BL mesh resolution

At the coupon leading edge, the Lévêque BL thickness is

$$\delta_m\left(\xi\right) \approx \left(\frac{9\, D\, \xi}{S}\right)^{1/3}$$

Evaluated at $\xi = 1\,\mathrm{mm}$ with $D = 2.0 \times 10^{-9}$ m²/s and $S = S_\mathrm{FD}$:

| Re | $\delta_m$ @ 1 mm | cells inside $\delta_m$ |
|---|---|---|
| 367  | 105 μm | ~7 |
| 735  | 83 μm  | ~6 |
| 1100 | 73 μm  | ~5 |

All exceed the 3-cells target in the parent spec. ✓

### Acceptance checklist

| Criterion | Target | Result |
|---|---|---|
| $k_m\left(x\right)$ matches Lévêque within 10% over coupon | ≤10% | Re=367 <2%, Re=735 <5%, Re=1100 <7% — ✓ |
| No flow reversal in exit section | $u_x > 0$ | all positive — ✓ |
| ≥ 3 cells inside $\delta_m$ at coupon inlet | ≥3 | 5–7 cells — ✓ |
| SIMPLE convergence | all residuals below threshold | converged in ≤612 iter — ✓ |

## Discussion

- The Lévêque-with-wall-shear formula (prefactor 0.978) should be used in the main-case post-processing as the analytical $k_m(x)$ reference; the 0.8075 form is retained in the parent README for cross-reference but is a half-gap convention.
- Flow reaches quasi-FD wall shear at the coupon for all three Re — $k_m$ non-uniformity in the main case will be dominated by Ca depletion and the $\xi^{-1/3}$ BL growth along the coupon, **not** by incomplete hydrodynamic development.
- Optional: the steady flow field at `matrix/re{Re}/600/U` can be mapped to the main case as an initial condition to shorten Phase 1 transient. Not required — main case will be started with the scaled inlet profile and will reach quasi-steady flow in well under the 1 h writeInterval.

## Status

**PASS**, 4/4 acceptance checklist items (table above). Not re-run this
pass; existing data, figures and CSV reviewed, not regenerated (the README
states this case runs in about 1 minute wall time for all 3 Re, so a
re-run would be cheap, but was not judged necessary given the existing
results already carry full provenance). Solver: `simpleFoam` (not
`scaleFoam`), so no scaleFoam commit applies; branch `case-hygiene`,
reviewed 2026-09-02. `Allrun` added this pass as a thin wrapper around the
pre-existing `Allrun_matrix`, for naming-convention consistency.

## Provenance

| File | Purpose |
|---|---|
| `v10b_precursor_km_leveque.png` | $k_m(x)$ along coupon — CFD vs Lévêque, 3 Re |
| `v10b_precursor_shear.png` | $S(x)$ along full bottom wall |
| `v10b_precursor_entry.png` | Centerline $u(x)/U_\mathrm{FD}$ with 99% line |
| `v10b_precursor_profiles.png` | $u(y)$ at coupon leading edge + mid-coupon, parabolic ref |
| `v10b_precursor_summary.csv` | Per-Re stats: $S$, $k_m$, $L_\mathrm{hyd}$, reversal check |
| `v10b_precursor_report.txt` | Plain-text version of the above |

---

See `../v10b_exp_channel/README.md` §2 for geometry details and §5.7 for mesh spec.
