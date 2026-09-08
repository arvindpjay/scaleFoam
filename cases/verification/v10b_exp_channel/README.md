# V-10b: EXP-CHANNEL Blind Prediction Matrix

**Status:** Case spec locked; setup in progress
**Created:** 2026-04-14
**Supersedes:** V-10 (`../v10_exp_kin01/`)
**Purpose:** Blind CFD predictions for the fabricated channel ($H = 5.08$ mm, constant $q''$), committed to git before fabrication. Also regenerates the K-L failure analysis with correct geometry and thermal BC.
**Related:** EXP-CHANNEL-VALIDATION.md, ADR-035 (K-L failure), ADR-039 (channel validation purpose), ADR-040 (skip independent $k_m$)

---

## 1. Purpose

V-10 used a preliminary geometry ($H = 4$ mm) and the wrong thermal BC (constant $T_{wall}$). V-10b re-runs the pre-fabrication validation on the actual channel being built:

- $H = 5.08$ mm (0.200")
- Constant $q''$ heat flux BC (matches cartridge heater, not isothermal wall)
- Physical entry/exit lengths (flow not fully developed at coupon — this is intentional)
- Full 18-case operating matrix: 9 cases for blind prediction, 9 cases for K-L analysis

The V-10 K-L failure conclusion is geometry-independent (driven by $L_{mt} \gg L_{coupon}$), so qualitative result is expected to stand. V-10b refreshes the numbers on the as-built geometry.

---

## 2. Physical Domain

Total fluid length 215.9 mm, 2D wedge (empty front/back).

| Section | Length | Purpose |
|---|---|---|
| (QD + V-plenum + honeycomb straightener) | 2" + 1" | **Not modeled.** Represented as uniform $U$ at inlet — honeycomb output. |
| **Entry (unheated, straight)** | 3" = 76.2 mm | **Modeled.** Flow develops through this section. Adiabatic bottom wall. |
| **Coupon (heated, SS 316L)** | 3" = 76.2 mm | **Modeled.** Constant $q''$ at coupon bottom face. CHT coupling to fluid. |
| **Exit (unheated, straight)** | 2.5" = 63.5 mm | **Modeled.** Damps backflow artefacts. Adiabatic bottom wall. |
| (V-plenum + QD outlet) | 2" | Not modeled. Pressure outlet. |

### Why not a longer entry for fully-developed flow?

Hydrodynamic entry length $L_{hyd} = 0.05 \cdot D_h \cdot Re$ (parallel-plate, $D_h = 2H = 10.16$ mm):

| $Q$ | Re | $L_{hyd}$ | 76.2 mm provides | State at coupon |
|---|---|---|---|---|
| 0.5 L/min | 367 | 186 mm | 41% | developing |
| 1.0 L/min | 735 | 373 mm | 20% | developing |
| 1.5 L/min | 1100 | 559 mm | 14% | developing |

The real channel *never* sees fully-developed flow at the coupon. Using an artificially long entry in the simulation would bias optimistic (cleaner BL, lower $k_m$ non-uniformity). The 76.2 mm entry is the physical reality and the simulation must respect it.

---

## 3. Tier 1 Solid Domain

Coupon-only:

- **Coupon solid:** SS 316L, 1/8" (3.175 mm) thick, 76.2 mm long. Under the coupon section only.
- **Entry bottom wall:** adiabatic fluid-only wall, no solid, no CHT coupling.
- **Exit bottom wall:** same.
- **Top wall:** adiabatic fluid-only wall (insulating acrylic approximation).
- **Front/back:** empty (2D wedge).

Cu heater block, PTFE bottom plate, acrylic top plate are **not** modeled in Tier 1. Constant $q''$ is applied directly to the coupon bottom face as an idealized uniform boundary condition. Real $q''$ distribution (peaked above the cartridge heater, spread by Cu conduction) is a **Tier 2** refinement deferred until post-advisor-meeting.

---

## 4. Operating Matrix (18 cases)

### 4.1 Blind-prediction sweep — 9 cases
**$T_{bulk} = 70\,°\mathrm{C}$, sweep $\left(Re, q''\right)$:**

| $Q$ (L/min) | Re | $q''$ = 39 kW/m² | $q''$ = 52 kW/m² | $q''$ = 65 kW/m² |
|---|---|---|---|---|
| 0.5 | 367 | `Re367_q39_T70` | `Re367_q52_T70` | `Re367_q65_T70` |
| 1.0 | 735 | `Re735_q39_T70` | `Re735_q52_T70` | `Re735_q65_T70` |
| 1.5 | 1100 | `Re1100_q39_T70` | `Re1100_q52_T70` | `Re1100_q65_T70` |

Heater powers 150, 200, 250 W on coupon area $A_c = 76.2 \times 50.8 = 3.87 \times 10^{-3}$ m² give $q''$ = 39, 52, 65 kW/m².

### 4.2 K-L regeneration sweep — 9 cases
**$q'' = 52$ kW/m² fixed, sweep $\left(Re, T_{bulk}\right)$:**

| Re | $T_{bulk}$ = 50 °C | 70 °C | 90 °C |
|---|---|---|---|
| 367 | `Re367_T50_q52` | `Re367_T70_q52` | `Re367_T90_q52` |
| 735 | `Re735_T50_q52` | `Re735_T70_q52` | `Re735_T90_q52` |
| 1100 | `Re1100_T50_q52` | `Re1100_T70_q52` | `Re1100_T90_q52` |

$T_{bulk}$ sweep matches V-10 for direct comparison (50/70/90 °C).

Note: `Re*_q52_T70` and `Re*_T70_q52` are identical cases; run once each and link.

### 4.3 pseudoCFL verification — 2 extra cases (pre-matrix)

Before the 18-case matrix, run `Re735_q52_T70` with and without `foulingPseudoCFL` to verify the 128× acceleration remains valid in the laminar developing-flow regime with Ca depletion:

- `Re735_q52_T70_brute` — pseudoCFL off, brute-force 24 h
- `Re735_q52_T70_accel` — pseudoCFL on, 24 h

**Acceptance:** coupon mass agrees ≤ 2%, axial peak position ≤ 5%. If fails, fall back to brute force for production matrix (still tractable overnight).

---

## 5. Solver Parameter Specification (LOCKED)

**All V-10b cases use identical solver parameters except where the matrix sweeps intentionally vary $\left(Re, q'', T_{bulk}\right)$.**

### 5.1 `speciesProperties`

| Parameter | Value | Rationale / source |
|---|---|---|
| `species` | `(C_Ca C_C4 C_Na C_Cl)` | Minimal CaCO₃–NaCl system (same as V-10) |
| `phreeqcDatabase` | `phreeqc.dat` | Within validity to 95 °C (ADR-022) |
| `phreeqcInputFile` | `v10b_fouling.pqi` | New file; kinetics same as V-10 |
| `phreeqcThreads` | `4` | Session 53: saturates at 4 for 500 chem cells |
| `phreeqcInitialSolution` | `1` | |
| `phreeqcInitialKinetics` | `1` | |
| `kineticsWallOnly` | `true` | ADR-014 — heterogeneous nucleation |
| `chemistryLayers` | `5` | Sweet spot: 3.6× speedup, 3% scale error (Session 29) |
| `Sct` | `0.7` | S-03: 1.01× sensitivity (negligible) |
| `chemistryTemperature` | `wall` | Current default; porous scale $\to$ $T_{chem} = T_{wall\text{-under-scale}}$ (ADR-026) |
| Diffusivity model | Stokes-Einstein $D\left(T\right)$ | ADR-020, v0.10.0 |

Base diffusivities at 25 °C (scaled by $\mu\left(25\right)/\mu\left(T\right)$ at runtime):

| Species | $D_{25}$ (m²/s) |
|---|---|
| C_Ca | 7.9 × 10⁻¹⁰ |
| C_C4 | 1.19 × 10⁻⁹ |
| C_Na | 1.33 × 10⁻⁹ |
| C_Cl | 2.03 × 10⁻⁹ |

### 5.2 Kinetics — `v10b_fouling.pqi` PARM values

Rate law: $R_{wall} = A_r \exp\!\left(-E_a / RT\right) \left(\Omega - 1\right)^n$ (mol/m²/s)

| PARM | Symbol | Value | Source |
|---|---|---|---|
| `PARM(1)` | $A_r$ | 1.366 mol/(m²·s) | Back-calculated from Pääkkönen W-03 (to be re-fit post-beaker) |
| `PARM(2)` | $E_a$ | 48000 J/mol | Inskeep & Bloom (1985), literature |
| `PARM(3)` | $n$ | 2.0 | Midpoint of Zuddas & Mucci (1998) range |
| `PARM(4)` | $a_v = 1/\Delta y_1$ | computed per mesh | Wall-only trick (ADR-014) |

### 5.3 Water chemistry (synthetic hard water — same as EXP-THERMO-01)

| Species | Value | Unit |
|---|---|---|
| Ca | 3.50 | mmol/kgw |
| C(4) | 7.00 | mmol/kgw (as HCO₃⁻) |
| Na | 7.00 | mmol/kgw |
| Cl | 7.00 | mmol/kgw |
| pH | 8.0 | charge-balanced |

This gives $\Omega\left(25\,°\mathrm{C}\right) \approx 5.5$ at the inlet; supersaturation increases near the heated wall due to retrograde solubility.

### 5.4 `controlDict`

| Setting | Value | Rationale |
|---|---|---|
| `application` | `scaleFoam` | |
| `endTime` | `86400` (24 h) | Matches W-04 and channel experiment duration |
| `deltaT` | `0.05` s | V-10-proven stable with chemistryInterval=5 |
| `adjustTimeStep` | `no` | Fixed dt; macro-stepping handled by `foulingPseudoCFL` |
| `chemistryInterval` | `5` | S-02: $Da_c < 1$, < 5% error (Session 12) |
| `writeInterval` | `3600` s (1 h) | 24 frames per run |
| `foulingAcceleration.enabled` | `true` (pseudoCFL, ADR-033; dict key retained for code compat) | 128× acceleration (Session 71) |
| `foulingAcceleration.maxDeltaT` | `3600` s | Max macro-step size (matches W-04 validated setting) |
| `foulingAcceleration.maxDeltaScale` | `5e-6` m | Absolute thickness increment cap per macro-step |
| `foulingAcceleration.deltaRef` | `1e-6` m | Reference thickness for 20% fractional-growth rule |
| `foulingAcceleration.equilibrationSteps / Time` | `100` / `10 s` | Micro-steps between macro-steps |
| `foulingAcceleration.kappaScale` | `2.19` W/(m·K) | Scale thermal conductivity for resistance BC |
| `splittingMethod` | `SNIA` | Default (ADR-013); corrected 2026-09-02, this row previously named the key `operatorSplitting`, which does not exist in `system/controlDict` (verified: `splittingMethod SNIA;` at line 51) |
| `frozenFlow` | `off` | Flow evolves live (T-coupling requires it) |

### 5.5 Numerical schemes

Inherit unchanged from V-10:

- **Time:** `Euler` (1st order implicit)
- **Divergence (species):** `Gauss linearUpwind default` — corrected 2026-09-02,
  this line previously said `Gauss upwind`; verified against
  `system/fluid/fvSchemes:24-27` (`div(phiV,C_*) Gauss linearUpwind default;`).
  Stable at $Sc \sim 1100$
- **Divergence (U):** `Gauss linearUpwind`
- **Laplacian:** `Gauss linear corrected`
- **PIMPLE:** 2 outer correctors, 1 non-orthogonal corrector

### 5.6 Boundary conditions

| Patch | U | T | Species C_* |
|---|---|---|---|
| `inlet` (fluid) | `fixedValue` per $Re$ | `fixedValue` per $T_{bulk}$ | `fixedValue` from PHREEQC SOLUTION 0 |
| `outlet` (fluid) | `pressureInletOutletVelocity` | `zeroGradient` | `zeroGradient` |
| `top` (fluid) | `noSlip` | `zeroGradient` (adiabatic) | `zeroGradient` |
| `entryWall` (fluid) | `noSlip` | `zeroGradient` | `zeroGradient` |
| `exitWall` (fluid) | `noSlip` | `zeroGradient` | `zeroGradient` |
| fluid–solid interface | `noSlip` | `scaleResistanceCoupledMixed` (ADR-012) | species: `zeroGradient` (wall-only kinetics) |
| `couponBottom` (solid) | — | `fixedGradient`, $\nabla T \cdot \hat{n} = q'' / \kappa_{SS}$ | — |
| `solidLeft`, `solidRight` | — | `zeroGradient` | — |

**The key BC change vs V-10:** `couponBottom` is `fixedGradient` (constant $q''$), not `fixedValue` (constant $T_{wall}$).

Inlet velocity (uniform, per Re at $T_{bulk}$):

$$U_{inlet} = \frac{Q}{H \cdot W_{wedge}} = \frac{Re \cdot \nu}{2 H}$$

(parallel-plate convention, $W_{wedge}$ cancels in 2D).

### 5.7 Mesh

| Region | Nx | Ny | simpleGrading (x, y, z) | $\Delta y_1$ |
|---|---|---|---|---|
| Entry (76.2 mm fluid) | 150 | 40 | (1, 30, 1) — expand toward bottom | ~12.5 μm |
| Coupon (76.2 mm fluid) | 80 | 40 | (1, 30, 1) | ~12.5 μm |
| Exit (63.5 mm fluid) | 32 | 40 | (1, 30, 1) | ~12.5 μm |
| Coupon solid (76.2 × 3.175 mm) | 80 | 6 | (1, 1, 1) | 529 μm |

Total fluid cells: (150 + 80 + 32) × 40 = **10 480 cells**
Total solid cells: 80 × 6 = **480 cells**
2D wedge, Nz = 1.

$y_{conc}^+$ (concentration-BL wall coordinate) to be verified in precursor run; V-10 had ~4 cells inside $\delta_m^+$ at $Sc \sim 1100$.

$a_v = 1/\Delta y_1 \approx 80\,000$ m⁻¹ (overrides `PARM(4)` in the `.pqi` post-blockMesh).

---

## 6. Execution Order

- [ ] **T2 — Precursor (`../v10b_precursor/`)** — pure-flow sanity check; 3 Re values; verify developing profile; extract $k_m\left(x\right)$; compare to Lévêque.
- [ ] **T3.0–T3.6 — Case setup** — blockMesh, BC files, matrix/ subfolders, `v10b_fouling.pqi`.
- [ ] **T3.7 — pseudoCFL verification** — `Re735_q52_T70_brute` vs `Re735_q52_T70_accel`. Acceptance ≤ 2% / ≤ 5%.
- [ ] **T4 — Run 18-case matrix** — `Allrun_matrix`. Expected ~25 min wall time with pseudoCFL.
- [ ] **T5 — Post-process** — K-L scatter, axial profiles, $E_a$ recovery, blind-prediction CSV.
- [ ] **T6 — Update presentation** — swap plots, update tables, concrete numbers, remove V-10b caveat banner.

---

## 7. Expected Outputs

| File | Purpose |
|---|---|
| `v10b_kl_plots.png` | K-L scatter plots (should show same qualitative failure as V-10) |
| `v10b_matrix_axial_profiles.png` | 3×3 axial $\delta\left(x\right)$ matrix (Re × T) |
| `v10b_Ea_recovery.csv` | Arrhenius $E_a$ recovered per Re; compare to true 48 kJ/mol |
| `v10b_blind_predictions.csv` | Coupon mass, peak position, $\Delta T_{wall}$ at 8h/24h for each $\left(Re, q''\right)$ |
| `v10b_matrix_results.csv` | Raw matrix results (all 18 cases × time frames) |
| `log.scaleFoam.*` | Run logs |

After `v10b_blind_predictions.csv` is committed, it is **locked** — channel measurements will be compared to that frozen prediction file.

---

## Status (added 2026-09-02, not part of the original numbered spec)

This README is a locked pre-run specification (architecture review D1.12b:
"a locked spec with an unchecked checklist and no results section"), and
that description still holds: it has never been updated with a Results
section. The Section 6 checklist boxes are all unchecked, but the matrix
has in fact run: `v10b_matrix_results.csv`, `v10b_blind_predictions.csv`
and `v10b_arrhenius_recovery.csv` are on disk, and `matrix/` holds 47
subdirectories, well beyond the 18-case matrix this spec describes (the
directory has accumulated further exploratory work: `adr046`/`adr048`/
`adr049` mesh-rule tests, an `M1_sweep/`, and a turbulent Re=6000
falsification family, per the architecture review D1.12b). Reconciling the
checklist and adding a real Results section synthesizing ~47 sub-cases and
roughly 50 ad hoc analysis scripts in this directory is outside what this
pass can responsibly verify number-by-number; it is not attempted here so
as not to misrepresent a partial read as a complete one. Two specific
stale strings in this README were corrected 2026-09-02 (A-23): the species
divergence scheme (was "Gauss upwind", is `Gauss linearUpwind default`)
and the splitting key name (was "operatorSplitting", is `splittingMethod`)
in Section 5. Solver commit not recorded; branch `case-hygiene`.

## 8. Presentation Reference — TODO

This parameter spec is the technical backing for the V-10b slides in the April 17 advisor presentation. **Action:** once V-10b runs complete, add an **"Appendix: V-10b Solver Parameters"** slide (or reference block) to the research repository that points back to this README, so the advisor and committee can audit the exact configuration if needed. See TASKBOARD.md entry.
