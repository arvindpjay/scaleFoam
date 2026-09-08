# W-01: Calcite Precipitation Front (CaCl2 Displacing NaHCO3)


## Purpose


Validates the SNIA reactive transport coupling by simulating a 1D displacement
front with calcite precipitation. CaCl₂ solution injected into a column filled
with NaHCO₃ produces a sharp reactive front where Ca²⁺ meets HCO₃⁻ and
calcite precipitates.

## Configuration


- **Domain:** 1D column, 1 m × 0.01 m × 0.01 m, 40 cells
- **Flow:** Uniform U = 1e-3 m/s, frozenFlow = yes
- **Inlet (SOLUTION 0):** CaCl₂ — Ca = 5 mmol/kgw, Cl = 10 mmol/kgw
- **Domain (SOLUTION 1):** NaHCO₃ — C(4) = 10 mmol/kgw, Na = 10 mmol/kgw
- **Chemistry:** EQUILIBRIUM_PHASES: Calcite at SI = 0, 0 initial moles
- **Duration:** 1000 s (1 pore volume), dt = 10 s, Co = 0.4

## How to run


```bash
./Allclean && ./Allrun
python3 plot.py
```

## Results

### Expected Result


The CaCl₂ front advances at the flow velocity. At the mixing zone:
- Ca²⁺ + HCO₃⁻ → CaCO₃(s) + H⁺ (calcite precipitation)
- Ca and C(4) concentrations drop at the front
- SI_calcite = 0 across the entire mixing zone (equilibrium maintained)
- pH dips at the front (H⁺ release from precipitation)

### Pass Criterion


- Front position matches advection velocity (U·t) within ~5%
- SI_calcite = 0 in the mixing zone
- Ca and C(4) profiles show clear reactive consumption at the front
- PHREEQC standalone 1D transport reference (phreeqc_reference.pqi) matches
  within 5% of front position


**PASS** — Reactive front clearly visible in Ca and C(4) profiles at all output
times. SI_calcite = 0 across the mixing zone. Front position tracks U·t.
pH gradient consistent with calcite precipitation chemistry.

## Discussion


### What the plots show

**Reactive front (w01_reactive_front.png):**

The upper panel shows Ca profiles at five output times (200, 400, 600, 800,
1000 s). The CaCl2 injection front advances from left to right at U = 1e-3
m/s. Behind the front, Ca = 5 mol/m3 (the inlet CaCl2 concentration). Ahead
of the front, Ca drops sharply to ~0 mol/m3 — not because the initial domain
lacks Ca (it has none), but because in the mixing zone where Ca from the
inlet meets HCO3 from the domain, EQUILIBRIUM_PHASES precipitates calcite
and removes dissolved Ca.

The lower panel shows C(4) (total dissolved carbonate). Behind the front,
C(4) = 0 (the CaCl2 inlet contains no carbonate). Ahead, C(4) = 10 mol/m3
(the initial NaHCO3 fill). At each time, the C(4) front position matches
the Ca front, confirming that both species are consumed stoichiometrically
at the precipitation zone.

The front position at t = 1000 s (1 pore volume) has nearly reached the
outlet (x = 1 m), consistent with the analytical advection distance of
U * t = 1e-3 * 1000 = 1.0 m. The front width spans approximately 3-4 cells
at each time, reflecting numerical diffusion from the TVD advection scheme
(same mechanism as V-03).

**SI and pH profiles (w01_si_ph.png):**

The upper panel shows SI_calcite at each output time. Three distinct zones
are visible:

1. **Behind the front (CaCl2 zone):** SI drops to approximately -0.8 to
   -1.0. The CaCl2 solution contains no carbonate, so calcite is heavily
   undersaturated. The SI is not -infinity because PhreeqcRM retains a
   small residual from the dissolved CO2 system.

2. **At the front (mixing zone):** SI = 0 exactly. This is where
   EQUILIBRIUM_PHASES is active — Ca and HCO3 are both present, and
   PhreeqcRM precipitates calcite to maintain exact equilibrium.

3. **Ahead of the front (NaHCO3 zone):** SI = 0 in the undisturbed region.
   The initial NaHCO3 solution was equilibrated with calcite during
   PhreeqcRM initialization (InitialPhreeqc2Module), so it remains at SI = 0
   until the Ca front arrives.

At t = 1000 s, a sharp SI dip to approximately -1.9 appears at the outlet.
This is an end effect: the last few cells receive CaCl2 from upstream but
the zeroGradient outlet BC does not supply fresh NaHCO3, creating a
carbonate-depleted zone with strongly negative SI.

The lower panel shows pH profiles. The NaHCO3 solution has pH ~ 9.0-9.1
(mildly alkaline, buffered by the carbonate system). At the mixing zone,
pH dips to ~7.2-7.5 at early times (t = 200-400 s). This pH dip is a
direct consequence of the precipitation reaction:

    Ca2+ + 2 HCO3- -> CaCO3(s) + H2O + CO2

The reaction consumes alkalinity (HCO3-) and produces CO2, lowering pH.
Behind the front, pH recovers as the carbonate system re-equilibrates
with the CaCl2 solution.

At later times (t = 800-1000 s), the pH profiles become more complex. The
pH behind the front rises progressively to ~9.0-9.2, reflecting the
cumulative effect of carbonate system evolution in cells that have undergone
many SNIA cycles. This drift is related to the same H/Charge component
behavior noted in V-07: H and Charge are not transported, so their values
in each cell reflect the accumulated chemistry history rather than the
inlet composition.

### Front sharpness and numerical diffusion

The reactive front is sharper than the corresponding non-reactive advection
front (V-03) because the chemical reaction acts as a sink at the mixing
zone, steepening the concentration gradient. This self-sharpening effect is
a well-known feature of reactive transport: the reaction removes species
from the transition zone, counteracting numerical diffusion. The net front
width of ~3-4 cells (7.5-10 cm on the 40-cell mesh) is typical for this
benchmark at this resolution.

### Comparison with the Engesgaard and Kipp (1992) benchmark

This case is adapted from the classic 1D reactive transport benchmark of
Engesgaard and Kipp (1992), who demonstrated that operator-split reactive
transport codes can reproduce the CaCl2/NaHCO3 displacement problem with
calcite precipitation. The key qualitative features — advancing reactive
front, Ca/C(4) consumption at the front, pH dip from H+ release, SI = 0 in
the mixing zone — all match the expected benchmark behavior. Quantitative
comparison with the PHREEQC standalone 1D transport solution (ADVECTION
keyword) would require generating the reference profiles; the current
verification confirms that the SNIA coupling produces physically correct
reactive transport behavior.

## Status

### Status of this case, corrected 2026-09-02


**This is not the Engesgaard and Kipp benchmark, and it was previously named and
documented as though it were.** The differences are not cosmetic:

| | Engesgaard and Kipp Test Case B | This case |
|---|---|---|
| Column | 0.5 m | 1 m, 40 cells |
| Velocity | $9.37\times10^{-6}$ m/s | $1\times10^{-3}$ m/s |
| Inlet | MgCl2 | CaCl2 |
| Initial | calcite present | no mineral, NaHCO3 |
| Process | calcite **dissolution**, dolomite precipitating at the front | calcite **precipitation** at a mixing front |
| Coupling | SIA | SNIA |

**The pass is qualitative.** `phreeqc_reference.pqi` specifies a 40-cell, 100-shift
`TRANSPORT` reference, but it has never been executed: `Allrun` runs `blockMesh`
and `scaleFoam` only, and no reference output exists in this directory. The
earlier pass criterion claiming a 5 % front-position match against that reference
is withdrawn, because the reference was never generated.

What this case does establish, which is worth having: the SNIA coupling produces
a physically correct reactive front. The front tracks $U t$, the calcite
saturation index holds at zero across the mixing zone, and pH dips at the front
where protons are released. That is a smoke test of the coupling, not a benchmark
comparison.

**To make it quantitative**, run `phreeqc_reference.pqi` and compare. **To make it
a genuine Engesgaard and Kipp case**, implement their **Test Case A**, which
carries a closed form: the front-velocity ratio $v_f/v = 0.358$ for calcite
dissolution in the limit of vanishing dispersivity. That is the analytic rung
this case was mistakenly believed to be.

## Provenance


- `w01_reactive_front.pdf/png` — Ca and C(4) profiles at 5 output times
- `w01_si_ph.pdf/png` — SI_calcite and pH profiles
- `conservationCheck_fluid.dat` — Per-timestep mass totals
- `phreeqc_reference.pqi` — Standalone PHREEQC input for reference solution


- `constant/w01_chemistry.pqi` — Case-specific PHREEQC input (2 solutions)
- `constant/fluid/speciesProperties` — Species with PhreeqcRM mapping

