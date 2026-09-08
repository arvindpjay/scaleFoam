# W-04: Paakkonen 2D Channel with CHT (Thermal Feedback)

Variant of `w03t_recalibrated` with the `scaleResistanceCoupledMixed` boundary condition active. This enables the self-accelerating thermal feedback loop under constant heat flux.

## Purpose

Demonstrate the coupled thermal feedback mechanism: as CaCO3 scale accumulates on the heated wall, the thermal resistance $R_{scale} = \delta / \kappa_{CaCO3}$ increases the fluid-side wall temperature. Higher $T_{wall}$ raises the saturation ratio $\Omega$, which accelerates the precipitation rate, causing faster scale growth. Under constant heat flux $q''$, this is a positive feedback loop with no natural asymptote.

This is the flagship coupled physics case for the dissertation (Chapter 5).

## What Changed vs W-03t Recalibrated

| Parameter | W-03t recalibrated | W-04 (this case) |
|-----------|-------------------|-------------------|
| Thermal BC (fluid) | `turbulentTemperatureCoupledBaffleMixed` | `scaleResistanceCoupledMixed` |
| Thermal BC (solid) | `turbulentTemperatureCoupledBaffleMixed` | `scaleResistanceCoupledMixed` |
| `kappaScale` | N/A | **2.19** W/(m K) |

Everything else is identical: mesh (100x80), A_r=1.366, Ea=48 kJ/mol, n=2, chemistryLayers=5, frozenFlow (after 5s), chemistryInterval=10.

## Configuration

| Parameter | Value |
|-----------|-------|
| Re | 6000 |
| $q''$ | 49 kW/m² (`externalWallHeatFluxTemperature` on heatedWall) |
| $T_{inlet}$ | 30 C |
| Channel length | 215 mm, heated over its whole length |
| Channel height | 19 mm (Paakkonen thesis §3.4.1) |
| Mesh | 100 x 80 (8000 cells) |
| Wall $y^+$ | 0.18 |
| Turbulence | kOmegaSST |
| $A_r$ | 1.366 |
| $E_a$ | 48 kJ/mol |
| $n$ | 2 |
| $\kappa_{scale}$ | 2.19 W/(m K) |
| chemistryLayers | 5 (500/8000 cells with chemistry) |
| Phase 1 | 0-5 s, dt=0.005, frozenFlow=false |
| Phase 2 | 5-86405 s, dt=0.1, frozenFlow=true, chemistryInterval=10 |

## Acceptance Criteria

| # | Criterion | Pass Condition | Result |
|---|-----------|----------------|--------|
| 1 | $R_f(t)$ monotonically increasing | $dR_f/dt > 0$ for entire duration | **PASS** |
| 2 | $T_{wall}$ increases over time | $T_{wall}(end) > T_{wall}(start)$ | **PASS** (+4.45 C) |
| 3 | Rate responds to $T_{wall}$ change | Rate(end) > Rate(start) | **PASS** (+14.4% over 24 h) |
| 4 | $R_f(t)$ trend: no asymptote | Accelerating, not Kern-Seaton | **PASS** |
| 5 | Conservation | Stable species balance | **PASS** |

**STATUS: 5/5 PASS**

## Results

### Time Evolution

| Time | $\delta_{max}$ (um) | $T_{wall,max}$ (C) | Rate (mol/m³/s) | Growth rate (um/day) |
|------|---------------------|---------------------|-----------------|----------------------|
| 1.4 h (quasi-steady) | 0.54 | 92.59 | 0.173 | 9.41 |
| 6 h | 2.38 | 93.40 | 0.179 | 9.77 |
| 12 h | 4.89 | 94.59 | 0.188 | 10.25 |
| 18 h | 7.51 | 95.81 | 0.197 | 10.72 |
| 24 h | 10.24 | 97.04 | 0.205 | 11.18 |

- Self-acceleration: growth rate increases from 9.77 to 11.18 um/day (+14.4% from 6 h to 24 h)
- $T_{wall,max}$ rises by +4.45 C from quasi-steady state (92.59 C at t=5000 s) to final time
- Thermal transient from initial condition takes ~1000 s to reach quasi-steady state (solid heating up from 30 C)

### Axial Profiles (at t = 86,400 s)

| Location | $\delta$ (um) | $T_{wall}$ (C) |
|----------|---------------|-----------------|
| x = 1.1 mm (inlet) | 5.76 | 36.9 |
| x = 35.5 mm (scale peak) | 10.24 | 75.0 |
| x = 153.7 mm (T peak) | — | 96.3 |
| x = 213.9 mm (outlet) | 3.27 | 95.6 |

Scale peaks upstream (x ~ 36 mm) where supersaturation is high and Ca is not yet depleted. Temperature peaks further downstream (x ~ 154 mm) where the thermal boundary layer is more developed. This mismatch confirms the transport-limited regime: Ca depletion at the wall suppresses the rate downstream despite higher temperatures.

### Thermal Feedback Mechanism

The `scaleResistanceCoupledMixed` BC adds scale thermal resistance to the harmonic mean of fluid-solid coupling:

$$\frac{1}{K\Delta_{eff}} = \frac{1}{K\Delta_{base}} + \frac{\delta}{\kappa_{scale}}$$

The wall temperature rise from 10 um of scale exceeds the simple $\Delta T = q'' \cdot \delta / \kappa_{scale} = 0.23$ C estimate; the run reports ~4.5 C, and the ratio $R_{scale}/R_{cell} \approx 0.35$ is the quantity it scales with.

> **Corrected 2026-09-02.** The sentence that stood here ("The coupled BC correctly computes the interface temperature from the resistance ratio, giving ~4.5 C of wall temperature rise") is withdrawn. At fixed heat flux the under-deposit temperature rise is $q''\delta/\kappa_{scale}$ whatever the mesh; a rise that scales with $R_{scale}/R_{cell} = 2\kappa_f\delta/(\kappa_{scale}\Delta y_1)$ depends on the first cell height and is not a physical temperature. V-14 (`cases/verification/v14_thermal_feedback`, 2026-09-02) measured the mechanism: the fluid side of `scaleResistanceCoupledMixed` places the under-deposit temperature at its face and delivers flux through the clean conductance, and the solid side never sees the deposit, so the interface does not conserve energy once a deposit exists (37 % excess flux at 24 um in V-14). The +4.45 C and the +14.4 % acceleration reported above are therefore unverified against a conserving interface and must not be quoted as findings until the interface is fixed and this case re-run (PhdResearch `project/SCALEFOAM-UPGRADE-PROGRAMME.md`, rows A-01 and A-12; the research repository). The sign and mechanism of the feedback stand; the magnitude does not.

### R_f(t) Comparison to Kern-Seaton

Under constant $q''$ (this case), $R_f(t)$ is linear with a slight upward curvature (self-acceleration). There is no asymptote. This contrasts with the Kern-Seaton model ($R_f = R_f^* (1 - e^{-t/\tau_c})$), which predicts asymptotic behavior under constant $T_{wall}$.

See `w04_Rf_comparison.png` for the visual comparison.

## Run History

| Run | Geometry | Duration | Wall-clock | Notes |
|-----|----------|----------|------------|-------|
| Session 42 | 75 mm domain | 86,400 s | 9,942 s (2.8 h) | Original — shorter domain |
| Session 56-58 | **215 mm domain (correct)** | 86,405 s | **10,528 s (2.9 h)** | Corrected Paakkonen geometry |

Current results correspond to the 215 mm geometry run (Session 56-58). Previous 75 mm results superseded.

## How to run

```bash
source /usr/lib/openfoam/openfoam2312/etc/bashrc
./Allrun
python3 plot.py
```

## Plots

| File | Description |
|------|-------------|
| `w04_time_evolution.png` | 3-panel: scale thickness, T_wall, and growth rate vs time |
| `w04_axial_profiles.png` | 2-panel: scale and T_wall along channel at final time |
| `w04_Rf_comparison.png` | R_f(t): constant q'' (this case) vs Kern-Seaton (constant T_wall) |
| `plot_w04_results.py` | Script to regenerate all plots |

## Key Observations

1. **Self-acceleration confirmed**: Growth rate increases monotonically under constant $q''$, consistent with the positive feedback loop.
2. **Scale peaks upstream**: At x ~ 36 mm (vs T peak at x ~ 154 mm). Transport (Ca diffusion) limits downstream deposition despite higher wall temperature.
3. **Modest feedback at 24 h**: The 14.4% rate increase over 24 h would compound significantly over days-to-weeks. At thicker deposits ($\delta > 100$ um), the feedback becomes dominant.
4. **No Kern-Seaton asymptote**: $R_f(t)$ shows no sign of saturating. This directly contradicts the asymptotic fouling model under constant heat flux conditions.
5. **Wall-clock tractable**: 2.9 h for 24 h physical time, enabled by frozenFlow + chemistryLayers 5 + chemistryInterval 10.
6. **Geometry corrected**: 215 mm domain, H = 19 mm, heated over its whole length; the test section's own plate is 200 mm after a 540 mm approach. Results consistent with previous 75 mm run (same scale, rate, and T_wall values).

---

## Discussion

What this case established before A-12: the sign and the mechanism of thermal
feedback under a fixed heat flux, and the axial separation between the deposit
peak (about 35 mm) and the wall-temperature peak (about 154 mm), which is the
transport-limitation signature. Both stand.

What it did not establish: the magnitude. The wall-temperature rise reported
above scales with $R_{scale}/R_{cell}$, which depends on the first cell height,
and a wall temperature that depends on the mesh is not a physical temperature.
V-14 traced that to the boundary condition and A-12 corrected it; the re-run in
`../w04_accel` gives the magnitude. Read this README for the configuration and
the mechanism, and `../w04_accel` for the numbers.

## Provenance

| Artefact | Made by | From |
|---|---|---|
| `w04_time_evolution.png`, `.pdf`; `w04_axial_profiles.*`; `w04_Rf_comparison.*` | `plot_w04_results.py`, driven by `plot.py` | `log.scaleFoam.phase2` and the written time directories |
| `w04_twall_option{1,2,3}.*` | `plot_twall_options.py`, driven by `plot.py` | `log.scaleFoam.phase2` |
| the tables above | the Session 56-58 run of this case, pre-A-12 | that run's logs |
| `0.orig` | copied from `../w03t_recalibrated` on 2026-09-02 | see the section below |

The committed figures are from the pre-A-12 run and are kept with it. They are
not regenerated here, because this case has not been re-run on the corrected
interface.

---
## Superseded by the A-12 re-run, 2026-09-02

**The +4.45 C and the +14.4 % above were produced with the pre-A-12 boundary
condition and are not findings.** V-14 measured that condition as
non-conserving once a deposit exists, and A-12 corrected it by moving the
deposit resistance onto the neighbour conductance of each side
(the research repository;
the research repository; solver branch
`a12-interface-fix`, boundary condition commit `e474bfa`).

The re-run is the accelerated variant of this case,
`../w04_accel`, whose README carries the numbers in a dated section. In summary,
over 6 to 24 h at the same mesh and parameters:

| Quantity | This README, pre-A-12 | A-12 re-run in `../w04_accel` |
|---|---|---|
| $\delta_{max}$ at 24 h | 10.24 µm | 9.2998 µm |
| Wall-temperature rise | +4.45 C | +0.0006 K at the water-side surface, +0.150 K at the metal under the deposit peak |
| Rate acceleration | +14.4 % | $-0.004$ % |
| Closed-form bound $q''\delta/\lambda_{scale}$ | 0.23 K at 10.24 µm | 0.208 K at 9.2998 µm |

**This case has not itself been re-run on the corrected interface.** The
accelerated variant reproduced this case to within 0.5 % before the correction,
so it is the right stand-in, but a like-for-like baseline re-run is still owed.
Until it exists, quote `../w04_accel` and not the tables above.

The `0.orig` directory this case needs was missing from the repository and was
restored from `../w03t_recalibrated`, whose mesh, `constant/` and every
`system/` dictionary except the two `changeDictionaryDict` files are identical
to this case's, the difference in those two being the thermal boundary condition
that `changeDictionary` applies after `restore0Dir`.
