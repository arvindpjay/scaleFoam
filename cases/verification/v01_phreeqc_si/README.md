# V-01: PHREEQC Database Verification — Calcite SI vs Temperature

## Purpose

Verify that PhreeqcRM correctly evaluates the thermodynamic expression encoded
in phreeqc.dat for calcite saturation as a function of temperature. This is the
entry point of the verification ladder — it tests the library interface, not the
CFD solver. It also contextualises the database accuracy relative to the
experimental reference of Plummer & Busenberg (1982).

## Test Description

Compute $SI_{calcite}$ for synthetic hard water at four temperatures: 25, 50,
70, 90°C using PhreeqcRM with phreeqc.dat. The solution composition is held
fixed (no precipitation allowed) to isolate the equilibrium thermodynamics.

### Water Chemistry

| Species | Value | Units |
|---|---|---|
| Ca | 3.5 | mmol/L |
| C(4) | 5.88 | mmol/L (as $\mathrm{HCO_3^-}$) |
| Cl | 7.0 | mmol/L |
| Na | charge balance | — |
| pH | 8.0 | — |

## Results

| $T$ (°C) | $SI_{calcite}$ | $\log K_{sp}$ | $\log \mathrm{IAP}$ | $\Omega$ |
|---|---|---|---|---|
| 25 | 1.184 | −8.480 | −7.296 | 15.3 |
| 50 | 1.544 | −8.736 | −7.192 | 35.0 |
| 70 | 1.822 | −9.036 | −7.214 | 66.4 |
| 90 | 2.092 | −9.406 | −7.314 | 123.5 |

## Figure Description

### Left panel — $SI_{calcite}$ vs Temperature

$SI$ increases monotonically from 1.18 at 25°C to 2.09 at 90°C. This
confirms retrograde solubility: as temperature rises, $K_{sp}$ decreases, so
a fixed-composition solution becomes progressively more supersaturated with
respect to calcite. The $\Omega$ annotations (15, 35, 66, 124) show the
supersaturation ratio $\mathrm{IAP}/K_{sp}$, which grows approximately
exponentially with temperature — a 65°C rise produces an 8-fold increase in
precipitation driving force.

This is the physical basis for scale formation on heated surfaces: the bulk
water may be only mildly supersaturated, but the hot wall creates a local
temperature elevation of 30–60°C that can raise $\Omega$ by an order of
magnitude in the wall-adjacent layer. The effect is proportional to the
wall heat flux and inversely proportional to the heat transfer coefficient.

### Right panel — $\log K_{sp}$ Verification

The right panel shows three curves and carries a two-tier interpretation:

**Tier 1 — Implementation check (dots vs red dashed):**
The PhreeqcRM output points (black circles) sit exactly on the Ellis (1959)
analytical curve (red dashed), with agreement to machine precision
($|\Delta \log K_{sp}| < 10^{-10}$). This confirms that PhreeqcRM reads
phreeqc.dat and evaluates the stored analytical expression correctly — there
are no transcription errors or numerical precision losses in the library
interface. This is the primary pass criterion for V-01.

**Tier 2 — Database accuracy check (red dashed vs black solid):**
The P&B (1982) 4-coefficient reference curve (black solid) represents the
experimental measurements of Plummer & Busenberg (1982), fitted to a
polynomial with a stronger temperature dependence. The Ellis (1959)
3-coefficient expression used in phreeqc.dat progressively underestimates
$K_{sp}$ (i.e., it makes calcite appear *less* soluble) relative to the P&B
reference. The divergence annotated by the double-headed arrow at 90°C is:

$$\Delta \log K_{sp} = -0.21 \text{ at } 90°\mathrm{C}$$

This means Ellis predicts $K_{sp}$ is $10^{0.21} \approx 1.6\times$ lower
than the P&B experimental value. Equivalently, for the same solution at 90°C,
phreeqc.dat computes a supersaturation index 0.21 log units higher than the
true experimental value. The divergence grows beyond 90°C (S-09 shows it
reaches 0.71 log units at 155°C), which is the thermodynamic motivation for
database switching at high temperatures (ADR-022, ADR-030).

**Physical consequence for scaleFoam:**
All production runs use phreeqc.dat. Because Ellis overestimates the retrograde
effect relative to P&B, the simulations compute a slightly higher supersaturation
at the wall than the P&B reference would give. The calibrated kinetic
pre-factor $A_r = 1.366$ absorbs this offset — it was fitted against
experimental deposition data using the same database, so it is internally
consistent. Switching databases without recalibrating $A_r$ would underpredict
deposition. S-09 quantifies this sensitivity by running the CFD with llnl.dat
and stimela.dat at fixed $A_r$.

## Acceptance Criteria

- [x] PhreeqcRM loads phreeqc.dat without errors
- [x] $SI_{calcite}$ increases monotonically with temperature (retrograde solubility)
- [x] PhreeqcRM $\log K_{sp}$ matches phreeqc.dat Ellis (1959) expression to machine precision
- [x] P&B (1982) reference curve added; Ellis divergence at 90°C = −0.21 log units (documented)

## Key Observations

1. **Retrograde solubility confirmed:** $SI$ increases 1.18 → 2.09 over 25–90°C.
   The driving force for precipitation nearly doubles each 35°C increment.

2. **PhreeqcRM implementation correct:** Library output agrees with the Ellis
   expression in phreeqc.dat to machine precision at all four temperatures.

3. **Ellis (1959) vs P&B (1982):** The database formula predicts stronger
   retrograde behaviour than the experimental reference. At 90°C the gap is
   0.21 log units; beyond 90°C it grows rapidly. This sets the upper validity
   boundary for phreeqc.dat at approximately 90°C (ADR-022).

4. **All conditions are supersaturated:** $\Omega > 1$ at all temperatures for
   this water chemistry. A heated surface at 90°C wall temperature produces
   $\Omega \approx 124$, approximately $8\times$ the room-temperature value.

## Files

| File | Description |
|---|---|
| `v01_si_batch.cpp` | Test program (C++, links PhreeqcRM) |
| `Makefile` | Build instructions |
| `v01_results.csv` | Machine-readable results |
| `plot.py` | Generates figure: SI(T) left panel + $\log K_{sp}$ verification right panel |
| `v01_si_verification.pdf/png` | Output figure |

## Build and Run

```bash
make        # compile
make run    # compile + run
make clean  # remove binary and results
python3 plot.py  # regenerate figure from existing CSV
```

## Related

- S-09: extends this comparison to all 5 databases over 5–200°C
- ADR-022: temperature validity boundary; phreeqc.dat valid to ~90°C
- ADR-029: S-09 CFD sensitivity (3-way database comparison at fixed $A_r$)
- ADR-030: high-temperature database selection (diagenesis.dat for Stage 6)
