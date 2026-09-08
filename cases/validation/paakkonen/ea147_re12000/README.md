# EA147-RE12000: the $E_a$ discriminating test at $Re = 12000$


**ADR-067** | **Status: DONE** | Evidence: the research repository

## Purpose


One half of a two-point test. The question: is Pääkkönen's steep collapse of
deposition rate with Reynolds number an **interface-temperature Arrhenius
effect**, or does our transport closure clamp the response flat?

Pääkkönen's $E_a = 147.7$ kJ/mol is **apparent** — fitted jointly with $k_0'$
under an assumption of infinite mass transfer, so it absorbs whatever transport
limitation was present in their test section. Our production runs use 48 kJ/mol
(intrinsic, Inskeep and Bloom 1985). This pair re-runs the $Re$ sweep at
their apparent value to see how far that alone moves the ratio.

## Configuration


- Pääkkönen 2D channel, $H = 19$ mm, $L = 215$ mm, 2 mm SS316L substrate
- **$Re = 12000$**, $q'' = 49$ kW/m² (fixed), CHT via `scaleResistanceCoupledMixed`
- $A_r = 5.9721\times10^{14}$ mol/(m² s), **$E_a = 147\,700$ J/mol**, $n = 2$
  (corrected 2026-09-02: this line previously stated $A_r = 1.366$, the
  anchor's value, not this case's; verified against
  `constant/w03_fouling.pqi:76`)
- $K_r = 0$ — no removal
- Run in two phases; `log.scaleFoam.phase2` carries the production window

## How to run


```bash
./Allclean
./Allrun                          # writes log.scaleFoam.phase1/phase2
python3 post_matched_window.py    # plate-averaged rate on Pääkkönen's window
```

Run **both** `ea147_re6000` and `ea147_re12000`; the result is their ratio,
not either number alone.

## Results

### Result


| $E_a$ | modelled $Re\,6000 \to 12000$ rate ratio |
|---|---|
| 48.0 kJ/mol (production) | 0.991 — essentially flat |
| **147.7 kJ/mol (this pair)** | **0.207** |
| pure Arrhenius on our own wall temperatures, 147.7 | 0.040 |
| Pääkkönen Fig. 5, measured | 0.054 |

**Both halves of the answer.** Raising $E_a$ moves the ratio 0.991 → 0.207, so
the flatness was largely the low intrinsic activation energy and not a missing
mechanism. But pure Arrhenius on the same wall temperatures gives 0.040, so our
transport closure **damps the response by 5.22×** — a direct measurement of its
strength that needs no Sherwood correlation. No admissible $E_a$ reaches the
measured 0.054.

## Discussion

### Caveats


- $E_a = 147.7$ kJ/mol is **not** a defensible intrinsic value and this pair is
  a diagnostic, not a calibration. Production stays at 48 kJ/mol per ADR-065.
- The wall temperature falls 82.6 → 61.0 °C across this $Re$ pair because
  $q''$ is held fixed. That is the whole mechanism, and it is why Wang (2016),
  who held $q/v$ constant, sees no such collapse.

## Status

**ADR-067, DONE**: the transport closure damps the Re-ratio response 5.22x
relative to pure Arrhenius on the same wall temperatures (Results above);
no admissible $E_a$ reaches the measured 0.054. Not a pass/fail acceptance
test. Not re-run this pass; existing `log.scaleFoam.phase1/phase2` and
Results table reviewed. Configuration's $A_r$ corrected 2026-09-02 (found during this pass, same defect as the A-23 .pqi header fix);
solver commit not recorded; branch `case-hygiene`.

## Provenance

### Related


- `ks_regression` — copies this case to guard the zero-removal path
- `w03t_matched_window` — the matched-window rate extraction this shares
- `w06_parametric_sweep` — the $Re$ sweep at production $E_a$
