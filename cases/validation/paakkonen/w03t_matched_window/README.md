# w03t_matched_window


Produces the one scaleFoam number the Pääkkönen comparison needs and did not
have: a **plate-averaged** CaCO₃ deposition rate on the **locked transport
model**, time-averaged over a window **matched to Pääkkönen's own runs**.

## Purpose

### Why this case exists


Neither existing case answered the question:

| case | duration | D(T) | rate |
|---|---|---|---|
| `w03t_recalibrated` | 24 h | **no** | 9.3 µm/day |
| `w03t_recal_dt` | 505 s | yes | 15.3 µm/day |

The two differ in transport model **and** duration at once, so the 1.64×
between them cannot be attributed to either. ADR-031 quotes the first, which
has no `temperatureDependentD` entry at all. And neither matches Pääkkönen,
whose reported $\dot m_d$ is a linear-phase time-average over runs of 1.39 h at
Re = 6000 (the 2015 worked example is 4.98 h).

This case fixes the transport model at the locked settings and sweeps only
**time**, writing often enough to test whether the rate is linear as Pääkkönen
assume, and to extract averages on both matched windows from one run.

## Configuration


Identical to `w03t_recalibrated` except where noted:

- $A_r$ = 1.366 mol/(m²s), $E_a$ = 48 kJ/mol, $n$ = 2 (unchanged)
- $Sc_t$ = 0.7, `chemistryLayers` 5, $N_y$ = 80 (unchanged)
- `temperatureDependentD true` — **the one addition**
- dt = 0.1, `chemistryInterval` 10, `frozenFlow` (unchanged)
- `endTime` 18005 s = 5 h after flow development — was 86405 / 505
- `writeInterval` 300 s → 62 snapshots — was 21600 / 500

## How to run

### Running


    ./Allrun                       # ~57 min wall clock
    python3 post_matched_window.py

`post_matched_window.py` reads the `calciteIntegral` and `wallArea` function
objects and prints the time series, both matched-window averages, a linearity
test, and ratios against four reference values.

## Results

### Results (2026-09-01)


**The rate is constant to four digits** from t = 605 s to t = 18005 s at
0.4244×10⁻⁶ kg/m²s. Pääkkönen's constant-rate assumption holds here, so the
window choice does not matter:

| window | rate | |
|---|---|---|
| Fig. 7, Re = 6000 (1.39 h) | 0.4266×10⁻⁶ kg/m²s | 13.60 µm/day |
| 2015 worked example (4.98 h) | 0.4250×10⁻⁶ kg/m²s | 13.55 µm/day |

Against the corrected Pääkkönen target (1.35×10⁻⁶ kg/m²s, CaCO₃ basis):
**0.315×**. ADR-031 records 0.79×.

Note the t = 5 s snapshot is the end of the flow-development phase, run at
dt = 0.005 with `chemistryInterval` 1. Its apparent rate is a startup artefact;
including it in a linearity test makes a linear run look like a decaying one.

## Discussion

### Gotchas


The function objects **must** be standalone files in `system/` for
`postProcess -func <name>` to find them, and each needs a `region fluid;`
entry — this is a multi-region case, and without it the object is silently
skipped and `postProcessing/` stays empty even though snapshots are written.
Both are now set in `system/controlDict` and as `system/calciteIntegral` and
`system/wallArea`.

`post_matched_window.py` searches `postProcessing/**/` recursively, because
multi-region output lands under `postProcessing/<region>/<fo>/`, not
`postProcessing/<fo>/`.

The solver log's `scaleThickness on fluid_to_solid: [min, max]` is a **local
peak**, not a plate average — about 6 % high here. Pääkkönen's $\dot m_d$ is a
spatial average, so the `volIntegrate` route in the post script is the correct
comparable.

Record: the research repository,
the research repository

## Status

This is the calibration anchor case. Measured agreement against the
corrected Pääkkönen target is **0.315x** (Results above); ADR-031's 0.79x
is superseded (ADR-067). Not a pass/fail acceptance test. Heavy 18005 s
run; not re-run this pass, existing `postProcessing/` outputs and the
Results table reviewed, not regenerated. Solver commit not recorded at run
time; branch `case-hygiene`, reviewed 2026-09-02.

## Provenance

- Results table: `post_matched_window.py`, reading `postProcessing/`
  function object output (`system/calciteIntegral`, `system/wallArea`) as
  recorded 2026-09-01. Neither `postProcessing/` nor a log containing these
  numbers is on disk in this directory as of 2026-09-02 (checked: `find`
  finds no `postProcessing/`, `allrun.out` does not contain them); the
  Results table is carried from the README as it stood before this pass,
  not independently re-verified this session.
- `constant/w03_fouling.pqi`: `-parms 1.366 48000 2 58548` (verified
  2026-09-02, A-23 pass).
