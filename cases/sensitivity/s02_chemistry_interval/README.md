# S-02: Chemistry Interval Sensitivity ($N_{couple}$)


## Purpose


Quantify the effect of chemistry interval ($N_{couple}$) on accuracy and
performance. Sweeps $N_{couple} = 1, 5, 10, 25, 50$ on the V-08 kinetic
precipitation geometry, saving each result for comparative analysis.

## Configuration

### Non-Dimensional Analysis


The coupling Damkohler number governs accuracy:

$$Da_c = \frac{N_{couple} \cdot \Delta t}{\tau_{rxn}}$$

where $\tau_{rxn}$ is the characteristic reaction timescale. For V-08 boosted
kinetics ($\tau_{rxn} \sim 0.3$ s), even $N = 5$ gives $Da_c \approx 0.33$.
For physical kinetics ($\tau_{rxn} \sim 300$ s), $N = 50$ gives
$Da_c \approx 0.003$ — negligible error expected.


| Run ID | $N_{couple}$ | $Da_c$ (boosted) | Subdirectory |
|--------|-------------|-------------------|--------------|
| 1 | 1 | 0.067 | `results_n01/` |
| 2 | 5 | 0.33 | `results_n05/` |
| 3 | 10 | 0.67 | `results_n10/` |
| 4 | 25 | 1.67 | `results_n25/` |
| 5 | 50 | 3.33 | `results_n50/` |

### Metrics


- Peak scale thickness (nm) and error vs $N = 1$ baseline
- Mean Ca removal (%)
- Wall clock time (s) and speedup factor
- Error vs $Da_c$ (for establishing a general accuracy criterion)


Identical to V-08: 2D channel with solid substrate, 50x20 fluid mesh
(same two-segment grading as V-07/V-08, wall-adjacent cell 1.017 mm,
the coarsest cell in its segment, not fine at the wall; see V-05's
README Notes for the derivation),
boosted kinetics (PARM(1) = 1e7, m0 = 1.0), SNIA splitting,
dt = 0.02 s, endTime = 15 s.

## How to run


```
cd ~/scaleFoam/cases/s02_chemistry_interval
./Allclean && ./Allrun
python3 plot.py
```

## Results


| $N_{couple}$ | $Da_c$ | Scale (nm) | Error (%) | Clock (s) | Speedup |
|---|---|---|---|---|---|
| 1 | 0.067 | 384.0 | — | 230 | 1.0x |
| 5 | 0.33 | 380.3 | 0.97 | 80 | 2.9x |
| 10 | 0.67 | 374.0 | 2.62 | 53 | 4.3x |
| 25 | 1.67 | 360.8 | 6.06 | 38 | 6.1x |
| 50 | 3.33 | 343.0 | 10.70 | 34 | 6.8x |

## Discussion


### Accuracy vs $N_{couple}$

Scale thickness error grows monotonically with $N_{couple}$. The 5% accuracy
threshold is crossed between $N = 10$ (2.6%) and $N = 25$ (6.1%), corresponding
to $Da_c \approx 1$. This confirms the theoretical expectation: when
$Da_c < 1$ (chemistry timestep shorter than the reaction timescale), the
coupling error is small. When $Da_c > 1$, the chemistry step spans multiple
reaction timescales and the sequential splitting introduces significant lag.

**Accuracy criterion for V-08 boosted kinetics:** $N_{couple} \leq 10$
($Da_c \leq 0.67$) keeps error below 3%.

### Speedup vs $N_{couple}$

The speedup curve shows diminishing returns above $N = 25$. This is because
the PhreeqcRM call ($\sim$0.16 s per call) dominates the cost at large $N$,
but it only runs every $N$ steps. The fixed per-step cost (flow + energy +
species transport) becomes the bottleneck. At $N = 50$, the chemistry runs
only 15 times in 750 steps, and the remaining 735 steps still each cost
$\sim$0.04 s.

| $N_{couple}$ | Chemistry calls | Chemistry cost (s) | Transport cost (s) | Total (s) |
|---|---|---|---|---|
| 1 | 750 | 120 | 110 | 230 |
| 10 | 75 | 12 | 41 | 53 |
| 50 | 15 | 2.4 | 32 | 34 |

### Implications for physical kinetics

The critical insight: V-08 uses boosted kinetics (8000x) with
$\tau_{rxn} \sim 0.3$ s. Physical kinetics have $\tau_{rxn} \sim 300$ s.
Extrapolating to physical parameters:

| $N_{couple}$ | $Da_c$ (boosted) | $Da_c$ (physical) | Expected error |
|---|---|---|---|
| 10 | 0.67 | 0.00067 | $\ll 1$% |
| 50 | 3.33 | 0.0033 | $\ll 1$% |
| 100 | 6.67 | 0.0067 | $\ll 1$% |

For the validation cases (W-03, W-04), $N_{couple} = 50$-$100$ is safe
with physical kinetics, providing 6-7x speedup from chemistry interval alone.
Combined with frozen flow ($\sim$2.5x), the total speedup reaches
$\sim$15-17x — sufficient to make hour-scale simulations tractable.

### Error scaling

The error scales approximately as $Da_c^{0.8}$, slightly sub-linear.
This is consistent with SNIA splitting where the error depends on the
product of the chemistry source term magnitude and the coupling interval.
At small $Da_c$, the source term is nearly linear over $\Delta t_{chem}$
and the SNIA approximation is accurate.

## Status


S-02 in project/VALIDATION.md. Same transferability caveat as S-01 (laminar,
1.017 mm first cell, bulk kinetics; see its Status). Not re-run this pass;
existing `results_n*` data reviewed, not regenerated. Solver commit not
recorded; branch `case-hygiene`, reviewed 2026-09-02.

## Provenance


- `s02_sensitivity.png` — 4-panel plot (scale, error, clock time, speedup vs $N$)
- `s02_summary.csv` — tabulated results for all configurations
- `results_*/log.scaleFoam_*` — full solver logs for each configuration
