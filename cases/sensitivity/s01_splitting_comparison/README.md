# S-01: Operator Splitting Comparison (SNIA vs Strang)


## Purpose


Compare SNIA and Strang operator splitting at various chemistry intervals
($N_{couple}$) on the V-08 kinetic precipitation geometry. Each configuration
saves results to a named subdirectory so all data is preserved for comparative
analysis.

## Configuration


| Run ID | Splitting | $N_{couple}$ | Subdirectory |
|--------|-----------|-------------|--------------|
| 1 | SNIA | 1 | `results_snia_n01/` |
| 2 | Strang | 1 | `results_strang_n01/` |
| 3 | SNIA | 10 | `results_snia_n10/` |
| 4 | Strang | 10 | `results_strang_n10/` |

### Metrics


- Peak scale thickness (nm)
- Mean Ca removal (%)
- Wall clock time (s)
- Error relative to SNIA N=1 baseline


Identical to V-08: 2D channel with solid substrate, 50x20 fluid mesh
(same two-segment grading as V-07/V-08, wall-adjacent cell 1.017 mm,
the coarsest cell in its segment, not fine at the wall; see V-05's
README Notes for the derivation),
boosted kinetics (PARM(1) = 1e7, m0 = 1.0), dt = 0.02 s, endTime = 15 s.

## How to run


```
cd ~/scaleFoam/cases/s01_splitting_comparison
./Allclean && ./Allrun
python3 plot.py
```

## Results


| Configuration | Scale (nm) | Error vs baseline | Clock (s) | Speedup |
|---|---|---|---|---|
| SNIA, $N = 1$ (baseline) | 384.0 | — | 231 | 1.0x |
| Strang, $N = 1$ | 385.1 | 0.27% | 229 | 1.0x |
| SNIA, $N = 10$ | 374.0 | 2.62% | 46 | 5.0x |
| Strang, $N = 10$ | 374.1 | 2.59% | 46 | 5.0x |

## Discussion


### SNIA vs Strang at the same $\Delta t_{chem}$

At $N = 1$ ($\Delta t_{chem} = 0.02$ s), Strang matches SNIA within 0.27%.
At $N = 10$ ($\Delta t_{chem} = 0.2$ s), both methods give 2.6% error —
indistinguishable. This is expected: the V-08 case uses a small $\Delta t$
relative to the chemistry timescale, so splitting error is already small for
both methods. The $O(\Delta t^2)$ advantage of Strang only manifests at
larger $\Delta t_{chem}$ (planned for the S-01 extended study with physical
kinetics and $\Delta t_{chem} \sim 1$-$5$ s).

### Why Strang shows no benefit here

The V-08 boosted kinetics have $\tau_{rxn} \sim 0.3$ s. At $N = 10$,
$\Delta t_{chem} = 0.2$ s, giving $Da_c = 0.67$. The splitting error at
this $Da_c$ is already dominated by the temporal integration of the kinetic
source term, not by the operator splitting order. For Strang to show a clear
advantage, we need $Da_c > 1$ (i.e., the chemistry timestep exceeds the
reaction timescale), which causes first-order SNIA to degrade while
second-order Strang remains stable.

### Practical implications

For the validation cases (W-03, W-04) with physical kinetics
($\tau_{rxn} \sim 300$ s), even $N = 50$ gives $Da_c = 0.003$. At this
regime, both SNIA and Strang produce negligible splitting error, making the
choice between them moot. SNIA is simpler and is retained as the default.
Strang remains available for cases where splitting error matters (e.g.,
fast-kinetics scenarios or very large chemistry intervals).

### Wall clock overhead

Strang requires two species transport solves per chemistry step instead
of one. At $N = 1$, the overhead is invisible (229 s vs 231 s — within
noise). At $N = 10$, both take 46 s because the dominant cost is the
PhreeqcRM call, which runs identically for both methods.

## Status


S-01 in project/VALIDATION.md (STAGE-5.A2). Finding: Strang shows no
measurable benefit over SNIA at this $\Delta t_{chem}$ (see Discussion).
Per the architecture review (D1.12a), this case is laminar with a 1.017 mm
first cell and bulk kinetics in every cell, unlike the anchor family (turbulent,
17.08 um, wall-only kinetics), so its splitting conclusion does not transfer
to the anchor. Not re-run this pass; existing `results_*` data reviewed, not
regenerated. Solver commit not recorded; branch `case-hygiene`, reviewed
2026-09-02.

## Provenance


- `s01_comparison.png` — 3-panel bar chart (scale thickness, clock time, error)
- `s01_summary.csv` — tabulated results for all configurations
- `results_*/log.scaleFoam_*` — full solver logs for each configuration
