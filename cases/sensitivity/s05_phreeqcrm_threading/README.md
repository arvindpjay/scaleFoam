# S-05: PhreeqcRM Threading Benchmark


## Purpose


Determine the optimal number of OpenMP threads for PhreeqcRM chemistry evaluation. With chemistryLayers=5 reducing the chemistry domain to 500 cells (of 8000 total), thread overhead may exceed the parallelism benefit at high thread counts.

### What It Tests


- PhreeqcRM OpenMP scaling for 500 chemistry cells
- Physics invariance across thread counts (results must be identical)
- Speedup saturation point (diminishing returns)

## Configuration


**Base case:** w03t_recalibrated configuration (Re=6000, q''=49 kW/m², A_r=1.366)

| Parameter | Value |
|-----------|-------|
| Mesh | 100 x 80 (8000 cells) |
| chemistryLayers | 5 (500 chemistry cells) |
| Physical time | 1000 s (frozen flow) |
| dt | 0.1 s, chemistryInterval=10 |
| Thread counts tested | 1, 4, 8, 16 |

## How to run


```bash
source /usr/lib/openfoam/openfoam2312/etc/bashrc
cd ~/scaleFoam/cases/s05_phreeqcrm_threading
./Allrun
python3 post.py
```

## Results


| Threads | Wall-clock (s) | ms/step | Speedup | Efficiency |
|---------|---------------|---------|---------|------------|
| 1 | 206 | 20.7 | 1.00x | 100% |
| 4 | 103 | 10.4 | 2.00x | 50% |
| 8 | 103 | 10.4 | 2.00x | 25% |
| 16 | 112 | 11.3 | 1.84x | 11% |

**Physics identical across all thread counts** (scale and rate match to machine precision).

## Discussion

### Key Finding


Speedup saturates at **4 threads** (2.0x) for 500 chemistry cells. Higher thread counts provide no additional benefit — 8 threads matches 4, and 16 threads is slightly slower due to spawn/join overhead at ~31 cells/thread.

**Recommendation:** Use `phreeqcThreads 4` for production cases with chemistryLayers=5.

## Status


S-05 in project/VALIDATION.md. Finding: speedup saturates at 4 threads
(2.0x) for 500 chemistry cells; 1/4/8/16-thread runs are bit-identical
(architecture review D1.12a). Not re-run this pass; existing
`threading_results.csv` and `threads_*` data reviewed, not regenerated.

## Provenance


- `Allrun` — runs all 4 thread variants sequentially
- `post.py` — extracts timing, verifies physics, generates 4-panel plot
- `threading_results.csv` — timing and physics data
- `s05_phreeqcrm_threading.png` — wall-clock, speedup, time/step, efficiency plots
- `threads_*/` — per-variant case directories with logs


**Correction (2026-09-02, V-18).** The identity claimed above rests on four log-printed maxima at one time, one run per thread count, with no field comparison and no repeat; the time directories are gone. V-18 Q1 (`cases/verification/v18_reproducibility_and_drift/q1_threading`) measured four-thread runs differing from each other by up to $2.0\times10^{-4}$ of the field range on `precipitationRate` because PhreeqcRM rebalances its partition from wall-clock timings. With `phreeqcRebalanceFraction 0` (the default since the V-18 merge) four threads reproduce the one-thread fields byte for byte. Cite V-18, not this case, for any threading claim.
