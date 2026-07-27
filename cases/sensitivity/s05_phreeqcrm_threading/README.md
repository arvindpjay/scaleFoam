# S-05: PhreeqcRM Threading Benchmark

## Purpose

Determine the optimal number of OpenMP threads for PhreeqcRM chemistry evaluation. With chemistryLayers=5 reducing the chemistry domain to 500 cells (of 8000 total), thread overhead may exceed the parallelism benefit at high thread counts.

## What It Tests

- PhreeqcRM OpenMP scaling for 500 chemistry cells
- Physics invariance across thread counts (results must be identical)
- Speedup saturation point (diminishing returns)

## Case Setup

**Base case:** w03t_recalibrated configuration (Re=6000, q''=49 kW/m², A_r=1.366)

| Parameter | Value |
|-----------|-------|
| Mesh | 100 x 80 (8000 cells) |
| chemistryLayers | 5 (500 chemistry cells) |
| Physical time | 1000 s (frozen flow) |
| dt | 0.1 s, chemistryInterval=10 |
| Thread counts tested | 1, 4, 8, 16 |

## Results

| Threads | Wall-clock (s) | ms/step | Speedup | Efficiency |
|---------|---------------|---------|---------|------------|
| 1 | 206 | 20.7 | 1.00x | 100% |
| 4 | 103 | 10.4 | 2.00x | 50% |
| 8 | 103 | 10.4 | 2.00x | 25% |
| 16 | 112 | 11.3 | 1.84x | 11% |

**Physics identical across all thread counts** (scale and rate match to machine precision).

## Key Finding

Speedup saturates at **4 threads** (2.0x) for 500 chemistry cells. Higher thread counts provide no additional benefit — 8 threads matches 4, and 16 threads is slightly slower due to spawn/join overhead at ~31 cells/thread.

**Recommendation:** Use `phreeqcThreads 4` for production cases with chemistryLayers=5.

## How to Run

```bash
source /usr/lib/openfoam/openfoam2312/etc/bashrc
cd ~/scaleFoam/cases/s05_phreeqcrm_threading
./Allrun
python3 post.py
```

## Files

- `Allrun` — runs all 4 thread variants sequentially
- `post.py` — extracts timing, verifies physics, generates 4-panel plot
- `threading_results.csv` — timing and physics data
- `s05_phreeqcrm_threading.png` — wall-clock, speedup, time/step, efficiency plots
- `threads_*/` — per-variant case directories with logs

## Sensitivity ID

S-05 in project/VALIDATION.md
