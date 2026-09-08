# W-03s: the stochastic onset and coverage closure on the calibration anchor

Does giving every wall face its own random onset time and a coverage fraction
that rises after it nucleates change the deposition rate the solver was
calibrated to produce? The rate constant `A_r` was fitted on the Paakkonen
heated-plate case, and the run that fixed its present value is
`w03t_reanchor_c` (ADR-086): 9.18 um/day plate-averaged over Paakkonen's own
4.98 h window. The closure is built so that the random onset threshold has
unit mean and the coverage reaches one, which should leave that number
untouched once every face is covered. This case is the test of that.

Specification: `the stochastic-onset specification`, test W-03s of
section 6, in the research repository.

## The runs

Each run is `w03t_reanchor_c` copied unchanged. Mesh, water, database,
splitting, time step, end time, writes, `A_r`, `E_a`, `n`, the transported
excess hydrogen and oxygen: all identical. Six keys are appended to
`constant/fluid/speciesProperties` by the Allrun and nothing else differs.

| Directory | `inductionGate` | `stochasticOnset` | `onsetSpread` | `onsetSeed` | `coverageTime` |
|---|---|---|---|---|---|
| `det_gate` | true | false | – | – | – |
| `seed1` | true | true | 1 | 1 | 600 s |
| `seed2` | true | true | 1 | 2 | 600 s |
| `seed3` | true | true | 1 | 3 | 600 s |

`det_gate` was launched to separate the gate's own delay from the randomness,
because the closure cannot be switched on without the induction gate. Four
concurrent runs proved too slow on a shared machine, and a complete
production-configuration run with all 61 writes was available on branch
`d1d2-ar-sweep` at commit `98c0e8f` as `w03t_reanchor_prod`. Its output was
copied into `ref_prod/` here, and it is the baseline the seeds are measured
against; it reproduces ADR-086 at 9.196 um/day over the 4.98 h window against
the recorded 9.18. `det_gate` was stopped by its process identifier at
t = 425.6 s and contributes the onset comparison and the induction-time field
only.

`ref_prod/` holds that baseline's `postProcessing` output, its
`speciesProperties`, and the deposit thickness and calcite inventory at every
write. The time directories are outside version control by the repository's
own rules; the `postProcessing` series, which is what the rate is computed
from, is committed.

`coverageTime` 600 s is the physics default of `SCALE-ONSET-PARAMETERS.md`
section 3 for a five-hour case. `onsetSpread` 1 is the Poisson case. The
attachment, porosity, site-quality, neighbour-seeding and area-polynomial
keys are absent, so they hold their defaults and contribute nothing.

## Running

```bash
source /usr/lib/openfoam/openfoam2312/etc/bashrc
export PATH=<the directory holding the solver built from this branch>:$PATH
export LD_LIBRARY_PATH=$HOME/scaleFoam/deps/PhreeqcRM/install/lib:$LD_LIBRARY_PATH

for d in det_gate seed1 seed2 seed3; do
  ( cd $d && setsid nohup ./Allrun > allrun.out 2>&1 < /dev/null & disown )
done
```

Each run takes several hours of clock time on its own and longer when the four
share a machine. Poll `log.scaleFoam.phase2`; never kill by name.

## Post-processing

`writing/figures/scripts/soc_w03s_anchor.py` in the research repository reads
all four run directories and writes the summary and the three figures the
evidence note carries: the window-averaged rate against time, the covered
fraction of the plate against time, and the deposit profile with the seed
band. The rate is computed exactly as `post_matched_window.py` computes it,
so the number is directly comparable with ADR-086.
