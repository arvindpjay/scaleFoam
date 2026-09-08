# KS-REGRESSION: zero-removal regression guard for the Kern–Seaton refactor


**ADR-067** | **Status: PASS** | Spec: `the Kern-Seaton removal specification`

## Purpose


Prove that adding the Kern–Seaton removal term, and later the deposit-balance
accounting, left every existing result untouched.

Every committed case runs $K_r = 0$. The refactor moved deposition and removal
into a single integrated update in `scaleAccumulation.H`, so the zero-removal
path is now a *branch* of new code rather than the old code. The claim that
nothing changed is only worth as much as the check behind it, which is why the
baseline trajectory is vendored here instead of living in a session log.

This is not a physics case. It is a byte-level guard, and it is deliberately a
copy of `ea147_re6000` so that it exercises the real solver on a real geometry
rather than a toy.

## Configuration


Identical to `ea147_re6000` in every respect:

- Pääkkönen 2D channel, $H = 19$ mm, $L = 215$ mm, 2 mm SS316L substrate
- $Re = 6000$, $q'' = 49$ kW/m², CHT with `scaleResistanceCoupledMixed`
- $A_r = 5.9721\times10^{14}$ mol/(m² s), $E_a = 147\,700$ J/mol, $n = 2$
  (corrected 2026-09-02: this line previously read "$A_r = 1.366$", the
  `w03t_matched_window` anchor's value, not this case's; verified against
  `constant/w03_fouling.pqi:76`, `-parms 5.9721e14 147700 2 58548`)
- **`kernSeatonKr` absent from `speciesProperties`**, so $K_r = 0$ and removal
  is off — which is the entire point

## How to run


```bash
./Allclean          # optional; wipes meshes, time dirs and logs
./Allrun            # ~380 s wall clock, writes log.scaleFoam.phase2
python3 post_ks_regression.py
```

`post_ks_regression.py` parses the per-chemistry-step `scaleThickness` range
out of `log.scaleFoam.phase2` and diffs it against `ks_reference_trace.csv`.
It requires **exact** agreement: the zero-removal branch takes the series limit
$x + \phi_d\,\Delta t$ and performs no floating-point operation the
pre-refactor code did not, so anything but a bit-for-bit match means the path
was disturbed. Exit 0 pass, 1 fail, 2 could not compare.

## Discussion

### Why this passes, mechanically


Two design choices make it possible at all, and both are recorded in the spec:

1. **Removal is skipped entirely when $K_r = 0$** — `devRhoReff()` is not even
   constructed, so no turbulence-model call enters the old path.
2. **Deposition and removal are integrated together, not split.** Lie splitting
   would have changed the zero-removal arithmetic; the single integrated update
   with an early `continue` for $K_r = 0$ does not.

The deposit-balance fields added on 2026-09-02 accumulate `scaleDeposited` in
the zero-removal branch too, but that is a *new* field written alongside the
old arithmetic, not a change to it.

## Status

**PASS**, 1800/1800 samples bit-for-bit against `ks_reference_trace.csv`
(worst relative difference 0.000e+00, per the 2026-09-02 re-run recorded
below). This pass corrected the Configuration section's $A_r$ (was stated
as the anchor's 1.366, actually 5.9721e14, see above); not re-run again
this session (~380 s wall clock, heavy relative to a smoke test, and the
2026-09-02 regression re-run already stands). Branch `case-hygiene`,
reviewed 2026-09-02.

## Provenance

### Baseline provenance


`ks_reference_trace.csv` — 1800 samples, min and max deposit thickness per
chemistry step, final max $3.8587406\times10^{-7}$ m.

| Build | Result |
|---|---|
| `5a6d268` — Kern–Seaton removal implemented | produced the trace |
| deposit-balance build, 2026-09-02 | **re-ran and reproduced it, 1800/1800 identical, worst relative difference 0.000e+00** |

**`log.scaleFoam.phase2` is not committed** — it is 18 MB and the house
convention across this tree keeps `allrun.out` but not `log.*`. The distilled
1800-sample trace in `ks_reference_trace.csv` *is* the committed artifact, and
it is what `post_ks_regression.py` diffs against. To verify from scratch, run
`./Allrun` and then the post script; it reconstructs the trace from the log it
has just produced.

The 2026-09-02 re-run was performed in a scratch copy of this case on the
rebuilt binary, and its trace was compared line by line against the reference:
1800 of 1800 samples identical, worst relative difference 0.000e+00.
Regenerate the reference **only** for a deliberate change to the zero-removal
path, and say so in the commit message.

### Related


- `cases/tests/t03_kern_seaton_unit/` — U-1…U-7, the unit-level tests
- `ea147_re6000` / `ea147_re12000` — the physics case this copies
- the research repository — whether the closure
  has the right functional form, which this case does not address
