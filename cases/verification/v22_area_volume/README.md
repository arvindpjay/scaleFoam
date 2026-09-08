# V-22 — Per-cell area-to-volume ratio

**Status: PASS.**

## What it verifies

The calcite rate law returns a rate per unit of wall area, and the solver needs
a rate per unit of cell volume. The conversion is the area-to-volume ratio

$$a_v = \frac{A_\mathrm{face}}{V_\mathrm{cell}} = \frac{1}{\Delta y_1},$$

and it is passed to PHREEQC as `PARM(4)`, a single number for the whole run.
That is exact only when every wall cell has the same height. On a snapped or
graded mesh the heights differ, and one constant is then wrong on every cell
except the one it was chosen for.

`perCellAreaVolume` computes $a_v$ from the mesh for each wall cell and scales
that cell's kinetic increment by $a_v / a_{v,\mathrm{ref}}$. The scale is
applied through the same kept-fraction path as the induction gate and the shear
factor, so the deposit and the restored solution totals are scaled together and
the mass balance holds by construction.

## The test

Four columns of a conjugate box, thermally and chemically identical, differing
only in the height of the wall cell: 20, 40, 80 and 160 µm. Each column is a
closed batch reactor with a known answer,

$$C(t) = c_\mathrm{eq} + (C_0 - c_\mathrm{eq})\,e^{-a_v k_r t},
\qquad
\delta(t) = \frac{V_m (C_0 - c_\mathrm{eq})}{a_v}\left(1 - e^{-a_v k_r t}\right).$$

Depletion and thickness move in **opposite** directions with $a_v$, so no single
global value can satisfy both. That is what makes the test discriminating.

The acceptance criterion is the **spread of the error across the four columns**,
because that is the geometry error and nothing else. A constant offset shared by
all four is bookkeeping and is reported separately.

## Result

Same mesh, same 0.01 s chemistry step, 100 s of reaction, against the closed form.

| | one global $a_v$ | `perCellAreaVolume` |
|---|---|---|
| depletion error, spread across columns | 64.7 % | 0.32 % |
| thickness error, spread across columns | 136.1 % | 0.00 % |
| worst depletion error | 44.6 % | 0.005 % |
| worst thickness error | +84.8 % | +0.01 % |
| mass balance closure | — | 8.7e-6 |

The correction post-scales an increment PhreeqcRM integrated at the reference
$a_v$, so its own error is first order in the chemistry step. Running at 1, 0.1
and 0.01 s shows that error falling with the step, which is what separates a
first-order splitting error from a wrong implementation. At 0.01 s it is below
one part in $10^4$, so the exact alternative — one `KINETICS` definition per
distinct wall-cell height — is not needed unless a case must run at a much
longer chemistry step.

## The initial-condition rule this test established

Every species field in `0/` must be the solver's own equilibrated composition.
An independently computed one differs by about 5 % through the conversion
between moles per litre of solution and moles per kilogram of water, and the
difference appears as a step change at the edge of the chemistry zone that then
advects into the domain. Here it left a constant −0.49 % on thickness and a
1.3e-2 mass-balance gap that looked like deposit bookkeeping.

Procedure: run the case for one step, read the `C_x: initial range [...]` lines
the solver prints at start-up, write those values into `0/`, re-run.

## Running it

```bash
./Allrun
```

Four runs of the same solver: `base` with the correction off, then the
correction on at three chemistry steps. `check.py` prints the per-column
comparison and returns non-zero if the cross-column spread exceeds tolerance.

## Companion utility

`avStats <patch>` reports the wall-cell height percentiles and the $a_v$ spread
of any patch, together with the local rate error a single global value would
carry and the fraction of wall area beyond 10 % and 25 %. Run it on a mesh
before deciding whether the correction is needed.
