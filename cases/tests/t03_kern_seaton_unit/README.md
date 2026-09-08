# T-03: Kern-Seaton removal unit test

## Purpose

Exercise the deposit-thickness update rule in
`src/scaleFoam/fluid/scaleAccumulation.H` against the closed-form solution of

$$\frac{\mathrm{d}x_f}{\mathrm{d}t} = \phi_d - K_r\,\tau_w\,x_f$$

The rule is duplicated here, not linked, because it lives in an OpenFOAM
`.H` fragment that cannot be compiled standalone: a change to the solver's
integrator must be mirrored in `updateThickness()`.

Spec: the research repository (PhdResearch repo).

## Configuration

$K_r = 4.63\times10^{-5}$ m s/kg, not an arbitrary value: from
$x_{f,\infty} = \phi_d/(K_r\tau_w)$, that gives a 50 um asymptote and a
3.6-day time constant at $Re = 6000$ conditions. $\phi_d = 14$ um/day,
$\tau_w = 0.07$ Pa. The tests were first written with $K_r = 10^3$, whose
time constant is 14 ms: everything saturated inside one step, the reference
trajectory was constant to twelve digits from the first sample, and all
tests passed while checking nothing.

## How to run

```bash
make && ./t03_kern_seaton
```

Corrected 2026-09-02: this line previously read
`make && ./t03_kern_seaton      # or: bash Alltest  (runs T1, T2, T3)`.
`~/scaleFoam/Alltest` actually runs T-01, then this case (T-03), then T-02,
in that order, not T1/T2/T3.

Exit code 0 on all-pass. Writes `t03_reference.csv`, a 20-day trajectory at
1 h steps (about 5.6 time constants) for regression against future changes.

## Results

| ID | What it checks | Result |
|---|---|---|
| U-1 | Asymptote tends to $\phi_d/(K_r\tau_w)$ within 0.1% over 20 time constants | PASS |
| U-2 | One step matches independent RK4 sub-stepping to $10^{-10}$ | PASS |
| U-3 | $K_r = 0$ reproduces $x_f = \phi_d t$ | PASS |
| U-4 | Clean wall stays clean; thickness never negative at any $\Delta t$ | PASS |
| U-5 | Asymptote ratio equals the inverse $\tau_w$ ratio | PASS |
| U-6 | $a\Delta t = 7\times10^{8}$ stays bounded, non-negative, and correct | PASS |
| U-7 | Deposit balance closes across all regimes (\|deposited - removed - onWall\|/deposited) | PASS |

**7/7 PASS** (re-run 2026-09-02; the pre-existing Tests table listed only
U-1 to U-6, the binary reports U-7 as well, added here).

![T-03 deposit balance](t03_deposit_balance.png)

Figure: `plot_deposit_balance.py`, from `t03_reference.csv`.

## Discussion

**U-2 does not compare against the closed form.** Checking an implementation
against the same algebra it implements is near-tautological and would not
catch an error in the derivation. RK4 on the ODE is an independent route.

**U-3's tolerance is $10^{-12}$, not $10^{-14}$.** Summing $n = 1000$ terms in
double precision carries $O(n\varepsilon) \approx 2\times10^{-13}$ relative
error. A tighter bound fails on correct arithmetic; it did, the first time.

**This is a standalone re-implementation**, not the solver's own code path.
Per the architecture review (D1.12b), the solver's own Kern-Seaton branch in
`scaleAccumulation.H:136-175` has never executed in a production case;
`ks_regression` runs with $K_r = 0$, which takes the other branch. T-03
protects the algebra in isolation; it does not exercise the solver's branch.

## Status

**PASS**, 7/7 checks. Re-run 2026-09-02, branch `case-hygiene`: rebuilt
with `make` (standalone binary, not `scaleFoam`) and ran in 0.024 s;
`t03_reference.csv` was bit-identical to the previously committed version.

## Provenance

- `t03_kern_seaton.cpp`, `Makefile`: standalone reimplementation of the
  update rule; compiled and run fresh 2026-09-02.
- `t03_reference.csv`: regenerated 2026-09-02, bit-identical to the
  previously committed version.
- `t03_deposit_balance.png`/`.pdf`: `plot_deposit_balance.py`, re-run
  2026-09-02 (PDF export added, the script previously saved PNG only).
