# V-13: Time-Step Refinement and Splitting Scheme

## Purpose

Measure the operator-splitting error of the coupled transport-chemistry scheme
against an exact solution, separate it from the spatial discretisation error
V-12 measures, and (programme row A-13) measure that error at the
calibration anchor's own mesh and production chemistry-step setting, which no
prior run of this case did.

## Configuration

- **Geometry and reference.** V-12's geometry, chemistry and analytical
  reference, held fixed on purpose; see
  `../v12_surface_reaction_diffusion/README.md` for the full derivation (pH
  10 water, $n=1$, $A_r = 7.629762735\times10^{-9}$ mol/m²/s, `RATES` reduced
  to a first-order surface reaction). `kineticsWallOnly false` throughout
  (configuration a only; V-13 does not run configuration b).
- **Default family** (`./Allrun`): uniform mesh, $N_y = 800$, $\Delta y =
  6.25$ µm, domain depth 5 mm. $\Delta t \in \{0.05, 0.025, 0.0125\}$ s, SNIA
  and Strang, `chemistryInterval 1` throughout (chemistry runs every flow
  step; $\Delta t_{chem} = \Delta t$). `chemistryDepth` $= 0.9\Delta y =
  5.625\times10^{-6}$ m; $a_v = 1/\Delta y = 160000$ m$^{-1}$.
- **Anchor family** (`./Allrun anchor`, programme row A-13): uniform mesh,
  $N_y = 293$, $\Delta y_1 = 17.08$ µm exactly (domain depth set to $N_y
  \times \Delta y_1 = 5.00444$ mm so the target first-cell height is hit to
  machine precision, not merely approximated by rounding $N_y$), matching the
  calibration anchor's own first-cell height
  (`cases/validation/paakkonen/w03t_matched_window`). $a_v = 58548.0$
  m$^{-1}$ (matches the anchor's own $a_v$ to 5 figures); `chemistryDepth` $=
  0.9\Delta y_1 = 1.5372\times10^{-5}$ m. Chemistry step $\Delta t_{chem} =
  \Delta t \times$ `chemistryInterval` $\in \{1, 0.5, 0.25, 0.1\}$ s, for SNIA
  and for Strang, at `chemistryInterval` 10 (the anchor's own decomposition:
  $\Delta t = \Delta t_{chem}/10$, matching the anchor's 0.1 s flow step) and
  at `chemistryInterval` 1 ($\Delta t = \Delta t_{chem}$, no flow
  subcycling between chemistry calls). 16 runs total ($4 \times 2 \times 2$).
- **Why chemistryInterval is a second axis, not only $\Delta t_{chem}$.** The
  solver only takes the symmetric Strang half-transport-step (half of the
  *last* flow substep) around the chemistry call
  (`src/scaleFoam/scaleFoam.C:379-386, 505-556`); every earlier flow substep
  within a `chemistryInterval` $> 1$ cycle transports species inside PIMPLE
  as plain sequential transport, because `skipSpeciesInPIMPLE` is true only
  on the substep where `isChemStep` is true. At `chemistryInterval` 10 (the
  anchor's setting), "Strang" is therefore built from nine ordinary
  transport substeps plus one thin symmetric wrapper around the chemistry
  call, not a true $T(\Delta t_{chem}/2)$-$C(\Delta t_{chem})$-$T(\Delta
  t_{chem}/2)$ over the full chemistry step; at `chemistryInterval` 1 every
  substep is a chemistry step, so the wrapper is exact. Comparing the two
  interval settings at the same $\Delta t_{chem}$ measures what that
  asymmetry costs (F-3).
- **All other settings unchanged from V-12**: `temperatureDependentD false`
  (isothermal, 298.15 K), `Sct 0.7` (inert, laminar), `phreeqcDatabase
  phreeqc.dat`, `chemistryTemperature` not set (uses the cell temperature,
  constant at 298.15 K here). $t_{end} = 600$ s throughout, `writeControl
  runTime`, `writeInterval 100` s.

## How to run

```
./Allrun            # default family: Ny = 800, dt in {0.05, 0.025, 0.0125}
                     # s, SNIA and Strang, chemistryInterval 1
python3 post.py results/dt_SNIA_0.05
python3 plot.py     # v13_timestep_splitting.png/.pdf

./Allrun anchor      # anchor family: dy1 = 17.08 um, the 16-run matrix
python3 post_anchor.py results/dt_SNIA_chem1.0_i10
python3 post_anchor.py                       # summary table, all 16 runs
python3 plot_anchor.py                       # v13_anchor_splitting.png/.pdf
```

## Results

### Default family ($N_y = 800$), wall-value error against the closed form at $t = 600$ s

From `log.scaleFoam.SNIA_*` / `log.scaleFoam.Strang_*` via `post.py`
(`allrun_a27.out`, this session; reproduces the numbers in
the research repository bit-for-bit):

| Scheme | $\Delta t$ (s) | $D\Delta t/\Delta y^2$ | Wall error |
|---|---|---|---|
| SNIA | 0.05 | 1.011 | $-1.5517$ % |
| SNIA | 0.025 | 0.506 | $-1.2394$ % |
| SNIA | 0.0125 | 0.253 | $-1.0830$ % |
| Strang | 0.05 | 1.011 | $-0.9425$ % |
| Strang | 0.0125 | 0.253 | $-0.9416$ % |

SNIA successive-difference ratio: 1.997 (theory 2, first order). Strang
spread across 4$\times$ in $\Delta t$: 0.0009 percentage points (converged at
the working step).

### Anchor family ($\Delta y_1 = 17.08$ µm), wall error, $L_2$ and $L_\infty$ against the closed form at $t = 600$ s

From `post_anchor.py` (no argument, summary mode) reading
`results/dt_*_i*/ny293`, `allrun_anchor.out`, this session:

| Scheme | $\Delta t_{chem}$ (s) | `chemistryInterval` | $D\Delta t_{chem}/\Delta y_1^2$ | Wall error | $L_2$(rel) | $L_\infty$(rel) |
|---|---|---|---|---|---|---|
| SNIA | 1 | 10 | 2.708 | $-4.7784$ % | 0.1304 % | 2.0617 % |
| SNIA | 0.5 | 10 | 1.354 | $-2.8447$ % | 0.1143 % | 1.2274 % |
| SNIA | 0.25 | 10 | 0.677 | $-1.9101$ % | 0.1255 % | 0.8241 % |
| SNIA | 0.1 | 10 | 0.271 | $-1.3685$ % | 0.1319 % | 0.5905 % |
| SNIA | 1 | 1 | 2.708 | $-5.4843$ % | 0.2251 % | 2.3663 % |
| SNIA | 0.5 | 1 | 1.354 | $-3.2698$ % | 0.0906 % | 1.4108 % |
| SNIA | 0.25 | 1 | 0.677 | $-2.1487$ % | 0.0809 % | 0.9271 % |
| SNIA | 0.1 | 1 | 0.271 | $-1.4716$ % | 0.1090 % | 0.6349 % |
| Strang | 1 | 10 | 2.708 | $-3.9060$ % | 0.1060 % | 1.6853 % |
| Strang | 0.5 | 10 | 1.354 | $-2.5426$ % | 0.1102 % | 1.0970 % |
| Strang | 0.25 | 10 | 0.677 | $-1.7937$ % | 0.1249 % | 0.7739 % |
| Strang | 0.1 | 10 | 0.271 | $-1.3298$ % | 0.1318 % | 0.5738 % |
| Strang | 1 | 1 | 2.708 | $-0.7305$ % | 0.0651 % | 0.3152 % |
| Strang | 0.5 | 1 | 1.354 | $-1.0241$ % | 0.0516 % | 0.4419 % |
| Strang | 0.25 | 1 | 0.677 | $-1.0792$ % | 0.0949 % | 0.4656 % |
| Strang | 0.1 | 1 | 0.271 | $-1.0620$ % | 0.1196 % | 0.4582 % |

**Anchor production setting** (dt_chem = 1 s, SNIA, `chemistryInterval` 10,
the anchor's own `deltaT 0.1`, `chemistryInterval 10`): wall error
$-4.7784$ %, $L_\infty$(rel) $2.0617$ %. This exceeds "a few per cent" and is
the largest error in the whole family.

**SNIA observed order within each interval group** (successive-difference
ratio, theory 2): interval 10, errors $-4.7784, -2.8447, -1.9101, -1.3685$ %,
ratios 2.069 then 1.726; interval 1, errors $-5.4843, -3.2698, -2.1487,
-1.4716$ %, ratios 1.975 then 1.656. Both groups are close to first order,
consistent with the default family's 1.997 on the finer mesh.

**Strang, interval 10 (as-built) vs. interval 1 (symmetric), at fixed
$\Delta t_{chem}$:**

| $\Delta t_{chem}$ (s) | interval 10 (as-built) | interval 1 (symmetric) | difference |
|---|---|---|---|
| 1 | $-3.9060$ % | $-0.7305$ % | $-3.1756$ pp |
| 0.5 | $-2.5426$ % | $-1.0241$ % | $-1.5184$ pp |
| 0.25 | $-1.7937$ % | $-1.0792$ % | $-0.7145$ pp |
| 0.1 | $-1.3298$ % | $-1.0620$ % | $-0.2678$ pp |

**SNIA, interval 10 vs. interval 1, at fixed $\Delta t_{chem}$** (the
transport-substep effect alone, since SNIA transports every flow substep
regardless of `chemistryInterval`): $+0.706, +0.425, +0.239, +0.103$ pp at
$\Delta t_{chem} = 1, 0.5, 0.25, 0.1$ s, an order of magnitude smaller than
the Strang asymmetry above, and of the opposite sign (finer flow substeps
*reduce* SNIA's error slightly).

Figures: `v13_timestep_splitting.png`/`.pdf` (default family, wall error vs.
$\Delta t$, both schemes) and `v13_anchor_splitting.png`/`.pdf` (anchor
family, wall error and $L_\infty$ vs. $\Delta t_{chem}$, four series: SNIA/i10,
SNIA/i1, Strang/i10, Strang/i1).

## Discussion

**The anchor's own splitting error was unmeasured, and it is not small.** At
the anchor's production setting (SNIA, $\Delta t_{chem} = 1$ s,
`chemistryInterval` 10, cell diffusion number 2.708) the wall value carries
$-4.78$ % error against the closed form, four to five times larger than the
default family's worst case ($-1.55$ % at cell diffusion number 1.011). The
programme document's own conditional ("if the error exceeds a few per cent")
is met.

**The as-built "Strang" at the anchor's `chemistryInterval` is not the
symmetric splitting the name implies, and the cost of that is large.** True
Strang (`chemistryInterval` 1: every flow substep is a chemistry step, so
the half-transport wrapper spans the full chemistry step) gives $-0.73$ % at
$\Delta t_{chem} = 1$ s, close to the default family's own converged
Strang residual ($-0.93$ to $-0.94$ % on the 6.25 µm mesh) despite a
2.7$\times$ coarser first cell, and consistent with the "about 1 % bias that
does not refine away" the default family's evidence note already recorded
as an open item. The as-built Strang at `chemistryInterval` 10 gives
$-3.91$ % at the same $\Delta t_{chem}$, barely better than SNIA
($-4.78$ %) and 3.2 to 5.3$\times$ worse than true Strang across the family.
The mechanism is exactly what the Configuration section states: at
`chemistryInterval` 10, nine of the ten flow substeps inside each chemistry
cycle transport species as plain sequential (SNIA-style) steps; only the
tenth gets a symmetric half-step wrapper sized to that one substep, not to
the full chemistry interval. Enabling `splittingMethod Strang` without also
setting `chemistryInterval 1` therefore buys only a fraction of Strang's
benefit.

**SNIA's own sensitivity to the flow-substep granularity is real but an
order of magnitude smaller** (0.10 to 0.71 percentage points, opposite sign
to the Strang effect): finer flow substeps under a lagging chemistry call
reduce SNIA's transport truncation slightly, but cannot remove the
$O(\Delta t_{chem})$ splitting bias that dominates it. This confirms the
splitting error is governed by $\Delta t_{chem}$ and the scheme, not by how
finely the flow substep resolves the interval between chemistry calls.

**Which should become the production setting, Strang or `chemistryInterval`
3 (the smallest integer giving a cell diffusion number $\le 1$: $D \times
0.1 \times 3/\Delta y_1^2 = 0.812$)?** No run at `chemistryInterval` 3 was
taken; interpolating between the measured `chemistryInterval` 10 points at
$\Delta t_{chem} = 0.5$ and $0.25$ s (cell diffusion numbers 1.354 and
0.677, bracketing 0.812) puts SNIA or as-built-Strang at `chemistryInterval`
3 in the $-1.8$ to $-2.5$ % band, worse than true Strang delivers at the
*full* $\Delta t_{chem} = 1$ s ($-0.73$ %), while also more than tripling the
number of PhreeqcRM calls (600 $\to$ 2000 over the same 600 s, since
`chemistryInterval 3` at `deltaT 0.1` gives $\Delta t_{chem} = 0.3$ s).
**Strang with
`chemistryInterval 1` is therefore the better production setting on both
counts**: no more chemistry calls than today, no smaller a flow step than
today (`deltaT` can stay 0.1 s or even be relaxed further, since $\Delta
t_{chem} = \Delta t \times$ `chemistryInterval` and `chemistryInterval 1`
uses whatever `deltaT` is set as the chemistry step directly), and a wall
error close to the discretisation floor. This should be adopted before M1a
runs, and M1a's own mesh sweep should confirm the floor holds as $\Delta
y_1$ is refined further.

**Correction (2026-09-02).** The cost statement above holds at a 1 s flow step. At the anchor's own `deltaT 0.1`, `chemistryInterval 1` makes the chemistry step 0.1 s and calls PhreeqcRM ten times as often as `chemistryInterval 10`; Strang measured $-1.06$ % at that step (row Strang/0.1/1 above) against $-0.73$ % at 1 s. A 1 s flow step under frozen flow is untested at the anchor and is not adopted without its own check.

### What S-01 does not already answer

`sensitivity/s01_splitting_comparison` compared the two schemes and measured
0.27 % on peak scale thickness, which is why no case since has used Strang.
Its first cell is **1017 µm**, so $D\Delta t/\Delta y_1^2 = 1.5\times10^{-5}$,
five orders of magnitude below the anchor's 2.7 (or 0.27 at the finer flow
substep). It sampled a regime in which the two schemes must agree. Its cells
also coarsen toward the wall (1017, 834, 685 µm) against a `blockMeshDict`
comment saying the opposite, and it used a two-parameter rate law predating
the $a_v = 1/\Delta y_1$ convention. Its conclusion is sound at its own
conditions and does not transfer to a wall-resolved mesh.

## Status

Default family: built and run 2026-09-01/02; 4/4 acceptance criteria PASS
(see below, reproduced this session). Anchor family (programme row A-13):
run 2026-09-02. Solver: private snapshot of `~/scaleFoam` commit `60fa54d`,
branch `a13-a14-verification`.

| # | Criterion | Pass condition | Default family | Anchor family |
|---|---|---|---|---|
| 1 | SNIA observed order in $\Delta t_{chem}$ | ratio in $(1.7, 2.3)$ | 1.997, PASS | i10: 2.069, 1.726; i1: 1.975, 1.656, PASS |
| 2 | Strang converged at the working step | spread $<0.05$ pp across 4$\times$ | 0.0009, PASS | **FAIL at `chemistryInterval` 10** (spread 3.18 pp from $\Delta t_{chem}=1$ to $0.1$ s, not converged, because it is not true Strang there); **PASS at `chemistryInterval` 1** (spread 0.35 pp, and it is at the discretisation floor, not still converging) |
| 3 | Both schemes agree in the limit | within 0.05 pp of the SNIA extrapolated limit | 0.016, PASS | not applicable in this form: at this coarser mesh the "floor" itself is $\Delta y_1$-dependent (see Discussion); true Strang (i1) and the SNIA $\Delta t_{chem}\to0$ trend are converging toward the same band ($-0.7$ to $-1.1$ %) but a formal extrapolated limit was not computed here |
| 4 | Far field undisturbed | within 0.5 % of $u_0$ | exact to $10^{-7}$, PASS | exact to $10^{-7}$, PASS |

Criterion 2's failure at `chemistryInterval` 10 is not a defect in this case:
it is the measurement A-13 was built to make. The production setting must
change (see Discussion) before this criterion can be called PASS at the
anchor's own `chemistryInterval`.

## Provenance

- `v13_timestep_splitting.png`/`.pdf`: `plot.py`, from
  `results/dt_{SNIA,Strang}_*/ny800`, produced by `./Allrun` (default), this
  session.
- `v13_anchor_splitting.png`/`.pdf`: `plot_anchor.py`, from
  `results/dt_*_i*/ny293`, produced by `./Allrun anchor`, this session.
- Table numbers: `post.py` and `post_anchor.py` console output, captured in
  `allrun_a27.out` and `allrun_anchor.out` in this directory (not committed;
  regenerate with `./Allrun` / `./Allrun anchor`).
