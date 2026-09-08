# V-12: First-Order Surface Reaction into a Stagnant Layer

## Purpose

Verify the wall-normal discretisation and the wall-chemistry coupling against a
closed-form solution, **with no advection present**, and (configuration b,
programme row A-14) measure what the ADR-018 drift reset (`kineticsWallOnly
true`) costs against that same closed form when the case runs away from the
reset's hard-coded 303.15 K reference temperature.

Every other case in this suite that exercises the wall reaction also carries
advection, so its observed order of accuracy is contaminated by the species
advection scheme. This case removes that variable entirely: $\mathbf{U} = 0$, so
the only discretisation under test is the wall-normal diffusion operator and the
chemistry coupling.

## Why it exists

No reference reactive-transport coupling surveyed ships an analytical near-wall
reactive-boundary case. porousMedia4Foam's reactive benchmarks are code-to-code
against PHREEQC `TRANSPORT`, MIN3P and TOUGHREACT; its only closed form is
Buckley-Leverett, which has no chemistry. This case fills a gap the reference
codes also have.

## Configuration

- **Geometry.** Fluid $4\times N_y$ cells, 4 mm $\times$ 10 mm ($N_y \in
  \{200, 400, 800\}$); 1 mm of isothermal solid below the wall, present only
  because the solver is multi-region. The mesh is **uniform** in $y$
  (`blockMeshDict`: `simpleGrading (1 1 1)`) at every level: the wall-normal
  structure sits at the diffusion scale $\sqrt{Dt}$ (281 µm at the first write
  time), well inside the domain, so no boundary-layer grading is needed and
  the refinement ratio between levels is exactly 2.
- **Boundary conditions.** `heatedWall` patch carries the wall reaction (named
  for consistency with the production cases; no heat flux is imposed here).
  $\mathbf{U} = 0$ everywhere, `frozenFlow` on. `top` and the domain sides are
  zero-gradient / inert; $x$ is inert throughout.
- **Chemistry.** Database `phreeqc.dat`; `SOLUTION 0`/`1` at pH 10, $\mathrm{Ca}
  = 3.0\times10^{-5}$, $\mathrm{C}(4) = 5.0\times10^{-2}$ mol/kgw (carbonate
  1600$\times$ calcium, so $\Omega$ stays linear in calcium to 0.0023 %, the
  condition the closed form needs). `RATES` block with $n = 1$, $E_a = 0$,
  $A_r = 7.629762735\times10^{-9}$ mol/m²/s (`PARM(1)`, calibrated to $k_r
  \sqrt{t/D} = 1.0$ at $t = 600$ s). `chemistryDepth` = $0.9\,\Delta y$ (one
  reactive cell row); $a_v = 1/\Delta y$, recomputed per mesh level (40000,
  80000, 160000 m$^{-1}$). `chemistryInterval 1`, `deltaT 0.05` s.
  `temperatureDependentD false` (isothermal at 298.15 K, Stokes-Einstein ratio
  exactly one). `Sct 0.7` (inert: $\nu_t = 0$, laminar).
- **Configuration a** (`kineticsWallOnly false`, the verification case):
  PHREEQC computes its own charge balance every step; the closed form is
  external to the code under test.
- **Configuration b** (`kineticsWallOnly true`, programme row A-14): every
  chemistry step, H, H$_2$O, O and Charge are overwritten from
  `computeIdealHexcess` at the cell's own temperature (298.15 K throughout,
  isothermal), scaled by a correction factor `hCorrectionFluid` computed
  **once**, at case start, against a **hard-coded** `T_init_K = 303.15` K
  (`createPhreeqcRM.H:719`), 30 °C, not this case's own 25 °C `SOLUTION`
  temperature. Everything else is identical to configuration a.

## How to run

```
./Allrun a       # configuration a (default); ./Allrun with no argument does the same
./Allrun b       # configuration b
python3 post.py results/a       # or results/b
python3 plot.py                 # v12_spatial_convergence.png/.pdf, configuration a only
python3 plot_ab_compare.py      # v12_config_ab_compare.png/.pdf, a vs b (needs both run first)
```

## Results

Wall-value error and relative $L_2$ against the Danckwerts/Carslaw-and-Jaeger
closed form at $t = 600$ s (from `log.scaleFoam.a.*` / `log.scaleFoam.b.*` via
`post.py`; see Provenance):

| $N_y$ | $\Delta y$ | config a: $L_2$ | a: wall err | config b: $L_2$ | b: wall err | wall err, b $-$ a |
|---|---|---|---|---|---|---|
| 200 | 25.00 µm | 0.1683 % | $-1.4520$ % | 0.1576 % | $-1.3486$ % | $+0.1034$ pp |
| 400 | 12.50 µm | 0.0965 % | $-1.2079$ % | 0.0648 % | $-0.9135$ % | $+0.2944$ pp |
| 800 |  6.25 µm | 0.0726 % | $-1.5517$ % | 0.0151 % | $-0.9270$ % | $+0.6247$ pp |

Observed order of $L_2$ convergence between the three levels, at $t = 600$ s:
configuration a is 0.803 (coarse-medium) then 0.411 (medium-fine); the wall
value does not converge and the finest mesh is the worst, the result V-13
explains as the operator-splitting error growing as $\Delta y^{-2}$ at fixed
$\Delta t$. **Configuration b's $L_2$ converges cleanly**: order 1.282 then
2.106, and its wall error is smallest, not largest, at the finest mesh.

Figures: `v12_spatial_convergence.png` (configuration a, profiles and spatial
error, unchanged by this session) and `v12_config_ab_compare.png` (new: wall
error and $L_2$, a against b, all three mesh levels).

**Independent check on the hard-coded reference temperature** (not from the
solver: a standalone Python evaluation of the same `computeIdealHexcess`
formula, `src/scaleFoam/fluid/computeHexcess.H:160-211`, at this case's water
composition, read-only, no source change):

| $T$ | $\Delta$ from $H_{ideal}(303.15\,\mathrm{K})$ |
|---|---|
| 298.15 K (25 °C, this case) | $-0.565$ % |
| 303.15 K (30 °C, the hard-coded reference) | 0 (reference) |
| 313.15 K (40 °C) | $+1.626$ % |
| 333.15 K (60 °C) | $+7.975$ % |
| 363.15 K (90 °C) | $+30.606$ % |

## Discussion

**The ADR-018 reset's cost against the closed form is 0.62 percentage points
at $N_y = 800$, the largest of the three levels tested, and does not exceed
2 %.** Per programme row A-14's decision rule, this does not on its own
justify building B-06 (transported excess H and O in place of the reset).

The reset's own hard-coded 5 K mismatch (25 °C actual vs. 30 °C assumed)
carries an intrinsic $-0.565$ % sensitivity in the ideal-H formula it uses,
which is the right order of magnitude for the 0.10-0.62 percentage-point
costs measured across the mesh family: this is consistent with the mechanism
being what ADR-018 says it is, not a proof of exact causality between the two
numbers, which measure different quantities (an internal correction factor
against a final wall concentration).

**The hard-coded reference does not stay small away from a mild mismatch.**
The standalone check above shows the ideal-H sensitivity growing to $+30.6$ %
at 90 °C against the 30 °C reference, a temperature separation the anchor's
own heated-wall conditions could plausibly reach downstream under $q'' = 49$
kW/m². V-12/V-13's own chemistry is isothermal at 25 °C, so this case cannot
measure that regime directly; the statement here is a bound on how large the
mismatch can become, not a measurement of the anchor's actual cost, which
would need a run at the anchor's own (non-isothermal) temperature field.

**Configuration b's error converging cleanly while configuration a's does
not is worth stating plainly rather than treated as an endorsement of
`kineticsWallOnly true`.** The two configurations share the same cell
diffusion number sequence ($D\Delta t/\Delta y^2 = 0.063, 0.253, 1.011$), so
the same competing-errors argument V-12/V-13 makes for configuration a
applies to configuration b's transport and chemistry coupling too. That its
$L_2$ nonetheless falls monotonically with refinement means the reset's own
bias is partially cancelling the splitting bias over this mesh family at
this water and this 5 K mismatch, not that the reset removes the splitting
error. A different water, a different mismatch, or a different mesh family
need not cancel the same way, and nothing here establishes that it would.

## Status

Configuration a: built and run 2026-09-01/02; 2/3 acceptance criteria PASS,
criterion 2 FAILS (explained below and by V-13). Configuration b: run
2026-09-02 for programme row A-14; 3/3 acceptance criteria PASS. Solver:
private snapshot of `~/scaleFoam` commit `60fa54d`, branch
`a13-a14-verification`.

| # | Criterion | Config a | Config b |
|---|---|---|---|
| 1 | Wall-normal $L_2$ within 2 % at every write time | PASS (max 0.1683 %) | PASS (max 0.1576 %) |
| 2 | Observed spatial order in $(1, 2)$ | **FAIL** at $t=600$ s (0.803, then 0.411); the wall value does not converge at fixed $\Delta t$, see V-13 | PASS at $t=600$ s (1.282, then 2.106) |
| 3 | Far field within 0.5 % of $u_0$ | PASS (exact to $10^{-7}$) | PASS (exact to $10^{-7}$) |

Criterion 2's configuration-a failure is not a defect in this case: it is the
result V-13 was built to explain (operator-splitting error growing as
$\Delta y^{-2}$ at fixed $\Delta t$), and it is why V-13 exists as a separate
case rather than a note here.

## Note on a defect this case caught before running

The closed form was first written with $\operatorname{erfc}\left(\eta\right)$
minus the exponential term, which gives a wall concentration *rising* toward
$u_0$ as the reaction proceeds. A consuming surface must deplete its own
boundary. The correct form is $\operatorname{erf}\left(\eta\right)$ **plus** the
exponential term. The limit checks in `post.py` exist so that this class of
error is caught by the case rather than by a reader.

## Provenance

- `v12_spatial_convergence.png`/`.pdf`: `plot.py`, from `results/a/ny{200,400,800}`,
  produced by `./Allrun a`, this session.
- `v12_config_ab_compare.png`/`.pdf`: `plot_ab_compare.py`, from
  `results/a/ny*` and `results/b/ny*`, produced by `./Allrun a` then
  `./Allrun b`, this session.
- Table numbers: `post.py results/a` and `post.py results/b` console output,
  captured in `allrun_a.out` and `allrun_b.out` in this directory (not
  committed; regenerate with `./Allrun a` / `./Allrun b`).
- Independent $H_{ideal}(T)$ check: standalone Python transcription of
  `src/scaleFoam/fluid/computeHexcess.H:160-211` against this case's water
  composition (`Ca` $3\times10^{-5}$, `C(4)` $5\times10^{-2}$, `Na`
  $1.756693350\times10^{-1}$, `Cl` $1\times10^{-1}$ mol/L); not part of the
  solver's own output.
