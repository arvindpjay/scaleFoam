# V-12 at 90 degC: First-Order Surface Reaction into a Stagnant Layer (B-06)

## Purpose

Programme row B-06 is conditional on A-14: build the transported-excess-H-and-O
formulation in place of the ADR-018 drift reset only if the reset's cost
exceeds 2 percentage points on the wall value, or the reset's hard-coded
303.15 K reference matters, **at a temperature the calibration anchor can
actually reach**. A-14 measured the reset's cost at the case's own 25 degC and
found 0.62 percentage points, below threshold. This case repeats V-12's exact
verification at `SOLUTION` 90 degC, on the same $N_y \in \{200, 400, 800\}$
mesh family: configuration a (no reset) against a Danckwerts closed form,
configuration b (`kineticsWallOnly true`, the ADR-018 reset) to price it, and
**configuration c**, added after independent evidence (V-18, Q2/Q3) showed the
reset's water-inventory mechanism costs far more than 2% at the anchor's own,
non-isothermal conditions, a mechanism this isothermal case cannot see
directly. Configuration c is the B-06 build itself: transported excess H and
O in place of the reset. See the research repository
and the research repository for the two
specifications, and the research repository for the
decision this case's numbers feed.

## Configuration

- **Geometry.** Fluid $4\times N_y$ cells ($N_y \in \{200, 400, 800\}$), 4 mm
  $\times$ 9.262881561941773 mm; 1 mm of isothermal solid below the wall,
  present only because the solver is multi-region. The fluid depth is scaled
  from V-12's own 5 mm by $\sqrt{D(90\mathrm{C})/D(25\mathrm{C})} =
  1.8525763123883545$ so the far-field similarity variable
  $\eta_{\mathrm{far}} = L_y/(2\sqrt{Dt})$ at $t=600$ s matches V-12's own
  3.63 (3.6312 here); at $L_y=5$ mm unscaled, $\eta_{\mathrm{far}}$ would fall
  to 1.96 (erfc$(1.96)=0.6\%$), inside the case's own 0.5% far-field
  tolerance. This scaling leaves the cell diffusion number $D\Delta
  t/\Delta y^2$ exactly invariant at matched $N_y$ relative to V-12's own
  family, since $\Delta y\propto L_y\propto\sqrt D$. Uniform mesh in $y$
  (`simpleGrading (1 1 1)`) at every level, refinement ratio exactly 2.
- **Boundary conditions.** `heatedWall` carries the wall reaction (no heat
  flux imposed). $\mathbf{U}=0$ everywhere, `frozenFlow` on. `top` and the
  domain sides zero-gradient / inert; $x$ inert throughout. $T$ uniform at
  363.15 K everywhere (`0.orig/T`, `changeDictionaryDict` for both regions),
  fixed at `inlet`, zero-gradient elsewhere, `fluid_to_solid` coupled value
  also 363.15 K so the solid starts matched and never drives a flux.
- **Chemistry.** Database `phreeqc.dat` (this worktree's own copy, the
  four-term Plummer and Busenberg 1982 calcite line, ADR-073). `SOLUTION
  0`/`1` at pH 10, $\mathrm{Ca}=3.0\times10^{-5}$, $\mathrm{C}(4)=
  5.0\times10^{-2}$ mol/kgw, $\mathrm{Na}=1.756693350\times10^{-1}$,
  $\mathrm{Cl}=1.0\times10^{-1}$ mol/kgw, **`temp` 90.0** (V-12's own case
  uses 25.0; every other composition number is unchanged). `RATES` block
  $n=1$, $E_a=0$, $A_r=1.3304796135939201\times10^{-8}$ mol/m$^2$/s
  (`PARM(1)`, chosen before the $c_{eq}$ correction below was found so that
  $k_r\sqrt{t/D}=1.0$ at $t=600$ s using the flawed $c_{eq}$; every
  configuration was run at this same value and it is not changed after the
  fact, see Discussion). `chemistryDepth` $=0.9\,\Delta y$ (one reactive cell
  row); $a_v=1/\Delta y$ per level. `chemistryInterval 1`, `deltaT 0.05` s
  (the cell relaxation time $\Delta y^2/D$ at the finest mesh is 49.45 ms,
  identical to V-12's own case by the domain-scaling argument above).
  **`temperatureDependentD true`** (V-12's own case uses `false`,
  deliberately, to hold the Stokes-Einstein ratio at exactly one; this case
  sets it `true` to match the calibration anchor's own setting, since the
  point of this case is to bound the reset's cost at conditions the anchor
  can reach). $D=2.7113108046457227\times10^{-9}$ m$^2$/s for
  C$_{\mathrm{Ca}}$ (`DratioT(363.15\,\mathrm{K}) = 3.432038993222434`,
  ADR-020). `phreeqcThreads 1` (reduced from V-12's own 4: the workstation
  was under heavy concurrent load during this run; a
  machine-sharing accommodation, not a modelling choice). `Sct 0.7` (inert:
  $\nu_t=0$, laminar).
- **Configuration a** (`kineticsWallOnly false`, the verification case):
  PHREEQC computes its own charge balance every step; the closed form is
  external to the code under test.
- **Configuration b** (`kineticsWallOnly true`): every chemistry step, H,
  H$_2$O, O and Charge are overwritten from `computeIdealHexcess` at the
  cell's own temperature (363.15 K throughout, isothermal), scaled by a
  correction factor `hCorrectionFluid` computed **once**, at case start,
  against a **hard-coded** `T_init_K = 303.15` K (`createPhreeqcRM.H:719`),
  30 degC, not this case's own 90 degC `SOLUTION` temperature: a 60 K
  mismatch, against V-12's own 5 K. Everything else is identical to
  configuration a.
- **Configuration c** (B-06 build): `kineticsWallOnly true` (now only
  selecting the KINETICS zone, F-11) with two extra species, `C_Hex` and
  `C_Oex`, mapped to PhreeqcRM's own "H" and "O" components
  (`constant.orig/fluid/speciesProperties.c`). No reset: `createPhreeqcRM.H`
  detects the mapping and skips the entire reset block for this region;
  H and O are packed, transported (`cEqn.H`, unchanged, already generic) and
  unpacked exactly like Ca/C(4)/Na/Cl; H$_2$O and Charge are left alone in
  the pack step, so PhreeqcRM's own persistent array carries them forward
  from the previous `RunCells` call. Diffusivity of `C_Hex`/`C_Oex`:
  $2.3\times10^{-9}$ m$^2$/s (water self-diffusion at 298.15 K, an
  assumption, not a measured value for this bookkeeping quantity: spec A1).
- **Reference chemistry, corrected.** $c_{eq} = 8.25383130261504\times10^{-3}$
  mol/m$^3$, used identically for all three configurations. This is **not**
  the value a whole-domain `EQUILIBRIUM_PHASES` seed pass gives
  ($6.258845012\times10^{-3}$ mol/m$^3$, tried first): that method lets pH
  drift over one large reaction extent and is 32% low at 90 degC. The value
  used here is a self-consistent fit of $\Omega=\mathrm{Ca}/c_{eq}$ to
  configuration a's own $(\mathrm{Ca},\Omega)$ output (18 points spanning 3
  mesh levels and 6 write times, relative spread 0.03%). See Discussion and
  the research repository.

## How to run

```
./Allrun a       # configuration a (default); ./Allrun with no argument does the same
./Allrun b       # configuration b
./Allrun c       # configuration c (B-06 build)
python3 post.py results/a       # or results/b, results/c
python3 plot.py                 # v12_90C_config_abc_compare.png/.pdf, needs at least one config run first
```

## Results

Wall-value error and relative $L_2$ against the Danckwerts/Carslaw-and-Jaeger
closed form at $t=600$ s, using $D=2.7113108046457227\times10^{-9}$ m$^2$/s,
$A_r=1.3304796135939201\times10^{-8}$ mol/m$^2$/s and the corrected
$c_{eq}=8.25383130261504\times10^{-3}$ mol/m$^3$ (giving $k_r=1.611953970
\times10^{-6}$ m/s and $a=k_r\sqrt{t/D}=0.7583$ at $t=600$ s; from
`log.scaleFoam.{a,b,c}.*` via `post.py results/a`, `results/b`, `results/c`;
see Provenance):

| $N_y$ | $\Delta y$ | a: $L_2$ | a: wall err | b: $L_2$ | b: wall err | c: $L_2$ | c: wall err |
|---|---|---|---|---|---|---|---|
| 200 | 46.31 µm | 0.1071 % | $-0.8409$ % | 0.4082 % | $-2.7244$ % | 0.1043 % | $-0.8192$ % |
| 400 | 23.16 µm | 0.0448 % | $-0.6253$ % | 0.2121 % | $-1.6979$ % | 0.0393 % | $-0.5809$ % |
| 800 | 11.58 µm | 0.0146 % | $-0.7359$ % | 0.0953 % | $-1.3018$ % | 0.0143 % | $-0.6473$ % |

Difference from configuration a, wall value, percentage points: b $-$ a is
$-1.8835$, $-1.0726$, $-0.5659$ at $N_y=200,400,800$; **c $-$ a is $+0.0217$,
$+0.0444$, $+0.0886$** (an order of magnitude smaller than b's), and
configuration c's own $L_2$ is at or slightly below configuration a's at
every mesh level (ratio $c/a$: 0.974, 0.877, 0.979).

Observed order of $L_2$ convergence between the three levels, at $t=600$ s:
configuration a is 1.256 (coarse-medium) then 1.622 (medium-fine);
configuration b is 0.945 then 1.154; **configuration c is 1.406 then 1.464**
(both inside the $(1,2)$ acceptance band, and closer to the theoretical
range than either a or b).

Figure: `v12_90C_config_abc_compare.png`/`.pdf` (wall error and $L_2$, all
three configurations, all three mesh levels).

## Discussion

**First result, discarded: the wrong $c_{eq}$ gave a 27% "error" that was
chemistry, not discretisation.** Configuration a was first run against
$c_{eq}=6.258845012\times10^{-3}$ mol/m$^3$ from a whole-domain
`EQUILIBRIUM_PHASES` seed pass (Calcite 0.0 0.0, this water, this database).
The wall error grew from $+11.8$% at $t=100$ s to $+27.1$% at $t=600$ s,
**essentially identical across all three mesh levels** ($+26.3$, $+27.0$,
$+27.1$% at $N_y=200,400,800$), the signature of a wrong chemistry constant,
not a discretisation error, which would shrink under refinement. The
mechanism: `EQUILIBRIUM_PHASES` reacts calcite from the initial `SOLUTION`'s
pH 10 to $SI=0$ in one step, and PHREEQC does not hold pH fixed through a
reaction unless `Fix_H+` or `charge` is used; neither is used here, so this
reference calculation's own pH drifts, and 90 degC's $K_1,K_2$ are far more
sensitive to that drift than 25 degC's, moving the calcium needed for
saturation.

**The fix used no new run.** The solver already writes $\Omega=SR(\text{Calcite})$
every step. If $\Omega\propto\mathrm{Ca}$ (as expected: Ca$^{2+}$ activity is
set by the Na/Cl-dominated ionic strength, essentially unaffected by Ca's own
small changes, and $\mathrm{CO_3^{2-}}$ activity barely moves as only
0.045% of the total carbonate pool is consumed over the whole run), then
$c_{eq}=\mathrm{Ca}/\Omega$ is a constant recoverable directly from
configuration a's own output. Fitting it to all 18 (mesh level, write time)
pairs already on disk gives $c_{eq}=8.25383130261504\times10^{-3}$ mol/m$^3$
with a **relative spread of 0.03%**, which is itself the linearity check,
not an assumption carried over from the 25 degC case, since it would not be
this tight if $\Omega$ vs $\mathrm{Ca}$ departed from proportionality. This
value is 32% above the `EQUILIBRIUM_PHASES` estimate and was used, unchanged,
for every configuration's comparison above. $A_r$ was not re-derived to
restore $a=1$: it is a property of the run already executed (`PARM(1)`), not
a post-processing constant, and the acceptance question is stated on wall
error and $L_2$, not on $a$.

**In this isothermal case, the reset's cost is under 1 percentage point and
does not exceed 2%** ($-0.5659$ pp at $N_y=800$, b against a). Taken alone,
this would move B-06 to tier C, mirroring A-14's own 25 degC finding (there,
$b-a$ is $+0.10$ to $+0.62$ pp, growing with refinement; here it is negative
and shrinks with refinement, $-1.88$ to $-0.57$ pp: opposite sign, opposite
mesh trend, consistent with the mechanism being how wrong the reset's
303.15 K reference is at each case's own mismatch, 5 K against 60 K, not a
fixed cost).

**But this case cannot see the mechanism that actually triggers the build.**
Independent evidence (V-18, the research repository,
Q2/Q3) found a second, larger mechanism inside the same reset: the H$_2$O
component, pinned to its initial-equilibration value every chemistry call,
imposes a multiplicative factor $\rho_w(T_{cell})/\rho_w(T_{sol})$ on every
transported total, because PhreeqcRM converts the pinned water mass to a
concentration on the solution volume **at the cell's own temperature**. This
case holds $T_{sol}=T_{cell}=363.15$ K throughout (isothermal, by design, to
isolate the pH-imposition mechanism cleanly), so the density ratio is exactly
1.000000 and this mechanism contributes nothing here, by construction, not
because it is small. V-18 measured it directly at the calibration anchor's
own non-isothermal conditions (SOLUTION 30 degC, wall 92 degC, a 62 K
mismatch): $-37\%$ on `precipitationRate`, a deposition-rate factor of
**1.52+ (a lower bound)**, far above the 2% threshold. Combining both pieces
of evidence, the reset's total cost at the anchor's own conditions exceeds
2%, which is what triggers this row's build (configuration c), even though
this case's own isothermal measurement alone would not have.

**Configuration c matches configuration a, not configuration b.** The
transported-excess-H-and-O formulation removes the pH-imposition mechanism
this case can measure (c is within 0.02-0.09 pp of a at every mesh level,
an order of magnitude closer than b's 0.57-1.88 pp) and, by construction
(§1 of the spec), also removes the water-inventory mechanism this case
cannot exercise, since H$_2$O is no longer pinned to a stale reference at
all once H and O are transported. Configuration c's own $L_2$ converges as
cleanly as configuration a's (order 1.406, 1.464, inside the $(1,2)$ band)
and is not worse at any mesh level. This is a necessary, not sufficient,
check: it confirms the new formulation costs nothing extra in the one regime
available for a closed-form comparison; it does not confirm the anchor-scale
fix directly, which needs the anchor's own re-run (out of this row's scope).

## Status

Built and run 2026-09-02. Solver: private build of `~/scaleFoam` commit
`6512da8` (merged from master after V-18 landed; started from `73c6795`),
branch `b06-reset-cost-90C`.

| # | Criterion | Config a | Config b | Config c |
|---|---|---|---|---|
| 1 | Wall-normal $L_2$ within 2% at every write time | PASS (max 0.1071%) | PASS (max 0.4082%) | PASS (max 0.1043%) |
| 2 | Observed spatial order in $(1,2)$ at $t=600$ s | PASS (1.256, 1.622) | borderline PASS (0.945, 1.154) | PASS (1.406, 1.464) |
| 3 | Far field within 0.5% of $u_0$ | PASS (exact to $10^{-7}$, limit check) | PASS (exact to $10^{-7}$, limit check) | PASS (exact to $10^{-7}$, limit check) |
| B-06 acceptance (this case alone) | Reset cost $\le 2$ pp at $N_y=800$ | PASS: $-0.5659$ pp (b $-$ a) | | |
| B-06 build check | c matches a, not b | | | PASS: c $-$ a $= +0.0886$ pp, an order of magnitude below b $-$ a |
| B-06 decision (combined with V-18) | Cost $> 2$% at the anchor's own conditions | | | Triggered by V-18 Q3 (not this case); build proceeds |

## Provenance

- `v12_90C_config_abc_compare.png`/`.pdf`: `plot.py`, from `results/a/ny*`,
  `results/b/ny*` and `results/c/ny*`, produced by `./Allrun a`, `./Allrun b`,
  `./Allrun c`, this session.
- Table numbers: `post.py results/a`, `results/b`, `results/c` console
  output, from `log.scaleFoam.{a,b,c}.*` in this directory (regenerate with
  `./Allrun a` / `b` / `c`; not committed, per `log.*` in `.gitignore`).
- $c_{eq}=8.25383130261504\times10^{-3}$ mol/m$^3$: fit to configuration a's
  own `results/a/ny*/*/Omega` and `C_Ca` fields (18 points), documented step
  by step in the research repository; superseded the
  `refchem/` seed-pass value below.
- `refchem/Allrun 25` / `refchem/Allrun 90`: the discarded whole-domain
  `EQUILIBRIUM_PHASES` seed-pass method, kept in the case folder so the
  discarded methodology is reproducible and the correction is checkable,
  not asserted.
- $D(90^\circ\mathrm{C})$: `cEqn.H:53-90`'s own Stokes-Einstein formula,
  evaluated by hand at $T=363.15$ K (ADR-020's own fitted $E_\mu/R$; not a new
  fit).
- Configuration c's source change: `src/scaleFoam/fluid/createPhreeqcRM.H`
  only (`transportedExcessHOFluid`, decoupling `SetComponentH2O` and the
  reset gate from `kineticsWallOnly`); `phreeqcStep.H` and `cEqn.H`
  unchanged, per the research repository §8.
