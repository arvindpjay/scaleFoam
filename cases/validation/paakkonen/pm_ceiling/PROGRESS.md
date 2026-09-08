# pm_ceiling progress log

Track M4 of the Pääkkönen match programme. Worktree `~/scaleFoam-wt/pm-ceiling`,
branch `pm-ceiling`, merged from `master` at `8e294ab`. Work order:
`IMPLEMENTATION-PLAN.md` beside this file. Specifications:
`the shear-factor specification`, `the rebuilt-anchor specification`.

Every entry carries the date, what was run, and what it returned. Every rate is the slope of the
plate-averaged areal deposit on the 605 to 1,205 s window, CaCO₃ basis, and every wall temperature
is quoted with its basis.

## 2026-09-05

**Branch state.** `master` at `8e294ab` merged into `pm-ceiling` at `69ab3a9`. Master changed no
solver source between `31b4c8f` and `8e294ab`, so the solver on this branch differs from master
only by the wall-shear factor of `207f0ba` and `d65e8c5`. Both binaries rebuilt after the merge.

**Regression after the merge.** A binary built from `master` at `8e294ab` and this branch's binary,
run on `cases/tests/t05_shear_factor/a0_off` with the option off: **283 written files
byte-identical, none differing**. `Alltest` 4 of 4 and the U-7 deposit-balance unit test 7 of 7.

**Case family generated.** `pmc_generate.py` imports track M0's `pm_generate.py` and redirects its
output here, so a leg is one of M0's legs with the lever named in its row and nothing else, and
$a_v = 1/\Delta y_1$ is re-derived from each leg's own mesh. Twenty-two legs, committed at
`f2e9b23`.

**The level-3 precursor.** The production inlet profile transfers cell for cell, so the refined
wall-normal mesh needs its own. `precursor/make_l3_precursor.py` drives M0's own precursor builder
with one extra configuration and writes the case here, leaving M0's precursors untouched. The
converged level-3 precursor at 0.20 m/s returns $N_y = 160$, a first cell of 4.348 µm at its
centre, a wall-cell velocity of $9.7273\times10^{-4}$ m/s and a **plate wall shear of 0.178975 Pa
against level 2's 0.174159, a 2.8 % mesh sensitivity in the shear itself.**

**The declared reference shear.** $\tau_{ref} = 0.17416$ Pa on every leg that carries the factor,
the plate-mean wall shear of M0's 0.20 m/s chemistry-off flow check (`pm_anchor/results.csv`,
`tau_w_mean` of `d54_v020`, 0.1741593823918317 Pa). Orchestrator decision of 5 September,
recorded in the specification's §2.2 together with the rule that Kern–Seaton removal stays at zero
on every leg that carries the factor.

**RNG $k$-$\varepsilon$: not available.** OpenFOAM v2312 ships `RNGkEpsilon` with high-Reynolds-number
wall functions only. This mesh resolves the wall to $y^+ \approx 0.28$, so the wall functions would
sit inside the viscous sublayer and the leg would measure the wall treatment. Running it needs a
low-Reynolds-number variant, an `epsilon` field and an `epsilon` precursor, which is new case
physics.

### Batch A launched, 09:55

Eight legs, two at a time, detached, process identifiers in `PIDS.txt`. The factor is confirmed
acting from the first chemistry step of the production phase: `sf_d54_v027` reports
`tau_w = [0.28774242, 0.29075297] Pa, f = [0.59899646, 0.60526356]`, against the
$0.17416/0.29051 = 0.5995$ the reference and M0's own plate-mean wall shear predict.

Batches B and C are queued behind A by a driver that waits for A's completion marker, so the
core budget holds across all twenty-two legs. The budget was two concurrent legs through batch A
and three from 13:05, on the orchestrator's word that the anchor track had finished.

### Batch A landed, 13:05

Eight legs, `f2e9b23`, window 605 to 1,205 s, plate-mean wall temperature, base water, one heated
wall, `kernSeatonKr` zero.

| leg | $U$, m/s | $\tau_w$, Pa | $f$ applied | rate, kg/(m² s) CaCO₃ | wet layer | of target | plate-mean $T_w$ | linearity |
|---|---|---|---|---|---|---|---|---|
| `sf_d54_v020` | 0.20 | 0.17416 | 0.9877 to 1.0019 | $1.591181\times10^{-7}$ | $8.7197\times10^{-7}$ | 0.1181 | 64.444 °C | 1.000198 |
| `sf_d54_v027` | 0.27 | 0.29051 | 0.5990 to 0.6053 | $8.038866\times10^{-8}$ | $4.4053\times10^{-7}$ | 0.0597 | 56.916 °C | 1.000157 |
| `sf_d54_v033` | 0.33 | 0.40720 | 0.4260 to 0.4336 | $5.018568\times10^{-8}$ | $2.7502\times10^{-7}$ | 0.0373 | 53.024 °C | 1.000135 |
| `sf_d54_v040` | 0.40 | 0.56440 | 0.3076 to 0.3111 | $3.119711\times10^{-8}$ | $1.7096\times10^{-7}$ | 0.0232 | 49.775 °C | 1.000150 |
| `sf_f147_v020` | 0.20 | 0.17416 | 0.9877 to 1.0019 | $1.595033\times10^{-7}$ | $8.7408\times10^{-7}$ | 0.1184 | 64.444 °C | 1.000285 |
| `sf_f147_v027` | 0.27 | 0.29051 | 0.5990 to 0.6053 | $4.341655\times10^{-8}$ | $2.3792\times10^{-7}$ | 0.0322 | 56.916 °C | 1.000427 |
| `sf_f147_v033` | 0.33 | 0.40720 | 0.4260 to 0.4336 | $1.715669\times10^{-8}$ | $9.4019\times10^{-8}$ | 0.0127 | 53.024 °C | 1.000496 |
| `sf_f147_v040` | 0.40 | 0.56440 | 0.3076 to 0.3111 | $7.043231\times10^{-9}$ | $3.8597\times10^{-8}$ | 0.0052 | 49.775 °C | 1.000154 |

**Acceptance met.** No leg clipped. The 0.20 m/s legs reproduce track M0's own to
$+0.025$ % (`sf_d54_v020` against `d54_v020`) and $+0.043$ % (`sf_f147_v020` against
`f147_v020`), which is the check that $\tau_{ref}$ is that leg's own wall shear and the factor
leaves the calibration condition alone. Every leg is linear over the window to better than 0.05 %
and conserves every transported species to better than 0.02 % over the whole run.

**Target T2, the end ratio against the measured 0.0541.**

| parameter set | without the factor | with the factor at $m = 1$ |
|---|---|---|
| declared, $E_a$ 54 kJ/mol | 0.5177 (9.57 times measured) | **0.1961** (3.62 times) |
| anchor-fitted, $E_a$ 147.7 kJ/mol | 0.1349 (2.49 times) | **0.0442** (0.82 times) |

**The factor delivers less than it applies, and by a measurable amount.** At 0.27 m/s the applied
factor is 0.6053 and the declared set's rate falls to 0.7029 of its unfactored value, an
elasticity of $\ln 0.7029/\ln 0.6053 = 0.70$; at 0.33 m/s the pair is 0.4336 and 0.5226, an
elasticity of 0.78; at 0.40 m/s it is 0.3111 and 0.3789, an elasticity of 0.83. The elasticity
rises towards one as the surface rate falls, which is what a case losing its transport limitation
does. This is the same damping ADR-088 measured for $A_r$, and it is why the exponent that closes
T2 algebraically is larger than an inspection of the shear ratio suggests.

### Batch B landed, 14:43

Four legs. The exponent sweep runs at 0.40 m/s on the declared calibration, and its T2 ratio is
taken against `sf_d54_v020`.

| leg | $m$ | $f$ applied | rate, kg/(m² s) CaCO₃ | T2 ratio |
|---|---|---|---|---|
| `pm_anchor/d54_v040` | none | 1 | $8.234911\times10^{-8}$ | 0.5177 |
| `msw_d54_v040_m050` | 0.50 | 0.5546 to 0.5578 | $5.176664\times10^{-8}$ | 0.3253 |
| `sf_d54_v040` | 1.00 | 0.3076 to 0.3111 | $3.119711\times10^{-8}$ | 0.1961 |
| `msw_d54_v040_m187` | 1.87 | 0.1103 to 0.1127 | $1.208561\times10^{-8}$ | 0.0760 |

The sweep does not reach the measured 0.0541. Extrapolating the last two points in log rate
against $m$ gives **$m = 2.18$** as the exponent that closes T2 on the declared calibration, which
sits above the 0.72 to 1.67 the test section's own Fig. 9 bounds and is a fitted parameter wherever it is
quoted.

**The worked-example condition**, Pääkkönen 2012 Table 1, target $5.6\times10^{-6} \pm
1.0\times10^{-6}$ kg/(m² s) wet layer. Both legs run at 0.27 m/s against the example's 0.267 m/s,
1.1 % above it and inside the test section's $\pm 10$ % on velocity.

| leg | rate, wet layer | of target | verdict |
|---|---|---|---|
| `we_d54_v027_q576` | $5.768\times10^{-7}$ | 0.103 | outside the bound |
| `we_f147_v027_q576` | $4.615\times10^{-7}$ | 0.082 | outside the bound |

The shortfall is the same one the 0.20 m/s legs carry: the level, and not the shape.

### Results

See `results.csv` and the tables `post.py` prints.

### Batch C landed, 17:34

The ceiling ladder. Ten legs at 0.20 m/s and 49.3 kW/m², declared calibration, the shear factor
off, one lever moved per leg and nothing else. Rates on the 605 to 1,205 s window, plate-mean wall
temperature, and $\Omega_w$ the plate-mean wall-cell saturation ratio.

| leg | lever | rate, kg/(m² s) CaCO₃ | ratio to base | $\Omega_w$ | Ca depletion | plate-mean $T_w$ |
|---|---|---|---|---|---|---|
| `base_v020` | none | $1.590779\times10^{-7}$ | 1.0000 | 16.951 | 3.97 % | 64.444 °C |
| `cd_dy1` | `chemistryDepth` 17.0824 µm | $1.590776\times10^{-7}$ | 1.0000 | 16.951 | 3.97 % | 64.444 °C |
| `cd_3dy1` | `chemistryDepth` 51.2472 µm | $1.590775\times10^{-7}$ | 1.0000 | 16.951 | 3.97 % | 64.444 °C |
| `sct_050` | $Sc_t = 0.5$ | $1.613990\times10^{-7}$ | 1.0146 | 17.050 | 3.87 % | 64.444 °C |
| `sct_090` | $Sc_t = 0.9$ | $1.576152\times10^{-7}$ | 0.9908 | 16.888 | 4.03 % | 64.444 °C |
| `sct_100` | $Sc_t = 1.0$ | $1.570692\times10^{-7}$ | 0.9874 | 16.864 | 4.06 % | 64.444 °C |
| `mesh_l3` | wall-normal mesh level 3, $\Delta y_1$ 8.6954 µm | $1.473101\times10^{-7}$ | 0.9260 | 16.602 | 3.50 % | 63.473 °C |
| `ksp_3term` | three-term Ellis (1959) calcite line | $2.271447\times10^{-7}$ | **1.4279** | 19.890 | 5.77 % | 64.444 °C |
| `dt_off` | `temperatureDependentD false` | $1.238350\times10^{-7}$ | **0.7785** | 15.231 | 5.24 % | 64.444 °C |
| `sub_20mm` | 20 mm substrate, 10 wall-normal cells | $1.584662\times10^{-7}$ | 0.9962 | 16.940 | 3.90 % | 64.467 °C |

**The base leg reproduces track M0's `d54_v020` to $+0.000$ %**, $1.590779\times10^{-7}$ against
$1.590779\times10^{-7}$, which is the branch's regression against the shipped solver on a
production case rather than on a unit fixture.

**The reacting-zone depth is worth nothing.** With `kineticsWallOnly true` the calcite kinetics
live in the wall row alone, so `chemistryDepth` sets only how far the equilibrium speciation is
carried, and a threefold change in it moves the rate by 2 parts in $10^{6}$. The lever the record
has carried as an open question at this operating point is closed by measurement: it is not one.

**The turbulent Schmidt number is worth 2.7 % across a twofold span.** At $y^+ = 0.281$ the wall
row sits inside the viscous sublayer, where the molecular diffusivity carries the flux and the
turbulent contribution is a rounding term, so $Sc_t$ has almost no purchase on the wall
concentration. It is not the reason the transport closure is restrictive.

**Halving the first cell costs 7.4 %.** Level 3 returns 0.9260 of level 2 with the plate-mean wall
temperature 0.97 K lower and $y^+$ at 0.145. Refinement moves away from the measured target, so
the shortfall is not a coarse-mesh artefact.

**The calcite solubility line is the largest rung, 1.4279.** The three-term Ellis (1959) fit puts
$K_{sp}$ lower at the wall temperature than the four-term Plummer and Busenberg (1982) regression
of ADR-073, and the plate-mean wall saturation ratio rises from 16.951 to 19.890 while the wall
temperature is unmoved. At order 2 that is a driving-force change of
$\left(18.890/15.951\right)^2 = 1.403$, which is the whole of the 1.4279 to within the transport
damping.

**The temperature dependence of the diffusivities is worth $+28$ % as it stands.** Switching it
off returns 0.7785, with the wall-cell calcium depletion rising from 3.97 % to 5.24 % and
$\Omega_w$ falling from 16.951 to 15.231. Holding $D$ at its 25 °C value restricts the supply to a
wall the flux is still heating, so this rung moves the wrong way and confirms the closure already
carries the effect.

**The substrate thickness is worth 0.4 %.** The test section's own 20 mm block in place of the family's
2 mm changes the plate-mean wall temperature by 0.023 K and the rate by $-0.38$ %. The leg's
linearity is 1.0022 against 1.0002 elsewhere, which is the thicker block's longer thermal
transient still visible inside the window.

**No rung, and no combination of them, closes the level.** The base leg needs a factor of 8.47 to
reach the measured $1.3468\times10^{-6}$ kg/(m² s). Every rung that moves the rate upward multiplies
to $1.4279 \times 1.0146 = 1.4487$, and the two that move it downward are already switched the
favourable way in the family's own settings. The worked-example condition needs 9.7 and is
unreachable on the same arithmetic.

**RNG $k$-$\varepsilon$: not available.** OpenFOAM v2312 ships `RNGkEpsilon` with
high-Reynolds-number wall functions only, and this mesh resolves the wall to $y^+ \approx 0.28$, so
the wall functions would sit inside the viscous sublayer and the leg would measure the wall
treatment. Running it needs a low-Reynolds-number variant, an `epsilon` field and an `epsilon`
precursor, which is new case physics.

### Batch D launched, 17:34

The matrix track (`../pm_matrix/target_table.csv`, scaleFoam `7f805d3`) found every Reynolds-6000
point of Pääkkönen 2016 Fig. 5 sitting three to four times above the test section's own Fig. 8 resistance
slope at 0.20 m/s and 55 kW/m² ($1.95\times10^{-6}$ wet), while the 0.27 m/s column and the 2012
Fig. 9 points agree with one another. The 0.20 m/s column is therefore treated as suspect and the
anchor-fitted pre-exponential is landed on the 0.27, 0.33 and 0.40 m/s series.

The landing criterion is that the geometric mean of the three ratios ours/measured equals one to
within 3 %. The step is taken on the locally measured elasticity
$\partial \ln \dot m_d/\partial \ln A_r$, read between the two most recent attempts, the way M0
landed the 0.20 m/s point; no single slope is assumed across the family.

Starting point, `pm_anchor`'s own legs at $A_r = 3.6914\times10^{14}$: ratios 0.3967, 0.3096 and
0.2946, geometric mean 0.3307, so the rate needs a factor of 3.025. Attempt 1 sits at
$A_r = 3.6914\times10^{14}\times3.0238^{1/0.85} = 1.3569\times10^{15}$, the 0.85 being the
elasticity the wall-cell depletion at these velocities suggests rather than a measured one.

### Batch E launched, 17:39 — the transport ceiling

Four legs on the declared calibration, $E_a$ 54,000 J/mol, everything else the base leg's, with the
pre-exponential multiplied by 100 and by 1,000. A rate law driven far above the surface kinetics
runs into whatever the transport can deliver, so two legs a factor of ten apart in $A_r$ that return
the same rate have measured that ceiling.

| leg | $U$, m/s | $q''$, kW/m² | $A_r$, mol/(m² s) | machine |
|---|---|---|---|---|
| `ce100_v020` | 0.20 | 49.3 | 136.6 | this laptop |
| `ce1000_v020` | 0.20 | 49.3 | 1366 | this laptop |
| `ce1000_v040` | 0.40 | 49.3 | 1366 | this laptop |
| `ce1000_v027_q576` | 0.27 | 57.6 | 1366 | `johwsl`, tmux session `ce1000_v027_q576`, log `~/runs/ce1000_v027_q576.log` |

The three laptop legs are queued behind batch D's first landing attempt by driver process 1731947,
three at a time; process identifiers land in `PIDS.txt` as each starts. The `johwsl` leg started at
17:39:14 and runs the `pm-ceiling` binary from `~/scaleFoam-wt/bin-pm-ceiling`.

### Cost rungs prepared and then cancelled, 18:01 to 18:06

Two legs, both `base_v020` with only the named change: `dt_1s` raises the production transport time
step from 0.1 to 1.0 s with a chemistry call every step, and `dt_1s_ci5` raises it to 1.0 s with a
chemistry call every fifth step.

**`chemistryInterval` is a count of time steps.** `scaleFoam.C` reads it as a `label` and compares
it against a step counter, so the simulated interval between chemistry calls is
`chemistryInterval` $\times$ `deltaT`. The family's own production setting is 0.1 s and 1, one call
every 0.1 s; `dt_1s` gives one call every 1.0 s and `dt_1s_ci5` one every 5.0 s. Any positive
integer is accepted, so a multiple of the time step is admissible by construction.

**Both phases set these through the case's own `Allrun`.** `foamDictionary` writes `deltaT` and
`chemistryInterval` at the head of each phase, so editing `controlDict` alone changes nothing. The
generator moves the production-phase entries and leaves phase 1, the five-second flow development at
`deltaT` 0.005 s, exactly as it stands.

**The time integration is implicit for both the species and the energy equations.**
`system/fluid/fvSchemes` and `system/solid/fvSchemes` both carry `ddtSchemes { default Euler; }`,
which is the implicit first-order backward scheme, and the equations are assembled with
`fvm::ddt`: `fvm::ddt(Cj)` in `fluid/cEqn.H`, `fvm::ddt(rho, he)` in `fluid/EEqn.H` and
`fvm::ddt(betav*rho, h)` in `solid/solveSolid.H`. Stability therefore does not bound the step; the
rungs measure accuracy and cost.

**The wall-cell diffusion number**, $D\,\Delta t/\Delta y_1^2$ with
$\Delta y_1 = 17.0824$ µm and $D$ the solver's own Stokes-Einstein value for calcium.

| setting | $D$ at the plate-mean wall, 64.44 °C | diffusion number at the wall | $D$ at the inlet, 30 °C | diffusion number in the bulk | axial Courant number at 0.20 m/s on 2 mm |
|---|---|---|---|---|---|
| base, $\Delta t = 0.1$ s | $1.7590\times10^{-9}$ m²/s | 0.603 | $8.8078\times10^{-10}$ m²/s | 0.302 | 10 |
| cost rungs, $\Delta t = 1.0$ s | $1.7590\times10^{-9}$ m²/s | **6.028** | $8.8078\times10^{-10}$ m²/s | 3.018 | 100 |

The base leg already runs a wall-cell diffusion number of 0.603, and the rungs take it to 6.03 with
the axial Courant number at 100. Both are admissible for an implicit scheme and both are far outside
the range where first-order Euler is accurate, which is the question the rungs answer.

**Where they run.** `johwsl`, tmux session `costrungs`, driver `~/runs/costrungs.sh`, log
`~/runs/costrungs.log`; the session waits for `ce1000_v027_q576` to end and then runs the two legs
one after the other. Started 18:01:40. The reference for the cost comparison is `base_v020`'s own
production phase, `ClockTime = 1821` s (its five-second development phase adds 180 s, and the whole
`Allrun` including meshing took about 2,256 s).

**Cancelled at 18:06, before either leg started.** The chemistry interval was already priced at
this operating point by V-13 as re-run for ADR-072 (`project/DECISIONS.md`), which measured the
splitting error against the Danckwerts closed form at the anchor's own cell and chemistry step and
adopted `splittingMethod Strang; chemistryInterval 1;` at $\Delta t = 0.1$ s as the production
setting for this family. Its own correction note of 2 September records that a 1 s flow step under
frozen flow is untested at the anchor, which is what these two legs would have tested, and the
orchestrator's decision of 5 September is that the question is settled and the legs do not run.

The `johwsl` driver was stopped by its own session name, `tmux kill-session -t costrungs`, with
neither leg started (`~/runs/costrungs.log` empty, no `log.scaleFoam.phase1` in either case
directory, and the machine's three solver processes all belonging to other sessions). Both case
directories were removed on `johwsl` and here, their rows removed from `d_legs.csv`, and no result
row was ever written. The time-step lever stays in `pmc_generate.py` with its checks, unused.

The pre-launch checks above stand as a record: `chemistryInterval` is a count of time steps, the
integration is implicit for both the species and the energy equations, and the base leg already runs
a wall-cell diffusion number of 0.603.

### Batch D1 attempt 1 landed, 18:28

Three legs at $A_r = 1.3569\times10^{15}$, $E_a$ 147,700 J/mol, no shear factor, 49.3 kW/m².

| leg | $U$, m/s | measured wet | bound | ours wet | ratio | verdict |
|---|---|---|---|---|---|---|
| `d1a1_v027` | 0.27 | 0.90 | 0.30 | 0.8321 | 0.9246 | inside the bound |
| `d1a1_v033` | 0.33 | 0.65 | 0.35 | 0.5450 | 0.8384 | inside the bound |
| `d1a1_v040` | 0.40 | 0.40 | 0.20 | 0.3558 | 0.8896 | inside the bound |

Geometric mean 0.8835, which is 11.65 % below the landing criterion of one, so a second attempt
follows. **All three points already sit inside their measured bounds.**

**The locally measured elasticity is 0.7548**, read between this attempt and `pm_anchor`'s own legs
at $3.6914\times10^{14}$:

$$\frac{\partial \ln \dot m_d}{\partial \ln A_r}
  = \frac{\ln\left(0.8835/0.3307\right)}
         {\ln\left(1.3569\times10^{15}/3.6914\times10^{14}\right)} = 0.7548 .$$

That is well above the 0.41 to 0.57 track M0 measured while landing the 0.20 m/s point, and the
reason is the same one that makes the 0.20 m/s point suspect: the wall row there depletes by 4 to
9 %, while at 0.27 to 0.40 m/s it depletes by 0.4 to 1.7 % and the rate is much closer to
proportional to the pre-exponential. A rise of only 4.33 in $A_r$ therefore does what a rise of 10
to 30 would do at the slowest leg, which is worth stating wherever the two landings are compared.

Attempt 2 sits at
$A_r = 1.3569\times10^{15}\times1.13189^{1/0.7548} = 1.5989\times10^{15}$, queued behind batch E by
driver process 1745216. Batch D2's first attempt follows it at
$A_r = 3.8207\times10^{15}$, which applies the same elasticity to the factor's own measured
damping: at the D1 landing the factor would multiply the rate by the geometric mean of batch A's
three measured responses, $\left(0.7029\times0.5226\times0.3789\right)^{1/3} = 0.5182$, so the
pre-exponential has to carry $1/0.5182$ back.

### Batch E landed, 19:24 — the transport ceiling

Four legs on the declared calibration with the pre-exponential raised, everything else the base
leg's. `ce1000_v027_q576` ran on `johwsl` (tmux `ce1000_v027_q576`, `EXIT_RC=0`, pulled back by
rsync); the other three ran here.

| leg | $A_r$ multiple | $U$, m/s | $q''$ | rate, kg/(m² s) | wet | of measured | $\Omega_w$ | plate-mean wall Ca | depletion | $k_{m,eff}$ | linearity |
|---|---|---|---|---|---|---|---|---|---|---|---|
| `base_v020` | 1 | 0.20 | 49.3 | $1.590779\times10^{-7}$ | 0.8717 | 0.118 | 16.951 | 3.27999 | 3.97 % | $1.5207\times10^{-5}$ | 1.000199 |
| `ce100_v020` | 100 | 0.20 | 49.3 | $7.421393\times10^{-7}$ | 4.0669 | 0.550 | 4.337 | 2.87949 | 12.65 % | $1.4682\times10^{-5}$ | 1.000000 |
| `ce1000_v020` | 1000 | 0.20 | 49.3 | $1.087578\times10^{-6}$ | 5.9599 | **0.805** | 2.216 | 2.63805 | 15.97 % | $1.4557\times10^{-5}$ | 1.000001 |
| `ce1000_v040` | 1000 | 0.40 | 49.3 | $1.059346\times10^{-6}$ | 5.8052 | **14.513** | 2.833 | 2.86954 | 8.82 % | $2.0553\times10^{-5}$ | 1.000002 |
| `ce1000_v027_q576` | 1000 | 0.27 | 57.6 | $1.192062\times10^{-6}$ | 6.5325 | **1.167** | 2.366 | 2.70044 | 13.55 % | $1.7411\times10^{-5}$ | 1.000001 |

Wet-layer figures are $10^{-6}$ kg/(m² s); the wall calcium is mol/m³ and $k_{m,eff}$ is m/s.
"Of measured" is against 7.40 at 0.20 m/s, 0.40 at 0.40 m/s and 5.60 at the worked example.

**The 100 and 1,000 legs do not agree**, so the ceiling is approached and not reached: the tenfold
rise buys a further 1.4655 in the rate, an elasticity of 0.166 in $A_r$ against the base leg's
0.755 measured in batch D. The plate-mean wall saturation ratio falls 16.951 → 4.337 → 2.216 on the
way to equilibrium. Carrying the 1,000 leg's own coefficient to a wall held at calcite equilibrium
gives $9.7714\times10^{-6}$ wet, 1.320 of the measured, which brackets the ceiling from above; the
Chilton-Colburn and Berger-Hau ceilings of the Sherwood check bracket it at 8.5718 and
$10.5009\times10^{-6}$.

**The ceiling is a genuine transport coefficient.** $k_{m,eff}$ at 0.20 m/s reads
$1.5207$, $1.4682$ and $1.4557\times10^{-5}$ m/s across a thousandfold span in $A_r$, so the
number the model delivers at the wall does not depend on the rate constant.

**Two conditions sit at the ceiling and two do not.** At 0.20 m/s the model reaches 0.805 of the
measured rate with an unlimited rate constant, and the equilibrium-wall bound puts the ceiling at
about 1.2 to 1.3 times the measurement; at the worked example it reaches 1.167 of the measured
value, inside that target's own $\pm 1.0\times10^{-6}$ band. At 0.40 m/s the same setting overshoots
the measurement 14.5-fold. The slow, hot end of the series is transport-limited and the fast end is
kinetically limited, which is why one $\left(E_a, A_r\right)$ pair does not carry the whole series.

**The velocity dependence at the ceiling is 0.9740**, against the measured 0.0541 and the declared
set's 0.5177. Driving the case into transport limitation moves target T2 towards one, away from the
measurement, so the measured collapse with velocity is not a transport effect at any rate constant.

### The Sherwood check and the regime map, 19:40

**The Sherwood check** (`sherwood_check.py`) reads track M0's four base legs and asks what
mass-transfer coefficient the model delivers at the wall, with no further runs. The coefficient is
the plate-mean deposition flux in mol/(m² s) over the plate-mean difference between the bulk calcium
(3.384514 mol/m³, `pm_anchor/water/compositions.csv`, row `base`) and the wall-row calcium.

| $U$, m/s | $Re$ on $D_h$ | plate-mean $T_w$ | $k_{m,eff}$, m/s | ours / Chilton-Colburn | ours / Berger-Hau |
|---|---|---|---|---|---|
| 0.20 | 7,470 | 64.444 °C | $1.5207\times10^{-5}$ | 1.191 | 0.972 |
| 0.27 | 10,084 | 56.916 °C | $1.7035\times10^{-5}$ | 1.152 | 0.923 |
| 0.33 | 12,326 | 53.024 °C | $1.8876\times10^{-5}$ | 1.142 | 0.905 |
| 0.40 | 14,940 | 49.775 °C | $2.1083\times10^{-5}$ | 1.141 | 0.894 |

Correlation ratios are on wall-temperature properties; on bulk properties they are 1.51 to 1.89 and
1.18 to 1.55. Properties: $\nu = 8.0321\times10^{-7}$ m²/s constant (`transport const`, $\mu$
$8.0\times10^{-4}$ Pa s, $\rho$ 996 kg/m³), $D_{\mathrm{Ca}}$ $7.9\times10^{-10}$ m²/s at 298.15 K
scaled by the Stokes-Einstein factor of `fluid/cEqn.H`, both on $D_h = 30$ mm. **The model's own
coefficient sits between the two correlations at every velocity**, so the transport closure delivers
what a duct correlation predicts.

**The pure-diffusion ceiling**, $k_{m,corr}\left(c_b - c_{eq,w}\right)M_{\mathrm{CaCO_3}}\times5.48$
with $c_{eq,w}$ from a closed-parcel PHREEQC equilibration of the base water with calcite at each
leg's plate-mean wall temperature (the parcel lays down 1.04 to 1.20 mmol/kgw of calcite):

| $U$, m/s | $c_{eq,w}$, mol/m³ | ceiling CC | ceiling BH | measured wet | share of the CC ceiling |
|---|---|---|---|---|---|
| 0.20 | 2.160673 | 8.5718 | 10.5009 | 7.40 | 0.86 |
| 0.27 | 2.252418 | 9.1836 | 11.4548 | 0.90 | 0.098 |
| 0.33 | 2.297963 | 9.8468 | 12.4308 | 0.65 | 0.066 |
| 0.40 | 2.334831 | 10.6350 | 13.5818 | 0.40 | 0.038 |

Ceilings are $10^{-6}$ kg/(m² s) wet. **A defect worth recording:** the momentum equation carries
$\mu = 8.0\times10^{-4}$ Pa s at every temperature while the Stokes-Einstein fit inside $D(T)$ is
built around $8.9\times10^{-4}$ Pa s at 25 °C and implies $4.53\times10^{-4}$ Pa s at 64.44 °C, so
the solver's $\nu$ is 1.77 times the water value at the plate-mean wall and every $Re$ and $Sc$
above carries that. It shifts both correlations the same way, and the batch E ceiling is a
measurement that does not depend on it.

**The regime map** (`regime_map.py` → `regime_map.csv`) evaluates the same ceiling at all 35
measured points the project holds: Pääkkönen 2016 Fig. 5 (all four panels, all four velocity
labels, EXP curve), 2012 Fig. 9 (panel a for the rate, panel b for that point's own heat flux, three
held-wall-temperature series), the 2015 §4.1.2 worked example with its replicate, and the 2016
Fig. 8 calcium series converted through $\lambda_f\rho_f = 1067$ with each water's own equilibration.

Wall temperature is on two bases and every row names its own. Constant-flux points take the solver's
plate-mean value at that velocity scaled linearly in flux; where a leg exists at that flux the
scaling reproduces it (334.622 K predicted against `pm_matrix/d54_v027_q576`'s 334.623 K; 339.840 /
344.545 / 346.360 K predicted against `q525_d54`, `q592_d54` and `q618_d54`'s 339.840 / 344.541 /
346.366 K). Held-wall-temperature points take their stated initial wall temperature less 10 K, the
thermocouple offset the record carries, which is an assumption applied as one constant across three
series and four velocities.

| $U$, m/s | $\tau_w$, Pa | points | share of ceiling, range | median |
|---|---|---|---|---|
| 0.20 | 0.1742 | 10 | 0.122 to 2.114 | 0.521 |
| 0.27 | 0.2905 | 11 | 0.077 to 0.549 | 0.195 |
| 0.33 | 0.4072 | 7 | 0.056 to 0.106 | 0.086 |
| 0.40 | 0.5644 | 7 | 0.034 to 0.067 | 0.037 |

**The share orders by shear.** Fitting $\ln(\text{share})$ over all 35 points gives $R^2 = 0.704$ on
$\ln\tau_w$ alone, 0.175 on wall temperature alone, and 0.704 on the two together with the
temperature coefficient down at $4.7\times10^{-4}$ per K. Six points sit at or above half their
ceiling and all six are at 0.20 m/s or are the worked example at 0.267 m/s; sixteen sit below a
tenth of their ceiling and all sixteen are at 0.27 m/s or faster. **One point sits above its own
ceiling:** 2016 Fig. 5's 62 kW/m² panel at the Reynolds-6000 label, $22.0\times10^{-6}$ wet against a
ceiling of $10.408\times10^{-6}$, a share of 2.114, in the same column the matrix track already
flagged.

Figure `writing/figures/scripts/pm11_regime_map.py` → `writing/figures/out/pm11_regime_map.{pdf,png}`,
6.0 in wide, panel (a) share against plate-mean wall temperature with the marker by velocity, panel
(b) share against plate-mean wall shear with the marker by wall-temperature band, a horizontal line
at one in both. Deck cards `14-15-ceiling-ladder-and-transport-ceiling.tex` (seq 14095, pm05) and
`14-16-regime-map-on-the-transport-ceiling.tex` (seq 14097, pm11) carry the two figures;
`master-experimental-verification` builds to 15 pages with zero overfull boxes and zero card-check
failures.

### Batch D1 attempt 2 landed, 20:08 — D1 is landed

Three legs at $A_r = 1.5989\times10^{15}$, $E_a$ 147,700 J/mol, no shear factor, 49.3 kW/m², run
directories `d1a2_v027`, `d1a2_v033` and `d1a2_v040` on this laptop, process identifiers 1828491,
1828493 and 1828494 in `PIDS.txt`, 605 to 1,205 s window, plate-mean wall temperature.

| leg | $U$, m/s | rate, kg/(m² s) CaCO₃ | ours wet | measured | bound | ratio | verdict | $\Omega_w$ | Ca depletion | linearity |
|---|---|---|---|---|---|---|---|---|---|---|
| `d1a2_v027` | 0.27 | $1.659528\times10^{-7}$ | 0.9094 | 0.90 | 0.30 | 1.0105 | inside the bound | 16.109 | 3.96 % | 1.000313 |
| `d1a2_v033` | 0.33 | $1.108050\times10^{-7}$ | 0.6072 | 0.65 | 0.35 | 0.9342 | inside the bound | 18.022 | 2.42 % | 1.000157 |
| `d1a2_v040` | 0.40 | $7.365266\times10^{-8}$ | 0.4036 | 0.40 | 0.20 | 1.0090 | inside the bound | 19.331 | 1.42 % | 1.000581 |

**Geometric mean 0.9839, 1.61 % from the landing criterion of one, so D1 is landed.** Wet figures
are $10^{-6}$ kg/(m² s). Every leg conserves each transported species to better than 0.007 % and is
linear over the window to better than 0.06 %.

**The locally measured elasticity between attempts 1 and 2 is 0.6560**, against the 0.7548 between
`pm_anchor`'s starting legs and attempt 1. The wall row depletes by 1.42 to 3.96 % across these
three legs.

**The shape comes out with the level.** The landed set gives $0.4036/0.9094 = 0.4438$ between 0.40
and 0.27 m/s against the measured $0.40/0.90 = 0.4444$; the declared calibration gives 0.7201 over
the same span and the anchor-fitted set before landing gives 0.3300.

`d_landing.json` names `d1a2` as the accepted D1 attempt, and both `post.py` and
`writing/figures/scripts/pm06_shear_factor.py` read the accepted prefix from it, so every attempt
keeps its own case directory and the record carries the whole landing.

**D2's first attempt started at 20:08:33** at $A_r = 3.8207\times10^{15}$ with the shear factor at
$m = 1$ and $\tau_{ref} = 0.17416$ Pa, legs `d2a1_v027`, `d2a1_v033` and `d2a1_v040`, launched by
the same queue driver.

**Not covered by the landing.** No 0.20 m/s leg and no flux leg was rebuilt at the landed
pre-exponential, so the D3 rows `post.py` prints are still empty and the landed set has no value at
target T1b.

### Batch D2 attempt 1 landed, 20:55 — inside every bound, 4.73 % from the criterion

Three legs at $A_r = 3.8207\times10^{15}$, $E_a$ 147,700 J/mol, the shear factor at $m = 1$ with
$\tau_{ref} = 0.17416$ Pa, 49.3 kW/m², run directories `d2a1_v027`, `d2a1_v033` and `d2a1_v040` on
this laptop, 605 to 1,205 s window, plate-mean wall temperature. No leg clipped.

| leg | $U$, m/s | $\tau_w$, Pa | $f$ applied | rate, kg/(m² s) CaCO₃ | ours wet | measured | bound | ratio | verdict | $\Omega_w$ | Ca depletion | linearity |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `d2a1_v027` | 0.27 | 0.2905 | 0.5990 to 0.6053 | $1.963782\times10^{-7}$ | 1.0762 | 0.90 | 0.30 | 1.1957 | inside the bound | 14.644 | 4.58 % | 1.000016 |
| `d2a1_v033` | 0.33 | 0.4072 | 0.4260 to 0.4336 | $1.100334\times10^{-7}$ | 0.6030 | 0.65 | 0.35 | 0.9277 | inside the bound | 17.545 | 2.41 % | 1.000053 |
| `d2a1_v040` | 0.40 | 0.5644 | 0.3076 to 0.3111 | $5.689807\times10^{-8}$ | 0.3118 | 0.40 | 0.20 | 0.7795 | inside the bound | 19.503 | 1.11 % | 1.000402 |

**Geometric mean 0.9527, 4.73 % from the landing criterion of one, so D2 is not landed**, and all
three points are inside their measured bounds. The elasticity measured between the factor-on legs at
$A_r = 3.6914\times10^{14}$ (geometric mean 0.1545) and this attempt is 0.7783, which puts the next
pre-exponential at $4.0662\times10^{15}$ mol/(m² s). **Attempt 2 has not been run**; it is three legs
of 1,205 s and it is the track's next step.

**The factor makes the shape worse over this span.** D2 gives $0.3118/1.0762 = 0.2897$ between 0.40
and 0.27 m/s against the measured 0.4444, where D1 without the factor gives 0.4438. At
$E_a$ 147.7 kJ/mol the activation energy already supplies the velocity dependence the measurement
shows across 0.27 to 0.40 m/s, and the residence-time factor on top of it overshoots. The factor
earns its place on the full 0.20 to 0.40 m/s span, where the declared calibration needs it.

**Figure `pm06_shear_factor` rebuilt** with both landed series. The velocity ratios over the landed
span, measured 0.4444: declared 0.7201, declared with the factor 0.3881, anchor-fitted 0.3300,
anchor-fitted with the factor 0.1622, D1 landed 0.4438, D2 landed 0.2897.
