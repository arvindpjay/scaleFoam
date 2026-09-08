# pm_anchor progress

Track M0 of the Pääkkönen match programme. One entry per run, appended as it lands.

Every entry carries: the run directory, the parameters that distinguish it, the process
identifier it was launched under, the commit the binary was built from, the metric window, the
rate on both bases with its wall-temperature basis named, and the conservation figures.

The specification is `the rebuilt-anchor specification` in the PhdResearch repository;
the work order is `IMPLEMENTATION-PLAN.md` beside this file.

## Entries

### 2026-09-05, the water precursor

Commit `f8aea5f`, worktree `pm-anchor` from `master` at `31b4c8f`.

Four constructions of the test section's recipe at 30 °C, on the project's own database with the four-term
Plummer and Busenberg calcite line, read through a standalone IPhreeqc whose only difference from
the solver's file is the removal of two blocks it cannot parse (`GAS_BINARY_PARAMETERS` and
`MEAN_GAMMAS`, both for high-pressure gas mixtures and mean ionic activity coefficients, neither
consulted for a dilute solution at one atmosphere).

| key | total C(4), mmol/kgw | pH | $SI_{calcite}$ | $\Omega$ | charge error |
|---|---|---|---|---|---|
| `base`, measured pH 8.10 held, carbonate by charge balance | 5.8611 | 8.1000 | 1.3098 | 20.406 | $-4\times10^{-12}$ % |
| `closed`, recipe closed to air | 5.9500 | 7.9401 | 1.1613 | 14.497 | $7\times10^{-14}$ % |
| `openair`, alkalinity held, CO₂(g) at $10^{-3.5}$ atm | 5.1335 | 8.9307 | 1.9750 | 94.397 | $-8\times10^{-14}$ % |
| `ph816`, the 2015 calculated pH held | 5.8266 | 8.1600 | 1.3644 | 23.143 | $-4\times10^{-11}$ % |

The test section reports 5.14 mmol/L at a calculated pH of 8.16 and a measured 8.1. The open-air
construction reproduces the carbonate to 0.1 % and misses the measured pH by 0.83 units; the base
construction reproduces the pH by construction and carries 14 % more carbonate than the paper's
own figure, a difference that is the activity model and the complex set between PHREEQC with
`phreeqc.dat` and MINEQL+ 4.5 with the Davies equation. Pääkkönen 2015's own three statements
cannot hold together: its printed bicarbonate of 4.22 and carbonate of 0.263 mmol/L put the pH at
8.90 through the second dissociation constant with Davies coefficients at an ionic strength of
0.0157 mol/kgw, and a solution genuinely at equilibrium with air at pH 8.16 carries about
1.0 mmol/kgw of carbonate with a 24 % charge imbalance.

Against the base water, $\left(\Omega - 1\right)^2$ is 0.484 for the closed recipe and 23.2 for
the open-air equilibrium, so the two bound legs bracket the base by a factor of 48.

### 2026-09-05, the inlet precursors

Commit `97133a9`. Eight streamwise-periodic channels, one per velocity for each channel
construction, on the production case's own wall-normal distribution, driven by a
`meanVelocityForce` at the leg's bulk velocity and closed by `kOmegaSST` with the low-Reynolds
wall set. Each converged in about four seconds of execution time.

| case | $N_y$ | $U$, m/s | wall shear, Pa | Petukhov reference, Pa |
|---|---|---|---|---|
| `oneside_v180` | 80 | 0.18 | 0.148103 | 0.13293 |
| `oneside_v240` | 80 | 0.24 | 0.238709 | 0.21792 |
| `oneside_v290` | 80 | 0.29 | 0.327832 | 0.30222 |
| `oneside_v350` | 80 | 0.35 | 0.450270 | 0.41880 |
| `symmetry_v180` | 33 | 0.18 | 0.148037 | 0.13293 |
| `symmetry_v240` | 33 | 0.24 | 0.238604 | 0.21792 |
| `symmetry_v290` | 33 | 0.29 | 0.327693 | 0.30222 |
| `symmetry_v350` | 33 | 0.35 | 0.450088 | 0.41880 |

The one-sided and symmetry meshes agree on wall shear to 0.04 % at every velocity, which is the
cross-check that the half channel reproduces the full one. Against Petukhov the closure runs
11.4 % high at 0.18 m/s falling to 7.5 % at 0.35 m/s, the low-Reynolds-number behaviour V-20
already records for this closure at a friction Reynolds number near 120.

### 2026-09-05, the excess hydrogen and oxygen seeds

Commit `97133a9`. One $10^{-6}$ s pass per water with the chemistry zone opened to the whole
domain and the rate coefficient set to zero, following `../w03t_reanchor_c`.

| water | `C_Hex`, mol/m³ | `C_Oex`, mol/m³ |
|---|---|---|
| `base` | 5.5860074 | 17.423331 |
| `closed` | 5.6842842 | 17.649361 |
| `openair` | 4.3075507 | 15.335913 |

The closed recipe's 5.684 reproduces `w03t_reanchor_c`'s own 5.6838981 to four figures, which
ties the rebuilt family's water bookkeeping to the published anchor.

### 2026-09-05, the chemistry-off flow and heat check

Run directory `flow_v018`, PID 1547964, commit `e0140ca`, binary built in this worktree from
`master` at `31b4c8f`. 0.18 m/s, 49.3 kW/m², base water, wall reaction switched off by setting the
rate coefficient to zero and consulting PhreeqcRM once at start-up. Transient throughout, 0 to
60 s at $\Delta t = 0.005$ s. Fields at $t = 60$ s.

**Convergence.** Plate-mean wall temperature 67.2772 °C at 50 s, 67.2906 °C at 55 s and
67.2967 °C at 60 s: a drift of 0.00196 K/s, which is 0.0052 % of the wall-to-inlet rise per
second, four times inside the 0.02 %/s V-20 uses.

**Bands, declared in the specification's section 4.1 before the run.**

| quantity | simulation | band | verdict |
|---|---|---|---|
| plate-mean wall temperature | 67.297 °C | 60 to 75 °C | PASS |
| maximum wall temperature | 72.982 °C | below 87 °C | PASS |
| $y^+$ maximum | 0.2595 | below 1 | PASS |
| bulk temperature rise | 0.6869 K | 0.6574 to 0.7266 K | PASS |

**Against the correlations**, on the meshed domain's own $D_h = 2H = 38$ mm at $Re = 8516$ and
$Pr = 5.431$.

| quantity | correlation | simulation | ratio |
|---|---|---|---|
| wall shear stress | 0.13290 Pa (Petukhov) | 0.14649 Pa mean, 0.14825 Pa maximum | 1.102 |
| $y^+$ at the first cell centre | 0.1228 | 0.2579 mean, 0.2595 maximum | 2.11 |
| wall-to-bulk difference | 48.90 K (Gnielinski, fully developed) | 37.30 K plate mean | 0.763 |
| bulk rise over the plate | 0.6922 K (energy balance) | 0.6869 K | 0.992 |

The wall shear runs 10.2 % above Petukhov, which is the same low-Reynolds-number behaviour the
precursors show (11.4 % at this velocity) and which V-20 records for this closure at a friction
Reynolds number near 120. The bulk rise closes the energy balance to 0.8 %.

The plate-mean wall temperature sits 11.6 K below the fully developed estimate of 78.75 °C, an
entrance enhancement of 1.306 in the heat transfer coefficient. Level 2's own enhancement at
0.127 m/s is 1.32 (81.9 °C plate mean against a fully developed 98.4 °C), so the two geometries
agree on how much the thermal entrance is worth even though their velocities differ.

$y^+$ is essentially uniform along the plate, 0.2579 mean against 0.2595 maximum. Level 2's is
0.207 mean against 0.622 maximum, a threefold spread produced by its plug inlet's leading-edge
boundary layer. The fully developed inlet removes that spike, which is one of the things the
rebuild was for.

**Verdict: all four declared bands met.** The rebuilt geometry's flow and thermal field sit inside
the test section's own stated surface-temperature range of 60 to 87 °C and within about 10 % of the
standard turbulent-channel correlations, so a later disagreement in the deposition rate is not
attributable to the hydrodynamics.

### 2026-09-05, the velocity set moves to the 2012 values

Orchestrator decision, recorded as section 11 of the specification. The base velocities become
0.20, 0.27, 0.33 and 0.40 m/s, because Pääkkönen 2016 states in its own words which velocity
carries which Reynolds label: Fig. 8's caption reads "$v = 0.2$ m/s ($Re = 6000$), $q = 55$
kW/m²" and §4.3 repeats it. On the 30 mm hydraulic diameter that fixes
$\nu = 0.20 \times 0.030/6000 = 1.00\times10^{-6}$ m²/s, and the remaining labels map onto
0.267, 0.333 and 0.400 m/s, which is the 2012 set to within a 1 % rounding. The 2015 set is that
paper's own relabelling and is priced by one bound leg at 0.18 m/s.

Eight further precursors were run. Wall shear from the converged profiles, against Petukhov on
the meshed domain's $D_h = 2H = 38$ mm:

| case | $U$, m/s | wall shear, Pa | Petukhov, Pa | ratio |
|---|---|---|---|---|
| `oneside_v200` | 0.20 | 0.176251 | 0.15923 | 1.107 |
| `oneside_v270` | 0.27 | 0.290802 | 0.26707 | 1.089 |
| `oneside_v330` | 0.33 | 0.407788 | 0.37811 | 1.079 |
| `oneside_v400` | 0.40 | 0.564862 | 0.52838 | 1.069 |
| `symmetry_v200` | 0.20 | 0.176170 | 0.15923 | 1.106 |
| `symmetry_v270` | 0.27 | 0.290677 | 0.26707 | 1.088 |
| `symmetry_v330` | 0.33 | 0.407621 | 0.37811 | 1.078 |
| `symmetry_v400` | 0.40 | 0.564632 | 0.52838 | 1.069 |

The one-sided and symmetry meshes agree to 0.05 % at every velocity. The excess over Petukhov
falls from 10.7 % at 0.20 m/s to 6.9 % at 0.40 m/s, the low-Reynolds-number behaviour of this
closure and the same trend V-20 records.

The four 0.18 m/s chemistry legs already running were allowed to finish. `d54_v018` is the
2015-label bound leg the decision calls for; `d54_v024`, `d54_v029` and `d54_v035` complete that
label set and are reported as a supplementary series.

### 2026-09-05, the chemistry-off flow and heat check at 0.20 m/s

Run directory `flow_v020`, commit `a6c04c2`, wall clock 1,127 s. Fields at $t = 60$ s.

| quantity | correlation reference | simulation | band | verdict |
|---|---|---|---|---|
| plate-mean wall temperature | 74.19 °C fully developed | **64.522 °C** | 57 to 72 °C | PASS |
| maximum wall temperature | | **69.602 °C** | below 87 °C | PASS |
| minimum wall temperature | | 42.736 °C | | |
| $y^+$ maximum | 0.1345 at the first cell centre | **0.2830** (0.2812 mean) | below 1 | PASS |
| bulk temperature rise | 0.6229 K by energy balance | **0.6184 K** | 0.5918 to 0.6540 K | PASS |
| wall shear stress | 0.15923 Pa (Petukhov) | 0.17416 Pa mean, 0.17633 maximum | | ratio 1.094 |

All four declared bands met. The thermal entrance enhancement is 1.279, against 1.306 at 0.18 m/s
and 1.32 for level 2 at 0.127 m/s, so the three geometries agree on what the thermal entrance is
worth. The wall shear runs 9.4 % above Petukhov, the same low-Reynolds-number behaviour the
precursors and V-20 record. $y^+$ is uniform along the plate to 0.6 %, where level 2's plug inlet
gives a threefold spread.

### 2026-09-05, the 2015-label velocity series at $E_a$ 54 kJ/mol

Base water, one heated wall, $A_r = 1.366$ mol/(m² s), 49.3 kW/m², 605 to 1205 s window, commit
`995940b`, four PhreeqcRM threads. These four legs were running when the velocity set moved to the
2012 values; they were allowed to finish and are the price of the 2015 relabelling.

| run | $U$, m/s | rate, kg/(m² s) CaCO₃ | wet layer | µm/day | of target | plate-mean $T_w$ | $\Omega_w$ mean | Ca depletion | linearity |
|---|---|---|---|---|---|---|---|---|---|
| `d54_v018` | 0.18 | $1.754058\times10^{-7}$ | $9.6122\times10^{-7}$ | 5.592 | 0.1302 | 67.339 °C | 16.437 | 4.62 % | 1.000230 |
| `d54_v024` | 0.24 | $1.278022\times10^{-7}$ | $7.0036\times10^{-7}$ | 4.075 | 0.0949 | 59.483 °C | 17.555 | 2.78 % | 1.000130 |
| `d54_v029` | 0.29 | $1.072435\times10^{-7}$ | $5.8769\times10^{-7}$ | 3.419 | 0.0796 | 55.462 °C | 18.119 | 2.10 % | 1.000116 |
| `d54_v035` | 0.35 | $9.153568\times10^{-8}$ | $5.0162\times10^{-7}$ | 2.918 | 0.0680 | 51.991 °C | 18.601 | 1.59 % | 1.000157 |

Wall clock 2,130 to 2,214 s each, five runs at once. Conservation over the whole run stays within
0.02 % on every species of every leg. The ratio across this span,
$\dot m_d\left(0.35\right)/\dot m_d\left(0.18\right) = 0.522$, against the measured 0.054 read at
the labels these velocities carry in the 2015 paper.

The flow check's plate mean of 67.297 °C at 0.18 m/s and this leg's 67.339 °C agree to 0.04 K,
which is the check that switching the wall reaction on moves the thermal field by nothing
measurable, as it must with no deposit feedback in the interface condition.

### 2026-09-05, the declared calibration on the 2012 velocity set

Base water, one heated wall, $E_a = 54000$ J/mol, $A_r = 1.366$ mol/(m² s), 49.3 kW/m², the 605 to
1205 s window, commit `a6c04c2`, four PhreeqcRM threads, five runs at once.

| run | $U$, m/s | test section label | rate, kg/(m² s) CaCO₃ | wet layer | µm/day | of target | plate-mean $T_w$ | $\Omega_w$ mean | Ca depletion | $y^+$ max | linearity | wall clock |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `d54_v020` | 0.20 | 6000 | $1.590779\times10^{-7}$ | $8.7175\times10^{-7}$ | 5.072 | 0.1181 | 64.444 °C | 16.951 | 3.97 % | 0.2830 | 1.000199 | 2,256 s |
| `d54_v027` | 0.27 | 8000 | $1.143613\times10^{-7}$ | $6.2670\times10^{-7}$ | 3.646 | 0.0849 | 56.916 °C | 17.915 | 2.32 % | 0.3634 | 1.000120 | 2,315 s |
| `d54_v033` | 0.33 | 10000 | $9.603077\times10^{-8}$ | $5.2625\times10^{-7}$ | 3.062 | 0.0713 | 53.024 °C | 18.460 | 1.74 % | 0.4309 | 1.000129 | 2,362 s |
| `d54_v040` | 0.40 | 12000 | $8.234911\times10^{-8}$ | $4.5127\times10^{-7}$ | 2.625 | 0.0611 | 49.775 °C | 18.896 | 1.30 % | 0.5070 | 1.000425 | 2,413 s |

Target T1 at 0.20 m/s: **0.1181** of $1.3468\times10^{-6}$ kg/(m² s), against the old anchor's
0.2136 at 0.127 m/s on the 215 mm geometry. Target T2 across this span:
$8.234911\times10^{-8}/1.590779\times10^{-7} = 0.518$, against the measured 0.054.

Conservation stays within 0.02 % on every species of every leg. The plate-mean wall temperature at
0.20 m/s, 64.444 °C, matches the chemistry-off check's 64.522 °C to 0.08 K.

### 2026-09-05, the first landing attempt at 147.7 kJ/mol

`f147_v020`, base water, $E_a = 147700$ J/mol at the prior estimate
$A_r = 4.9520\times10^{13}$ mol/(m² s) carried from `../ea147t_pair`, wall clock 1,950 s.

| quantity | value |
|---|---|
| rate | $4.100884\times10^{-8}$ kg/(m² s) CaCO₃, 1.3074 µm/day, 0.0304 of the target |
| against `d54_v020` | 0.258, that is 74.2 % low |
| plate-mean wall temperature | 64.444 °C, identical to `d54_v020` as it must be with no deposit feedback |
| $\Omega_w$ mean | 22.577, above `d54_v020`'s 16.951 because the wall row is less depleted |
| Ca depletion | 1.45 %, against 3.97 % |

The prior estimate was landed on the old geometry at 0.127 m/s against level 2's own rate, so on
the rebuilt geometry at a wall 17 K cooler it is far too small. Through the elasticity of 0.366
measured on this rate law in `../ea147t_pair`,

$$A_r' = 4.9520\times10^{13}\times 3.87911^{1/0.366}
       = 2.0107\times10^{15}\ \mathrm{mol/(m^2\,s)},$$

which the verification leg tests against the 2 % the orchestrator's decision allows.

### 2026-09-05, the symmetry bound and the closed-water bound

Base water except where stated, $E_a = 54000$ J/mol, $A_r = 1.366$ mol/(m² s), 49.3 kW/m², 605 to
1205 s, commit `b5a1001`, four threads.

The symmetry construction is the lower half of the channel with a symmetry plane at 9.5 mm, so the
represented channel is 19 mm heated on both walls, which is the test section's two opposed blocks. Its
mesh had to be regenerated once: the template's `0.orig` fields carry a single wildcard boundary
entry, and `splitMeshRegions` reads them before `changeDictionary` runs, so a `zeroGradient` or
`calculated` wildcard on a `symmetryPlane` patch stopped the region split. The generator now
writes an explicit `top` entry into every field of `0.orig` for that construction.

| run | $U$, m/s | rate, kg/(m² s) CaCO₃ | µm/day | of target | plate-mean $T_w$ | ratio to the one-sided leg | wall clock |
|---|---|---|---|---|---|---|---|
| `sym54_v020` | 0.20 | $1.596002\times10^{-7}$ | 5.088 | 0.1185 | 64.386 °C | **1.0033** | 2,017 s |
| `sym54_v027` | 0.27 | $1.143986\times10^{-7}$ | 3.647 | 0.0849 | 56.923 °C | 1.0003 | 2,040 s |
| `sym54_v033` | 0.33 | $9.606316\times10^{-8}$ | 3.063 | 0.0713 | 53.030 °C | 1.0003 | 2,056 s |
| `sym54_v040` | 0.40 | $8.236381\times10^{-8}$ | 2.626 | 0.0612 | 49.779 °C | 1.0002 | 2,080 s |

**Heating both walls moves the rate by 0.33 % at the base velocity and by less at every other
one.** Programme decision point 2 sets 15 % as the threshold at which the heating question goes to
the researcher, so it is not triggered. The reason is visible in the wall temperature: the
symmetry construction heats the bulk twice as fast, 1.246 K against 0.623 K over the plate, but
that rise is small against the 34 K wall-to-bulk difference, so the plate-mean wall temperature
moves by 0.06 K and the reaction sees the same conditions. The unknown the audit records, whether
one or both of the test section's blocks carried flux in a given run, therefore costs the comparison
nothing at this operating point.

**The closed-recipe water bound.**

| run | water | $\Omega$ at the inlet | rate, kg/(m² s) CaCO₃ | of target | $\Omega_w$ mean | ratio to `d54_v020` |
|---|---|---|---|---|---|---|
| `d54_v020` | base, measured pH 8.10 | 20.406 | $1.590779\times10^{-7}$ | 0.1181 | 16.951 | 1 |
| `w1_v020` | closed recipe, level 2's water | 14.497 | $1.226041\times10^{-7}$ | 0.0910 | 14.933 | **0.771** |

Wall clock 2,054 s. The closed recipe's driving force $\left(\Omega - 1\right)^2$ is 0.484 of the
base water's, and a pure kinetic response would give exactly that. The measured ratio of 0.771 is
$0.484^{0.36}$, which is the transport-damped elasticity of 0.366 that `../ea147t_pair` measured
on this rate law, recovered here from a change in the water instead of a change in $A_r$.

### 2026-09-05, landing the pre-exponential at 147.7 kJ/mol

Both parameter sets have to sit on the same 0.20 m/s rate, or the velocity comparison carries an
absolute offset between them and stops being a comparison of shape. The activation energy is
fixed at 147,700 J/mol, so the free parameter is $A_r$.

| attempt | $A_r$, mol/(m² s) | rate, kg/(m² s) CaCO₃ | against `d54_v020`'s $1.590779\times10^{-7}$ | kept in |
|---|---|---|---|---|
| 1 | $4.9520\times10^{13}$ | $4.100884\times10^{-8}$ | $-74.2$ % | `f147_v020_attempt1/` |
| 2 | $2.0107\times10^{15}$ | $3.334525\times10^{-7}$ | $+109.6$ % | `f147_v020_attempt2/` |
| 3 | $5.4360\times10^{14}$ | $1.939641\times10^{-7}$ | $+21.9$ % | `f147_v020_attempt3/` |
| 4 | $3.3682\times10^{14}$ | $1.517842\times10^{-7}$ | $-4.6$ % | `f147_v020_attempt4/` |
| 5 | $3.6914\times10^{14}$ | $1.594353\times10^{-7}$ | $+0.22$ % | in place |

Attempt 1 is the value `../ea147t_pair` landed on the old geometry at 0.127 m/s. Attempt 2 applied
that family's elasticity of 0.366 and overshot, because the elasticity is not the same here. The
two attempts give the local value directly:

$$\frac{\partial \ln \dot m_d}{\partial \ln A_r}
  = \frac{\ln\left(3.334525\times10^{-7}/4.100884\times10^{-8}\right)}
         {\ln\left(2.0107\times10^{15}/4.9520\times10^{13}\right)} = 0.566,$$

so attempt 3 sits at $A_r = 2.0107\times10^{15}\times0.47706^{1/0.566} = 5.4360\times10^{14}$.

Attempt 3 still lands 21.9 % high, because the elasticity falls as the pre-exponential falls. Read
between attempts 2 and 3, where the step is small enough for the local slope to hold, it is

$$\frac{\ln\left(1.939641\times10^{-7}/3.334525\times10^{-7}\right)}
        {\ln\left(5.4360\times10^{14}/2.0107\times10^{15}\right)} = 0.414,$$

and attempt 4 sits at $A_r = 5.4360\times10^{14}\times0.82014^{1/0.414} = 3.3682\times10^{14}$.
Attempt 4 undershoots by 4.6 %, because the elasticity rises again once the wall row stops being
depleted: read between attempts 3 and 4 it is 0.512. Attempt 5 therefore sits at
$A_r = 3.3682\times10^{14}\times1.04805^{1/0.512} = 3.6914\times10^{14}$.

The elasticity is itself the transport damping, and it is not a constant. Across the landing it
reads 0.566 over the 40-fold span from attempt 1 to attempt 2, 0.414 between attempts 2 and 3, and
0.512 between attempts 3 and 4. The dip in the middle is the wall row running short of calcium at
the highest pre-exponential: at attempt 2 the 0.20 m/s leg depletes it by 9.24 %, at attempt 4 by
4.72 %. Reporting a single elasticity for this family would hide that, so the landing is done by
measurement at each step, with no single assumed slope carried across the family.

**Attempt 2 is itself a measurement of the transport ceiling.** At that pre-exponential the
0.20 m/s leg depletes the wall row's calcium by 9.24 % and its mean wall saturation ratio falls to
11.68, while the 0.27, 0.33 and 0.40 m/s legs at the same pre-exponential deplete it by 0.32 %,
0.14 % and 0.06 % and sit at 22.8, 22.5 and 22.3. The velocity dependence read at that
pre-exponential, 0.0094, is therefore a depletion artefact of the slowest leg and is not reported
as target T2. Pure Arrhenius between those two plate-mean wall temperatures, 64.444 and 49.775 °C,
gives 0.0916 at 147.7 kJ/mol and 0.4173 at 54 kJ/mol, which brackets what the shape can be once
the pre-exponential is landed low enough for depletion to stay small.

### 2026-09-05, the open-air water bound

`w2_v020`, 0.20 m/s, 49.3 kW/m², $E_a = 54000$ J/mol, $A_r = 1.366$ mol/(m² s), one heated wall,
the recipe equilibrated with atmospheric carbon dioxide at $10^{-3.5}$ atm. Wall clock 2,509 s.

| water | $\Omega$ at the inlet | rate, kg/(m² s) CaCO₃ | µm/day | of target | $\Omega_w$ mean | Ca depletion | ratio to `d54_v020` |
|---|---|---|---|---|---|---|---|
| `closed` (`w1_v020`) | 14.497 | $1.226041\times10^{-7}$ | 3.909 | 0.0910 | 14.933 | 3.24 % | 0.771 |
| `base` (`d54_v020`) | 20.406 | $1.590779\times10^{-7}$ | 5.072 | 0.1181 | 16.951 | 3.97 % | 1 |
| `openair` (`w2_v020`) | 94.397 | $6.326486\times10^{-7}$ | 20.170 | **0.4697** | 32.601 | 10.84 % | **3.977** |

The three waters span a factor of 47.9 in the driving force $\left(\Omega - 1\right)^2$ and produce
a factor of 5.16 in the rate. Read as a power law against the driving force, the closed bound
gives an exponent of 0.359 and the open-air bound 0.439, which is the transport-damped elasticity
band the record already carries (0.28 to 0.44 from the D1 and D2 sweep, 0.366 from
`../ea147t_pair`), measured here twice more by changing the water while the rate constant stands.

**The water choice is worth a factor of four on target T1 by itself.** On the open-air water the
declared calibration reaches 0.470 of the measured rate at 0.20 m/s, against 0.118 on the base
water. That construction reproduces the test section's reported total carbonate to 0.1 % and misses its
measured pH by 0.83 units; the base water reproduces the measured pH by construction and carries
14 % more carbonate than the paper prints. Neither reproduces all three statements the source
makes, because those three statements are not consistent with one another.


### 2026-09-05, where the disagreement actually sits

Plotting the declared calibration against the digitised 49.3 kW/m² panel of Pääkkönen 2016 Fig. 5
point by point, on the wet-layer basis the figure uses, changes the reading of target T1.

| test section label | $v$, m/s | measured, $10^{-6}$ kg/(m² s) | 95 % bound | `d54` model | model / measured | inside the bound |
|---|---|---|---|---|---|---|
| 6000 | 0.20 | 7.40 | $\pm 1.10$ | 0.872 | 0.118 | no |
| 8000 | 0.27 | 0.90 | $\pm 0.30$ | 0.627 | 0.696 | yes |
| 10000 | 0.33 | 0.65 | $\pm 0.35$ | 0.526 | 0.810 | yes |
| 12000 | 0.40 | 0.40 | $\pm 0.20$ | 0.451 | 1.128 | yes |

The declared calibration lands inside the test section's own 95 % bounds at three of the four velocities.
The whole of the reported disagreement sits in the single lowest-velocity point, which the model
misses by a factor of 8.5.

That point is also an outlier within the test section's own series: it is 8.2 times its 8000 neighbour
across a velocity ratio of 1.35, while the remaining three points fall by only a factor of 2.25
across a velocity ratio of 1.48. Target T2, the ratio 0.40/0.20, is therefore a measurement of
that one point, and the series shape escapes it. Read across the three upper points alone, the
measured ratio 0.40/0.27 is 0.444 against the model's 0.719, and the model's shape and the test section's
shape are the same to within the bounds.

This does not resolve the 6000 point. It locates it: the question is no longer why the model is
uniformly eight times too slow, but why the test section's slowest run deposits eight times faster than
its own neighbour 0.07 m/s away.


### 2026-09-05, the landed pre-exponential and the velocity series at 147.7 kJ/mol

Attempt 5 lands at $A_r = 3.6914\times10^{14}$ mol/(m² s), giving $1.594353\times10^{-7}$
kg/(m² s) CaCO₃ at 0.20 m/s against `d54_v020`'s $1.590779\times10^{-7}$, a difference of
0.22 %. That is inside the 2 % band the landing was required to reach, so the two parameter sets
now sit on the same 0.20 m/s rate and their velocity dependence can be compared as shape alone.

The four legs at that pre-exponential, all on the base water with one heated wall:

| leg | $v$, m/s | test section label | rate, kg/(m² s) CaCO₃ | µm/day | of target | plate-mean $T_w$, °C | $\Omega_w$ | Ca depletion |
|---|---|---|---|---|---|---|---|---|
| `f147_v020` | 0.20 | 6000 | $1.594353\times10^{-7}$ | 5.083 | 0.1184 | 64.444 | 17.388 | 4.92 % |
| `f147_v027` | 0.27 | 8000 | $6.514731\times10^{-8}$ | 2.077 | 0.0484 | 56.916 | 20.263 | 1.70 % |
| `f147_v033` | 0.33 | 10000 | $3.671737\times10^{-8}$ | 1.171 | 0.0273 | 53.024 | 21.127 | 0.86 % |
| `f147_v040` | 0.40 | 12000 | $2.150025\times10^{-8}$ | 0.686 | 0.0160 | 49.775 | 21.469 | 0.44 % |

Target T2, the ratio 0.40 over 0.20 m/s, is **0.1349** on this parameter set against **0.5177** on
the declared one, with the measured value 0.054. Raising the activation energy from 54 to
147.7 kJ/mol moves the velocity dependence a factor of 3.8 towards the measurement and still
leaves a factor of 2.5.

Depletion is small enough at every leg for the shape to belong to the rate law and no longer to the
boundary layer: 4.92 % at the slowest leg and below 2 % at the other three, against the 9.24 % that made
attempt 2's shape unusable.

### 2026-09-05, both parameter sets against the measured points

On the wet-layer basis of Fig. 5's 49.3 kW/m² panel, with the test section's own 95 % bounds:

| test section label | $v$, m/s | measured | bound | `d54` | ratio | inside | `f147` | ratio | inside |
|---|---|---|---|---|---|---|---|---|---|
| 6000 | 0.20 | 7.40 | $\pm1.10$ | 0.872 | 0.118 | no | 0.874 | 0.118 | no |
| 8000 | 0.27 | 0.90 | $\pm0.30$ | 0.627 | 0.696 | yes | 0.357 | 0.397 | no |
| 10000 | 0.33 | 0.65 | $\pm0.35$ | 0.526 | 0.810 | yes | 0.201 | 0.310 | no |
| 12000 | 0.40 | 0.40 | $\pm0.20$ | 0.451 | 1.128 | yes | 0.118 | 0.295 | no |

Rates are $10^{-6}$ kg/(m² s) wet layer.

**The declared calibration is the better description of the test section's series.** It sits inside the
measured bounds at three of the four velocities. The anchor-fitted set sits outside at all four:
landing it on the 0.20 m/s point buys agreement there at the cost of the three points it then
undershoots by factors of 2.5 to 3.4.

The steeper velocity dependence that the higher activation energy produces is closer to target T2
in isolation, and it is bought by moving away from three of the four measurements. T2 is a ratio
built from the one point that neither parameter set reaches, so on this evidence it should not be
used on its own to choose between the two.
