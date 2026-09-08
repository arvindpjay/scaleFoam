# pm_matrix: run-by-run progress

Track M2 of the Pääkkönen match programme. Plan: `IMPLEMENTATION-PLAN.md`.

### 2026-09-05, setup

Worktree `~/scaleFoam-wt/pm-matrix` created from `master` at `8e294ab` (branch `pm-matrix`).
Solver built into this worktree's own `bin/` (`build.sh`, `env.sh` pointed at this worktree).

Water precursor for the two new calcium levels run: `water/water_precursor.pqi`,
`water/run_precursor.py`, on the standalone-reader database copied unmodified from
`../pm_anchor/water/phreeqc_reader.dat`.

| key | Ca, mmol/L | pH | total C(4), mmol/kgw | $SI_{calcite}$ | $\Omega$ |
|---|---|---|---|---|---|
| `ca20` | 2.0 | 8.1000 | 5.90748 | 1.1160 | 13.0627 |
| `ca34` | 3.4 | 8.1000 | 5.86112 | 1.3098 | 20.4062 |
| `ca48` | 4.8 | 8.1000 | 5.82096 | 1.4282 | 26.8037 |

`ca34` reproduces M0's `base` water exactly (pH 8.1000, total C(4) 5.86112 mmol/kgw, $\Omega$
20.4062, transported totals `C_Ca` 3.384514, `C_C4` 5.834428, `C_Na` 5.922900, `C_Cl` 6.769028
mol/m³ to six figures), confirming the construction rule is the base water's own rule applied at
three calcium levels. `base` is carried in `water/compositions.csv` as a direct copy of M0's row,
for the flux and T1a legs.

`pm_generate.py` written: M0's own generator loaded and monkey-patched at four path constants so
that every writer function is M0's, unmodified.

### 2026-09-05, core budget raised to three

Orchestrator update: the anchor track (M0) finished, so the machine has headroom; up to three
legs may run at once from here on. Batches 1 to 4 (flux legs `q525`/`q592`/`q618`, and the
worked-example legs `d54_v027_q576`/`f147_v027_q576`) already ran two at a time. The six calcium
legs run in two batches of three.

### 2026-09-05, all fourteen legs

Run two at once for the first four batches, three at once for the last two (core budget raised
mid-run). Every leg completed to 1205 s in a single execution, wall clock 2337 to 2933 s.

| leg | wall clock, s | rate, kg/(m² s) CaCO₃ | µm/day | plate-mean $T_w$, °C | linearity | max \|conservation\|, % |
|---|---|---|---|---|---|---|
| `q525_d54` | 2528 | $1.78722\times10^{-7}$ | 5.698 | 66.690 | 1.000254 | 0.01335 |
| `q525_f147` | 2510 | $2.01295\times10^{-7}$ | 6.418 | 66.690 | 1.000169 | 0.01431 |
| `q592_d54` | 2590 | $2.26791\times10^{-7}$ | 7.231 | 71.391 | 1.000222 | 0.01677 |
| `q592_f147` | 2609 | $3.11330\times10^{-7}$ | 9.926 | 71.391 | 1.000024 | 0.02090 |
| `q618_d54` | 2623 | $2.48271\times10^{-7}$ | 7.915 | 73.216 | 1.000093 | 0.01825 |
| `q618_f147` | 2637 | $3.62758\times10^{-7}$ | 11.565 | 73.216 | 1.000014 | 0.02403 |
| `d54_v027_q576` | 2701 | $1.47303\times10^{-7}$ | 4.696 | 61.473 | 1.000175 | 0.00594 |
| `f147_v027_q576` | 2632 | $1.20129\times10^{-7}$ | 3.830 | 61.473 | 1.000176 | 0.00523 |
| `ca20_d54` | 2933 | $1.21679\times10^{-7}$ | 3.879 | 68.444 | 1.000163 | 0.01175 |
| `ca20_f147` | 2901 | $1.54306\times10^{-7}$ | 4.920 | 68.444 | 1.000097 | 0.01524 |
| `ca34_d54` | 2925 | $1.95494\times10^{-7}$ | 6.233 | 68.444 | 1.000307 | 0.01456 |
| `ca34_f147` | 2363 | $2.38705\times10^{-7}$ | 7.610 | 68.444 | 1.000068 | 0.01654 |
| `ca48_d54` | 2337 | $2.54043\times10^{-7}$ | 8.099 | 68.444 | 1.000395 | 0.01734 |
| `ca48_f147` | 2364 | $3.03924\times10^{-7}$ | 9.690 | 68.444 | 1.000064 | 0.01971 |

Every leg: linearity within 0.04 % of 1, conservation within 0.025 % against the 0.1 % criterion.
Full table: `results.csv`. Commit: `0092e49` for the run of the first eight legs and the scripts
that produced them; the calcium legs and this entry land in the closing commit.

### 2026-09-05, T3 against the panels

Rate ratio 61.8 / 49.3 kW/m² at 0.20 m/s (measured target 2.97, ADR-067): declared calibration
1.5607, anchor-fitted 2.2753. Every flux point against its panel (wet-layer basis,
$10^{-6}$ kg/(m² s)):

| flux, kW/m² | measured | declared | ratio | anchor-fitted | ratio |
|---|---|---|---|---|---|
| 49.3 | 7.40 | 0.872 | 0.118 | 0.874 | 0.118 |
| 52.5 | 5.30 | 0.979 | 0.185 | 1.103 | 0.208 |
| 59.2 | 8.10 (of two digitised points, 8.10 and 5.20; the legible-bound point is primary) | 1.243 | 0.153 | 1.706 | 0.211 |
| 61.8 | 22.00 (the 62 kW/m² panel; an outlier, as Re 6000 already was in T2) | 1.361 | 0.062 | 1.988 | 0.090 |

No flux point lands inside its bound on either parameter set. The shortfall grows with flux rather
than shrinking, on both sets: T3 does not resolve in the model's favour the way three of T2's four
points did.

### 2026-09-05, T1a against the worked example

`d54_v027_q576` / `f147_v027_q576`, 0.27 m/s (worked example's literal 0.267), 57.6 kW/m². Target
$5.6\times10^{-6} \pm 1.0\times10^{-6}$ kg/(m² s) wet ($1.02\times10^{-6}$ CaCO₃ basis, ±18 %).

| set | rate, kg/(m² s) CaCO₃ | wet layer, kg/(m² s) | ratio to target | inside the bound |
|---|---|---|---|---|
| declared, $E_a$ 54 | $1.47303\times10^{-7}$ | $8.072\times10^{-7}$ | 0.144 | no |
| anchor-fitted, $E_a$ 147.7 | $1.20129\times10^{-7}$ | $6.583\times10^{-7}$ | 0.118 | no |

The anchor-fitted set is *lower* than the declared set at this condition, opposite to their
ordering at 0.20 m/s: the higher activation energy's steeper velocity dependence dominates once
velocity rises to 0.27 m/s, consistent with the T2 finding that the anchor-fitted set undershoots
the three higher-velocity points of the test section's own series.

### 2026-09-05, T5 against Fig. 8

Fit window 0.0 to 5.0 h (the full digitised range; tested against 0.5, 0.6, 0.7 and 1.0 h starts,
which all gave equal or worse $R^2$ — see `pm04_rate_vs_calcium.py` docstring for the comparison
table). Slopes converted by $\lambda_f\rho_f = 1067$ (kg/m³)(W/(m K)) to a wet rate and by $/5.48$
to the CaCO₃ basis (ADR-067).

| Ca, mmol/L | $dR_f/dt$, m²K/(W s) | $R^2$, n | measured rate, kg/(m² s) CaCO₃ | declared, ratio | anchor-fitted, ratio |
|---|---|---|---|---|---|
| 2.0 | $7.9045\times10^{-10}$ | 0.848, 242 | $1.539\times10^{-7}$ | 0.791 | 1.003 |
| 3.4 | $1.8235\times10^{-9}$ | 0.940, 257 | $3.551\times10^{-7}$ | 0.551 | 0.673 |
| 4.8 | $2.0263\times10^{-9}$ | 0.976, 251 | $3.945\times10^{-7}$ | 0.644 | 0.770 |

Calcium exponent $d\ln(\text{rate})/d\ln(\text{Ca})$: test section 1.118, declared calibration 0.845,
anchor-fitted 0.778. The anchor-fitted set is inside 1 % of the measured rate at Ca 2.0 mmol/L (the
only near-exact match anywhere in this track's targets) but falls to 0.67 to 0.77 at the two higher
levels; the declared set sits 0.55 to 0.79 across the series. Both parameter sets under-predict at
every level and both give a calcium exponent shallower than the test section's own 1.118.

### 2026-09-05, closing

Fourteen legs, all conserving to within 0.025 % and linear to within 0.04 % of 1. `results.csv`,
`target_table.csv` (merged with M0's velocity legs), `README.md`, both figures
(`pm03_rate_vs_flux`, `pm04_rate_vs_calcium`) and the evidence note
the research repository complete. No target of T1a, T3 or T5 lands inside its bound on
either parameter set; T5's calcium exponent and the anchor-fitted set's near-exact match at the
lowest calcium level are the closest approaches this track measured.

### 2026-09-05, T3 re-based to the test section's Re 8000 column (0.27 m/s)

The heat-flux target T3 was re-based: the primary comparison is now the 0.27 m/s column (0.90 +/-
0.3 at 49.3 kW/m2, 0.95 +/- 0.3 at 52.5, 2.90 +/- 0.6 at 59.2, x1e-6 kg/(m2 s) wet, measured ratio
59.2/49.3 = 3.2), mutually consistent with 2012 Fig. 9, in place of the 0.20 m/s column used
above. The 49.3 kW/m2 point already exists as `../pm_anchor/d54_v027` / `f147_v027`, and 57.6
kW/m2 as `d54_v027_q576` / `f147_v027_q576` in this track. Two flux points were missing: 52.5 and
59.2 kW/m2 at 0.27 m/s, on both parameter sets. Four legs added to `pm_generate.py`'s `FAMILY`
table and generated with `--only`: `q525_d54_v027`, `q525_f147_v027`, `q592_d54_v027`,
`q592_f147_v027` (0.27 m/s, base water, reusing M0's `oneside_v270` precursor). Verified per leg
before running: `system/solid/changeDictionaryDict` `q` entry (52500.0 / 59200.0 W/m2 as named);
`w03_fouling.pqi` `-parms` line (`1.366 54000 2 58539.8` for the `d54` legs, `3.6914e14 147700 2
58539.8` for the `f147` legs); `profile_U.csv` identical byte-for-byte to
`../pm_anchor/precursor/oneside_v270/profile_U.csv` (the same precursor already used and verified
by the existing 0.27 m/s legs), and the case header comment confirms `U = 0.27 m/s; the test section's
Reynolds label 8000`.

This laptop's five run slots are taken by other tracks, so all four legs run on the work machine
`johwsl` (12 processors, three four-thread runs at once). Checked first: `johwsl`'s
`~/scaleFoam` (master, `7f805d3`, same commit as this worktree, no source diff) already has
`cases/validation/paakkonen/pm_anchor/precursor/oneside_v270/` and the `pm_matrix/` family up to
the fourteen already-run legs, so no precursor rsync was needed. Each new leg rsynced with
`rsync -a --exclude='/0' --exclude='log.*' <leg>/ johwsl:~/scaleFoam/cases/validation/paakkonen/pm_matrix/<leg>/`
(the blanket `[0-9]*` exclude pattern in the general recipe would have dropped `0.orig`, which
`Allrun`'s `restore0Dir` needs; a fresh generated leg has no post-run `0/`, `constant/`,
`processor*/` or `log.*` yet, so `/0`, an exact-match exclude, is the only one that matters here)
and confirmed present with `0.orig` and `constant.orig` intact and `Allrun`/`Allclean` executable.

Launched three first (`johwsl`'s three-slot limit): `tmux new -d -s q525_d54_v027 ...`,
`-s q525_f147_v027 ...`, `-s q592_d54_v027 ...`, each via `source ~/runs/env-master.sh` (the
shared master binary, since the pm-matrix branch carries no source changes) logging to
`~/runs/<leg>.log`. All three confirmed into Phase 1 (flow development) within 20 s of launch.
`q592_f147_v027` follows when one of the three finishes. Session names double as the record of
what was started; no PID beyond the tmux session is tracked, per the `johwsl` recipe in
`project/RESOURCES.md`.

### 2026-09-05, all four legs complete

All three first-batch legs (`q525_d54_v027`, `q525_f147_v027`, `q592_d54_v027`) finished together
at 16:22 (tmux server exited on `johwsl` with no sessions left, the expected signature of a
finished batch). `q592_f147_v027` launched immediately after (`tmux new -d -s q592_f147_v027 ...`,
16:23:09) and finished at 16:31. Every leg's `~/runs/<leg>.log` on `johwsl` shows `EXIT_RC=0` and
`Snapshots: 0 0.orig 5 305 605 905 1205`. Pulled back with
`rsync -a johwsl:.../pm_matrix/<leg>/ <leg>/`; every leg's `conservationCheck_fluid.dat` reaches
1205 s and `log.scaleFoam.phase2` ends `End`.

| leg | wall clock (Phase 2), s | rate, kg/(m² s) CaCO₃ | µm/day | plate-mean $T_w$, °C | linearity | max \|conservation\|, % |
|---|---|---|---|---|---|---|
| `q525_d54_v027` | 1454 | $1.26205\times10^{-7}$ | 4.024 | 58.673 | 1.000129 | 0.00500 |
| `q525_f147_v027` | 1412 | $8.33773\times10^{-8}$ | 2.658 | 58.673 | 1.000241 | 0.00395 |
| `q592_d54_v027` | 1459 | $1.54530\times10^{-7}$ | 4.927 | 62.351 | 1.000190 | 0.00625 |
| `q592_f147_v027` | 1334 | $1.33793\times10^{-7}$ | 4.266 | 62.351 | 1.000203 | 0.00571 |

Linearity within 0.03 % of 1, conservation within 0.00625 % against the 0.1 % acceptance
criterion — both well inside the family's existing bounds (0.04 % and 0.025 % respectively).

`post.py` re-run over all eighteen legs, `results.csv` rewritten; `build_target_table.py` re-run,
`target_table.csv` rewritten with three new T3 rows at 0.27 m/s (49.3 kW/m², cited from
`pm_anchor/d54_v027` / `f147_v027`; 52.5 and 59.2 from the four new legs).

**T3 at 0.27 m/s (primary), against the test section's Re 8000 column:**

| flux, kW/m² | measured (95 % bound) | declared | ratio | inside | anchor-fitted | ratio | inside |
|---|---|---|---|---|---|---|---|
| 49.3 | $0.90 \pm 0.30$ | $0.627\times10^{-6}$ | 0.696 | **yes** | $0.357\times10^{-6}$ | 0.397 | no |
| 52.5 | $0.95 \pm 0.30$ | $0.692\times10^{-6}$ | 0.728 | **yes** | $0.457\times10^{-6}$ | 0.481 | no |
| 59.2 | $2.90 \pm 0.60$ | $0.847\times10^{-6}$ | 0.292 | no | $0.733\times10^{-6}$ | 0.253 | no |

Rate ratio 59.2/49.3 kW/m² at 0.27 m/s (measured 3.2): declared calibration **1.3512**,
anchor-fitted **2.0537** — both short of the measured steepness, in the same direction the 0.20
m/s column already showed (1.5607 and 2.2753 against 2.97). Two of the three points at 0.27 m/s
land inside their bound on the declared calibration — the first target points this track has hit
on either parameter set — while the third (59.2 kW/m²) misses by a margin similar to the 0.20 m/s
column's own worst point.

Figure rebuilt: `writing/figures/scripts/pm03_rate_vs_flux.py` now draws two panels, (a) 0.20 m/s
Re 6000 (secondary) and (b) 0.27 m/s Re 8000 (primary), sharing one rate axis; the 62 kW/m² panel's
own Re 8000 points (digitised but not run) are left off panel (b) since no leg exists at that flux
and velocity. Zero label-overlap warnings from `sfplot.finish()`.

Evidence note the research repository extended with a "T3 at 0.27 m/s" section (in
PhdResearch, commit tracked separately from this worktree).
