# V-18 Q3: what the H2O inventory reset costs the calibration anchor

## Purpose

Q2 measured the drift in a case built to isolate it: no flow, no diffusion, no
reaction. The question this case answers is what the same mechanism does to a
case that matters, `cases/validation/paakkonen/w03t_matched_window`, where an
unheated inlet continually replaces the water at the wall and the deposition
rate is the number the calibration rests on. The architecture review records
the anchor family's inventory as stationary over 24 h, which is often read as
evidence that nothing is wrong; this case shows why that reading does not
follow, and measures what is actually happening.

## Configuration

**Base state.** `base/` is a copy of
`cases/validation/paakkonen/w03t_matched_window` at its latest written time,
$t = 18005.000000018485$ s, together with its `constant/` and `system/`.
Nothing in that case is modified. Mesh 100 by 80, first cell 17.08 µm, $Re$
6000 at 0.127 m/s, $q'' = 49$ kW/m², `kOmegaSST`, `chemistryLayers 5` (500
chemistry cells of 8000), `kineticsWallOnly true` (100 kinetic cells),
`-parms 1.366 48000 2 58548`, `Sct 0.7`, `temperatureDependentD true`,
`phreeqcThreads 4`, plain coupled interface temperature. The SOLUTION in
`w03_fouling.pqi` is at 30.0 °C; the wall row at the restart is at 92.35 °C
(`base/../log.scaleFoam.phase2`, last `T range` line), so the mismatch that
drives the drift is 62 K.

**The window.** Each leg restarts from that state with `startFrom latestTime`,
`frozenFlow true`, $\Delta t = 0.1$ s, `chemistryInterval 10`, and runs a
further 100 s, which is 100 chemistry calls of 1 s each. Fields are written
every 20 s.

**The legs.**

| leg | `waterInventoryReset` | binary |
|---|---|---|
| `on` | true, the behaviour of every case before V-18 | `phreeqcRebalanceFraction 0` |
| `off` | false, the water inventory carries forward | `phreeqcRebalanceFraction 0` |
| `rep_a`, `rep_b` | true | PhreeqcRM's default rebalance fraction 0.5 |

`rep_a` and `rep_b` are two runs of one configuration, to measure the anchor
family's own run-to-run spread at four threads on the binary S-05's claim was
made about.

## How to run

```bash
source /usr/lib/openfoam/openfoam2312/etc/bashrc
cd cases/verification/v18_reproducibility_and_drift/q3_anchor
SOLVER=<binary> SOLVER_PRE=<binary before the rebalance change> ./Allrun
```

`post.py` writes `q3_results.txt`; `plot.py` writes `v18_q3_anchor.png` and
`.pdf`. `base/` is not committed; recreate it by copying the anchor case's
`constant`, `system` and latest time directory.

## Results

All numbers from `q3_results.txt`.

**The wall row after 100 chemistry calls**, averaged over the 100 axial
positions of the wall-adjacent row.

| field | reset on | reset off | on over off |
|---|---|---|---|
| `C_Ca` /mol m⁻³ | 2.4481583 | 2.5872819 | $-5.38$ % |
| `C_C4` /mol m⁻³ | 4.8368931 | 5.2441804 | $-7.77$ % |
| $\Omega$ | 5.6109571 | 6.0785782 | $-7.69$ % |
| `SI_calcite` | 0.73737363 | 0.77556969 | $-4.93$ % |
| `precipitationRate` /mol m⁻³ s⁻¹ | 0.24820511 | 0.39418446 | $-37.03$ % |
| `scaleThickness` /m | $2.8339642\times10^{-6}$ | $2.8427221\times10^{-6}$ | $-0.31$ % |
| $T$ /K | 355.03957 | 355.03957 | 0 |

**Deposition rate over the window**, from the wall-row average thickness.

| leg | $\delta$ at 18005 s /m | $\delta$ at 18105 s /m | rate /µm day⁻¹ |
|---|---|---|---|
| `on` | $2.8172307\times10^{-6}$ | $2.8339642\times10^{-6}$ | 14.4578 |
| `off` | $2.8172307\times10^{-6}$ | $2.8427221\times10^{-6}$ | 22.0246 |

Ratio off over on: **1.5234**.

**Wall-normal profile of calcium through the chemistry zone**, each row the
average of its 100 axial cells.

| row | $y$ /µm | reset on /mol m⁻³ | reset off /mol m⁻³ | on over off |
|---|---|---|---|---|
| 1 | 8.541 | 2.4481583 | 2.5872819 | 0.946228 |
| 2 | 26.857 | 2.7086154 | 2.9953698 | 0.904267 |
| 3 | 47.818 | 2.7484982 | 3.0263486 | 0.908190 |
| 4 | 71.806 | 2.8122214 | 3.0745368 | 0.914681 |
| 5 | 99.259 | 2.8996170 | 3.1361175 | 0.924588 |
| 6 | 130.676 | 3.0657631 | 3.2045678 | 0.956685 |
| 7 | 166.631 | 3.1769773 | 3.2718695 | 0.970998 |
| 8 | 207.778 | 3.2734429 | 3.3279829 | 0.983612 |

Rows 1 to 5 are the chemistry zone; rows 6 to 8 lie outside it and are
depressed only by diffusion out of the zone.

**Run-to-run spread of the anchor at four threads**, from
`../q1_threading/compare.py` on the two repeat legs: `leg_rep_a` against
`leg_rep_b`, 148 files compared, **148 byte-identical**. Both are also
byte-identical to `leg_on`, which ran the same configuration with the partition
frozen.

![V-18 Q3](v18_q3_anchor.png)

## Discussion

**Why the conservation check could not see this.** The anchor's own
`conservationCheck_fluid.dat` gives the domain totals as
$1.38656\times10^{-5}$ mol of calcium at $t = 6$ s and
$1.38657\times10^{-5}$ mol at $t = 18005$ s, a change of $+0.0005$ %, or
$+3.0\times10^{-8}$ % per chemistry call; carbon changes $+0.064$ % over the
run, $+3.5\times10^{-6}$ % per call. The file is constant to all eight printed
digits from about $t = 1000$ s onward. That is a genuine steady state and it is
also uninformative: the domain has a fixed inlet composition and an outlet, so
at steady state inflow minus outflow equals whatever is being lost inside, and
the total is stationary for **any** loss rate. A whole-domain inventory sum
cannot detect a distributed sink in a flow-through case. What the sink does
show up in is the level of the near-wall concentration, which is what the two
legs above differ in.

**What the drift costs.** The wall row sits 5.4 % lower in calcium and 7.7 %
lower in $\Omega$ with the reset on. Because the rate law is
$(\Omega - 1)^2$, a 7.7 % depression in $\Omega$ is a larger depression in the
rate: 37.0 % measured in `precipitationRate` and a factor 1.523 in the
deposition rate over the window.

**This is a lower bound, and why.** The `off` leg starts from a state produced
by 18 005 s of running *with* the reset, so its near-wall profile is still
relaxing upward at the end of the 100 s window and has not reached the
steady state it would settle at. A run started clean under `off` would sit
higher still. The 1.523 should therefore be read as "at least".

**What it bears on.** ADR-067 records that the transport closure damps the rate
by a factor of about 5.22 relative to a pure Arrhenius response, and concludes
that the closure is 4 to 5 times too restrictive. The mechanism measured here
is a second, entirely numerical, depression of the near-wall driving force that
acts in the same direction and was inside every number that argument was built
from. It does not account for a factor of 5 on its own, and this case does not
show that it does. It does mean the anchor's calibrated $A_r$ was fitted
against a wall concentration that the solver had depressed, and any restatement
of that argument has to be made on runs with the mechanism removed.

**Threading at the anchor.** Two runs of the anchor at four threads on the
binary carrying PhreeqcRM's default rebalancing are byte-identical over this
window, and identical to the frozen-partition run. S-05's conclusion therefore
happens to hold for its own case family, even though its method (four
log-printed maxima, one time, one run per thread count) could not have
established it. It does not transfer to V-08, where the same comparison finds
differences up to $7.4\times10^{-4}$ of the field range (Q1). The difference
between the two cases is how much of the mesh carries kinetics: 100 of 8000
cells at the anchor against 1000 of 1000 in V-08.

## Status

| # | Acceptance criterion | Measured | |
|---|---|---|---|
| 1 | say whether the anchor's inventory bounds the drift | $+3.0\times10^{-8}$ % per call in calcium, stationary, and uninformative about a distributed sink in a flow-through case | PASS |
| 2 | measure what the reset costs the anchor's near-wall state | $-5.38$ % in wall calcium, $-7.69$ % in $\Omega$ after 100 calls | PASS |
| 3 | measure what it costs the deposition rate | 14.4578 against 22.0246 µm/day, factor 1.5234, a lower bound | PASS |
| 4 | measure the anchor's own run-to-run spread at four threads | 148 of 148 files byte-identical | PASS |

Date 2026-09-02. Branch `v18-reproducibility-drift`; solver commit `6942984`,
built from master `c05a2bc`.

## Provenance

- `q3_results.txt` from `post.py`, from the time directories under `leg_*/`.
- `v18_q3_anchor.png` and `.pdf` from `plot.py`.
- The inventory figures are computed from
  `cases/validation/paakkonen/w03t_matched_window/conservationCheck_fluid.dat`,
  first and last rows.
- The wall temperature at the restart is the last `T range` line of
  `cases/validation/paakkonen/w03t_matched_window/log.scaleFoam.phase2`.
- The byte comparison of `leg_rep_a` against `leg_rep_b` is
  `../q1_threading/compare.py`.
