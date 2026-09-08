# pm_ceiling: the wall-shear factor, the ceiling ladder and the landing on the series

Track M4 of the Pääkkönen match programme (ADR-094). Specifications:
`the shear-factor specification` and `the rebuilt-anchor specification` in the
PhdResearch repository. Work order: `IMPLEMENTATION-PLAN.md` beside this file. Run-by-run record:
`PROGRESS.md`. Evidence note: the research repository.

## Purpose

Track M0 rebuilt the calibration anchor on the test section's own geometry, velocities and water, and left
two numbers on the table.

**The level.** At 0.20 m/s and 49.3 kW/m² the declared calibration returns 0.118 of the measured
deposition rate.

**The shape, target T2.** Pääkkönen 2016 Fig. 5's 50 kW/m² panel falls from 7.40 to
0.40 × 10⁻⁶ kg/(m² s) between 0.20 and 0.40 m/s, a ratio of 0.0541. The solver returns 0.518 on the
declared calibration and 0.135 on the anchor-fitted one, and the plate-mean wall temperature falls
only 14.67 K across that span, so no admissible activation energy closes the gap on it.

This family answers three questions.

1. **Does the term Pääkkönen's own rate law carries close the shape?** His 2015 Eq. (14) and 2016
   Eq. (14) multiply the surface-integration rate by a residence time $\mu_l/(\rho_l V^2)$, and
   since $\rho_l V^2 = \tau_w$ exactly, that factor is $\mu_l/\tau_w$. Batch A runs it at his own
   exponent, which adds no fitted parameter; batch B sweeps the exponent.
2. **How much of the shortfall in the level is a modelling choice?** Batch C is a ladder of nine
   single-lever legs at the anchor condition, each moving one numerical or constitutive setting and
   nothing else.
3. **Where does the pre-exponential sit when it is landed on the part of the series that is
   internally consistent?** The matrix track found every Reynolds-6000 point of Fig. 5 sitting three
   to four times above the test section's own Fig. 8 resistance slope at 0.20 m/s and 55 kW/m², while the
   0.27 m/s column and the 2012 Fig. 9 points agree with one another. Batch D therefore treats the
   0.20 m/s column as suspect and lands the anchor-fitted pre-exponential on 0.27, 0.33 and
   0.40 m/s, once without the factor and once with it.

## What a leg is

Every leg is one of track M0's legs with the single change its row names and nothing else.
`pmc_generate.py` imports `../pm_anchor/pm_generate.py` and redirects its output here, so the
geometry, the water, the precursor profiles, the mechanics and the derivation
$a_v = 1/\Delta y_1$ from the leg's own mesh all come from M0's generator. All legs run 1,205 s
with the rate taken as the slope of the plate-averaged areal deposit on the 605 to 1,205 s window,
base water at the measured pH of 8.10, one heated wall, and Kern–Seaton removal at zero.

## The batches

| batch | legs | condition | what it moves |
|---|---|---|---|
| A | 8 | 0.20, 0.27, 0.33, 0.40 m/s at 49.3 kW/m² | the shear factor at $m = 1$ on both parameter sets |
| B | 4 | 0.40 m/s, and the worked example at 57.6 kW/m² | the exponent at 0.5 and 1.87, and the 2012 Table 1 condition |
| C | 10 | 0.20 m/s at 49.3 kW/m², factor off | one ceiling lever per leg |
| D | 16 | 0.27 to 0.40 m/s, and three fluxes at 0.27 m/s | the pre-exponential landed on the series |

The ceiling levers are `chemistryDepth` at one and at three first cells; the turbulent Schmidt
number at 0.5, 0.9 and 1.0 against the family's 0.7; the wall-normal mesh at the mesh study's
level 3 with its own precursor; the three-term Ellis (1959) calcite solubility line in place of the
four-term Plummer and Busenberg (1982) regression of ADR-073; `temperatureDependentD false`; and a
20 mm substrate, the test section's own block thickness, in place of the family's 2 mm.

**RNG $k$-$\varepsilon$ is absent by decision.** OpenFOAM v2312 ships the model with
high-Reynolds-number wall functions only, and this mesh resolves the wall to $y^+ \approx 0.28$, so
those wall functions would sit inside the viscous sublayer and the leg would measure the wall
treatment.

## The declared reference wall shear

$\tau_{ref} = 0.17416$ Pa on every leg that carries the factor, the plate-mean wall shear stress of
M0's 0.20 m/s chemistry-off flow check on the rebuilt mesh (`../pm_anchor/results.csv`,
`tau_w_mean` of `d54_v020`, 0.1741593823918317 Pa). Holding it fixed makes the factor one at
0.20 m/s, so the pre-exponential keeps its calibrated meaning there and the factor changes only the
other legs.

## Files

| file | what it does |
|---|---|
| `pmc_generate.py` | builds a leg from M0's generator plus the one lever its row names; `--custom` builds a single batch-D leg |
| `post.py` | reads every leg through M0's own reader and prints the batch A to D tables, then writes `results.csv` |
| `land_d.py` | reads a three-leg series, reports the ratios and the geometric mean, and solves the next pre-exponential on the locally measured elasticity |
| `build_target_table_D.py` | writes `target_table_D.csv` in the matrix track's own column format |
| `sherwood_check.py` | the mass-transfer coefficient the model delivers at the wall, set beside two duct correlations and beside the pure-diffusion ceiling, from the base legs alone |
| `regime_map.py` | every measured Pääkkönen point as a share of that ceiling; writes `regime_map.csv` |
| `d_legs.csv` | the batch-D roster, written by the generator as each leg is built |
| `precursor/` | the level-3 inlet precursor, built by driving M0's own precursor builder with one extra configuration |
| `IMPLEMENTATION-PLAN.md` | the work order |
| `PROGRESS.md` | the run-by-run record |

## Running

```bash
source /usr/lib/openfoam/openfoam2312/etc/bashrc
export PHREEQCRM_DIR=$HOME/scaleFoam/deps/PhreeqcRM/install
export FOAM_USER_APPBIN=$HOME/scaleFoam-wt/pm-ceiling/bin
export PATH=$FOAM_USER_APPBIN:$PATH
export LD_LIBRARY_PATH=$PHREEQCRM_DIR/lib:$LD_LIBRARY_PATH

python3 pmc_generate.py --batch A B C
cd sf_d54_v020 && ./Allrun            # about 55 minutes on four threads
cd .. && python3 post.py              # every table, and results.csv
```

Three legs at a time is the budget this track ran under. Each leg detaches with
`setsid nohup ./Allrun > allrun.out 2>&1 < /dev/null &`, and two OpenFOAM cases must never be
generated concurrently from one script, because `splitMeshRegions` writes region fields through a
shared path and the second case loses them.

## Figures

`writing/figures/scripts/pm05_ceiling_ladder.py` draws the ladder as a rate ratio to the base leg;
`writing/figures/scripts/pm06_shear_factor.py` draws the velocity dependence against Fig. 5's
50 kW/m² panel for both calibrations with and without the factor and for the two batch-D landings;
`writing/figures/scripts/pm11_regime_map.py` draws every measured Pääkkönen point as a share of the
transport ceiling, against wall temperature and against wall shear. All three read `results.csv` or
`regime_map.csv` through the `SCALEFOAM_CASES` environment variable and write to
`writing/figures/out/`.

## The transport ceiling

`sherwood_check.py` and `regime_map.py` need `phreeqpython` and read the family's own reader
database (`../pm_anchor/water/phreeqc_reader.dat`, the four-term calcite line of ADR-073). Neither
runs the solver: the first reads track M0's four base legs and this family's batch E legs, and the
second reads the digitised measurement files under `writing/figures/data/`. Run them from this
directory:

```bash
python3 sherwood_check.py      # the coefficient, the correlations and the ceiling
python3 regime_map.py          # regime_map.csv, 35 measured points and their shares
```
