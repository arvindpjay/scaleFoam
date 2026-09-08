# pm_anchor: the rebuilt Pääkkönen calibration anchor

Track M0 of the Pääkkönen match programme (ADR-094). Specification:
`the rebuilt-anchor specification` in the PhdResearch repository. Work order:
`IMPLEMENTATION-PLAN.md` beside this file. Run-by-run record: `PROGRESS.md`.

## Purpose

The calibration anchor as it stood since W-03t departs from Pääkkönen's test section on four counts,
established by the audit of 5 September 2026
(the research repository):

1. the inlet runs 0.127 m/s at a nominal Reynolds number of 6000, because the number was defined
   on twice the channel height where the test section's papers use a duct hydraulic diameter and report
   0.18 m/s at that label;
2. the heat flux covers the whole 215 mm bottom face while every mesh comment states
   "15 mm unheated inlet + 200 mm heated", against the test section's 200 mm plate preceded by a 540 mm
   approach;
3. the water carries the recipe's 5.95 mmol/kgw of carbonate closed to air, where the test section reports
   5.14 mmol/L at a measured pH of 8.1;
4. one wall is heated, where the test section carries cartridge heaters in both steel blocks.

Every agreement figure in the record — ADR-067's 0.315, ADR-086's 0.214 and 9.18 µm/day,
ADR-088's Reynolds ratios — was measured against that geometry. This case rebuilds the anchor on
the test section as its own papers describe it, and re-measures the absolute rate and the velocity
dependence on it for two parameter sets reported side by side.

## Geometry and mechanics

Fluid $0 \le y \le 0.019$ m over a 2 mm AISI 316L solid, both spanning $0 \le x \le 0.200$ m at
100 uniform axial cells, one cell in the span. The wall-normal distribution is held byte-identical
to the mesh study's level 2: three segments at fractions 0.35, 0.30, 0.35 with 30, 20, 30 cells
and expansions 50, 1, 0.02, giving $\Delta y_1 = 17.0824$ µm, $a_v = 1/\Delta y_1 = 58539.8$ 1/m
and a five-cell chemistry zone at `chemistryDepth` 114 µm.

The symmetry variant is the lower half of the channel, $0 \le y \le 0.0095$ m, with the top
boundary declared `symmetryPlane`. The wall segment is the same 6.65 mm at 30 cells and expansion
50, which on a 9.5 mm block is the fraction 0.700 exactly; the remaining 0.300 carries 3 uniform
cells. $\Delta y_1$ and $a_v$ therefore do not move between the two constructions, and the
represented channel is 19 mm heated on both walls, which is the test section's two opposed blocks.

The heat flux is 49.3 kW/m² on the whole outer face of the solid over the 200 mm, with every other
boundary adiabatic. The inlet carries the fully developed turbulent profile from a
streamwise-periodic precursor on the same wall-normal mesh, read by `fixedProfile` from the three
csv files in each case root, at a uniform 303 K, so the thermal layer starts at the plate's
leading edge. That is the test section's own condition: "the experiments are fully developed
hydrodynamically but developing thermally" (Pääkkönen et al. 2012, §2.1).

Everything else is level 2's: `kOmegaSST` with the low-Reynolds-number wall set, $Sc_t = 0.7$,
Strang splitting at `chemistryInterval` 1, the four-term Plummer and Busenberg calcite line of
`chemistry/phreeqc.dat`, transported excess hydrogen and oxygen, `temperatureDependentD true`,
frozen flow after the 5 s development phase, $\Delta t = 0.1$ s, zero gravity, the plain coupled
thermal interface with no deposit feedback, and reaction order 2.

## Water

`water/` holds the PHREEQC precursor and its results. The base water holds the test section's measured pH
of 8.10 and solves the carbonate by charge balance from the recipe's calcium, sodium and chloride,
which is the construction the test section's own authors used. The closed recipe and the open-air
equilibrium are bound legs at 0.18 m/s, so the water is priced by measurement in the same
campaign.

| key | construction | total C(4), mmol/kgw | pH | $SI_{calcite}$ | $\Omega$ |
|---|---|---|---|---|---|
| `base` | measured pH 8.10 held, carbonate by charge balance | 5.8611 | 8.1000 | 1.3098 | 20.406 |
| `closed` | recipe closed to air, pH by charge balance (level 2's water) | 5.9500 | 7.9401 | 1.1613 | 14.497 |
| `openair` | alkalinity held, equilibrated with CO₂(g) at $10^{-3.5}$ atm | 5.1335 | 8.9307 | 1.9750 | 94.397 |

Pääkkönen 2015 reports 5.14 mmol/L at a calculated pH of 8.16 against a measured 8.1. Its three
statements cannot hold together: its own printed bicarbonate and carbonate concentrations put the
pH at 8.90 through the second dissociation constant, and a solution genuinely at equilibrium with
air at pH 8.16 carries about 1.0 mmol/kgw of carbonate. The base water reproduces the measurement
by construction and the two bounds bracket it by a factor of 48 in
$\left(\Omega - 1\right)^2$.

The transported excess hydrogen and oxygen are read off PhreeqcRM's own initial equilibration by
`seed_excess.sh`, following `../w03t_reanchor_c`. For the closed recipe it returns 5.684 mol/m³,
reproducing that case's own 5.684 to four figures.

## How to run

```bash
source ~/scaleFoam-wt/pm-anchor/env.sh          # this worktree's own binary
cd cases/validation/paakkonen/pm_anchor
python3 precursor/make_precursors.py            # the eight inlet precursors
( cd precursor/oneside_v180 && ./Allrun )       # ... and the other seven
python3 precursor/extract_profiles.py           # the profile csv files
python3 water/reader_db.py && python3 water/run_precursor.py
python3 pm_generate.py --all                    # every run directory
./seed_excess.sh base                           # and closed, and openair
python3 pm_generate.py --all                    # again, with the seeds in place
./run_legs.sh d54_v018 d54_v024 d54_v029 d54_v035 flow_v018   # five at once
python3 flow_check.py                           # the chemistry-off check
python3 post.py                                 # results.csv and the summary
```

`run_legs.sh` starts each leg detached and records its process identifier in the case folder.
Progress is read by polling the case's own log. Five at once is the machine's limit at four
PhreeqcRM threads per run.

## Scripts

| file | what it does |
|---|---|
| `water/reader_db.py` | builds the standalone-reader copy of the project database |
| `water/run_precursor.py` | runs the water precursor, writes `precursor.out` and `compositions.csv` |
| `precursor/make_precursors.py` | writes the eight streamwise-periodic inlet cases |
| `precursor/extract_profiles.py` | turns each converged precursor into the three profile csv files |
| `pm_generate.py` | writes every run directory from the mesh study's level 2 |
| `seed_excess.sh` | reads the excess hydrogen and oxygen off PhreeqcRM's own equilibration |
| `run_legs.sh` | launches a batch detached, with process identifiers recorded |
| `flow_check.py` | the chemistry-off flow and heat check against the correlations and the declared bands |
| `post.py` | every leg's rate on both bases, the three wall-temperature bases, wall saturation ratio, calcium depletion and conservation |
| `fix_record_defects.py` | the value-free correction of the two record defects across the family |
| `note_tables.py` | renders the evidence note's results table from `results.csv` |
| `land_ar.py` | solves the next pre-exponential from a measured rate and elasticity |

## Results

Nineteen legs, all conserving every species to within 0.047 % over the run. The headline numbers:

| quantity | value |
|---|---|
| rate at 0.20 m/s, declared calibration | $1.590779\times10^{-7}$ kg/(m² s) CaCO₃, 0.118 of target |
| landed pre-exponential at $E_a$ 147.7 kJ/mol | $3.6914\times10^{14}$ mol/(m² s), matching to 0.22 % |
| target T2, rate(0.40)/rate(0.20), declared | 0.5177 |
| target T2, anchor-fitted at 147.7 kJ/mol | 0.1349 |
| target T2, measured | 0.054 |
| both walls heated, against one | $\times 1.0033$ |
| closed-recipe water, against the base | $\times 0.7707$ |
| open-air water, against the base | $\times 3.9770$ |
| reference leg against the mesh study's level 2 | $+0.000$ % |

Against the test section's own 95 % bounds, the declared calibration lands inside at three of the four
velocities and misses only the 6000 label; the anchor-fitted set lands outside at all four.

See `PROGRESS.md` for the run-by-run record and `results.csv` for the full table. The table in the
evidence note is rendered by `note_tables.py`. The figure is `pm02_rate_vs_velocity`, built by
`writing/figures/scripts/pm02_rate_vs_velocity.py` in the PhdResearch repository.

## Provenance

Every number carries its case, run directory, commit, metric window and wall-temperature basis in
`PROGRESS.md` and in `results.csv`. The rate is the slope of the plate-averaged areal deposit
between the endpoints of the 605 to 1205 s window, taken by `post.py`, which imports the readers
and the metric from `../m1a_mesh_study/post.py` so that the two families cannot drift apart.
