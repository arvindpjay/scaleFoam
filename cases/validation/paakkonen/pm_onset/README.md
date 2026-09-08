# `pm_onset`: the onset track's case family

Track M3 of the Pääkkönen match programme. Specification:
`the onset-shear specification`. Work order: `IMPLEMENTATION-PLAN.md` beside this file.
Evidence: the research repository.

## What is here

| file | what it does |
|---|---|
| `pmo_generate.py` | builds the onset legs from the ceiling ladder's generator, which builds them from the rebuilt anchor's. Every leg runs the test section's own 20 mm block, which is this family's one departure from the anchor and is argued in the file's own header and in section 10 of the specification |
| `calibrate_onset.py` | fits the gate's two constants and the shear exponent to the test section's measured induction times and writes `calibration.csv` |
| `calibration.csv` | every fit, every condition, the measured and predicted induction time and the residual as a factor |
| `IMPLEMENTATION-PLAN.md` | the work order, the graded checks and what each would catch |
| `PROGRESS.md` | every run with its PID, window and outcome |

## The conditions the calibration reads

The gate's law needs a wall temperature and a saturation ratio at each of the test section's measured
induction conditions, and those come from the solver rather than from the papers. Each row of
`calibrate_onset.py`'s condition table names the leg it came from, and a row that was interpolated
or scaled says so. The wall temperature is exactly linear in flux on the solver's own legs, to
four digits, which is what makes the scaling defensible.

## Running it

```
source /usr/lib/openfoam/openfoam2312/etc/bashrc
export PHREEQCRM_DIR=$HOME/scaleFoam/deps/PhreeqcRM/install
export FOAM_USER_APPBIN=$HOME/scaleFoam-wt/bin-pm-onset
python3 calibrate_onset.py
python3 pmo_generate.py --list
```

`pmo_generate.py` refuses to build a leg that asks for the fitted exponent until one is given with
`--p`, because a leg carrying an unstated exponent is a result nobody can trace.
