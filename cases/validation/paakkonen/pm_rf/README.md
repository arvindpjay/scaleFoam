# pm_rf: the fouling resistance against time, with the deposit's own resistance

Track M1 of the Pääkkönen match programme (ADR-094). Work order:
`IMPLEMENTATION-PLAN.md` beside this file. Run-by-run record: `PROGRESS.md`.
Geometry, mesh, water and numerics: `the rebuilt-anchor specification` in the
PhdResearch repository. Evidence note: the research repository.

## Purpose

Every anchor number the record carries is a deposition rate read over a 600 s window on a clean
plate. Pääkkönen's test section never measures that. It measures a fouling resistance against time, over
hours, from a thermocouple 2 mm inside the steel block, and the mass rates its papers quote are
derived from that curve through a declared layer conductivity. This case puts the solver on the
test section's own measurand.

The condition is the 2015 worked example, which is the same run as 2012 Fig. 6 and carries a
replicate, a linear fit and 95 % precision bounds: 0.267 m/s, 57.6 kW/m², bulk inlet 30 °C, a
35 min induction period excluded and 267 min of linear growth after it.

## What is different from the anchor family

One thing: the deposit's own thermal resistance is switched on. Everything else — the 19 mm
channel over 2 mm of AISI 316L, the 200 mm plate, the fully developed inlet profile from the
precursor, the base water at the test section's measured pH, `kOmegaSST` with the low-Reynolds-number wall
set, $Sc_t = 0.7$, `chemistryDepth` 114 µm, Strang splitting with chemistry every flow step,
transported excess hydrogen and oxygen, `temperatureDependentD true`, the four-term calcite line,
reaction order 2, frozen flow after the 5 s development phase and zero gravity — is the M0
velocity legs' configuration.

**The interface** is `scaleResistanceCoupledMixed` on both sides of the conjugate patch, the
corrected condition of ADR-081 and programme row A-12, verified by
`cases/verification/v14_thermal_feedback` (7/7 PASS, two-sided patch heat rates agreeing to
$6\times10^{-5}$ %). The deposit's resistance is placed on the neighbour conductance of each side,
so both sides carry $R_{own} + R_{scale} + R_{nbr}$ and the deposit is counted once.

**The deposit basis** is the porous basis of ADR-081 at the layer properties Pääkkönen 2015
§4.1.1 measured, set in `constant/fluid/speciesProperties` and repeated in the two patch
dictionaries:

| key | value |
|---|---|
| `depositPorosity` | 0.93 |
| `kappaWater` | 0.66 W/(m K) |
| `kappaScale` | 5.0885714 W/(m K), the solid phase |
| `molarVolume` | 36.93e-6 m³/mol, calcite |

The parallel law returns $\lambda_{eff} = 0.93\times0.66 + 0.07\times5.0885714 = 0.9700$ W/(m K),
which is the paper's own layer conductivity, and $V_m/(1-\varepsilon) = 5.2757\times10^{-4}$ m³/mol,
so `scaleThickness` is the thickness of the wet layer. The solver's own banner states the basis in
every log, including the resistance per deposited mass, $5.4342\times10^{-3}$ m⁴K/(W kg).

`kappaScale` is quoted to eight significant figures because `changeDictionary` rewrites the patch
dictionaries at the case's `writePrecision` of 8; at ten figures the value reached the boundary
condition truncated and its own agreement check fired on the truncation.

## The three routes to the fouling resistance

Pääkkönen 2012 Eq. 5 defines $R_f = \left(T_w(t) - T_w(t_0)\right)/q''$. The run supplies the
interface temperature on both sides of the deposit and the deposit's own thickness, so the same
quantity is formed three ways:

1. **fluid side**, the deposit-water surface;
2. **solid side**, the metal face under the deposit;
3. **thickness**, $\delta_{wet}/\lambda_{eff}$.

Under a fixed heat flux with fixed hydrodynamics the water-side surface temperature is set by the
fluid resistance and the flux, neither of which the deposit changes, so route 1 stays near zero
and the deposit's resistance raises the metal side instead. That is V-14's finding in one
dimension, and it is the physical reason routes 1 and 2 differ. **Route 2 minus route 1 is the
deposit's own temperature drop and has to equal route 3**, which is this case's interface check.
The test section's thermocouple sits inside the block, so **route 2 is the route the measurement is
compared on**.

## The runs

| run | $U$, m/s | $q''$, kW/m² | $E_a$, J/mol | $A_r$, mol/(m² s) | endTime, s |
|---|---|---|---|---|---|
| `rf54_v027_q576` | 0.27 | 57.6 | 54000 | 1.366 | 18005 |
| `rf147_v027_q576` | 0.27 | 57.6 | 147700 | $3.6914\times10^{14}$ | 5004 |

$A_r = 3.6914\times10^{14}$ is M0's landed value at 147.7 kJ/mol (`../pm_anchor/PROGRESS.md`,
`8e294ab`). The velocity is 0.27 m/s, P2012's own listed set point and the velocity the whole M0
and M2 family carries at the test section's 8000 label; the worked example's 0.267 m/s is 1.1 % below it,
inside the test section's own $\pm10$ % velocity uncertainty.

## How to run

```bash
export FOAM_USER_APPBIN=$HOME/scaleFoam-wt/pm-rf/bin      # this worktree's own binary
export PATH=$FOAM_USER_APPBIN:$PATH
cd ../pm_anchor
python3 pm_generate.py --name rf54_v027_q576 --velocity 0.27 --flux 57600 \
        --ea 54000 --ar 1.366 --endtime 18005 --feedback on --outdir ../pm_rf
cd ../pm_rf/rf54_v027_q576
setsid nohup ./Allrun > allrun.out 2>&1 < /dev/null & disown
cd .. && python3 rf_history.py
```

`rf_history.py` writes `<run>/rf_history.csv` and prints the comparison against the measured
values. The figure is `pm01_rf_history`, drawn by
`writing/figures/scripts/pm01_rf_history.py` in the PhdResearch repository.

## Results

Both runs reached `endTime` in a single execution, no restart. On the solid (metal) side, the
route the test section's thermocouple is compared on, the fouling-resistance slope over the paper's own
fitting window is $7.9750\times10^{-10}$ m²K/(W s) for the declared set and
$6.5214\times10^{-10}$ for the anchor-fitted set, against the measured
$5.24\times10^{-9}\pm7.06\times10^{-10}$ (95 %) — ratios 0.1522 and 0.1245, both outside the
$\pm13.5$ % band. This is the same shortfall the mass rate already carries at this condition
(0.1441 to 0.1438 of the worked example's target); a hour-by-hour check
(`stage_of_growth.py`) finds the rate declines only 0.45 % over 5 h (declared) and 0.09 % over
1.38 h (anchor-fitted) from its own first-600-s value, so the stage of growth is not the reason
either set misses the target. See `PROGRESS.md` for the run-by-run record and
the research repository for every number with its case, commit, window and basis.

## Provenance

The rate is the slope of the plate-averaged areal deposit from the `calciteIntegral` function
object and the plate area, exactly as `../pm_anchor/post.py` takes it, so the 605 to 1205 s figure
is directly comparable with every M0 and M2 leg. The resistance is the interface temperature rise
divided by the imposed flux, sampled every 50 s by the function objects and interpolated to the
window endpoints, which `rf_history.py` states wherever it does so.
