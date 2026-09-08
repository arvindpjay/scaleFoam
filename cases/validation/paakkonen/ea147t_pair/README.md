# ea147t_pair

The activation-energy test at $E_a = 147.7$ kJ/mol on the transported-excess
basis. Follow-up item F13 of `project/PROPOSAL-FOLLOWUP.md`; decisions ADR-067,
ADR-079, ADR-085, ADR-086.

## Purpose

The project's record holds two measurements of how far the coupled solver damps
the Reynolds dependence of the deposition rate relative to the rate law's own
exponential, and they disagree by a factor of four and a half. The earlier pair
`../ea147_re6000` and `../ea147_re12000` measured a damping of 5.22 at an
activation energy of 147,700 J/mol; the Reynolds pair inside
`../m1a_mesh_study` measured 1.18 at 54,000 J/mol. The two differ in the
activation energy and in the treatment of the water inventory at the same time:
the first ran with the ADR-018 reset active, a three-term calcite solubility
line and chemistry every tenth flow step, the second with transported excess
hydrogen and oxygen, the four-term line of ADR-073 and chemistry every flow
step. Neither number can be attributed to its cause while both differences are
in play.

This pair removes one of them. It runs 147,700 J/mol on the transported basis,
so its only difference from the mesh study's own Reynolds pair is the
activation energy and the pre-exponential that goes with it.

**What turns on the answer.** Contribution 3 of the September 2026 proposal
states that the transport closure is about four to five times too restrictive,
and that statement rests on the 5.22. If the damping at 147.7 kJ/mol on this
basis is near unity, the closure is close to transparent at both activation
energies and the disagreement between the two calibration sources is a
disagreement about temperature dependence, not about transport. If it is near
5, the damping is real and depends on where the rate law puts the operating
point.

## Configuration

Every setting is the mesh study's `level2` and `re12000_level2` setting apart
from the two named below, because the same code writes them: `ea147t_generate.py`
imports `../m1a_mesh_study/m1a_generate.py` and overrides the output directory,
$A_r$, $E_a$, the run list and two comment lines of the generated run script.
Nothing else is touched.

| | `re6000` | `re12000` |
|---|---|---|
| Reynolds number | 6000 | 12000 |
| Inlet velocity | 0.127 m/s | 0.2530 m/s |
| Inlet $k$, $\omega$ | 6.0e-5, 5.33 | 2.4e-4, 10.63 |
| Wall-normal cells | 30 / 20 / 30, $N_y = 80$ | the same |
| First cell $\Delta y_1$ | 17.0824 µm | the same |
| $a_v = 1/\Delta y_1$ | 58539.8 1/m | the same |
| $A_r$ | see Attempts | the final value of `re6000` |
| $E_a$ | 147,700 J/mol | 147,700 J/mol |
| $n$ | 2 | 2 |

Held across both, from the anchor: fluid 215 mm by 19 mm over a 2 mm stainless
substrate, heated over the whole 215 mm, one cell in the
span, axial mesh 100 uniform cells, solid 100 by 5; inlet 303 K, outer face of
the solid at a uniform $q'' = 49$ kW/m²; the fluid-solid interface the plain
`compressible::turbulentTemperatureCoupledBaffleMixed` condition with no
deposit-feedback term, as the whole anchor family runs it; `chemistryDepth`
114 µm, five cells per column; `kineticsWallOnly true`, so kinetics act on the
100 wall cells; `chemistryTemperature` at its default, so the rate law is handed
the temperature at the wall-adjacent fluid cell centre; $Sc_t = 0.7$,
`temperatureDependentD true`, `phreeqcThreads 1`; the four-term Plummer and
Busenberg calcite `-analytic` line of ADR-073, taken from the repository's
`chemistry/phreeqc.dat` at run time; transported `C_Hex` and `C_Oex` seeded at
5.754175400000 and 17.857484000000 mol/m³ from PhreeqcRM's own equilibration of
this case's `SOLUTION 1`, which is what makes this the transported basis and not
the reset basis; species convection `Gauss limitedLinear 1`; flow development
0 to 5 s at $\Delta t = 0.005$ s with SNIA, production 5 to 1205 s at
$\Delta t = 0.1$ s with Strang and `chemistryInterval 1`.

**The metric window is 605 to 1205 s** and the rate is the slope of the
plate-averaged areal deposit between its endpoints, not an integral divided by
elapsed time. `calciteMoles` carries the kinetic reactant's initial charge of
0.01 mol per litre of solution in the wall row, and on a 600 s window that
offset is several times the signal; a slope removes it exactly. This is
`../m1a_mesh_study/post.py`'s definition and this directory's `post.py` imports
it rather than restating it.

## How to run

    export FOAM_USER_APPBIN=$HOME/OpenFOAM/andam-v2312/platforms/linux64GccDPInt32Opt/bin
    export PATH=$FOAM_USER_APPBIN:$PATH

    python3 ea147t_generate.py --ar <A_r>          # writes re6000/ and re12000/
    ./run_case.sh re6000                           # or launched detached
    ./run_case.sh re12000
    python3 post.py                                # results.csv, ratio.csv

Detached, which is how they were actually run on the shared machine:

    setsid nohup nice -n 10 ./run_case.sh re6000 > re6000_run.log 2>&1 </dev/null & disown

`seed_excess.sh` regenerates the two transported-component seeds from scratch;
the values above are the mesh study's, produced from the same anchor and the
same water.

## Landing the pre-exponential

The pair has to sit on the same $Re = 6000$ operating point as the mesh study's
own pair, or the comparison would confound the activation energy with a change
of operating point. The target is that pair's $Re = 6000$ rate,
$2.8764\times10^{-7}$ kg/(m² s), and $A_r$ is the free parameter that lands it.

The first estimate is Arrhenius scaling of the mesh study's own
$A_r = 1.366$ mol/(m² s) at the rate law's temperature at $Re = 6000$,
$T = 355.75$ K:

$$A_r' = A_r \exp\left(\frac{147700 - 54000}{R\,T}\right) = 7.8322\times10^{13}.$$

That is the same construction the earlier reset-basis pair used, which scaled
from 48,000 J/mol and reached $5.9721\times10^{14}$.

| Attempt | $A_r$, mol/(m² s) | Rate on 605 to 1205 s, kg/(m² s) | µm/day | Against the target | Kept in |
|---|---|---|---|---|---|
| 1 | 7.8322e13 | 3.402295e-07 | 10.8472 | **+18.28 %** | `attempt1/` |
| 2 | 6.6216e13 | 3.199368e-07 | 10.2002 | **+11.23 %** | `attempt2/` |
| 3 | **4.9520e13** | **2.860742e-07** | **9.1206** | **-0.54 %** | in place |

**Attempt 2 was scaled as if the rate were linear in $A_r$** and came out at
11 % rather than the 0 % that assumption predicts. The two points give the local
slope directly:

$$\frac{\partial \ln \dot m_d}{\partial \ln A_r} = \frac{\ln(3.199368/3.402295)}{\ln(6.6216/7.8322)} = 0.366,$$

so a 15.5 % cut in $A_r$ bought a 6.0 % cut in the rate. Attempt 3 used that
slope and landed at $-0.54$ %, inside the $\pm 5$ % the procedure allows, and
$A_r = 4.9520\times10^{13}$ mol/(m² s) is the value both halves of the pair run.

**That elasticity is itself a measurement.** A rate that moved with $A_r$ one for
one would be under kinetic control; 0.366 says that at this operating point most
of a change in the intrinsic rate coefficient is absorbed by the near-wall
calcium the reaction removes. It is measured here at 147,700 J/mol and at
$A_r \sim 5\times10^{13}$, which is not the anchor's operating point, so it does
not replace the re-measurement of the anchor's own elasticity that ADR-086 owes.
It does show that the S-05 value of 0.217, measured on the superseded reset
basis, was not an artefact of the reset alone: strong sub-linearity survives on
the transported basis.

## Results

Both halves at $A_r = 4.9520\times10^{13}$ mol/(m² s), $E_a = 147{,}700$ J/mol.
Rates are slopes over 605 to 1205 s; temperatures are the wall-adjacent fluid
cell row at 1205 s, which is the field the rate law is handed.

| | `re6000` | `re12000` |
|---|---|---|
| Rate, kg/(m² s) | 2.860742e-07 | 1.665590e-08 |
| µm/day | 9.1206 | 0.5310 |
| Linearity max/min in the window | 1.000020 | 1.000074 |
| Wall $T$, plate mean | 81.889 °C | 60.818 °C |
| Wall $T$, plate maximum | 91.671 °C | 65.020 °C |
| Wall $T$, deposit-weighted mean | 88.497 °C | 63.616 °C |
| $\Omega$ at the wall, maximum | 19.690 | 19.006 |
| Deposit peak | 142.97 mm | 158.03 mm |
| Phase-2 wall clock | 1649 s | 1411 s |

**The wall temperature does not depend on the chemistry.** All three attempts
returned a plate-mean wall temperature of 81.889 °C and a maximum of 91.671 °C
at $Re = 6000$ despite $A_r$ changing by a third, and the maximum agrees to two
decimal places with the 91.67 °C ADR-086 records for the re-anchoring run at
54 kJ/mol. The interface is the plain coupled condition with no deposit-feedback
term and the deposit after 1205 s is a few tens of nanometres, so the thermal
field is set by the flow and the fixed heat flux alone. The temperatures below
are therefore properties of the two operating points, not of this pair's
calibration.

### The ratio

$$r_s = \frac{\dot m_d(Re\,12000)}{\dot m_d(Re\,6000)} = \frac{1.665590\times10^{-8}}{2.860742\times10^{-7}} = 0.05822.$$

The pure-Arrhenius reference is $r_A = \exp\left(-\frac{E_a}{R}\bigl(\frac{1}{T_{12000}} - \frac{1}{T_{6000}}\bigr)\right)$,
and because the wall temperature is a field over a hundred reacting cells rather
than one number, three summaries of it are reported. The plate mean is the
primary one; the other two bound it.

| Wall temperature summary | $T(6000)$ | $T(12000)$ | $r_A$ at 147.7 kJ/mol | $r_A$ at 54 kJ/mol | Damping $r_s/r_A$ |
|---|---|---|---|---|---|
| Plate mean (primary) | 81.889 °C | 60.818 °C | 0.04255 | 0.31530 | **1.368** |
| Deposit-weighted mean | 88.497 °C | 63.616 °C | 0.02653 | 0.26530 | 2.194 |
| Plate maximum | 91.671 °C | 65.020 °C | 0.02154 | 0.24584 | 2.702 |
| The 82.6 / 61.0 °C of ADR-085 | 82.600 °C | 61.000 °C | 0.03964 | 0.30722 | 1.469 |

The plate mean reproduces the ADR-085 temperatures to within 0.7 and 0.2 K and
its $r_A$ to within 7 %, so the earlier pair's reference was formed on the same
quantity and the two are comparable.

### Against the record

| Basis | $E_a$ | $r_s$ | $r_A$ | Damping |
|---|---|---|---|---|
| Pääkkönen Fig. 5, measured | — | **0.054** | — | — |
| Water-inventory reset (ADR-067) | 147.7 kJ/mol | 0.207 | 0.040 | 5.22 |
| Transported excess (ADR-085) | 54 kJ/mol | 0.361 | 0.307 | 1.18 |
| **Transported excess, this pair** | **147.7 kJ/mol** | **0.0582** | **0.0426** | **1.37** |

## Discussion

**The outcome is (a): the transport closure is close to transparent at 147.7
kJ/mol on this basis, and the disagreement is about temperature dependence.**
The solver returns 0.0582 against a measured 0.054, 8 % apart, where the same
activation energy on the reset basis returned 0.207, four times the measurement.
The damping is 1.37 on the primary temperature summary and 1.47 on the ADR-085
temperatures, against 5.22 on the reset basis. The factor of four between the
two damping measurements is the water inventory, not the activation energy.

**The "four to five times too restrictive" statement of ADR-067 does not
survive.** It was measured on a basis where the reset stripped the wall row of
calcium faster than the flow replenished it, which suppresses the high-$Re$ half
of the pair by more than the low-$Re$ half and inflates $r_s$; on the
transported basis the same test returns a closure that is within 40 % of the
kinetic response. Contribution 3 of the September 2026 proposal rests on that
statement and is restated rather than withdrawn: what the pair now shows is that
the model reproduces the source's Reynolds dependence when it is given the
source's own apparent activation energy, and does not when it is given Turner
and Smith's.

**The two calibration sources disagree about temperature dependence, and the
ADR-065 split cannot straddle them.** Turner and Smith's effective 54 kJ/mol
gives $r_s = 0.361$ against a measured 0.054, six and a half times too flat, and
that gap is not something a transport closure can close: pure Arrhenius at
54 kJ/mol is already 0.307, so even a closure with no damping at all would land
near 0.31. Pääkkönen's own apparent 147.7 kJ/mol reaches the measurement. Taking
$E_a$ from one source and $A_r$ from the other, as ADR-065 does, therefore
cannot reproduce the second source's Reynolds dependence by construction, and
that is a property of the split rather than a defect of the solver.

**What this does not settle.** The damping is not a constant of the closure. It
is 1.18 at 54 kJ/mol and 1.37 at 147.7 kJ/mol on the same basis, so it grows
with the activation energy, and it is reported here at one operating point on
one mesh. $A_r$ was refit by a factor of $3.6\times10^{13}$ to hold the
$Re = 6000$ rate, which moves the balance between kinetic and transport control;
the measured elasticity of 0.366 says that balance is not far from the anchor's
own. Whether the residual 1.37 is closure error or the reported temperature
summary is not decided here: the deposit-weighted mean gives 2.19 and the plate
maximum 2.70, and choosing among them needs a statement of what temperature the
comparison is meant to be at rather than another run. Nothing here bears on
whether 147.7 kJ/mol is a defensible intrinsic activation energy; it is not, and
production stays at the ADR-065 value.

## Status

Date 2026-09-03. Branch `ea147t-pair` of `~/scaleFoam`, cut from master
`3b834dc`. Solver: the shared build at
`$HOME/OpenFOAM/andam-v2312/platforms/linux64GccDPInt32Opt/bin/scaleFoam`, built
2 September 22:24 from master `6215c78`; `src/` is unchanged between `6215c78`
and `3b834dc`, so the binary is current for this branch. Not rebuilt for this
work and no source change was needed.

Three $Re = 6000$ runs and one $Re = 12000$ run, each 1205 s of simulated time,
phase-2 wall clock 1737, 1713, 1649 and 1411 s on a shared twenty-core machine
running two cases at a time.

## Provenance

- Cases generated by `ea147t_generate.py`, which imports
  `../m1a_mesh_study/m1a_generate.py` and overrides the output directory, $A_r$,
  $E_a$, the run list and two comment lines of the run script. Every other
  dictionary is written by the mesh study's own code from the anchor case
  `../w03t_matched_window`.
- Rates, temperatures and ratios: `post.py`, which imports the mesh study's
  readers and its 605 to 1205 s slope. Writes `results.csv`, `ratio.csv` and
  `post.out`.
- Attempts 1 and 2: `attempt1/` and `attempt2/` hold each run's two solver logs,
  its `allrun.out`, the `w03_fouling.pqi` and `Allrun` it ran with, its
  `postProcessing` output and the `post.py` reading of it.
- The comparison values 0.054, 0.207, 0.040, 0.361, 0.307 and the wall
  temperatures 82.6 and 61.0 °C: `../ea147_re6000/README.md`,
  `../ea147_re12000/README.md` and the ADR-085 note in `project/DECISIONS.md` of
  the research repository.
- The mesh study's own $Re = 6000$ target of $2.8764\times10^{-7}$ kg/(m² s):
  `../m1a_mesh_study/results.csv`, run `level2`.
