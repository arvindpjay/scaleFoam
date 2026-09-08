# Front migration, part C: run log

Case `cases/validation/annular/run4`, branch `f17c-annular-porous`, built from
scaleFoam master `1572588` into the branch's own `bin/`. No solver source file
changed. Specification: the research repository.

Appended after every run, in order.

---

## 2026-09-02, C-V2: the inlet fix is a null change without buoyancy

`clean_graetz_ffp`, identical to A-16's `clean_graetz` except for
`fixedFluxPressure` on the inlet `p_rgh`. Gravity off, `rhoConst`, $A_r = 0$,
steady at $t = 1230$ s.

| Quantity | `clean_graetz` (A-16, `zeroGradient`) | `clean_graetz_ffp` (`fixedFluxPressure`) |
|---|---|---|
| Inlet flux $-\sum\phi$ | $1.7329\times10^{-4}$ kg/s (99.8 % of nominal) | $1.733654\times10^{-4}$ kg/s (99.87 %) |
| V1 energy balance | $-0.722$ % | $-0.722$ % |
| V2 $Nu_{fd}$ over 51 stations | 5.488 | 5.488 |
| $h$ over the developed region | 887.7 W/(m² K) | 887.7 W/(m² K) |
| $T_b$ rise | 52.349 K | 52.349 K |

Every reduced number is identical to the digits `post.py` prints. **C-V2 PASS.**
Source: `log.allrun.clean_ffp`, and `post.py` run against `clean_graetz_ffp`.

## 2026-09-02, C-V1: the inlet fix with gravity on, and a correction to its reference

`al_freeflow`, aluminium, porosity 0.93, `fixedFluxPressure` on the inlet
`p_rgh`, at the end of the 300 s development phase with the flow solved.

| Reference | Value | Measured $-\sum\phi$ as a fraction |
|---|---|---|
| $\rho_0 u A$, $\rho_0 = 990.5$ kg/m³ at the 44 °C reference (A-16's reference) | $1.735857\times10^{-4}$ kg/s | 101.068 % |
| $\rho(T_{in}) u A$, $\rho_{in} = 1002.3464$ kg/m³ | $1.756617\times10^{-4}$ kg/s | **99.873 %** |

The inlet velocity is prescribed, so the mass flux the boundary carries is the
inlet density times $uA$. The solver's own `rho` on the inlet patch is
1002.3464 kg/m³, which is exactly $\rho_0\left(1-\beta\left(T_{in}-T_0\right)\right)$
for the Boussinesq state at 18 °C, so the 1.196 per cent offset between the two
references is the density difference and not a flux error. **C-V1 PASS at
$-0.13$ %** on the correct reference. Both numbers are printed by
`inlet_flux.py` so that neither can be quoted without the other. A-16's 87.1 %
and 69.9 % were quoted against $\rho_0 u A$ and read 86.1 % and 69.1 % against
$\rho(T_{in}) u A$; the defect and the fix are unaffected.

Source: `log.allrun.freeflow`, `al_freeflow/300/fluid/{phi,rho}`.

## 2026-09-02, C-F: the free-flow confirmatory run, at 300 s

With the flow solved and the inlet flux now correct, the reconstructed axial
velocity at the end of the development phase spans $-0.4594$ to $+0.5492$ m/s
against a bulk of 0.033 m/s. The global enthalpy balance on the two open
patches carries 24.30 W out against 38.19 W in, $-36.4$ %, so the domain is
still storing enthalpy at 300 s. The same balance closes to $-0.02$ % on
`clean_graetz_ffp`, which is what validates the reduction. Phase 2 continues
with `frozenFlow false` and the macro-step off to 7500 s, that is 2.00 h of
clock.

## 2026-09-02, carried from track A: the macro-step's first step after a face opens

Track A found that the fouling macro-step takes its first step after a face's
rate law switches on using the rate field from **before** the switch, which for
a face held shut by the onset gate is a stale zero. Each face that opens can
therefore lose up to one macro-step of deposition. The loss is bounded by the
macro-step's own thickness criterion, `maxDeltaScale`, which is
$5\times10^{-6}$ m on the declared basis in every part-C run, so **no face can
lose more than 5 µm**. It is one macro-step per face, not per write, and it does
not accumulate.

Against the part-C thicknesses this is small: 5 µm is 1.0 per cent of a 490 µm
layer and 3.7 per cent of a 134 µm one. Against the front positions it is
smaller still, because a face that has just opened carries a thickness near zero
and the deposit edge is defined on a fraction of the current peak. The bound is
restated beside every thickness and front number in the README. The fix is a
separate follow-up and no part-C run is repeated for it.

## 2026-09-02, the runs

`al_porous` launched 21:29 alongside the free-flow run, which the workstation
had room for at four threads each; `steel_porous` chained behind the free-flow
run by `run_partC_chain.sh`.

## 2026-09-02, C-F: the free-flow confirmatory run, finished

`al_freeflow`, aluminium, porosity 0.93, inlet fixed, `frozenFlow false` and
the macro-step off, so the clock is real time. 300 s of development then 7200 s
of solved flow, that is **2.00 h of fouling clock in 10 433 s of wall clock**
(1.45 times real time). The end time was cut from the 14 700 s the script
defaults to down to 7500 s against the wall-clock budget; that is stated rather
than hidden, and the answer below is stationary from the first write.

| Quantity | Result |
|---|---|
| Inlet flux | 99.873 % of $\rho(T_{in})uA$, C-V1 **PASS** |
| Reconstructed axial velocity, final | $-0.6847$ to $+0.5758$ m/s against a bulk of 0.033 m/s |
| The same, across all 25 writes | between $-0.685$ and $+0.576$ m/s, with no trend |
| Global enthalpy balance on the open patches | $-27$ to $-73$ %, ending at $-45.55$ %; never closes |
| Position of the flux peak, successive writes | 0.003, 0.128, 0.003, 0.003, 0.003, 0.003, 0.992, 0.003, 0.671, 0.003, 0.003, 0.003, 0.003, 0.427, 0.997, 0.992, 0.095, 0.003, 0.139, 0.617, 0.084, 0.003, 0.764, 0.720 |
| $h/h_0$ and $U/U_0$ | oscillate between 0.87 and 1.12 with no trend while the deposit grows |
| Deposit at 2.00 h | 12.67 µm, $R_d h = 0.0147$ |

**The column overturns, the overturning does not decay, and the field never
reaches a steady state.** Two hours of solved flow is 514 residence times at the
14 s residence time of this geometry, and the reversal is as strong at the end
as at the beginning. The inlet flux is correct throughout, so this is not the
A-14 defect. It follows that the recirculation A-16 reported was not an artefact
of freezing an unconverged field: it is what an axisymmetric wedge does at this
operating point with gravity on, and freezing it merely holds one sample of it.

**This is the limit statement on every absolute number from the annular
geometry.** No wall temperature, deposit-surface temperature, heat-transfer
coefficient or deposit thickness from any gravity-on annular run, frozen or
free, is the test section's. What survives is what does not depend on the absolute field:
positions, ordering, the separation between the flux peak and the deposit peak,
and the ratios between stations within one run.

## 2026-09-02, the two eighteen-hour runs, finished

Both on the frozen basis, as the coordinator directed at decision point 3, with
the free-flow result carried as the limit on every absolute number.

| | `al_porous` | `steel_porous` |
|---|---|---|
| Wall clock, phase 2 | 3090 s, 155 macro-steps | 2301 s, 138 macro-steps |
| Deposit maximum at 18 h | 457.47 µm at $s/L=0.9973$ | 292.57 µm at $s/L=0.7364$ |
| $R_d h$ at the peak | 0.5294 | 0.3386 |
| Blockage | 11.65 % | 7.45 % |
| Faces open | 184/184 | 163/184 |
| Deposit-surface T | 34.5 to 84.5 °C | 30.2 to 254.7 °C |
| Overall $U/U_0$ | 0.550 | 0.498 |
| Water-side $h/h_0$ | 0.896, flat | 0.645, flat |
| Deposit centroid, first deposit to 18 h | $-5.42$ mm | $-17.42$ mm |
| C-A3, flux drawn off the deposit peak | $-27.71$ % against $-34.61$ % predicted | $+6.38$ %, FAIL |

The macro-step's onset phase cost 42 macro-steps and 1023 s of wall clock on
`al_porous`, bounded by criterion 3 and not by `maxDeltaScale`. Full status
table, discussion and provenance are in `README.md`.
