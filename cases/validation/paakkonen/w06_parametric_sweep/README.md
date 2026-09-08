# W-06 Parametric Sweep

## Purpose

Sweep heat flux and Reynolds number away from the calibration anchor while
holding every kinetic and transport setting fixed, so that the comparison
against Pääkkönen et al. (2016) Fig. 5 reads as a sensitivity of one anchored
model rather than as six separately fitted cases. The sweep feeds the
proposal's Figure 6.3
(`writing/figures/scripts/c13_paakkonen_fig5_comparison.py`).

Six sub-cases, one directory each: `re7000_q49`, `re9000_q49`, `re12000_q49`
(Reynolds sweep at $q'' = 49$ kW/m²) and `re6000_q52`, `re6000_q59`,
`re6000_q62` (heat-flux sweep at $Re = 6000$). The base point is
`../w03t_reanchor_c`, not a seventh directory here.

## The 2026-09-03 re-run and its basis

Every sub-case was re-run on 2026-09-03 (branch `run-fluxsweep`). The earlier
results are superseded, not corrected: they predated four changes that all
act on the deposition rate.

| Change | Old sweep | Current basis | Record |
|---|---|---|---|
| Solubility line | three-term Ellis (1959) `-analytic 17.118 -0.046528 -3496` | four-term Plummer and Busenberg (1982) `-analytic -171.9065 -0.077993 2839.319 71.595` | ADR-073 |
| Diffusivity | constant $D$ (no `temperatureDependentD` entry at all) | `temperatureDependentD true` | anchor family |
| Water inventory | ADR-018 reset, four transported species | transported excess H and O, `(C_Ca C_C4 C_Na C_Cl C_Hex C_Oex)` | ADR-079, ADR-083 |
| Activation energy | $E_a = 48\,000$ J/mol (Inskeep and Bloom) | $E_a = 54\,000$ J/mol, effective Turner and Smith | ADR-065 Decision 2 |
| Operator splitting | SNIA, `chemistryInterval 10` | Strang, `chemistryInterval 1` | ADR-072, ADR-083 |
| Prefactor | $A_r = 1.366$ mol/(m²s) | $A_r = 1.366$ mol/(m²s), explicitly held | ADR-086 Decision 4 |

The reference case is `../w03t_reanchor_c`, which returns
$2.881\times10^{-7}$ kg/m²s on Pääkkönen's 4.98 h window, 9.18 µm/day, 0.213
of the corrected target (ADR-086). Note that the sweep's prior banner cited
`w03t_matched_window`; that case is one generation older ($E_a$ 48 kJ/mol,
three-term line, reset on) and is no longer the basis.

### Settings changed in this pass, and where each came from

Everything below was taken from `../w03t_reanchor_c` and applied to all six
sub-cases. The anchor's dictionaries were copied file by file rather than
edited by hand, so the sweep and the anchor are byte-identical outside the
three per-case entries listed further down.

| File | Change | Source |
|---|---|---|
| `constant/fluid/speciesProperties` | species list gains `C_Hex`, `C_Oex` mapped to PhreeqcRM's `H`/`O`, $D = 2.3\times10^{-9}$ m²/s; `temperatureDependentD true`; `phreeqcRebalanceFraction 0` added | anchor's `speciesProperties.base` plus the same `Allrun` generation block; ADR-079, ADR-083 |
| `speciesProperties.base` | new file, the template `Allrun` expands | anchor |
| `w03_fouling.pqi`, `constant/w03_fouling.pqi` | `-parms 1.366 54000 2 58548`; $E_a$ 48000 to 54000 J/mol | anchor; ADR-065 Decision 2 |
| `constant/phreeqc.dat` | four-term Calcite `-analytic` line; `Allrun` copies `chemistry/phreeqc.dat` as loaded at run time | repository database; ADR-073 |
| `system/controlDict` | `endTime` 86405 to 18005 s; `writeInterval` 21600 to 300 s; `chemistryInterval` 10 to 1; `functions` block with `calciteIntegral` and `wallArea`, both carrying `region fluid` | anchor |
| `system/fluid/fvSchemes` | `div(phiV,C_Hex)` and `div(phiV,C_Oex)`, `Gauss linearUpwind default` as for the other species | anchor |
| `system/fluid/fvSolution` | solver regex extended to `C_Hex`, `C_Oex` | anchor |
| `system/fluid/changeDictionaryDict` | `C_Hex`/`C_Oex` boundary blocks, inlet `fixedValue` 5.6838981 and 17.649143 mol/m³ | anchor; each run's own `C_Hex/C_Oex: initial range` print confirms the value |
| `0.orig/C_Hex`, `0.orig/C_Oex` | new fields, uniform 5.6838981 and 17.649143 | anchor |
| `Allrun` | rewritten on the anchor's two-phase pattern: phase 1 SNIA at `chemistryInterval 1`, phase 2 Strang at `chemistryInterval 1`, $\Delta t = 0.1$ s, to 18005 s; database copy, species generation and the $E_a$ substitution added | anchor |
| `Allclean` | the anchor's git-aware version, which does not delete tracked derived files | anchor |
| `post_matched_window.py` | new file, copied unmodified | anchor |
| `0.orig/k`, `0.orig/omega`, `system/fluid/changeDictionaryDict` | inlet turbulence made consistent with each case's own $Re$ (see below) | derived, closure below |
| `system/blockMeshDict` | header comment now names each case's own $Re$ and $q''$; mesh body unchanged | this pass |
| `run.log` | renamed `run.log.superseded-2026-09-02` so the superseded run cannot be read as the current one | this pass |

### The inlet turbulence defect this pass also fixed

Four of the six sub-cases carried the $Re = 12000$ inlet turbulence values
regardless of their own Reynolds number: `re6000_q52` and `re6000_q59` ran at
$U = 0.127$ m/s with $k = 2.4\times10^{-4}$ and $\omega = 10.63$, which belong
to $U = 0.253$ m/s, and `re7000_q49` and `re9000_q49` carried the same pair.
Only `re6000_q62` (the anchor's own values) and `re12000_q49` were
self-consistent.

The closure that produced the anchor's values is
$k = \tfrac{3}{2}\left(I U\right)^2$ at $I = 5$ % and
$\omega = \sqrt{k}/\left(C_\mu^{1/4}\ell\right)$ with $\ell = 0.07 D_h$,
$D_h = 38$ mm. It reproduces the anchor's $6.0\times10^{-5}$ and 5.33 and the
$Re = 12000$ leg's $2.4\times10^{-4}$ and 10.63 exactly, so the intermediate
legs are evaluated from it rather than copied from a neighbour.

| Case | $Re$ | $U_{in}$ (m/s) | inlet $k$ (m²/s²) | inlet $\omega$ (1/s) | $q''$ (W/m²) | phase-1 $\Delta t$ (s) |
|---|---:|---:|---:|---:|---:|---:|
| `re6000_q52` | 6000 | 0.127 | 6.0e-5 | 5.33 | 52 500 | 0.005 |
| `re6000_q59` | 6000 | 0.127 | 6.0e-5 | 5.33 | 59 000 | 0.005 |
| `re6000_q62` | 6000 | 0.127 | 6.0e-5 | 5.33 | 62 000 | 0.005 |
| `re7000_q49` | 7000 | 0.1482 | 8.24e-5 | 6.23 | 49 000 | 0.004 |
| `re9000_q49` | 9000 | 0.1905 | 1.36e-4 | 8.01 | 49 000 | 0.003 |
| `re12000_q49` | 12000 | 0.2530 | 2.4e-4 | 10.63 | 49 000 | 0.0025 |

The phase-1 time step is a Courant limit of the flow-development phase and is
the one remaining per-case numerical difference; the production phase runs at
0.1 s in every case, the anchor included.

## Shared configuration

Shared W-03t 100×80 mesh (`system/blockMeshDict`, wall-normal first cell
17.08 µm at the heated wall), `kOmegaSST`, `frozenFlow` after 5 s, plain
coupled interface (`compressible::turbulentTemperatureCoupledBaffleMixed`, no
scale-resistance term), `chemistryLayers 5` (500/8000 cells), $Sc_t = 0.7$,
`kineticsWallOnly true`, $n = 2$, $a_v = 58\,548$ 1/m,
`temperatureDependentD true`, transported excess H and O, four-term
solubility line, Strang splitting at `chemistryInterval 1`, and
`endTime 18005` s with `writeInterval 300` s so that both Pääkkönen windows
(1.39 h = 5004 s, 4.98 h = 17928 s) come out of one run.

`chemistryLayers` is deprecated in favour of `chemistryDepth`; the anchor
uses the layer count, so the sweep does too, and the solver's deprecation
warning is expected in every log.

## How to run

```bash
source /usr/lib/openfoam/openfoam2312/etc/bashrc
cd re7000_q49
setsid nohup ./Allrun > allrun.detached.out 2>&1 < /dev/null & disown
```

Each sub-case is serial; the six ran concurrently. No case decomposes, so
there is no `decomposePar` step and no core budget to divide; each solver
process draws about 2.1 cores through PhreeqcRM's own threading
(`phreeqcThreads 4`), so the six together sit near thirteen of the machine's
twenty.

### Launch record, 2026-09-03

| Case | `Allrun` PID | Phase-1 `scaleFoam` PID | Phase-2 `scaleFoam` PID |
|---|---:|---:|---:|
| `re6000_q52` | 3753274 | 3753296 | 3755255 |
| `re6000_q59` | 3753302 | 3753323 | 3755271 |
| `re6000_q62` | 3753329 | 3753350 | 3755284 |
| `re7000_q49` | 3753356 | 3753377 | 3755404 |
| `re9000_q49` | 3753385 | 3753406 | 3759688 |
| `re12000_q49` | 3753412 | 3753433 | 3760329 |

The `Allrun` PID is the durable handle; each phase forks its own `scaleFoam`
child. Resolve a live PID with `readlink /proc/<pid>/cwd` over
`pgrep -x scaleFoam`, and never end a run by process name: several runs from
other worktrees share the binary.

Phase 2 advances at about 0.43 s of simulated time per second of wall clock
with all six running, so the 18 000 s window takes roughly 11.5 h from the
start of phase 2. The anchor took 21 943 s alone; the factor of two is
contention, not a change in the case.

## Post-processing

1. Per case, `python3 post_matched_window.py` prints the plate-averaged
   CaCO₃ deposition rate on both matched windows, in kg/m²s and µm/day, plus
   the linearity check that says whether the window choice matters. It reads
   the `calciteIntegral` and `wallArea` function objects out of
   `postProcessing/fluid/`, so it is a plate average; the solver log's
   `scaleThickness on fluid_to_solid: [min, max]` is a local peak and runs
   about 6 % high.
2. Across the sweep, `writing/figures/scripts/c13_paakkonen_fig5_comparison.py`
   in the PhdResearch repository builds Figure 6.3. It reads the same two
   function objects directly from each case directory and takes a
   least-squares slope over every sample after t = 10 s. Before it is re-run
   on this sweep it needs its `CASES` base point moved from
   `w03t_recalibrated` to `w03t_reanchor_c`, its `PAAK` root pointed at
   whichever tree holds the completed runs, and its constant-$D$ caveat
   (docstring and figure footnote) removed, because it no longer applies.

## Results

Pending. The six runs were launched on 2026-09-03 and are not complete. The
previous results table has been removed rather than carried forward: it was
produced on the superseded basis in the table above, and its SF/EXP column
was already superseded by ADR-067.

## Status

Set up on the ADR-086 basis and launched 2026-09-03, branch `run-fluxsweep`.
Solver binary not rebuilt for this sweep: master as built 2 September 2026 at
`/home/andam/OpenFOAM/andam-v2312/platforms/linux64GccDPInt32Opt/bin/scaleFoam`.

The three figures previously listed here
(`scripts/w06_vs_paakkonen_fig5.png`, `scripts/w06_thickness_vs_time.png`,
`scripts/w06_growth_rate_summary.png`) and the scripts that made them are
left on disk untouched and are not regenerated. `w06_vs_paakkonen_fig5.py`
in particular is the script whose experimental dataset was found to be
fabricated; `c13_paakkonen_fig5_comparison.py` replaces it and is the only
one that should be used.

## Provenance

- Basis and every changed setting: `../w03t_reanchor_c` and
  `project/DECISIONS.md` (PhdResearch repository), ADR-086, ADR-083,
  ADR-079, ADR-073, ADR-072, ADR-067, ADR-065, ADR-064.
- Re-anchored rate and ratios: ADR-086 Decision 1;
  the research repository.
- Corrected Pääkkönen target and the wet-layer basis:
  the research repository, ADR-067.
- Inlet turbulence closure: derived here and checked against the anchor's and
  the $Re = 12000$ leg's committed values.
