# W-06a: Pääkkönen $Re = 12000$, $q'' = 49$ kW/m² parametric run

Re-run 2026-09-03 on the current calibration basis (branch `run-fluxsweep`).
The previous run of this directory is superseded: it predated the
temperature-dependent diffusivity, the transported-basis water inventory, the
four-term solubility line and the re-anchored prefactor. Its log is kept as
`run.log.superseded-2026-09-02` and its numbers are not carried forward.

## Purpose

One leg of the W-06 heat-flux and Reynolds sweep behind the proposal's
Figure 6.3 (`writing/figures/scripts/c13_paakkonen_fig5_comparison.py`, the
comparison against Pääkkönen et al. (2016) Fig. 5). The leg holds every
kinetic and transport setting at the anchor's value and changes only $Re$ and
$q''$, so the sweep reads as a sensitivity of the anchored model rather than
as six separately fitted cases.

## Configuration

The basis is `../../w03t_reanchor_c`, the re-anchoring run of ADR-086
(9.18 µm/day on the 4.98 h window, 0.213 of the corrected target). Every
setting below is that case's, unchanged:

- Geometry and mesh: shared W-03t 100×80 grid, `system/blockMeshDict`
  identical to the anchor's (2D channel, 19 mm fluid and 2 mm solid, 215 mm
  long); wall-normal first cell $\Delta y_1 = 17.08$ µm at the heated wall.
- Interface: `compressible::turbulentTemperatureCoupledBaffleMixed` (plain
  coupled, no deposit-resistance term); turbulence `kOmegaSST`, low-Re wall
  treatment; `frozenFlow` after the 5 s flow-development phase.
- Database: `chemistry/phreeqc.dat` as loaded, copied by `Allrun` at run
  time, carrying the four-term Plummer and Busenberg (1982) Calcite
  `-analytic` line adopted by ADR-073.
- Rate law: `-parms 1.366 54000 2 58548`, that is $A_r = 1.366$ mol/(m²s)
  held (ADR-086 Decision 4), $E_a = 54\,000$ J/mol, the effective Turner and
  Smith value (ADR-065 Decision 2), $n = 2$ (ADR-064) and
  $a_v = 58\,548$ 1/m.
- Species: `(C_Ca C_C4 C_Na C_Cl C_Hex C_Oex)`. The transported excess
  hydrogen and oxygen replace the ADR-018 water-inventory reset, which is
  mandatory at `chemistryInterval 1` (ADR-079, ADR-083). Initial and inlet
  values 5.6838981 and 17.649143 mol/m³, confirmed against this case's own
  `C_Hex/C_Oex: initial range` print at solver start.
- Transport: `temperatureDependentD true`, $Sc_t = 0.7$,
  `chemistryLayers 5` (500/8000 cells), `phreeqcRebalanceFraction 0`.
- Splitting and stepping: phase 1 (0 to 5 s, flow development) SNIA at
  $\Delta t = 0.0025$ s; phase 2 (5 to 18005 s, production) Strang,
  `chemistryInterval 1`, $\Delta t = 0.1$ s (ADR-072, as amended by
  ADR-083).
- Windows: `endTime` 18005 s, `writeInterval` 300 s, so both of Pääkkönen's
  averaging windows (1.39 h = 5004 s and 4.98 h = 17928 s) come out of one
  run.

This case differs from the anchor in exactly three entries, and each follows
from the case name:

| Entry | Anchor | This case | File |
|---|---|---|---|
| $Re$ (inlet velocity) | 6000 (0.127 m/s) | 12000 (0.2530 m/s) | `system/fluid/changeDictionaryDict`, `0.orig/U` |
| Inlet $k$, $\omega$ | 6.0e-5, 5.33 | 2.4e-4, 10.63 | `system/fluid/changeDictionaryDict`, `0.orig/k`, `0.orig/omega` |
| $q''$ | 49 000 W/m² | 49 000 W/m² | `system/solid/changeDictionaryDict` |

The phase-1 time step is 0.0025 s rather than the anchor's 0.005 s. That is a
Courant limit of the flow-development phase at this $Re$ and does not touch
the production phase, which runs at 0.1 s in every case.

Inlet $k$ and $\omega$ follow the closure that produced the anchor's own
values: $k = \tfrac{3}{2}\left(I U\right)^2$ at turbulence intensity
$I = 5$ %, and $\omega = \sqrt{k}/\left(C_\mu^{1/4}\ell\right)$ with
$\ell = 0.07 D_h$ and $D_h = 38$ mm. That closure reproduces the anchor's
6.0e-5 and 5.33 and the $Re = 12000$ leg's 2.4e-4 and 10.63 exactly, so the
intermediate legs are evaluated from it rather than copied from a neighbour.

## How to run

```bash
source /usr/lib/openfoam/openfoam2312/etc/bashrc
setsid nohup ./Allrun > allrun.detached.out 2>&1 < /dev/null & disown
python3 post_matched_window.py       # after the run completes
```

## Run record

| Item | Value |
|---|---|
| Launched | 2026-09-03, detached with `setsid nohup` |
| `Allrun` PID | 3753412 |
| Phase-1 `scaleFoam` PID | 3753433 |
| Phase-2 `scaleFoam` PID | 3760329 |
| Phase-1 log | `log.scaleFoam.phase1` |
| Phase-2 log | `log.scaleFoam.phase2` |
| Launcher output | `allrun.detached.out` |
| Solver binary | `/home/andam/OpenFOAM/andam-v2312/platforms/linux64GccDPInt32Opt/bin/scaleFoam`, master as built 2 September 2026, not rebuilt for this sweep |

The phase-2 `scaleFoam` process is a new PID forked by the same `Allrun` PID
above. Resolve it with `readlink /proc/<pid>/cwd` over `pgrep -x scaleFoam`,
never by name.

## Results

Pending: the run was launched on 2026-09-03 and is not complete. Fill this
table from `post_matched_window.py` when it finishes.

| Window | Rate (kg/m²s) | µm/day |
|---|---|---|
| 1.39 h (Fig. 7, $Re = 6000$) | | |
| 4.98 h (2015 worked example) | | |

## Status

Set up and launched, not complete. This leg on its own is a sensitivity
point, not a pass/fail test; the comparison lives in `../README.md` and in
the proposal's Figure 6.3.

## Provenance

- Basis: `../../w03t_reanchor_c`, dictionaries copied file by file; ADR-086,
  ADR-083, ADR-079, ADR-073, ADR-072, ADR-065, ADR-064.
- Case parameters: `Allrun`, `constant/fluid/speciesProperties`,
  `system/fluid/changeDictionaryDict`,
  `system/solid/changeDictionaryDict`.
- Transported-excess initial values: this case's own
  `log.scaleFoam.phase1`, line `C_Hex/C_Oex: initial range`.
- Superseded run: `run.log.superseded-2026-09-02`.
