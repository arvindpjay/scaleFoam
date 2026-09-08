# W-04 fixed power: volumetric source in place of the outer-face flux

## Purpose

Answer the question programme row B-08 and `FIXED-POWER-SOURCE-SPEC.md` pose
for the validation tier: does representing a resistance element's heat
delivery correctly (fixed total power, generated volumetrically inside the
sheath, with the outer face insulated) change where or how fast W-04's
deposit forms, relative to the fixed-flux convention every other W-04 case
uses? This case is `w04_accel` (the A-12 conserving-interface re-run) with
the outer-face flux replaced by the volumetric source of the same total
power; everything else (mesh, `scaleResistanceCoupledMixed` interface,
chemistry, rate law, `foulingAcceleration` schedule) is unchanged.

The prediction from D2.1 Test 2 and `FIXED-POWER-SOURCE-SPEC.md` Sec 7 is
that the deposit-peak location and the metal-temperature profile keep their
shape and shift by no more than the redistribution length $L_r$ evaluated at
this case's $\kappa_s=16.3$ W/(m K) and its own (turbulent) $h$, D2.1
estimates 12-20 mm for steel/Incoloy at the laminar-annulus $h$ it had
available; this case's own $h$ is higher (turbulent, $Re=6000$), which makes
$L_r$ smaller, so 12-20 mm is a conservative (upper) bound here, not a
prediction re-derived for this $h$.

## Configuration

Identical to `../w04_accel/` (Pääkkönen 2D channel, CHT thermal feedback,
turbulent, $Re=6000$, 215 mm $\times$ 19 mm, 100 $\times$ 80 fluid mesh,
100 $\times$ 5 solid mesh, `chemistryLayers 5`, `chemistryInterval 10`,
$A_r=1.366$ mol/(m² s), $E_a=48$ kJ/mol, $n=2$, `kappaScale 2.19`,
`scaleResistanceCoupledMixed` interface, `foulingAcceleration` enabled,
24 h accelerated), **except**:

- `system/solid/changeDictionaryDict`: `heatedWall` is `zeroGradient`
  (was `externalWallHeatFluxTemperature`, `mode flux`, $q''=49{,}000$ W/m²).
- `constant/solid/fvOptions` (new): `scalarSemiImplicitSource`,
  `selectionMode all`, `volumeMode absolute`, $P=10.535$ W -
  $q''\times A_{heatedWall}$ using the outer-face area **as built**:
  $0.215\ \mathrm{m}\times0.001\ \mathrm{m}$. `w04_accel`'s `heatedWall`
  patch spans the full 215 mm solid length, not the 200 mm its
  `blockMeshDict` comment names (a documented pre-existing discrepancy,
  `project_numbers-without-their-case` in the project record; not
  introduced here, and using the area as built keeps the two cases at the
  same total power).

## How to run

```bash
./Allrun                     # builds the mesh, runs Phase 1 (flow
                              # development) and Phase 2 (foulingAcceleration,
                              # 24 h), writes log.scaleFoam.phase{1,2}

# Reference data (read-only, not committed by this case): a copy of the
# committed w04_accel result's final time directory, for the shift and
# shape comparison this case's post.py and plot.py make.
mkdir -p ../w04_accel_ref
cp -r <path-to-committed-scaleFoam-repo>/cases/validation/paakkonen/w04_accel/86400 ../w04_accel_ref/

python3 post.py               # deposit peak, outer-face T range, shift vs w04_accel
python3 plot.py                # w04_fixed_power.png/.pdf
```

## Results

Filled in from `post.py` against `log.scaleFoam.phase2` and the written
fields at 86400 s (24 h); see Status and Provenance.

| Quantity | This case | w04_accel (A-12), outer face | Reference |
|---|---|---|---|
| Deposit peak location $x$ | 35.48 mm | 35.48 mm | shift $\le L_r$ (12-20 mm) |
| Deposit peak $\delta_{max}$ | 10.1984 µm | 10.1978 µm | (not a criterion) |
| Outer-face $T$ range | 42.744-99.960 °C | 45.713-102.691 °C | shape unchanged |
| Deposit-profile shape correlation | 1.00000 | - | high (shape preserved) |
| Outer-face $T$ profile correlation | 0.999996 | - | high (shape preserved) |
| Outer-face $T$: max abs. difference | 2.969 K (at $x=1.075$ mm) | - | (not a criterion, reported) |
| Outer-face $T$: mean difference | $-2.751$ K | - | (not a criterion, reported) |

Note: the numbers this table compares against are the **outer-face** (sheath)
temperature, read the same way in both cases (the `heatedWall` boundary's
written `value`, or for `zeroGradient` the adjacent solid cell, see
`post.py`). This is a different quantity from the "metal side" figures in
`../w04_accel/README.md`'s re-run table, which are the **interface**-side
solid temperature; the two differ by the through-solid drop
$q''t_s/\kappa_s\approx6$ K at this case's flux, and mixing the two bases is
exactly the error the project record flags elsewhere. Both are legitimate;
this case uses the outer face because that is what D2.1's mechanism (c)/(d)
and $L_r$ describe (a sheath **surface** thermocouple).

![deposit and outer-face temperature profiles](w04_fixed_power.png)

## Discussion

The deposit-peak location did not move at all (35.48 mm in both cases, the
same cell), $\delta_{max}$ agrees to five significant figures (10.1984 µm
against 10.1978 µm), and the whole deposit profile correlates with
`w04_accel`'s at $r=1.00000$. This is the strongest form of the D2.1
prediction: the shift is not merely inside the $L_r$ bound (12-20 mm), it is
undetectable at this run's precision.

The reason is the same one `w04_accel`'s own A-12 re-run already established:
the CaCO$_3$ rate law is handed the **water-side** wall-adjacent cell
temperature (`CONSERVING-SCALE-INTERFACE-SPEC.md` Sec 2.4), and that
temperature is set by the local bulk temperature and $h$, not by how the
outer face's flux is generated. Whatever axial redistribution the sheath's
own conduction performs under fixed power is confined to the **outer** face,
which this case's Results table shows moved by a small, nearly constant
$-2.75$ K on average (max $2.97$ K, at the inlet end where the flux
mismatch between the two representations is largest) while keeping the
profile's shape (correlation $0.999996$). The outer-face shift is a real,
measurable consequence of representing the element correctly; it does not
reach the reacting cell because the interface's own resistance network
dominates the last step before the water.

This says nothing new about A-16 (the annular case): that case runs a much
lower, laminar $h$, so its $L_r$ is one to two orders larger relative to the
heated length, and D2.1's own Test 2 for that geometry is still the
open question. What this case does establish is that **at W-04's turbulent
$h$, representing the element correctly changes only the metal, not the
water or the deposit**. The fixed-flux convention every other W-04 case
uses is, for this specific comparison, not the source of any error in where
or how fast scale forms.

## Status

| Criterion | Result | Date | Solver commit | Branch |
|---|---|---|---|---|
| Deposit-peak shift $\le L_r$ (12-20 mm) | PASS (0.000 mm) | 2026-09-02 | c02c55e | b08-fixed-power-source |
| Profile shape preserved (high correlation) | PASS ($r=1.00000$ deposit, $0.999996$ outer-face $T$) | 2026-09-02 | c02c55e | b08-fixed-power-source |

Solver binary: private snapshot of `master` at commit `c02c55e` (see
`v17_fixed_power_strip/README.md`'s Status section for the timestamp match
and the note on the concurrent `b03-induction-gate` merge).

## Provenance

| Artefact | Made by | From |
|---|---|---|
| Numbers in the Results table | `post.py` | this case's `86400/{solid,fluid}` and `../w04_accel_ref/86400/{solid,fluid}` |
| `w04_fixed_power.png`/`.pdf` | `plot.py` | the same fields |
| `../w04_accel_ref/86400/` | not generated by this case; copied read-only from the committed `cases/validation/paakkonen/w04_accel/86400/` (master, not this branch) | - |
