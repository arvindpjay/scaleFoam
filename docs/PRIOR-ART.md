# Prior Art: OpenFOAM–PHREEQC Reactive Transport Couplings

This document records the existing OpenFOAM–PHREEQC coupling codes that were
reviewed during the design of scaleFoam, what each one does, and where scaleFoam
differs from them.

It exists for two reasons. First, scaleFoam's contribution is defined by
contrast with these codes, so the contrast should be stated plainly and be
checkable. Second, these codes were read closely during design, and several
architectural ideas in scaleFoam were taken from them. That debt is recorded
below.

**No source code from any of these projects is copied into, vendored by, or
compiled into scaleFoam.** scaleFoam derives from the OpenFOAM solver
`chtMultiRegionFoam` and links against PhreeqcRM (USGS) as an external shared
library. Per-file provenance is recorded in the source headers and summarised in
[PROVENANCE.md](PROVENANCE.md).

Detailed per-code reading notes are in [`prior-art/`](prior-art/).

---

## 1. Comparison

| | porousMedia4Foam | GeoChemFoam | gwaterFreakFoam | Omidi & Baumann (2025) | **scaleFoam** |
|---|---|---|---|---|---|
| Base | OpenFOAM v11 (Foundation) | OpenFOAM (ESI) | OpenFOAM (Foundation) | GeoChemFoam-based | **OpenFOAM v2312 (ESI)** |
| Chemistry engine | PhreeqcRM | modified PHREEQC | PhreeqcRM | PhreeqcRM | **PhreeqcRM v3.8.8** |
| Coupling scheme | SNIA, 1:1 cell map | SNIA, 1:1 cell map | SNIA, 1:1 + subdomain | SNIA | **SNIA (Strang optional), wall-region subsetting** |
| Energy equation | No — isothermal | Yes | No — isothermal | Yes | **Yes** |
| Conjugate heat transfer | No | Partial (porous media) | No | No | **Yes, two-region fluid/solid** |
| Precipitation kinetics | Equilibrium + porosity update | **Equilibrium only** | Equilibrium | **Equilibrium only** | **Kinetic `RATES` block** |
| Heated-wall boundary condition | No | No | No | No | **Yes** |
| Deposit thermal-resistance feedback | No | No | No | No | **Yes** |
| Target domain | Porous media | Pore scale / micro-CT | Groundwater | Geothermal bubble column | **Heated channel, equipment scale** |

## 2. The gap

Every reviewed coupling solves reactive transport in a geological or subsurface
setting. Three consequences follow, and together they define the gap scaleFoam
addresses.

**Isothermal or weakly thermal.** porousMedia4Foam and gwaterFreakFoam carry no
energy equation at all. GeoChemFoam has added conjugate heat transfer for
porous media, and Omidi & Baumann model a geothermal column, but neither treats
a heated solid wall bounding a flowing fluid — the configuration of every heat
exchanger and water heater.

**Equilibrium, not kinetics.** Published applications of GeoChemFoam and of
Omidi & Baumann compute saturation state without invoking PHREEQC's kinetic
`RATES` block. Crystallization fouling is rate-controlled: what is wanted is not
whether the water is supersaturated but how fast solid forms on a surface at a
given temperature and supersaturation. An equilibrium formulation cannot answer
that.

**No deposit feedback.** None of these codes lets a growing solid layer alter
the thermal boundary condition that produced it. This feedback — deposit grows,
thermal resistance rises, wall temperature rises, retrograde solubility drives
the rate higher — is the mechanism that makes fouling self-accelerating, and it
is the reason a coupled solver is needed rather than a post-processed
correlation.

## 3. What scaleFoam took from this work

Ideas, not code.

**Wall-region chemistry subsetting** (`chemistryLayers`, later `chemistryDepth`)
generalises the observation in gwaterFreakFoam that PhreeqcRM need not be called
on every cell every step. gwaterFreakFoam triggers on concentration change;
scaleFoam instead selects a geometric reactive zone near the wall, which suits a
problem where reaction is confined to a boundary layer. The underlying insight —
that the chemistry engine, not the transport solve, is the cost — came from
reading their optimisation.

**SNIA wrapper structure.** porousMedia4Foam's operator-splitting workflow and
its mass-conservation bookkeeping were the clearest available reference for how
to structure a PhreeqcRM wrapper inside OpenFOAM, and informed the organisation
of `createPhreeqcRM.H` and `phreeqcStep.H`.

**Engesgaard & Kipp (1992) as a benchmark.** Both porousMedia4Foam and
gwaterFreakFoam validate against this 1D reactive-front problem. scaleFoam
adopts it as verification case W-01 for exactly that reason: it is the common
currency for SNIA operator-splitting correctness, and using it makes scaleFoam
comparable to the codes above on the one axis where they overlap.

## 4. References

- Soulaine, C. et al. (2021). porousMedia4Foam. <https://github.com/csoulain/porousMedia4Foam>
- Maes, J. & Menke, H. GeoChemFoam. <https://github.com/GeoChemFoam/GeoChemFoam>
- Atteia, O., Schäfer, G. & Prommer, H. (2024). muFlowReacT / gwaterFreakFoam. <https://github.com/zguoch/gwaterFreakFoam>
- Omidi, M. & Baumann, T. (2025). Reactive transport in a geothermal bubble column. *Chemical Engineering Journal*, 518, 163301.
- Obst, K. et al. (2023). OpenFOAM–PhreeqcRM coupling (conference abstract).
- Darand, A. & Jafarian, A. (2024). CaCO₃ fouling simulation in OpenFOAM via level-set interface tracking.
- Engesgaard, P. & Kipp, K. L. (1992). A geochemical transport model for redox-controlled movement of mineral fronts. *Water Resources Research*, 28(10), 2829–2843.
