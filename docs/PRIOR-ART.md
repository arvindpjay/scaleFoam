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

**Engesgaard & Kipp (1992) as a benchmark.** Not used by the codes above, and
not what W-01 implements.

> **Corrected 2026-09-02, then revised the same day after a full-text check of
> the paper corpus.** The first correction reached the right conclusion by the
> wrong route, and one of its claims was false.
>
> **The claim withdrawn.** This section previously said both porousMedia4Foam
> and gwaterFreakFoam validate against Engesgaard and Kipp. Neither does.
>
> **The right ground.** Not "they ship no such case" — porousMedia4Foam does
> ship `tutorials/pM4F-Benchmarks/`, eight continuum-scale cases. The ground is
> that its papers never mention the benchmark: `Engesgaard` occurs zero times in
> Soulaine et al. (2021) and Pavuluri et al. (2022). Those eight cases are the
> PHREEQC `TRANSPORT` module plus Benchmarks 1, 2, 3, 5 and 6 of **Xie et al.
> (2015)** and Benchmark 3a of **Poonoosamy et al. (2018)**. MIN3P and
> TOUGHREACT are the comparison *codes*, not the benchmark definitions. The
> confusion is understandable: Xie Benchmark 1 is also a 1D calcite-dissolution
> front.
>
> gwaterFreakFoam is published as **muFlowReacT** (Atteia et al., *Groundwater*
> 62(3):357-370, 2024). It cites Engesgaard and Kipp only for the
> total-aqueous-component formulation, and benchmarks against MT3DMS, MIN3P and
> TOUGHREACT. In its repository `EK` is **electrokinetics**.
>
> **Codes that do use the benchmark**, for the record: OGS#IPhreeqc (He et al.,
> *Geosci. Model Dev.* 8:3333-3348, 2015, section 2.4) and FEniCS-Reaktoro
> (Damiani et al., *Comput. Geosci.* 24:1071-1085, 2020, section 4.4). In every
> case "the Engesgaard benchmark" means **Test Case B**: a 0.5 m calcite column
> flushed with MgCl2, calcite dissolving and dolomite precipitating transiently
> at the front, compared at 21,000 s. Not the pyrite/nitrate redox application
> in the paper's title.
>
> **W-01 is not that problem, and the earlier claim that it "remains sound on
> its own source" is retracted.** W-01 is a 1 m, 40-cell column at
> $U = 10^{-3}$ m/s in which CaCl2 displaces NaHCO3 and calcite *precipitates*
> at a mixing front. Engesgaard and Kipp's column is 0.5 m at
> $9.37\times10^{-6}$ m/s with calcite initially present and *dissolving*.
> W-01's PHREEQC `TRANSPORT` reference (`phreeqc_reference.pqi`) has never been
> executed: `Allrun` runs `blockMesh` and `scaleFoam` only, and no reference
> output exists. Its pass is therefore **qualitative** — the front tracks
> $U t$, the saturation index holds at zero across the mixing zone, pH dips at
> the front — which is a defensible smoke test of the SNIA coupling and not a
> benchmark comparison. The case is renamed accordingly.
>
> **An opportunity this uncovered.** Engesgaard and Kipp **Test Case A** carries
> a closed form: the front-velocity ratio $v_f/v = 0.358$ for calcite
> dissolution as dispersivity tends to zero. It is 1D, cheap, analytic, and
> currently unused.

## 4. References

- Soulaine, C. et al. (2021). porousMedia4Foam. <https://github.com/csoulain/porousMedia4Foam>
- Maes, J. & Menke, H. GeoChemFoam. <https://github.com/GeoChemFoam/GeoChemFoam>
- Atteia, O., Schäfer, G. & Prommer, H. (2024). muFlowReacT / gwaterFreakFoam. <https://github.com/zguoch/gwaterFreakFoam>
- Omidi, M. & Baumann, T. (2025). Reactive transport in a geothermal bubble column. *Chemical Engineering Journal*, 518, 163301.
- Obst, K. et al. (2023). OpenFOAM–PhreeqcRM coupling (conference abstract).
- Darand, A. & Jafarian, A. (2024). CaCO₃ fouling simulation in OpenFOAM via level-set interface tracking.
- Engesgaard, P. & Kipp, K. L. (1992). A geochemical transport model for redox-controlled movement of mineral fronts. *Water Resources Research*, 28(10), 2829–2843.
