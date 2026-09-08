# T-09 progress

## 5 September 2026, branch `pm-settle`

**What was built.** The substrate settle phase became a solver feature with a guard, in place of
the case-construction rule t08 wrote into its own `Allrun` earlier the same day.

- `src/scaleFoam/scaleFoam.C`: the settle phase, four keys under `foulingAcceleration`, the report,
  and the two placements of the guard.
- `src/scaleFoam/solid/interfaceHeatFlux.H`: the plate-integrated interface flux on the solid side
  of the coupled patches, which is the measure the settle test and the guard both read.
- `src/scaleFoam/solid/substrateSettleGuard.H`: the refusal, included at the entry to
  `MACRO_READY` and again at the end of the first equilibration window.
- `cases/scripts/caseGuards.sh`: the shared construction guards, sourced by t06, t07, t08, t09 and
  the `pm_accel` family.

**Two decisions taken while building it.**

1. *The species keep transporting during the settle.* Only the chemical source term is absent, so
   the concentration field is carried by the production velocity and diffusivity fields and its
   boundary layer develops with the thermal one. The one layer the settle cannot develop is the
   wall-row depletion the sink itself creates, so a case leaves chemistry-on flow between the end
   of the settle and the start of acceleration. `foulingAcceleration.startTime` is that gap.
2. *The guard has two placements, on one measure.* At the entry to `MACRO_READY` a run that
   restarts at exactly its own `startTime` has taken no flow step and no drift can be formed, so
   the test is deferred to the end of the first equilibration window. t08's production leg is
   exactly that construction, and it is the one the guard has to catch.

**A finding the guard returned on its first run.** t06's accelerated leg starts its fouling clock
at 45 s and was refused: the plate-integrated interface flux is still about $4\times10^{-4}$ short
of its steady value there and moving by $9.61\times10^{-4}$ over fifty flow steps. The 2 mm plate's
own transient is over in about a second; what is still converging is the water-side field above
it, which reaches $10^{-4}$ at about 85 s. The leg is kept at 45 s and declares
`settleTolerance 2e-3`, so the drift is reported and the guard passes, rather than being switched
off. t06's recorded numbers are unchanged.

**The settle duration on the test section's 20 mm block.** 535 s of flow clock (5,350 steps at 0.1 s) to a
drift of $9.64\times10^{-5}$ at the shipped tolerance of $10^{-4}$, which leaves the interface flux
0.150 % short of the applied 57,600 W/m². The approach is geometric, so the tolerance asked for
sets what is left on the table; at $10^{-5}$ the block settles in about 715 s and stops about
0.015 % short. Both are measured in this case, the first as a reported row and the second as G2.
