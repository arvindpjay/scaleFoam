# M1a mesh study progress

Dated lines, appended as each run finishes. Times are UTC.

2026-09-02T11:23:58Z  family generated: four mesh levels at a mean refinement ratio 1.9471 in dy1, plus the scheme A/B, the four-point depth line and a repeat of level1. Mesh levels run to 1805 s, the rest to 1205 s; the common metric window is 605 to 1205 s.
2026-09-02T11:23:58Z  smoke test on level2 passed: chemistry zone 500/8000 cells (chemistryDepth 114 um selects exactly the five cells chemistryLayers 5 selects), kinetics on 100 wall cells, wall temperature 363.9 K.
2026-09-02T11:36:51Z  level1 SMOKE FAILED, chain stopped (see level1/smoke.out)
2026-09-02T11:36:55Z  ab_linearUpwind SMOKE FAILED, chain stopped (see ab_linearUpwind/smoke.out)
2026-09-02T11:38:17Z  level1 SMOKE FAILED, chain stopped (see level1/smoke.out)
2026-09-02T11:42:11Z  ab_linearUpwind SMOKE FAILED, chain stopped (see ab_linearUpwind/smoke.out)
2026-09-02T11:43:44Z  correction to the first line above: after a timing probe every run, mesh levels included, ends at 1205 s. The common metric window is 605 to 1205 s for the whole family.
2026-09-02T11:45:02Z  level1 smoke passed. Chemistry zone: 300/4000 cells (chemistryDepth=114 um, 7.5 %, wall-distance selection). Kinetics assigned to 100 wall-adjacent cells (kineticsWallOnly=true)
2026-09-02T11:47:20Z  ab_linearUpwind smoke passed. Chemistry zone: 500/8000 cells (chemistryDepth=114 um, 6.25 %, wall-distance selection). Kinetics assigned to 100 wall-adjacent cells (kineticsWallOnly=true)
2026-09-02T12:11:36Z  level1 complete: 1594 s wall clock, last snapshot t = 1205 s
2026-09-02T12:15:57Z  level2 smoke passed. Chemistry zone: 500/8000 cells (chemistryDepth=114 um, 6.25 %, wall-distance selection). Kinetics assigned to 100 wall-adjacent cells (kineticsWallOnly=true)
2026-09-02T12:31:37Z  ab_linearUpwind complete: 2657 s wall clock, last snapshot t = 1205 s
2026-09-02T12:35:44Z  depth_34um smoke passed. Chemistry zone: 200/8000 cells (chemistryDepth=34.16 um, 2.5 %, wall-distance selection). Kinetics assigned to 100 wall-adjacent cells (kineticsWallOnly=true)
2026-09-02T12:39:40Z  both run chains were stopped externally at about 12:39Z; ab_linearUpwind and level1 were complete, level2 was at 4339 of 12000 production steps and depth_34um had just started. Relaunched detached; every case restarts from scratch because each Allrun begins with Allclean.
2026-09-02T12:44:00Z  cross-check against the re-anchoring run of ADR-073, read from its own postProcessing output: its plate-averaged rate is 2.050177e-09 kg/m2s over 605-1205 s, over 605-1805 s and over 305-1205 s, identical to seven figures, so the shortened window costs nothing. This study's ab_linearUpwind run, which differs from it only in chemistryDepth 114e-6 in place of chemistryLayers 5 and one PhreeqcRM thread in place of four, gives 2.049906e-09 kg/m2s, a difference of 0.013 %.
2026-09-02T12:43:53Z  depth_34um smoke passed. Chemistry zone: 200/8000 cells (chemistryDepth=34.16 um, 2.5 %, wall-distance selection). Kinetics assigned to 100 wall-adjacent cells (kineticsWallOnly=true)
2026-09-02T12:46:40Z  level2 smoke passed. Chemistry zone: 500/8000 cells (chemistryDepth=114 um, 6.25 %, wall-distance selection). Kinetics assigned to 100 wall-adjacent cells (kineticsWallOnly=true)
2026-09-02T12:49:33Z  level2 run attempt 1 failed after 173 s
2026-09-02T12:49:33Z  depth_34um run attempt 1 failed after 340 s
2026-09-02T13:06:00Z  level2 and depth_34um were both stopped again at 12:49:33Z and were restarted automatically by the chain's own retry. The cross-check against the re-anchoring run above used that run's 605 to 1205 s window, read while it was in flight; it does not depend on that run reaching its full 18,005 s.
2026-09-02T13:23:36Z  depth_34um complete: 2043 s wall clock, last snapshot t = 1205 s
2026-09-02T13:28:22Z  depth_57um smoke passed. Chemistry zone: 300/8000 cells (chemistryDepth=57 um, 3.75 %, wall-distance selection). Kinetics assigned to 100 wall-adjacent cells (kineticsWallOnly=true)
2026-09-02T13:43:28Z  level2 complete: 3235 s wall clock, last snapshot t = 1205 s
2026-09-02T13:55:19Z  depth_57um complete: 1617 s wall clock, last snapshot t = 1205 s
2026-09-02T13:55:28Z  level3 smoke passed. Chemistry zone: 1000/16000 cells (chemistryDepth=114 um, 6.25 %, wall-distance selection). Kinetics assigned to 100 wall-adjacent cells (kineticsWallOnly=true)
2026-09-02T14:00:52Z  depth_228um smoke passed. Chemistry zone: 800/8000 cells (chemistryDepth=228 um, 10 %, wall-distance selection). Kinetics assigned to 100 wall-adjacent cells (kineticsWallOnly=true)
2026-09-02T14:51:58Z  depth_228um complete: 3066 s wall clock, last snapshot t = 1205 s
2026-09-02T14:54:08Z  repeat_level1 smoke passed. Chemistry zone: 300/4000 cells (chemistryDepth=114 um, 7.5 %, wall-distance selection). Kinetics assigned to 100 wall-adjacent cells (kineticsWallOnly=true)
2026-09-02T15:06:55Z  level3 complete: 4287 s wall clock, last snapshot t = 1205 s
2026-09-02T15:08:52Z  level4 smoke attempt 1 failed
2026-09-02T15:10:49Z  level4 smoke attempt 2 failed
2026-09-02T15:10:49Z  level4 SMOKE FAILED twice, chain stopped (see level4/smoke.out)
2026-09-02T15:14:14Z  repeat_level1 complete: 1206 s wall clock, last snapshot t = 1205 s
2026-09-02T15:25:00Z  level4 failed its smoke test twice with a PhreeqcRM speciation failure in the flow-development phase at t = 0.35 s ("Activity of water has not converged", residual 0.359, cell 699, a speciation-only cell about 50 um from the wall at the outlet end). The initial velocity field is zero, so during the first fraction of a second the downstream near-wall fluid is heated with no replenishment, and on a 4.46 um cell that strips it far enough that PHREEQC cannot solve it. level3, at 8.70 um, runs. Fix: the flow-development phase of level4, re12000_level4 and a new level1_p1check runs with A_r = 0, the calibrated rate being restored for the production phase. level1_p1check measures what that treatment is worth on a mesh where both treatments run.
2026-09-02T15:17:17Z  correction: the timestamp on the level4 entry above was typed, not taken from the clock; the diagnosis and relaunch happened at 15:17Z.
2026-09-02T15:18:35Z  re12000_level2 smoke passed. Chemistry zone: 500/8000 cells (chemistryDepth=114 um, 6.25 %, wall-distance selection). Kinetics assigned to 100 wall-adjacent cells (kineticsWallOnly=true)
2026-09-02T15:19:07Z  level4 smoke attempt 1 failed
2026-09-02T15:21:18Z  level4 smoke attempt 2 failed
2026-09-02T15:21:18Z  level4 SMOKE FAILED twice, chain stopped (see level4/smoke.out)
2026-09-02T15:35:00Z  correction to the level4 diagnosis: the reaction is not the cause. level4 fails at the same time and in the same cell with A_r = 0. The actual cause is the pressure equation: during flow development the GAMG solve on p_rgh hits its shipped iteration limit of 200 and stops at a residual of 0.057, the time-step continuity error reaches 0.18 and the velocity field handed to the species equations is bad enough that PhreeqcRM cannot speciate the result. level1 and level2 never hit the limit; level3 hits it 609 times and recovers, ending at a continuity error of 1.5e-11. level4 and re12000_level4 therefore raise the limit to 2000 for the development phase only, and level3_p1check prices that treatment on the finest mesh where the shipped limit still produced a run. Phase 2 runs frozenFlow and solves no pressure equation at all (0 p_rgh solves in level3's phase-2 log against 4000 in its phase-1 log), so the setting cannot touch the production phase.
2026-09-02T15:28:14Z  correction: the timestamp on the entry above was typed, not read from the clock; that diagnosis and relaunch happened at 15:28Z. Timestamps written by run_chain.sh are taken from the clock.
2026-09-02T15:32:56Z  level4 smoke attempt 1 failed
2026-09-02T15:37:19Z  level4 smoke attempt 2 failed
2026-09-02T15:37:19Z  level4 SMOKE FAILED twice, chain stopped (see level4/smoke.out)
2026-09-02T15:49:52Z  level4 at a 4.46 um first cell cannot be run. Raising the GAMG limit from 200 to 2000 was not enough: the limit is still hit and the run fails at the same time and in the same cell. Replacing GAMG with PCG and DIC gives a floating point exception at t = 0.37 s instead. Reducing the development time step to 0.0005 s does remove the pressure difficulty, 0 hits of the limit, but at 0.28 steps per second a 10,000 step development phase is ten hours and is not affordable. The cell aspect ratio at that level is 482 against 247 at level3, and the development phase is an impulsive start from a zero velocity field. A fourth level, level4b, is added at 5.83 um instead, aspect ratio 369, refinement ratio 1.491 from level3 rather than 1.95, and the failed attempt stays in the record.
2026-09-02T15:57:46Z  re12000_level2 complete: 2351 s wall clock, last snapshot t = 1205 s
2026-09-02T15:58:32Z  level4b smoke attempt 1 failed
2026-09-02T16:00:11Z  re12000_level4 smoke attempt 1 failed
2026-09-02T16:02:40Z  re12000_level4 smoke attempt 2 failed
2026-09-02T16:02:40Z  re12000_level4 SMOKE FAILED twice, chain stopped (see re12000_level4/smoke.out)
2026-09-02T16:06:14Z  level4b smoke attempt 2 failed
2026-09-02T16:06:14Z  level4b SMOKE FAILED twice, chain stopped (see level4b/smoke.out)
2026-09-02T16:06:52Z  re12000_level4b smoke attempt 1 failed
2026-09-02T16:10:13Z  re12000_level4b smoke attempt 2 failed
2026-09-02T16:10:13Z  re12000_level4b SMOKE FAILED twice, chain stopped (see re12000_level4b/smoke.out)
2026-09-02T16:13:17Z  level4b at 5.83 um also fails, with a floating point exception at t = 0.825 s and 10 hits of the raised pressure limit, and re12000_level4b fails the same way at t = 0.36 s. The stability boundary of the anchor's own flow-development procedure therefore lies between 8.70 um, where the pressure solve hits its shipped limit 609 times and still recovers, and 5.83 um, where it does not. The mesh family closes at three levels, 32.92, 17.08 and 8.70 um, ratios 1.9272 and 1.9645, which is exactly enough for one observed order. The remaining time goes to the Reynolds pair at levels 2 and 3, which delivers the transport-damping criterion, and to level3_p1check.
2026-09-02T16:23:16Z  re12000_level3 smoke passed. Chemistry zone: 1000/16000 cells (chemistryDepth=114 um, 6.25 %, wall-distance selection). Kinetics assigned to 100 wall-adjacent cells (kineticsWallOnly=true)
2026-09-02T16:23:42Z  level3_p1check smoke passed. Chemistry zone: 1000/16000 cells (chemistryDepth=114 um, 6.25 %, wall-distance selection). Kinetics assigned to 100 wall-adjacent cells (kineticsWallOnly=true)
2026-09-02T16:25:03Z  the re12000_level3 and level3_p1check runs were stopped by hand at 16:26Z: the study's basis changes, see the entry below.
2026-09-02T16:29:00Z  basis change. Every rate above was computed with the ADR-018 water-inventory reset active at chemistryInterval 1, where V-18 measured the reset to remove a fixed fraction of each cell's totals per chemistry call, so the wall row is stripped by an artefact whose size scales with cell volume and would contaminate an observed order. master was merged in at 4e21150, carrying B-06, and the family is regenerated with the transported excess components C_Hex and C_Oex mapped to PhreeqcRM's H and O, diffusivity 2.3e-9, exactly as configuration c of v12_surface_reaction_90C sets them up; the reset is then not consulted. The seed values, 5.754175400000 and 17.857484000000 mol/m3, come from PhreeqcRM's own equilibration of this case's SOLUTION 1 through seed_excess.sh. levels 1 to 3, the scheme A/B, the depth line and the repeat re-run on that basis. The reset-on numbers are kept as the record of the artefact.
2026-09-02T16:31:04Z  level1 smoke passed. Chemistry zone: 300/4000 cells (chemistryDepth=114 um, 7.5 %, wall-distance selection). Kinetics assigned to 100 wall-adjacent cells (kineticsWallOnly=true)
2026-09-02T16:32:46Z  ab_linearUpwind smoke passed. Chemistry zone: 500/8000 cells (chemistryDepth=114 um, 6.25 %, wall-distance selection). Kinetics assigned to 100 wall-adjacent cells (kineticsWallOnly=true)
2026-09-02T17:04:42Z  level1 complete: 2018 s wall clock, last snapshot t = 1205 s
2026-09-02T17:08:30Z  level2 smoke passed. Chemistry zone: 500/8000 cells (chemistryDepth=114 um, 6.25 %, wall-distance selection). Kinetics assigned to 100 wall-adjacent cells (kineticsWallOnly=true)
2026-09-02T17:19:34Z  ab_linearUpwind complete: 2808 s wall clock, last snapshot t = 1205 s
2026-09-02T17:22:02Z  depth_34um smoke passed. Chemistry zone: 200/8000 cells (chemistryDepth=34.16 um, 2.5 %, wall-distance selection). Kinetics assigned to 100 wall-adjacent cells (kineticsWallOnly=true)
2026-09-02T17:54:43Z  depth_34um complete: 1961 s wall clock, last snapshot t = 1205 s
2026-09-02T17:57:35Z  depth_57um smoke passed. Chemistry zone: 300/8000 cells (chemistryDepth=57 um, 3.75 %, wall-distance selection). Kinetics assigned to 100 wall-adjacent cells (kineticsWallOnly=true)
2026-09-02T17:57:35Z  level2 complete: 2945 s wall clock, last snapshot t = 1205 s
2026-09-02T18:08:10Z  level3 smoke passed. Chemistry zone: 1000/16000 cells (chemistryDepth=114 um, 6.25 %, wall-distance selection). Kinetics assigned to 100 wall-adjacent cells (kineticsWallOnly=true)
2026-09-02T18:34:46Z  depth_57um complete: 2231 s wall clock, last snapshot t = 1205 s
2026-09-02T18:39:41Z  depth_228um smoke passed. Chemistry zone: 800/8000 cells (chemistryDepth=228 um, 10 %, wall-distance selection). Kinetics assigned to 100 wall-adjacent cells (kineticsWallOnly=true)
2026-09-02T19:31:45Z  level3 complete: 5015 s wall clock, last snapshot t = 1205 s
2026-09-02T19:31:45Z  chain finished: level1 level2 level3
2026-09-02T19:41:45Z  depth_228um complete: 3724 s wall clock, last snapshot t = 1205 s
2026-09-02T19:43:39Z  repeat_level1 smoke passed. Chemistry zone: 300/4000 cells (chemistryDepth=114 um, 7.5 %, wall-distance selection). Kinetics assigned to 100 wall-adjacent cells (kineticsWallOnly=true)
2026-09-02T19:56:14Z  re12000_level2 smoke passed. Chemistry zone: 500/8000 cells (chemistryDepth=114 um, 6.25 %, wall-distance selection). Kinetics assigned to 100 wall-adjacent cells (kineticsWallOnly=true)
2026-09-02T20:15:04Z  re12000_level3 smoke passed. Chemistry zone: 1000/16000 cells (chemistryDepth=114 um, 6.25 %, wall-distance selection). Kinetics assigned to 100 wall-adjacent cells (kineticsWallOnly=true)
2026-09-02T20:18:48Z  repeat_level1 complete: 2109 s wall clock, last snapshot t = 1205 s
2026-09-02T20:18:48Z  chain finished: ab_linearUpwind depth_34um depth_57um depth_228um repeat_level1
2026-09-02T20:32:21Z  family complete on the transported-excess basis. level1 3.096876e-07, level2 2.876368e-07, level3 2.839627e-07 kg/m2s over 605 to 1205 s; level2 to level3 -1.277 % on the rate and 2.056 % on the wall-row profile; observed order 2.7468, outside 1 to 2, so no Grid Convergence Index is quoted. Scheme A/B -0.128 %, depth line flat to 11 parts per million across a factor of 6.7, repeat run bit-identical. re12000_level2 and re12000_level3 left running; post.py prints AC5 when they finish.
2026-09-02T20:45:31Z  re12000_level2 complete: 2957 s wall clock, last snapshot t = 1205 s
2026-09-02T20:45:31Z  chain finished: re12000_level2
2026-09-02T21:34:19Z  re12000_level3 complete: 4755 s wall clock, last snapshot t = 1205 s
2026-09-02T21:34:19Z  chain finished: re12000_level3
2026-09-03T05:57:06Z  re12000_level3 smoke passed. Chemistry zone: 1000/16000 cells (chemistryDepth=114 um, 6.25 %, wall-distance selection). Kinetics assigned to 100 wall-adjacent cells (kineticsWallOnly=true)
2026-09-03T06:59:04Z  re12000_level3 complete: 3718 s wall clock, last snapshot t = 1205 s
2026-09-03T06:59:04Z  chain finished: re12000_level3
