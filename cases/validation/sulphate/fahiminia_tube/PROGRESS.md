# F-18: the calcium sulphate case, progress log

Appended after every run.  Newest last.

## 2026-09-02

- Branch `f18g-gypsum` from scaleFoam master `daee524`; documents on
  `f18g-docs` from PhdResearch master `119c178`.  Private binary in
  `~/scaleFoam-wt/f18g/bin`, never the shared one.
- Specification written first: the research repository.
- Solver: `phreeqcMineral` added (default `Calcite`, so the default path is
  unchanged); the carbonate equilibrium-coefficient lookup made conditional on
  the hydrogen-drift correction actually being active, without which
  `pitzer.dat` cannot be loaded at all; an unmapped `phreeqcName` promoted from
  a warning to a fatal error.  `Alltest` 4 of 4 after each change.
- Verification 1 (gypsum saturation against the database line): PASS.  Worst
  residual 4.9e-10 in log K at 1 atm, gypsum and anhydrite, on both databases,
  25 to 90 C.  The 6.45 atm run differs from the 1 atm line by the `-Vm` volume
  correction, +3.1e-3 to +4.7e-3 in log K, which is reported and not an error.
- Database decision: the test water's ionic strength is 0.1498 mol/kgw on
  `pitzer.dat` and 0.0922 to 0.1220 on `phreeqc.dat`, the difference being that
  the association model puts 23 to 52 % of the calcium into a neutral CaSO4 ion
  pair.  Above the 0.1 mol/kgw threshold either way, so `pitzer.dat` is the case
  database; `phreeqc.dat` is the sensitivity, and the two agree on Omega to 4 %.
  Neither database carries bassanite; both carry gypsum and anhydrite with
  temperature-dependent analytical expressions.
- Anhydrite becomes supersaturated at 42.3 C and overtakes gypsum in saturation
  index at 56.1 C (`pitzer.dat`; 31.8 C and 46.9 C on `phreeqc.dat`), so the
  model precipitates the metastable phase deliberately, on Fahiminia's own
  identification of the deposit.
- Two defects found by building the case, both now closed in the solver:
  `phreeqcName S(6)` maps to nothing, because the library's component is the
  element `S`, and the old code accepted that with a warning while transporting
  the species and never reacting it; and the carbonate coefficient table
  refused `pitzer.dat` outright for a correction the case does not use.
- Verification 2 and 3 (kinetic precipitation, mass conservation): PASS.  The
  interesting one is the balance.  On a fixed cell volume the calcium and
  sulphur inventories appear to GAIN 1.3e-5 of themselves over the run.  That
  drift is the water of crystallisation: gypsum takes two waters per mole out
  of the solution, the solution shrinks while the cell does not, and the mol/L
  basis inflates what remains.  The predicted drift is 1.22e-5 against the
  1.32e-5 observed, 8 %, and the corrected balances close to 9.9e-7 and 8.6e-7.
  Calcite removes no water and cannot exercise this.
- Mesh: 193 axial by 50 radial in the water plus 4 in the tube wall, 10,422
  cells, wall cell 9.909 um, y+ about 0.7.  An earlier 386 by 80 mesh at
  4.013 um was abandoned on cost, not on accuracy; the case is reaction
  controlled so the near-wall resolution is not the binding constraint.
- Clean state converged to 7e-5 K between writes.  Modelled interface
  temperature runs 1.8 to 2.9 K BELOW the measured clean wall temperatures of
  run 706, and the axial slope is 14.629 K/m against the measured 14.671, that
  is 0.3 %.  AC-3a (2 K per station) therefore FAILS at 2.89 K while AC-3b
  passes.  The offset is a uniform 9 % difference in the convective
  coefficient, not a profile error, and Fahiminia's thesis records the bulk
  entering the heated section near 55.6 C for run 703 against the 50 C tank
  temperature the paper quotes, which is ambiguity of the same size.

## 2026-09-02, later

- `routeThermal/base` complete: 17 500 s in **80 macro-steps** and 154 s of
  execution on 2 threads at `nice -n 10`.  Peak deposit 47.207 um.  The
  chemistry-free law's areal rate at the outlet station is
  2.3999e-5 mol/(m2 s), against the 2.3705e-5 the closed form predicts from the
  clean state and the same constants, 1.2 %.
- With the onset at 340 K, 188 of the 193 wall faces are above it; the five
  below are the inlet faces where the surface is still under 67 C.
- Post-processing defect found and fixed: `scaleThickness` is stored in the
  wall-adjacent CELL and the patch value of that field is written as zero, so
  the profile must be taken from the internal field at the wall cell row, not
  from the interface patch.  Reading the patch gave a deposit of exactly zero
  at every write and every station, which is the kind of silence that looks
  like a physical result.
- The chemistry-free path's front span, tau(T1)/tau(T10), is **3.11** against
  the measured 6.54.  That is a pure Arrhenius ordering: the closed form gives
  exp[(E/R)(1/T1 - 1/T10)] = 3.193, times 0.970 for the small difference in the
  threshold thickness between the two stations, that is 3.096.

## 2026-09-02, the discriminating test

- The sharpest test in the dataset needs no solver run at all, and it is now
  part of `post.py`.  Fahiminia's four delay-time runs sit at one velocity and
  differ only in concentration, 3128 to 3600 ppm.  Taking each water's gypsum
  saturation at a COMMON 80 C wall from the verification's own 0-D calculation,
  so that no thermal difference between the runs enters, gives Omega of 1.4068,
  1.4856, 1.5383 and 1.6348.
- A second-order growth law in (Omega - 1) predicts a delay-time span of
  **2.44** across that range.  The measurement is **16.78** at the outlet
  station and 10.73 at the inlet.  The growth law is **6.9 times too weak**.
- Classical nucleation, with Fahiminia's own fitted slope K = 0.48 and his own
  reported supersaturation ratios, predicts **16.95** against the 16.78
  measured, that is **1.0 %**.
- The conclusion is specific: the sulphate front is a front of NUCLEATION
  times, and no growth-rate law of this form can carry its concentration
  sensitivity.  Along the tube the model does much better, because there the
  ordering is set by temperature and the concentration is common to every
  station.

## 2026-09-02, the tube result

- `routeGypsum/base` complete: 17 500 s of physical time, macro-stepping from
  10 s, peak deposit 12.181 um.  `routeThermal/base` complete in 80 macro-steps
  and 154 s of execution.
- **The specification's calibration argument fails, and the run is why.**
  Section 5.3 of the specification argued that the growth is exactly linear in
  A_r, so one run measures the rate profile and the prefactor follows in closed
  form.  That holds only in the reaction-controlled limit.  The wall row
  depletes 17 % over the run (calcium 24.175 to 20.392 mol/m3, wall Omega
  1.5261 to 1.3858) and the areal rate falls from 2.381 to 0.421 mol/(m3 s), a
  factor of 5.7, while the fluid temperature is constant to five figures.  The
  raw model is therefore reported and the linear rescaling is written to the
  CSV unscored.
- The a priori mass transfer Damkohler number was about 0.04, that is firmly
  reaction controlled.  It was wrong.  Assumption A-11 of the specification
  argued the near-wall resolution away on the strength of that number; the wall
  cell is 9.909 um against a concentration sublayer of order 4 um at Sc about
  440, so a wall-normal refinement is the first thing this case needs next.
- **With the chemistry on the front is FLATTER, not steeper.**  Span
  tau(T1)/tau(T10) 2.198 with chemistry, 3.102 without it, 6.542 measured.  On
  a clean wall the retrograde saturation term would steepen the front by 1.34;
  the run flattens it by 0.708, because the hot end reacts fastest and depletes
  most.  Same mechanism as the annular case, measured rather than argued.
- The chemistry-free path lands 9 of 9 stations within a factor of 2 (ratios
  0.56 to 1.27) and the gypsum path 6 of 9 (1.28 to 2.45).  That is not
  evidence that the chemistry-free path is the better model: its prefactor was
  taken from the gypsum path's clean-wall rate and it carries no supply
  limitation at all.
- The rate the run needs, once its own transport is included, is
  1.19e-4 mol/(m2 s), within 7 % of Helalizadeh's independently fitted
  constants converted to this form.  Krause's are 1.8 times high and Najibi's
  6 times low on the clean-wall basis.
- **The induction-gate law carries what the growth law cannot.**  With A and B
  fitted to two of the forty measured delay times, log10 t_ind = A + B/(T^3
  (ln Omega)^2) predicts 32 of the other 38 within a factor of 2 and 25 within
  1.5, geometric mean ratio 0.991.  A = 1.885710, B = 1.377142e7 K3, against
  the solver's provisional calcite B of 5.729808e8: gypsum's is 42 times
  smaller.  Running the gate inside the solver is the next run.
- AC-8, the macro-step against an un-accelerated run, is NOT TESTED: outside
  the compute budget here.  The macro-step code is unchanged from the
  front-migration demonstration, where it agreed with an un-accelerated run to
  -0.050 % on a thermal deposit.
