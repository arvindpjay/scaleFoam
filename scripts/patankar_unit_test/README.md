# Patankar linearization unit test

Week-1 verification artifact for ADR-053. Confirms the analytical
`S_P = n * Omega * R / (c_Ca * (Omega - 1))` formula is structurally
correct against a full PHREEQC-speciation finite-difference reference.

## What this tests

- **Scope:** the wall-cell reaction-sensitivity formula used to move the
  chemistry sink from the explicit source to the implicit diagonal in
  `cEqn.H` (see ADR-053 Decision 2).
- **Method:** for each operating point (`T`, `c_Ca`, fixed other species
  at Pääkkönen-style synthetic hard water composition), compute the
  analytical `S_P`, then compare against a central finite-difference
  `dR/dc_Ca` obtained by solving PHREEQC speciation at `c_Ca ± eps`.
- **Result:** the bare formula over-estimates the true `dR/dc_Ca` by
  10–49 % across the V-10b envelope. The gap is captured by an
  effective exponent `alpha = d ln Omega / d ln c_Ca` in [0.67, 0.91]
  that reflects activity-coefficient variation and CaCO3(aq) ion
  pairing. The over-estimate is in the stabilizing direction and mass
  balance is preserved at the reference state regardless.

## Files

- `unit_test_sp.py` — the test driver. Run directly with `python3`.
- `sp_unit_test_report.txt` — tabulated results + implementation verdict.
- `sp_analytical_vs_fd.png` — plot: analytical vs FD, and bias vs Omega.

## Dependencies

- `phreeqpython` (pip-installable; wraps IPhreeqc).
- `numpy`, `matplotlib`.

## Reproducibility

```bash
cd ~/scaleFoam/scripts/patankar_unit_test
python3 unit_test_sp.py
```

Deterministic — no randomness. FD is converged at `eps_rel = 1e-3`
(checked at `eps_rel = 1e-5`, identical to 6 sig figs).

## Verdict

GO on ADR-053 Week-1 checkpoint. Formula is correct in sign and
structure; quantitatively within factor 1.1–1.5 of truth; correction
pathway identified. Proceed to Week-2 (solver implementation) when
post-proposal schedule allows.
