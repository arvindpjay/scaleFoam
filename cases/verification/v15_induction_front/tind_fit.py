#!/usr/bin/env python3
"""
Provisional CaCO3 heterogeneous-nucleation induction law for the scaleFoam
induction gate (upgrade-programme row B-03).

    log10(t_ind) = A + B / (T^3 (ln Omega)^2)      t_ind in s, T in K

Functional form: classical steady-state nucleation with a heterogeneous
correction folded into the constants.  Amjad and Demadis (2015) eq 3.18
(Zotero 6D54NMKA) gives ln t_ind = ln(n0/A0) + 16 pi gamma^3 v^2 /
(3 k^3 T^3 (ln S)^2); the heterogeneous factor f(theta) < 1 of their eq 3.11
multiplies the numerator.  Klepetsanis et al. (1999) eq 7 (VIBTBUFJ) use the
identical base-10 T^-3 form for CaSO4.2H2O at 25-80 degC; Mwaba et al. (2006)
eqs 5-6 (5XFKZHJE) use it for CaSO4 with f(theta) = 0.01 for heterogeneous
nucleation.  A and B are lumped constants here, not resolved into gamma and
theta: no fitted contact angle for CaCO3 on a heated surface exists in the
corpus.

SOURCE DATA.  Turner and Smith (1998), Ind. Eng. Chem. Res. 37(2), 439-448
(FXSLTYU2), the only heated-surface CaCO3 study in the corpus that reports
induction quantitatively.  The paper publishes NO induction-time table.  What
it publishes is:

  Table 1  T_s at the midpoint of the heated test section;
  Table 2  the supersaturation ratio S at T_b and at T_s.  Their eq 5 defines
           S = [Ca][CO3] f_D^2 / K_s, the ion activity product over the
           solubility product -- the same quantity the solver reports as
           Omega = 10^SI.  No conversion is needed;
  Table 3  precipitation rates W (mol m-2 s-1) in the induction stage and in
           the post-induction stage.

and, in the Discussion (p. 444):

  "The duration of the induction period decreases with increasing deposition
   rate, which suggests that the transition to a higher deposition rate is
   prompted by the accumulation of a critical mass of deposit.  The deposit
   mass that marks the end of the induction period is approximately
   0.5 g/m^2."

Three experiments -- 10, 11 and 13 -- report BOTH an induction-stage and a
post-induction rate, so in those three the induction period began and ended
inside the run and t_ind is recoverable as

    t_ind = M_c / (M_CaCO3 W_ind).

One induction time is stated directly: experiment 11, "The induction phase
lasted about 5 h in this experiment" (p. 442), at S = 8.1 and T_s = 60 degC.
M_c is set from that value, because M_c enters log10(t_ind) as an ADDITIVE
CONSTANT ONLY -- it shifts A and leaves B exactly unchanged.  The resulting
M_c = 0.216 g/m^2 is 2.31x smaller than the paper's own "approximately
0.5 g/m^2"; the paper is internally inconsistent by that factor and both
bases are reported below.

FIVE LOWER BOUNDS.  Experiments 1, 2, 5, 8 and 12 have S(T_s) < 7 and report
only an induction-stage rate: "For experiments where S < 7, the precipitation
of calcium carbonate remained in this preliminary, or induction, stage for
the duration of the test (i.e., generally < 40 h)" (p. 442).  Each is a
one-sided constraint t_ind > 40 h.  They are NOT fitted as points; they are
imposed as inequality constraints, because ignoring them produces a law that
places three of them at 11-35 h, contradicting the source that supplied the
three fitted points.

Two fits are reported.  The BOUND-RESPECTING fit is the shipped default.
"""
import numpy as np
from scipy.optimize import minimize

M_CACO3 = 0.10009                    # kg/mol
T_ANCHOR = 5.0 * 3600.0              # s, exp 11, stated in the text
T_CENSOR = 40.0 * 3600.0             # s, "generally < 40 h"

# exp: (T_s degC [Table 1], S at T_s [Table 2], W_induction mol/m2/s [Table 3])
FITTED = {10: (76.0, 9.3, 4.0e-7),
          11: (60.0, 8.1, 1.2e-7),
          13: (60.0, 12.8, 5.8e-7)}
CENSORED = {1: (41.0, 2.4), 2: (41.0, 3.1), 5: (63.0, 6.8),
            8: (61.0, 6.7), 12: (60.0, 6.6)}

SCALE = 1e9                          # conditions the design variable


def design(Ts_C, S):
    """1 / (T^3 (ln Omega)^2), scaled by 1e9 for conditioning."""
    T = np.asarray(Ts_C, float) + 273.15
    return SCALE / (T**3 * np.log(np.asarray(S, float))**2)


def data(Mc):
    ex = sorted(FITTED)
    Ts = np.array([FITTED[e][0] for e in ex])
    S = np.array([FITTED[e][1] for e in ex])
    W = np.array([FITTED[e][2] for e in ex])
    t = Mc / (M_CACO3 * W)
    return ex, Ts, S, W, t, design(Ts, S), np.log10(t)


def unconstrained(Mc):
    _, _, _, _, _, X, y = data(Mc)
    (A, b), *_ = np.linalg.lstsq(np.vstack([np.ones_like(X), X]).T, y,
                                 rcond=None)
    return A, b


def constrained(Mc):
    _, _, _, _, _, X, y = data(Mc)
    Xc = np.array([design(*CENSORED[e]) for e in sorted(CENSORED)])
    lb = np.log10(T_CENSOR)
    obj = lambda p: float(np.sum((y - (p[0] + p[1] * X))**2))
    cons = [{'type': 'ineq', 'fun': (lambda p, x=x: p[0] + p[1] * x - lb)}
            for x in Xc]
    best = None
    for guess in ([2.13, 0.343], [0.0, 0.8], [-2.0, 1.2], [-5.0, 1.6],
                  [1.0, 0.6]):
        r = minimize(obj, guess, constraints=cons, method='SLSQP',
                     options={'maxiter': 5000, 'ftol': 1e-16})
        if r.success and (best is None or r.fun < best.fun):
            best = r
    return best.x


def report(label, Mc, A, b):
    ex, Ts, S, W, t, X, y = data(Mc)
    B = b * SCALE
    print(f"\n=== {label} ===")
    print(f"M_c = {Mc*1e3:.4f} g/m2")
    print(f"{'exp':>4} {'Ts/degC':>8} {'Omega':>7} {'W_ind':>11} "
          f"{'t_ind/s':>9} {'t_ind/h':>8} {'log10 t':>9} {'fit':>8} "
          f"{'resid':>8} {'factor':>8}")
    for k, e in enumerate(ex):
        f = A + b * X[k]
        print(f"{e:>4} {Ts[k]:>8.1f} {S[k]:>7.2f} {W[k]:>11.3e} "
              f"{t[k]:>9.0f} {t[k]/3600:>8.2f} {y[k]:>9.4f} {f:>8.4f} "
              f"{y[k]-f:>+8.4f} {10**(y[k]-f):>8.3f}")
    res = y - (A + b * X)
    print(f"A = {A:.6f}   B = {B:.6e} K^3   "
          f"(t_ind in s, T in K, Omega = IAP/Ksp)")
    print(f"residuals log10 t: rms = {np.sqrt(np.mean(res**2)):.4f}, "
          f"max |r| = {np.max(np.abs(res)):.4f} "
          f"({10**np.max(np.abs(res)):.3f}x); n = {len(ex)} points, "
          f"2 parameters")
    ok = True
    print(f"lower bounds (must be >= 40 h = {T_CENSOR:.0f} s):")
    for e in sorted(CENSORED):
        x = design(*CENSORED[e])
        ti = 10 ** (A + b * x)
        good = ti >= T_CENSOR - 1.0
        ok &= good
        print(f"{e:>4} Ts={CENSORED[e][0]:>5.1f} Omega={CENSORED[e][1]:>5.2f}"
              f"  t_ind = {ti:>10.4g} s = {ti/3600:>10.4g} h   "
              f"{'OK' if good else 'VIOLATED'}")
    print(f"lower-bound check: {'PASS' if ok else 'FAIL'}")
    return A, B


def contours(A, b):
    print("\nOmega required for a given t_ind (shipped law):")
    print(f"{'T_s/degC':>9}" + "".join(f"{h:>11}" for h in
          ("0.5 h", "1 h", "5 h", "10 h", "40 h")))
    for Tc in (50.0, 60.0, 70.0, 80.0, 90.0):
        row = f"{Tc:>9.0f}"
        for th in (1800., 3600., 18000., 36000., 144000.):
            d = np.log10(th) - A
            if d <= 0:
                row += f"{'-':>11}"
            else:
                lnOm = np.sqrt(b * SCALE / ((Tc + 273.15)**3 * d))
                row += f"{np.exp(lnOm):>11.3f}"
        print(row)


def surface_energy(B):
    """Back the fitted barrier out into a surface energy, as a plausibility
    check on the fit.  Classical nucleation gives

        B = 16 pi f(theta) gamma^3 v^2 / (3 k^3 ln 10)

    (Amjad and Demadis 2015 eqs 3.11, 3.18, converted to base 10), with v the
    molecular volume of a calcite growth unit, V_m / (N_A nu), and f(theta) the
    heterogeneous correction, 1/4 (2 + cos a)(1 - cos a)^2, which is 1 for
    homogeneous nucleation and falls toward zero on a wetting substrate.

    Two conventions have to be carried, because the law here is fitted in
    ln(Omega) and classical theory writes ln S with S = Omega^(1/nu), nu = 2 for
    calcite.  Adopting the classical convention divides the fitted B by 4 and
    changes not one fitted induction time.

    This is a check that the fit is not physically absurd.  It is NOT evidence
    that the law is accurate: gamma and f(theta) are not independently known for
    CaCO3 on a heated metal surface, which is gap G-7.
    """
    kB = 1.380649e-23
    NA = 6.02214076e23
    Vm, nu = 36.93e-6, 2.0
    v = Vm / (NA * nu)
    print(f"\nSurface energy implied by the fitted barrier "
          f"(v = {v:.4e} m3 per growth unit):")
    print(f"{'convention':>28}" + "".join(f"{'f='+str(f):>12}"
                                          for f in (0.01, 0.1, 0.4, 1.0)))
    for conv, lab in ((1.0, 'S = Omega, as fitted'),
                      ('4', 'S = Omega^(1/2), nu = 2')):
        c = 1.0 if conv == 1.0 else 4.0
        row = f"{lab:>28}"
        for f in (0.01, 0.1, 0.4, 1.0):
            g3 = 3.0*(B/c)*kB**3*np.log(10.0) / (16*np.pi*f*v**2)
            row += f"{g3**(1/3)*1e3:>12.1f}"
        print(row + "   mJ/m2")
    print("   Reported range of the most reliable calcite surface energies: "
          "60 to 100 mJ/m2")
    print("   (Myasnikov et al. 2013, which cites Soehnel and Mullin at 83 and "
          "85 mJ/m2)")


if __name__ == "__main__":
    Mc11 = T_ANCHOR * FITTED[11][2] * M_CACO3     # exp-11-anchored
    Mc05 = 0.5e-3                                  # as stated in the paper

    A_u, b_u = unconstrained(Mc11)
    report("UNCONSTRAINED three-point fit, exp-11-anchored M_c",
           Mc11, A_u, b_u)

    A_u5, b_u5 = unconstrained(Mc05)
    report("UNCONSTRAINED three-point fit, M_c = 0.5 g/m2 as stated",
           Mc05, A_u5, b_u5)
    print(f"\nB identical to {abs(b_u-b_u5)*SCALE:.3e} K^3 between the two "
          "M_c bases, as it must be: M_c shifts A only "
          f"(dA = {A_u5-A_u:+.4f}, a factor {10**(A_u5-A_u):.3f}).")

    A_c, b_c = constrained(Mc11)
    A_ship, B_ship = report(
        "BOUND-RESPECTING fit, exp-11-anchored M_c  [SHIPPED DEFAULT]",
        Mc11, A_c, b_c)

    A_c5, b_c5 = constrained(Mc05)
    report("BOUND-RESPECTING fit, M_c = 0.5 g/m2 as stated  [SENSITIVITY]",
           Mc05, A_c5, b_c5)

    contours(A_ship, b_c)

    print("\nCross-check against the two statements Turner and Smith make "
          "in words, neither of which was fitted as a point:")
    for Tc, th, what in ((60.0, T_ANCHOR, "exp 11: about 5 h at Omega 8.1"),
                         (60.0, T_CENSOR, "no transition within 40 h "
                                          "below Omega 7")):
        d = np.log10(th) - A_ship
        lnOm = np.sqrt(B_ship / ((Tc + 273.15)**3 * d))
        print(f"  {what:<48} -> law gives Omega = {np.exp(lnOm):.3f}")

    surface_energy(B_ship)

    print(f"\nSHIPPED DEFAULTS for speciesProperties:")
    print(f"  inductionA   {A_ship:.6f};")
    print(f"  inductionB   {B_ship:.6e};")
