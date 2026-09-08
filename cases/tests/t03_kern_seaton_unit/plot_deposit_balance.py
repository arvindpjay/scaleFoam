#!/usr/bin/env python3
"""
T-03 companion plot: the deposit balance the accounting fields make visible.

WHY THIS PLOT EXISTS.  The Kern-Seaton removal term was added, and then its
mass-balance accounting, with no figure at any point -- the only artifacts were
a pass/fail line from the unit test and a numeric log entry.  That is not
enough to see whether the balance closes for the right reason or by accident.

WHAT IT SHOWS.  Left: the three tracked quantities over a 20-day run at the
nominal K_r.  Gross deposition rises linearly; the wall thickness saturates at
the Kern-Seaton asymptote; the difference is the detached material, which is
the quantity that previously went nowhere.  Right: the closure residual,
deposited - removed - on_wall, over the same run and across the stiff and
clipping regimes.  It is at the floating-point floor, which is the claim U-7
makes and this draws.

Note this is the DEPOSIT balance, not the species balance.  Removed CaCO3
leaves as detached solid; it is deliberately not returned to solution, because
the bulk is supersaturated.  PhreeqcRM still holds the material as kinetic
calcite, so the chemical inventory was never at risk.

Mirrors the update rule in src/scaleFoam/fluid/scaleAccumulation.H.
Usage: python3 plot_deposit_balance.py   ->  t03_deposit_balance.png
"""

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

PHI_D = 14.0e-6 / 86400.0     # m/s, ~14 um/day
TAU = 0.07                    # Pa, Re = 6000
KR = 4.63e-5                  # m.s/kg, 50 um asymptote


def update(x0, phi_d, Kr, tauW, dt):
    """Exact update for constant coefficients -- mirror of the solver."""
    a = Kr * tauW
    if a * dt < 1e-8:
        return max(x0 + phi_d * dt, 0.0)
    decay = np.exp(-a * dt)
    return max(x0 * decay + (phi_d / a) * (1.0 - decay), 0.0)


def march(phi_d, Kr, dt, n, x_init=0.0):
    """Return (t, thickness, deposited, removed) with the solver's bookkeeping."""
    t = np.empty(n + 1); x = np.empty(n + 1)
    dep = np.empty(n + 1); rem = np.empty(n + 1)
    t[0], x[0], dep[0], rem[0] = 0.0, x_init, x_init, 0.0
    for k in range(n):
        x0 = x[k]
        xn = update(x0, phi_d, Kr, TAU, dt)
        x[k + 1] = xn
        dep[k + 1] = dep[k] + phi_d * dt
        rem[k + 1] = rem[k] + (x0 + phi_d * dt) - xn
        t[k + 1] = t[k] + dt
    return t, x, dep, rem


def main():
    dt, n = 3600.0, 480                      # 20 days at 1 h
    t, x, dep, rem = march(PHI_D, KR, dt, n)
    td = t / 86400.0
    x_inf = PHI_D / (KR * TAU)
    tau_c = 1.0 / (KR * TAU) / 86400.0

    fig, (axA, axB) = plt.subplots(1, 2, figsize=(10.0, 3.8))

    # ---- A: where the deposited material goes ----
    axA.plot(td, dep * 1e6, lw=1.8, color="#b45309",
             label=r"deposited  $\int\phi_d\,dt$")
    axA.plot(td, x * 1e6, lw=1.8, color="#1d4ed8",
             label=r"on the wall  $x_f$")
    axA.plot(td, rem * 1e6, lw=1.8, color="#047857",
             label=r"detached  $\int\phi_r\,dt$")
    axA.axhline(x_inf * 1e6, ls=":", lw=1.1, color="#1d4ed8")
    axA.annotate(rf"$x_{{f,\infty}}=\phi_d/(K_r\tau_w)={x_inf*1e6:.0f}$ µm",
                 xy=(td[-1], x_inf * 1e6), xytext=(-8, 6),
                 textcoords="offset points", ha="right", fontsize=7.5,
                 color="#1d4ed8")
    axA.axvline(tau_c, ls="--", lw=0.9, color="0.55")
    axA.annotate(rf"$\tau_c={tau_c:.1f}$ d", xy=(tau_c, 0), xytext=(4, 8),
                 textcoords="offset points", fontsize=7, color="0.4")
    axA.set_xlabel("time (days)")
    axA.set_ylabel(r"thickness (µm)")
    axA.set_title("Deposited = on the wall + detached", fontsize=10)
    axA.grid(alpha=0.25, lw=0.4)
    axA.legend(fontsize=7.5, loc="upper left", framealpha=0.95)

    # ---- B: the closure residual, across regimes ----
    cases = [
        ("nominal $K_r$, 20 d", KR, PHI_D, 3600.0, 480, 0.0),
        (r"stiff, $a\Delta t \gg 1$", 1.0e2, PHI_D, 1.0e4, 200, 0.0),
        ("pure decay, $\\phi_d=0$", KR, 0.0, 3600.0, 480, 5.0e-6),
        ("clipping regime", 1.0e6, PHI_D, 1.0e4, 50, 5.0e-6),
    ]
    for lab, Kr, phi, dtc, nc, x0 in cases:
        # march() already seeds dep[0] = x_init, so the invariant is complete
        # as returned. Adding x0 again here double-counted it and showed a 50 %
        # residual on the two seeded cases -- a bug in this script, not the
        # solver, and one the per-series labels are what caught.
        tc, xc, dc, rc = march(phi, Kr, dtc, nc, x_init=x0)
        resid = np.abs(dc - rc - xc)
        scale = np.maximum(np.abs(dc), 1e-30)
        rel = resid / scale
        # Two of these regimes close EXACTLY -- the residual is 0.0, which a log
        # axis cannot draw. Report the worst value in the label so a flat-zero
        # series is still informative rather than an invisible line on the floor.
        worst = rel.max()
        tag = "exactly 0" if worst == 0.0 else f"max {worst:.0e}"
        axB.semilogy(np.arange(nc + 1), np.maximum(rel, 2e-18),
                     lw=1.4, label=f"{lab} — {tag}")
    axB.axhline(1e-12, ls="--", lw=1.0, color="#b91c1c")
    axB.annotate("U-7 tolerance $10^{-12}$", xy=(0, 1e-12), xytext=(6, 6),
                 textcoords="offset points", fontsize=7, color="#b91c1c")
    axB.set_xlabel("step")
    axB.set_ylabel(r"$|x_{dep}-x_{rem}-x_f|\,/\,x_{dep}$")
    axB.set_ylim(1e-18, 1e-9)
    axB.axhline(2e-18, lw=3.0, color="0.85", zorder=0)
    axB.set_title("Residual sits at the floating-point floor", fontsize=10)
    axB.grid(alpha=0.25, lw=0.4, which="both")
    axB.legend(fontsize=7, loc="upper left", framealpha=0.95)

    fig.tight_layout()
    fig.savefig("t03_deposit_balance.png", dpi=160)
    fig.savefig("t03_deposit_balance.pdf")
    print("wrote t03_deposit_balance.png")
    print(f"  x_inf = {x_inf*1e6:.1f} um, tau_c = {tau_c:.2f} d")
    print(f"  after 20 d: on wall {x[-1]*1e6:.2f} um, "
          f"detached {rem[-1]*1e6:.2f} um, deposited {dep[-1]*1e6:.2f} um")


if __name__ == "__main__":
    main()
