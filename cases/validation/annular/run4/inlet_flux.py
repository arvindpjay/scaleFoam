#!/usr/bin/env python3
"""C-V1: the inlet mass flux the solver actually carries.

The inlet pairs a `fixedValue` velocity with a pressure condition.  With
`zeroGradient` on p_rgh and gravity on, the pressure equation cannot correct a
boundary flux whose normal gradient it is told is zero, and the buoyancy term
is left out of the inlet flux.  `fixedFluxPressure` restores it.  This script
measures the difference on the solver's own phi field rather than asserting it
from the dictionary.

Usage:  python3 inlet_flux.py <sub-case directory> [time]
"""

import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import foamio
import generate as G

# The inlet velocity is prescribed, so the mass flux the boundary should
# carry is the INLET density times u A, not the reference density times u A.
# With the Boussinesq equation of state the solver's own inlet rho is
# rho0*(1 - beta*(T_in - T0)) = 1002.35 kg/m3 at 18 C against a rho0 of 990.5
# at the 44 C reference, so the two references differ by 1.196 per cent and
# the volumetric reference is the one the criterion is about.  A-16 quoted its
# 87.1 and 69.9 per cent against rho0 u A; both references are printed here.
NOMINAL = G.RHO0 * G.U_BULK * G.A_C * G.WEDGE_FRACTION      # kg/s per wedge


def rho_inlet(case, t):
    """The solver's own inlet density, or the Boussinesq value at T_in."""
    p = os.path.join(case, t, "fluid", "rho")
    if os.path.exists(p):
        v = foamio.read_patch(p, "inlet")
        if v is not None and np.atleast_1d(v).size:
            return float(np.mean(np.atleast_1d(v)))
    return G.RHO0 * (1.0 - G.BETA * (G.T_IN - G.T0))


def inlet_flux(case, t=None):
    t = t or foamio.latest_time(case)
    phi = foamio.read_patch(os.path.join(case, t, "fluid", "phi"), "inlet")
    if phi is None:
        raise RuntimeError(f"no inlet phi in {case}/{t}/fluid/phi")
    return t, float(-np.atleast_1d(phi).sum())


def main():
    case = sys.argv[1] if len(sys.argv) > 1 else "."
    t = sys.argv[2] if len(sys.argv) > 2 else None
    t, m = inlet_flux(case, t)
    rho_in = rho_inlet(case, t)
    nom_in = rho_in * G.U_BULK * G.A_C * G.WEDGE_FRACTION
    frac0 = 100.0 * m / NOMINAL
    frac = 100.0 * m / nom_in
    prgh = "unknown"
    p = os.path.join(case, t, "fluid", "p_rgh")
    if os.path.exists(p):
        txt = open(p).read()
        i = txt.find("inlet")
        if i > 0:
            seg = txt[i:i + 260]
            prgh = ("fixedFluxPressure" if "fixedFluxPressure" in seg
                    else "zeroGradient" if "zeroGradient" in seg else "other")
    print(f"  C-V1 inlet flux at t = {t} s, inlet p_rgh = {prgh}")
    print(f"       sum(phi)          = {m:.6e} kg/s")
    print(f"       rho0 u A          = {NOMINAL:.6e} kg/s (rho0 = {G.RHO0}, the "
          f"44 C reference)  -> {frac0:.3f} %")
    print(f"       rho(T_in) u A     = {nom_in:.6e} kg/s (rho_in = {rho_in:.4f}, "
          f"the density the inlet patch carries)  -> {frac:.3f} %")
    print(f"       C-V1 {'PASS' if abs(frac - 100.0) <= 1.0 else 'FAIL'} "
          f"(criterion: within 1 % of rho(T_in) u A, the prescribed volumetric "
          f"flux)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
