#!/usr/bin/env python3
"""Graetz problem with a boundary condition of the third kind: eigenvalues.

Parallel plates at eta = -1 and +1, fully developed Poiseuille flow
u/u_m = (3/2)(1 - eta^2).  One wall reacts to first order, the other is inert:

    phi'' + lambda^2 (3/2)(1 - eta^2) phi = 0
    phi'(-1) = 0                         inert wall
    phi'(1) + Da phi(1) = 0              reacting wall,  Da = k_1 b / D

The bulk-mean eigenfunction and the local Sherwood number on D_h = 4b are

    phi_m = (1/2) INT_-1^1 (3/2)(1 - eta^2) phi d(eta)
    Sh    = -4 phi'(1) / (phi_m - phi(1))

Solved by shooting.  The two limits are the tabulated Shah and London (1978)
values for one reacting wall, 5.385 with a prescribed flux and 4.861 with a
prescribed concentration; both are recovered below without being assumed.
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

def _shoot(lam, Da):
    def f(e, s): return [s[1], -lam*lam*1.5*(1.0-e*e)*s[0]]
    r = solve_ivp(f, (-1.0, 1.0), [1.0, 0.0], rtol=1e-12, atol=1e-14,
                  dense_output=True, method='DOP853')
    return r

def residual(lam, Da):
    r = _shoot(lam, Da)
    phi, dphi = r.y[0][-1], r.y[1][-1]
    return dphi + Da*phi

from functools import lru_cache

@lru_cache(maxsize=512)
def eigen(Da, lam_hi=1.2, n=240):
    """Smallest positive eigenvalue and the derived Sherwood number."""
    lams = np.linspace(1e-7, lam_hi, n)
    res  = np.array([residual(l, Da) for l in lams])
    idx  = np.where(np.sign(res[:-1]) != np.sign(res[1:]))[0]
    if len(idx) == 0:
        raise RuntimeError(f"no eigenvalue bracketed for Da = {Da}")
    lam = brentq(residual, lams[idx[0]], lams[idx[0]+1], args=(Da,),
                 xtol=1e-14, rtol=8.9e-16)
    r   = _shoot(lam, Da)
    eta = np.linspace(-1.0, 1.0, 4001)
    phi = r.sol(eta)[0]
    phim = 0.5*np.trapezoid(1.5*(1.0-eta*eta)*phi, eta)
    phiw, dphiw = r.y[0][-1], r.y[1][-1]
    return lam*lam, -4.0*dphiw/(phim - phiw), phim, phiw

if __name__ == '__main__':
    print("  Robin-wall Graetz, one reacting wall, recomputed by shooting")
    print("      Da        lambda_1^2       Sh")
    for Da in (1e-3, 0.01, 0.1, 1.0, 10.0, 100.0, 1e4):
        l2, sh, pm, pw = eigen(Da)
        print(f"   {Da:9.3g}   {l2:12.6f}   {sh:9.4f}")
    print("\n  limits: Sh -> 5.385 as Da -> 0 (prescribed flux),"
          " 4.861 as Da -> inf (prescribed concentration)")
