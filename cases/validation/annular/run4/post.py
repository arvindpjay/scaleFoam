#!/usr/bin/env python3
"""A-16: reduce the annular Run 4 sub-cases.

Verification half (clean_graetz): energy balance, fully developed Nusselt
number against the laminar annulus closed form, bulk temperature gradient,
species passivity.

Production half (al / steel / incoloy / steel_nogate): axial deposit profile
and its peak, wall temperature profile, onset front position against time, and
the blockage envelope.  The comparison with the A-15 record is ordering and
span, never a rate.
"""

import math
import os
import sys

import numpy as np

import foamio
import generate as G

HERE = os.path.dirname(os.path.abspath(__file__))

SIN_H = math.sin(math.radians(G.HALF_ANGLE))
COS_H = math.cos(math.radians(G.HALF_ANGLE))
WEDGE_A = SIN_H * COS_H          # V = WEDGE_A * (r2^2 - r1^2) * dy

NU_FD = 5.385                    # parallel-plate limit, inner wall at uniform q
A15_FRONTS = (0.857, 0.617, 0.533)


def radial_faces():
    """Radial face radii across the gap, wall (r_i) outward."""
    r = G.GRADE_R ** (1.0 / (G.N_R - 1))
    d = G.DY1 * r ** np.arange(G.N_R)
    return G.R_I + np.concatenate(([0.0], np.cumsum(d)))


class FluidMesh:
    def __init__(self, case):
        d0 = os.path.join(case, "0", "fluid")
        cx = foamio.read_internal(os.path.join(d0, "Cx"))
        cy = foamio.read_internal(os.path.join(d0, "Cy"))
        self.n = cx.size
        yv = np.unique(np.round(cy, 9))
        xv = np.unique(np.round(cx, 9))
        assert yv.size == G.N_AX and xv.size == G.N_R, (yv.size, xv.size)
        self.y = yv                                   # ascending: outlet -> inlet
        self.s = G.L - self.y                         # distance from the inlet
        self.iy = np.searchsorted(yv, np.round(cy, 9))
        self.ix = np.searchsorted(xv, np.round(cx, 9))
        rf = radial_faces()
        dy = G.L / G.N_AX
        vcell = WEDGE_A * (rf[1:] ** 2 - rf[:-1] ** 2) * dy
        self.V = vcell[self.ix]
        self.wall = np.where(self.ix == 0)[0]         # wall-adjacent row
        self.wall = self.wall[np.argsort(cy[self.wall])]
        self.dy = dy
        # wetted area of one axial station on the heated face
        self.a_station = 2.0 * SIN_H * G.R_I * dy

    def grid(self, f):
        """Field on the (axial, radial) grid."""
        g = np.zeros((G.N_AX, G.N_R))
        g[self.iy, self.ix] = f
        return g

    def bulk(self, T, U):
        """Mixing-cup temperature per axial station (downward flow)."""
        w = np.clip(-U[:, 1], 0.0, None) * self.V
        num = np.zeros(G.N_AX)
        den = np.zeros(G.N_AX)
        np.add.at(num, self.iy, w * T)
        np.add.at(den, self.iy, w)
        return num / den, den


def expand(v, n):
    """A field written as `uniform x` comes back as one value."""
    return np.full(n, v[0]) if v.size == 1 else v


def read_state(case, t, mesh):
    d = os.path.join(case, t, "fluid")
    T = foamio.read_internal(os.path.join(d, "T"))
    U = foamio.read_internal_vector(os.path.join(d, "U"))
    return T, U


def patch_profile(path, patch, mesh, ref):
    """Patch values ordered along the axis, checked against a reference row."""
    v = foamio.read_patch(path, patch)
    if v is None or v.size != G.N_AX:
        return None
    c = np.corrcoef(v, ref)[0, 1]
    if c < 0.99:
        # try the reverse order before giving up
        c2 = np.corrcoef(v[::-1], ref)[0, 1]
        if c2 > c:
            return v[::-1]
    return v


# ---------------------------------------------------------------------------
def do_clean():
    case = os.path.join(HERE, "clean_graetz")
    mesh = FluidMesh(case)
    t = foamio.latest_time(case)
    T, U = read_state(case, t, mesh)
    Tb, mflux = mesh.bulk(T, U)
    rho = G.RHO0
    mdot = rho * mflux.sum() / (G.L)              # kg/s through the wedge
    # mass flow is the same at every station; take the mean of the stations
    mdot = rho * np.mean(mflux) / mesh.dy
    print(f"\n=== clean_graetz (verification), t = {t} s ===")
    print(f"  mesh: {G.N_AX} axial x {G.N_R} radial, dy1 = {G.DY1*1e6:.2f} um")
    print(f"  wedge mass flow      {mdot:.6e} kg/s"
          f"   (full annulus {mdot/G.WEDGE_FRACTION:.6f} kg/s)")

    s = mesh.s
    order = np.argsort(s)
    s_o = s[order]
    Tb_o = Tb[order]
    Tin, Tout = Tb_o[0], Tb_o[-1]
    dT = Tout - Tin
    Q_fluid = mdot * G.CP * dT
    print(f"  T_b inlet {Tin-273.15:8.3f} C   outlet {Tout-273.15:8.3f} C"
          f"   rise {dT:6.3f} K")
    print(f"  V1 energy balance: P_wedge {G.P_WEDGE:.4f} W  against  "
          f"mdot cp dT {Q_fluid:.4f} W   -> {100*(Q_fluid-G.P_WEDGE)/G.P_WEDGE:+.3f} %")

    # local flux from the fluid's own enthalpy gain (exact at steady state)
    dTds = np.gradient(Tb_o, s_o)
    qpp = mdot * G.CP * dTds / (mesh.a_station / mesh.dy)
    print(f"  V3 dTb/ds: mean {np.mean(dTds[s_o > 0.15]):.2f} K/m against "
          f"P/(mdot cp L) = {G.P_WEDGE/(mdot*G.CP*G.L):.2f} K/m")

    Twall = patch_profile(os.path.join(case, t, "fluid", "T"),
                          "fluid_to_solid", mesh, T[mesh.wall])
    if Twall is None:
        Twall = T[mesh.wall]
        print("  (no patch value on fluid_to_solid; using the wall cell row)")
    Tw_o = Twall[order]
    Nu = qpp * G.D_H / (G.K_F * (Tw_o - Tb_o))
    Re = G.RHO0 * G.U_BULK * G.D_H / G.MU
    xstar = s_o / (G.D_H * Re * G.PR)
    dev = xstar > 0.1
    print(f"  Re {Re:.1f}  Pr {G.PR}  x* = 0.1 at s = "
          f"{0.1*G.D_H*Re*G.PR*1e3:.1f} mm")
    print(f"  V2 Nu over the developed region ({dev.sum()} stations): "
          f"mean {Nu[dev].mean():.3f}  min {Nu[dev].min():.3f}  max {Nu[dev].max():.3f}"
          f"   against Nu_fd = {NU_FD}  -> {100*(Nu[dev].mean()-NU_FD)/NU_FD:+.2f} %")
    h = Nu * G.K_F / G.D_H
    print(f"  h over the developed region: mean {h[dev].mean():.1f} W/(m2 K);"
          f"  superheat q''/h = {G.Q_PP/h[dev].mean():.2f} K")
    lev = 1.4905 * xstar ** (-1.0 / 3.0)
    print(f"  V4 Leveque entry law at s = 2.5, 10, 40 mm: "
          + ", ".join(f"{np.interp(x, s_o, lev):.2f}" for x in (0.0025, 0.010, 0.040))
          + "  against computed "
          + ", ".join(f"{np.interp(x, s_o, Nu):.2f}" for x in (0.0025, 0.010, 0.040)))

    # species passivity
    # The reference is the case's own initial field, not the hand-written
    # reconstruction: the seed pass writes what PhreeqcRM produces, which
    # differs from the reconstruction by the library's mol/L to mol/m3 scaling.
    worst = 0.0
    excess = {}
    for nm in ("C_Ca", "C_C4", "C_Na", "C_Cl", "C_Hex", "C_Oex"):
        f0 = os.path.join(case, "0", "fluid", nm)
        if not os.path.exists(f0):
            continue
        c0 = float(np.mean(expand(foamio.read_internal(f0), mesh.n)))
        c = expand(foamio.read_internal(os.path.join(case, t, "fluid", nm)), mesh.n)
        d = float(np.max(np.abs(c - c0)) / c0)
        if nm in ("C_Hex", "C_Oex"):
            excess[nm] = d
        else:
            worst = max(worst, d)
    print(f"  V5 species passivity (A_r = 0), the four ions: worst |dC|/C0 = "
          f"{worst:.3e}")
    if excess:
        print("  transported excess (not passive by design, it tracks the "
              "temperature-dependent speciation): "
              + ", ".join(f"{k} {v:.3e}" for k, v in excess.items()))

    np.savetxt(os.path.join(HERE, "clean_graetz_profile.csv"),
               np.column_stack([s_o, Tb_o, Tw_o, qpp, Nu, h]),
               delimiter=",", header="s_m,Tb_K,Tw_K,qpp_W_m2,Nu,h_W_m2K",
               comments="")
    return dict(Nu=Nu[dev].mean(), h=h[dev].mean(), s=s_o, Tb=Tb_o, Tw=Tw_o,
                Nu_x=Nu, xstar=xstar, balance=100*(Q_fluid-G.P_WEDGE)/G.P_WEDGE,
                mdot=mdot)


# ---------------------------------------------------------------------------
def onset_spread(case):
    """First and last face-opening times, from the solver's own gate report.

    The write interval is 3600 s and every face opens inside one of them, so
    the ordering has to come from the log rather than from the fields.
    """
    import re
    path = os.path.join(case, "log.scaleFoam.phase2")
    if not os.path.exists(path):
        return None
    t = None
    first = last = None
    prev = None
    for line in open(path):
        if line.startswith("Time = "):
            t = float(line.split()[2])
        m = re.search(r"Induction gate: (\d+) faces bare", line)
        if m:
            n = int(m.group(1))
            if prev is None:
                prev = n
            if n < G.N_AX and first is None:
                first = t
            if n == 0 and last is None:
                last = t
            prev = n
    return first, last


def do_case(name, h_ref):
    case = os.path.join(HERE, name)
    if not os.path.isdir(case):
        return None
    mesh = FluidMesh(case)
    # A run killed mid-write can leave a time directory without its fluid
    # fields; those are not results and are skipped.
    times = [tt for tt in foamio.time_dirs(case, positive_only=True)
             if os.path.exists(os.path.join(case, tt[1], "fluid", "U"))]
    if not times:
        return None
    order = np.argsort(mesh.s)
    s_o = mesh.s[order]
    kap = G.MATERIALS[{"al": "al", "steel": "steel", "incoloy": "incoloy",
                       "steel_nogate": "steel"}[name]]["kappa"]
    Lr = math.sqrt(kap * G.T_S / h_ref)

    print(f"\n=== {name}: kappa_s = {kap} W/(m K),  L_r = {Lr*1e3:.2f} mm "
          f"({100*Lr/G.L:.2f} % of the heated length) ===")

    front, peak, series = [], [], []
    for tval, tdir in times:
        d = os.path.join(case, tdir, "fluid")
        try:
            th = foamio.read_internal(os.path.join(d, "scaleThickness"))
        except Exception:
            continue
        T = expand(foamio.read_internal(os.path.join(d, "T")), mesh.n)
        U = foamio.read_internal_vector(os.path.join(d, "U"))
        if U.shape[0] == 1:
            U = np.repeat(U, mesh.n, axis=0)
        Tb, mflux = mesh.bulk(T, U)
        thw = expand(th, mesh.n)[mesh.wall][order]
        Tw = T[mesh.wall][order]
        # The test section's logged trace is a normalised heat-transfer efficiency.
        # Its model analogue is the length-averaged wall-to-bulk driving
        # temperature difference at fixed power: h_mean = q'' / mean(Tw - Tb).
        dTwb = float(np.mean(Tw - Tb[order]))
        mdot = G.RHO0 * float(np.mean(mflux)) / mesh.dy
        try:
            pin = foamio.read_patch(os.path.join(d, "phi"), "inlet")
            mdot_phi = float(-np.atleast_1d(pin).sum())
        except Exception:
            mdot_phi = float("nan")
        row = dict(t=tval, th=thw, Tw=Tw, Tb=Tb[order], dTwb=dTwb,
                   h_mean=G.Q_PP / dTwb, mdot=mdot, mdot_phi=mdot_phi,
                   Q=mdot * G.CP * float(Tb[order][-1] - Tb[order][0]))
        psi_path = os.path.join(d, "inductionProgress")
        if os.path.exists(psi_path):
            psi = expand(foamio.read_internal(psi_path), mesh.n)[mesh.wall][order]
            row["psi"] = psi
            opened = s_o[psi >= 1.0]
            row["front"] = opened.min() / G.L if opened.size else float("nan")
            row["edge"] = opened.max() / G.L if opened.size else float("nan")
            row["nopen"] = int((psi >= 1.0).sum())
        series.append(row)

    if not series:
        print("  no written deposit fields")
        return None

    last = series[-1]
    ipk = int(np.argmax(last["th"]))
    print(f"  end time {last['t']:.0f} s = {last['t']/3600:.2f} h "
          f"({(last['t']-300)/3600:.2f} h of fouling clock)")
    print(f"  T_b {last['Tb'][0]-273.15:.2f} -> {last['Tb'][-1]-273.15:.2f} C "
          f"(rise {last['Tb'][-1]-last['Tb'][0]:.2f} K)")
    print(f"  wall-cell T {last['Tw'].min()-273.15:.2f} to "
          f"{last['Tw'].max()-273.15:.2f} C")
    print(f"  deposit: max {last['th'].max()*1e6:.4f} um at s/L = "
          f"{s_o[ipk]/G.L:.4f} ({s_o[ipk]*1e3:.1f} mm from the inlet)")
    print(f"  blockage delta/D_h = {100*last['th'].max()/G.D_H:.4f} %")
    mdot_nom = G.RHO0 * G.U_BULK * G.A_C * G.WEDGE_FRACTION
    mp = last["mdot_phi"]
    dTb = float(last["Tb"][-1] - last["Tb"][0])
    print(f"  mass flow: nominal rho0 u A = {mdot_nom:.6e} kg/s; solver's own "
          f"inlet flux sum(phi) = {mp:.6e} kg/s ({100*mp/mdot_nom:.1f} % of nominal)")
    print(f"  A0/A2 energy balance on the solver's own flux: bulk rise {dTb:.2f} K "
          f"against P/(mdot_phi cp) = {G.P_WEDGE/(mp*G.CP):.2f} K "
          f"-> {100*(dTb*mp*G.CP-G.P_WEDGE)/G.P_WEDGE:+.2f} %; "
          f"against P/(mdot_nom cp) = {G.P_WEDGE/(mdot_nom*G.CP):.2f} K "
          f"-> {100*(dTb*mdot_nom*G.CP-G.P_WEDGE)/G.P_WEDGE:+.2f} %")
    if "psi" in last:
        print(f"  faces open: {last['nopen']}/{G.N_AX}; "
              f"front at s/L = {last['front']:.4f}")
        print("  opened region against time (s/L from the inlet). The model's "
              "analogue of the recorded front is its leading edge, the "
              "downstream-most opened face:")
        for r in series:
            if "front" in r:
                print(f"    t = {(r['t']-300)/3600:6.2f} h  open {r['nopen']:3d}"
                      f"/{G.N_AX}  upstream edge {r['front']:.4f}"
                      f"  leading edge {r['edge']:.4f}")
        sp = onset_spread(case)
        if sp and sp[0] is not None:
            f, l = sp
            print(f"  onset: first face at {(f-300)/3600:.3f} h, "
                  f"last at {'n/a' if l is None else format((l-300)/3600, '.3f')} h"
                  + ("" if l is None else
                     f", spread {(l-f):.0f} s = {(l-f)/3600:.3f} h"))
            psi0 = None
            for r in series:
                if "psi" in r and r["psi"].max() < 1.0:
                    psi0 = r
            if psi0 is not None:
                pk = psi0["psi"]
                print(f"  onset ORDER from the progress field at t = {psi0['t']:.0f} s: "
                      f"closest to opening at s/L {s_o[int(np.argmax(pk))]/G.L:.3f} "
                      f"(Psi {pk.max():.4f}), furthest at s/L "
                      f"{s_o[int(np.argmin(pk))]/G.L:.3f} (Psi {pk.min():.4f})")
        print(f"  A-15 recorded fronts (no times): "
              + ", ".join(f"{f:.3f}" for f in A15_FRONTS)
              + f"; span {max(A15_FRONTS)-min(A15_FRONTS):.3f} of the length")
    h0 = series[0]["h_mean"]
    print("  length-averaged h against time (q''/mean(Tw-Tb), normalised):")
    for r in series:
        print(f"    t = {(r['t']-300)/3600:6.2f} h  mean(Tw-Tb) {r['dTwb']:7.3f} K"
              f"  h {r['h_mean']:7.2f} W/(m2 K)  h/h0 {r['h_mean']/h0:.5f}")
    np.savetxt(os.path.join(HERE, f"{name}_profile.csv"),
               np.column_stack([s_o, last["th"], last["Tw"], last["Tb"]]),
               delimiter=",", header="s_m,scaleThickness_m,Twall_K,Tbulk_K",
               comments="")
    return dict(name=name, s=s_o, series=series, Lr=Lr, kappa=kap,
                peak_s=s_o[ipk], peak_th=last["th"].max(), last=last)


def main():
    res = {}
    if os.path.isdir(os.path.join(HERE, "clean_graetz")):
        res["clean"] = do_clean()
    h_ref = res["clean"]["h"] if "clean" in res and res["clean"] else 871.6
    for n in ("steel", "al", "incoloy", "steel_nogate"):
        r = do_case(n, h_ref)
        if r:
            res[n] = r
    prod = [res[n] for n in ("steel", "al", "incoloy") if n in res]
    if len(prod) > 1:
        print("\n=== material sensitivity ===")
        for r in prod:
            print(f"  {r['name']:12s} kappa {r['kappa']:6.1f}  L_r "
                  f"{r['Lr']*1e3:6.2f} mm  deposit peak at s/L "
                  f"{r['peak_s']/G.L:.4f}  ({r['peak_th']*1e6:.4f} um)")
        pk = np.array([r["peak_s"] for r in prod])
        print(f"  peak spread {1e3*(pk.max()-pk.min()):.2f} mm against the "
              f"largest L_r {1e3*max(r['Lr'] for r in prod):.2f} mm")
    return res


if __name__ == "__main__":
    main()
