#!/usr/bin/env python3
"""Front migration, part C: reduce the porous-basis annular variants.

Specification: the research repository in the research
repository.  The A-16 reduction in post.py is left untouched so that the
committed A-16 numbers stay reproducible; this file reads what part C asks for.

Per write, along the sleeve:
    q''(x)   heat flux into the water, from the deposit-surface patch
             temperature, the first cell temperature and the wall-to-centre
             distance:  q'' = k_f (T_s - T_1)/d_1
    T_s(x)   deposit-surface temperature   (fluid_to_solid patch value)
    T_m(x)   metal temperature             (solid_to_fluid patch value)
    d(x)     deposit thickness on the declared basis
    dd/dt    growth rate, differenced between consecutive writes

Against time:
    the flux peak position, the deposit peak position, the deposit edge at
    three thresholds, the opened-region edges, R_d h at the deposit peak, the
    blockage, and the length-averaged heat-transfer coefficient.

The deposit edge is the upstream-most station at which d(x) >= f * d_max(t).
f = 0.1 is the headline definition, fixed before the runs; 0.05 and 0.2 are
reported so that no conclusion rests on the threshold.
"""

import math
import os
import sys

import numpy as np

import foamio
import generate as G
import post as P

HERE = os.path.dirname(os.path.abspath(__file__))

H_CLEAN = 887.7                  # W/(m2 K), the A-16 clean-wall measurement
EDGE_FRACTIONS = (0.05, 0.10, 0.20)
A15_FRONTS = P.A15_FRONTS
COS_H = math.cos(math.radians(G.HALF_ANGLE))
X_WALL = G.R_I * COS_H           # x of the fluid_to_solid face plane

CASES_C = ("al_porous", "steel_porous", "al_freeflow")


def deposit_basis(case):
    """(eps, lambda_s, lambda_w, lambda_eff) as the case declares them."""
    f = os.path.join(case, "constant", "fluid", "speciesProperties")
    if not os.path.exists(f):
        f = os.path.join(case, "constant.orig", "fluid", "speciesProperties")
    eps, ks, kw = 0.0, 2.19, 0.66
    for line in open(f):
        t = line.split()
        if len(t) >= 2 and not line.lstrip().startswith("//"):
            key, val = t[0], t[1].rstrip(";")
            try:
                if key == "depositPorosity":
                    eps = float(val)
                elif key == "kappaScale":
                    ks = float(val)
                elif key == "kappaWater":
                    kw = float(val)
            except ValueError:
                pass
    return eps, ks, kw, eps * kw + (1.0 - eps) * ks


def wall_distance(mesh, case):
    """Distance from the heated face plane to the first cell centre."""
    cx = foamio.read_internal(os.path.join(case, "0", "fluid", "Cx"))
    return float(np.mean(cx[mesh.wall])) - X_WALL


def solid_patch_T(case, tdir, n_ax, ref):
    """Metal-surface temperature along the axis, or None."""
    p = os.path.join(case, tdir, "solid", "T")
    if not os.path.exists(p):
        return None
    v = foamio.read_patch(p, "solid_to_fluid")
    if v is None or v.size != n_ax:
        return None
    c = np.corrcoef(v, ref)[0, 1]
    c2 = np.corrcoef(v[::-1], ref)[0, 1]
    return v[::-1] if c2 > c else v


def edge(s_o, th, frac):
    """Upstream-most station with th >= frac*max(th), as s/L."""
    if th.max() <= 0.0:
        return float("nan")
    hit = s_o[th >= frac * th.max()]
    return float(hit.min() / G.L) if hit.size else float("nan")


def reduce_case(name, quiet=False):
    case = os.path.join(HERE, name)
    if not os.path.isdir(case):
        return None
    mesh = P.FluidMesh(case)
    times = [tt for tt in foamio.time_dirs(case, positive_only=True)
             if os.path.exists(os.path.join(case, tt[1], "fluid", "U"))]
    if not times:
        return None
    order = np.argsort(mesh.s)
    s_o = mesh.s[order]
    eps, ks, kw, keff = deposit_basis(case)
    d1 = wall_distance(mesh, case)
    mat = {"al_porous": "al", "steel_porous": "steel",
           "al_freeflow": "al"}.get(name, "steel")
    kap = G.MATERIALS[mat]["kappa"]
    Lr = math.sqrt(kap * G.T_S / H_CLEAN)
    mdot_nom = G.RHO0 * G.U_BULK * G.A_C * G.WEDGE_FRACTION

    print(f"\n=== {name} ===")
    print(f"  sleeve {mat}, kappa_s = {kap} W/(m K), L_r = sqrt(kappa_s t_s/h) "
          f"= {Lr*1e3:.2f} mm at h = {H_CLEAN} W/(m2 K) ({100*Lr/G.L:.2f} % of L)")
    print(f"  declared deposit basis: eps = {eps}, lambda_s = {ks}, "
          f"lambda_w = {kw} -> lambda_eff = {keff:.4f} W/(m K); "
          f"thickness multiplier {1.0/(1.0-eps):.3f}")
    print(f"  wall face to first cell centre d_1 = {d1*1e6:.3f} um; "
          f"k_f = {G.K_F:.4f} W/(m K)")

    series = []
    prev = None
    for tval, tdir in times:
        d = os.path.join(case, tdir, "fluid")
        T = P.expand(foamio.read_internal(os.path.join(d, "T")), mesh.n)
        U = foamio.read_internal_vector(os.path.join(d, "U"))
        if U.shape[0] == 1:
            U = np.repeat(U, mesh.n, axis=0)
        Tb, mflux = mesh.bulk(T, U)
        Tb_o = Tb[order]
        T1 = T[mesh.wall][order]                       # first cell
        Ts = P.patch_profile(os.path.join(d, "T"), "fluid_to_solid", mesh,
                             T[mesh.wall])
        Ts = T1 if Ts is None else Ts[order] if Ts.size == G.N_AX else T1
        Tm = solid_patch_T(case, tdir, G.N_AX, T[mesh.wall])
        Tm = None if Tm is None else Tm[order]
        qpp = G.K_F * (Ts - T1) / d1                   # into the water
        try:
            th = P.expand(foamio.read_internal(
                os.path.join(d, "scaleThickness")), mesh.n)[mesh.wall][order]
        except Exception:
            th = np.zeros(G.N_AX)
        try:
            pin = foamio.read_patch(os.path.join(d, "phi"), "inlet")
            mdot_phi = float(-np.atleast_1d(pin).sum())
        except Exception:
            mdot_phi = float("nan")
        # A global enthalpy balance on the boundary fluxes.  With a
        # recirculating column the station-wise mixing cup is not a
        # through-flow quantity, so this is the honest energy check: the net
        # enthalpy carried out of the two open patches against the power in.
        H_net = 0.0
        ok = True
        for patch in ("inlet", "outlet"):
            try:
                ph = np.atleast_1d(foamio.read_patch(
                    os.path.join(d, "phi"), patch))
                Tp = foamio.read_patch(os.path.join(d, "T"), patch)
                if Tp is None:
                    # zeroGradient writes no value: the face carries its own
                    # cell's temperature.  The patch is the axial end of the
                    # block, so its faces are the cells of that end row taken
                    # in the mesh's radial order.
                    row = 0 if patch == "outlet" else G.N_AX - 1
                    sel = np.where(mesh.iy == row)[0]
                    Tp = T[sel[np.argsort(mesh.ix[sel])]]
                Tp = np.atleast_1d(Tp)
                if Tp.size == 1:
                    Tp = np.full(ph.size, Tp[0])
                H_net += float(np.sum(ph * G.CP * Tp))
            except Exception:
                ok = False
        row_H = H_net if ok else float("nan")
        Uax = -U[:, 1]
        row = dict(t=tval, s=s_o, Ts=Ts, T1=T1, Tm=Tm, Tb=Tb_o, qpp=qpp, th=th,
                   mdot_phi=mdot_phi, u_min=float(Uax.min()),
                   u_max=float(Uax.max()),
                   Q_wall=float(np.sum(qpp) * mesh.a_station), H_net=row_H)
        row["rate"] = (np.zeros(G.N_AX) if prev is None
                       else (th - prev["th"]) / (tval - prev["t"]))
        row["dt_prev"] = 0.0 if prev is None else tval - prev["t"]
        psi_path = os.path.join(d, "inductionProgress")
        if os.path.exists(psi_path):
            psi = P.expand(foamio.read_internal(psi_path),
                           mesh.n)[mesh.wall][order]
            row["psi"] = psi
            op = s_o[psi >= 1.0]
            row["nopen"] = int((psi >= 1.0).sum())
            row["front"] = op.min() / G.L if op.size else float("nan")
            row["edge_open"] = op.max() / G.L if op.size else float("nan")
        ipk_th = int(np.argmax(th))
        ipk_q = int(np.argmax(qpp))
        row["s_peak_th"] = s_o[ipk_th] / G.L
        row["s_peak_q"] = s_o[ipk_q] / G.L
        row["th_max"] = float(th.max())
        row["Rd_peak"] = float(th.max()) / keff
        row["Rdh_peak"] = row["Rd_peak"] * H_CLEAN
        row["blockage"] = 100.0 * float(th.max()) / G.D_H
        for f in EDGE_FRACTIONS:
            row[f"edge{int(100*f):02d}"] = edge(s_o, th, f)
        dTwb = float(np.mean(Ts - Tb_o))
        row["dTwb"] = dTwb
        # The water-side film coefficient: the deposit surface against the
        # bulk.  The deposit does not move this, by construction.
        row["h_mean"] = G.Q_PP / dTwb
        # The OVERALL coefficient: the metal against the bulk, so the deposit's
        # own resistance is inside it.  This is the model's analogue of the
        # test section's normalised heat-transfer efficiency, which was built from wall
        # thermocouple readings and therefore sits on the metal side.
        row["U_mean"] = (G.Q_PP / float(np.mean(Tm - Tb_o)) if Tm is not None
                         else row["h_mean"])
        # Where the deposit is growing fastest now, which is the front
        # indicator: the thickness itself is cumulative and cannot move back.
        row["s_peak_rate"] = (float("nan") if row["rate"].max() <= 0.0
                              else s_o[int(np.argmax(row["rate"]))] / G.L)
        series.append(row)
        prev = row

    last = series[-1]
    dTb = float(last["Tb"][-1] - last["Tb"][0])
    print(f"  end time {last['t']:.0f} s = {(last['t']-300)/3600:.2f} h of clock, "
          f"{len(series)} writes")
    # The inlet velocity is prescribed, so the reference mass flux is the
    # INLET density times u A.  With the Boussinesq state at 18 C that is
    # 1.196 per cent above rho0 u A, and rho0 u A is what A-16 quoted.
    rho_in = G.RHO0 * (1.0 - G.BETA * (G.T_IN - G.T0))
    mdot_in = rho_in * G.U_BULK * G.A_C * G.WEDGE_FRACTION
    fr = 100.0 * last["mdot_phi"] / mdot_in
    print(f"  inlet flux sum(phi) = {last['mdot_phi']:.6e} kg/s; "
          f"rho(T_in) u A = {mdot_in:.6e} -> {fr:.3f} % "
          f"(C-V1/C-A0 {'PASS' if abs(fr - 100) <= 1 else 'FAIL'}); "
          f"rho0 u A = {mdot_nom:.6e} -> {100*last['mdot_phi']/mdot_nom:.3f} %")
    print(f"  station mixing-cup T_b {last['Tb'][0]-273.15:.2f} -> "
          f"{last['Tb'][-1]-273.15:.2f} C (rise {dTb:.2f} K); "
          f"P/(mdot_phi cp) = {G.P_WEDGE/(last['mdot_phi']*G.CP):.2f} K -> "
          f"{100*(dTb*last['mdot_phi']*G.CP-G.P_WEDGE)/G.P_WEDGE:+.2f} %")
    hn = last["H_net"]
    print(f"  C-A1 global enthalpy balance on the open patches: net enthalpy "
          f"out {hn:.4f} W against P_wedge {G.P_WEDGE:.4f} W -> "
          f"{100*(hn-G.P_WEDGE)/G.P_WEDGE:+.2f} % "
          f"(C-A1 {'PASS' if abs(100*(hn-G.P_WEDGE)/G.P_WEDGE) <= 15 else 'FAIL'})")
    print(f"  axial velocity, reconstructed: {last['u_min']:+.4f} to "
          f"{last['u_max']:+.4f} m/s against a bulk of {G.U_BULK} m/s")
    print(f"  wall-face heat flux integrated over the sleeve "
          f"{last['Q_wall']:.4f} W against P_wedge {G.P_WEDGE:.4f} W "
          f"({100*(last['Q_wall']-G.P_WEDGE)/G.P_WEDGE:+.2f} %)")
    print(f"  deposit-surface T {last['Ts'].min()-273.15:.2f} to "
          f"{last['Ts'].max()-273.15:.2f} C")
    if last["Tm"] is not None:
        print(f"  metal-surface T    {last['Tm'].min()-273.15:.2f} to "
              f"{last['Tm'].max()-273.15:.2f} C; "
              f"peak metal minus deposit surface "
              f"{float(np.max(last['Tm']-last['Ts'])):.3f} K")
    print(f"  deposit max {last['th_max']*1e6:.3f} um at s/L = "
          f"{last['s_peak_th']:.4f}; R_d = {last['Rd_peak']:.4e} m2 K/W, "
          f"R_d h = {last['Rdh_peak']:.4f}")
    print(f"  blockage delta/D_h = {last['blockage']:.3f} % "
          f"({'ABOVE' if last['blockage'] > 1.6 else 'within'} the 1.6 % "
          f"validity limit of the specification)")
    print(f"  flux peak at s/L = {last['s_peak_q']:.4f}, deposit peak at "
          f"{last['s_peak_th']:.4f}; separation "
          f"{1e3*abs(last['s_peak_q']-last['s_peak_th'])*G.L:.2f} mm against "
          f"L_r {Lr*1e3:.2f} mm")

    # The bare reference: the last write on which no face has yet deposited.
    # Using it rather than the first write removes the thermal development
    # transient of the 300 s phase-1 field from every ratio below.
    bare = series[0]
    for r in series:
        if r["th_max"] <= 0.0:
            bare = r
    print(f"  bare reference write: t = {bare['t']:.0f} s "
          f"({(bare['t']-300)/3600:.3f} h of clock), d_max = "
          f"{bare['th_max']*1e6:.4f} um")

    # C-A3: the predicted flux drop over the blanketed patch.
    ipk = int(np.argmax(last["th"]))
    q0 = bare["qpp"]
    pred = last["Rdh_peak"] / (1.0 + last["Rdh_peak"])
    meas = 1.0 - last["qpp"][ipk] / q0[ipk]
    print(f"  C-A3 flux drawn away from the deposit peak (station s/L = "
          f"{s_o[ipk]/G.L:.4f}): measured {100*meas:+.2f} % "
          f"({q0[ipk]*1e-3:.3f} -> {last['qpp'][ipk]*1e-3:.3f} kW/m2) "
          f"against the fixed-power prediction R_d h/(1+R_d h) = {100*pred:.2f} %")
    dq = last["qpp"] - q0
    ig = int(np.argmax(dq))
    print(f"  flux gained where the deposit is thinnest: largest rise "
          f"{dq[ig]*1e-3:+.3f} kW/m2 at s/L = {s_o[ig]/G.L:.4f}, "
          f"{1e3*abs(s_o[ig]-s_o[ipk]):.1f} mm from the deposit peak "
          f"(L_r = {Lr*1e3:.2f} mm)")

    print("  per write: t[h]  d_max[um]  R_d h  s/L(d peak)  s/L(q peak)  "
          "s/L(rate pk)  edge10  open  blockage[%]  h/h0  U/U0  dH[%]")
    h0 = bare["h_mean"]
    U0 = bare["U_mean"]
    for r in series:
        print(f"    {(r['t']-300)/3600:7.3f}  {r['th_max']*1e6:9.3f}  "
              f"{r['Rdh_peak']:6.4f}  {r['s_peak_th']:10.4f}  "
              f"{r['s_peak_q']:10.4f}  {r['s_peak_rate']:12.4f}  "
              f"{r.get('edge10', float('nan')):6.4f}  "
              f"{r.get('nopen', -1):4d}  {r['blockage']:9.3f}  "
              f"{r['h_mean']/h0:7.5f}  {r['U_mean']/U0:7.5f}  "
              f"{100*(r['H_net']-G.P_WEDGE)/G.P_WEDGE:+7.2f}")

    print("  deposit edge at three thresholds (s/L, upstream-most station):")
    for f in EDGE_FRACTIONS:
        k = f"edge{int(100*f):02d}"
        vals = [r[k] for r in series if not math.isnan(r[k])]
        if vals:
            print(f"    f = {f:.2f}: {vals[0]:.4f} -> {vals[-1]:.4f}, "
                  f"span {abs(vals[-1]-vals[0]):.4f}, "
                  f"{'UPSTREAM' if vals[-1] < vals[0] else 'downstream'}")
    print(f"  A-15 recorded fronts (no times): "
          + ", ".join(f"{f:.3f}" for f in A15_FRONTS)
          + f"; span {max(A15_FRONTS)-min(A15_FRONTS):.3f} of the length, upstream")

    # C-A7: the model's own loss over the test section's step window.
    tt = np.array([(r["t"] - 300) / 3600.0 for r in series])
    hh = np.array([r["U_mean"] / U0 for r in series])
    if tt.max() >= 8.18:
        h1 = float(np.interp(7.23, tt, hh))
        h2 = float(np.interp(8.18, tt, hh))
        print(f"  C-A7 over the test section's 7.23 to 8.18 h window the model's "
              f"length-averaged OVERALL U moves {h1:.5f} -> {h2:.5f}, "
              f"{100*(h2/h1-1):+.3f} %; the test section's trace fell 0.903 -> 0.690, "
              f"-23.6 %")
        print(f"  C-A7 over the whole run U/U0 {hh[0]:.5f} -> {hh[-1]:.5f}, "
              f"{100*(hh[-1]/hh[0]-1):+.3f} %")

    np.savetxt(os.path.join(HERE, f"{name}_profile.csv"),
               np.column_stack([s_o, last["th"], last["qpp"], last["Ts"],
                                last["Tm"] if last["Tm"] is not None
                                else np.full(G.N_AX, np.nan),
                                last["Tb"], last["rate"]]),
               delimiter=",",
               header="s_m,scaleThickness_m,qpp_W_m2,Tsurface_K,Tmetal_K,"
                      "Tbulk_K,growthRate_m_s", comments="")
    np.savetxt(os.path.join(HERE, f"{name}_history.csv"),
               np.column_stack([[r["t"] for r in series],
                                [r["th_max"] for r in series],
                                [r["Rdh_peak"] for r in series],
                                [r["s_peak_th"] for r in series],
                                [r["s_peak_q"] for r in series],
                                [r["edge10"] for r in series],
                                [r["blockage"] for r in series],
                                [r["h_mean"] for r in series],
                                [r["U_mean"] for r in series],
                                [r["s_peak_rate"] for r in series]]),
               delimiter=",",
               header="t_s,thmax_m,Rd_h,sL_deposit_peak,sL_flux_peak,"
                      "sL_edge10,blockage_pct,h_mean_W_m2K,U_mean_W_m2K,"
                      "sL_rate_peak", comments="")
    return dict(name=name, s=s_o, series=series, Lr=Lr, kappa=kap, eps=eps,
                keff=keff, last=last, h0=h0, bare=bare)


def main():
    res = {}
    for n in CASES_C:
        r = reduce_case(n)
        if r:
            res[n] = r
    if len(res) > 1:
        print("\n=== part C summary ===")
        for n, r in res.items():
            l = r["last"]
            print(f"  {n:14s} kappa {r['kappa']:6.1f}  L_r {r['Lr']*1e3:6.2f} mm"
                  f"  d_max {l['th_max']*1e6:8.2f} um  R_d h {l['Rdh_peak']:.4f}"
                  f"  deposit peak s/L {l['s_peak_th']:.4f}"
                  f"  flux peak s/L {l['s_peak_q']:.4f}")
    return res


if __name__ == "__main__":
    sys.exit(0 if main() is not None else 1)
