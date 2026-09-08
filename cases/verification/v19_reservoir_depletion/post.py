#!/usr/bin/env python3
"""V-19 post-processing: the closed form and the circuit ledger.

Everything is read from conservationCheck_<region>.dat, whose columns when the
reservoir balance is enabled are, per species,

    <name>_total(mol)  <name>_reservoir(mol)  <name>_deposit(mol)
    <name>_residual(mol)

preceded by the time.  Nothing is read from a field file, so the numbers here
are the ones the solver itself reported.
"""
import sys
import numpy as np

SPECIES = ["C_Ca", "C_C4", "C_Na", "C_Cl"]
NCOL = 4                      # total, reservoir, deposit, residual


def read_balance(path):
    d = np.loadtxt(path)
    t = d[:, 0]
    out = {}
    for k, s in enumerate(SPECIES):
        base = 1 + k*NCOL
        out[s] = dict(
            fluid=d[:, base],
            res=d[:, base + 1],
            dep=d[:, base + 2],
            resid=d[:, base + 3],
        )
    return t, out


def probe(path, vres, vres_prod):
    """Deposition per unit concentration and the domain's effective holdup.

    vres is the reservoir volume of the PROBE pass, used only to turn the
    reported reservoir inventory back into a concentration.  vres_prod is the
    volume the depletion passes will use, and is what enters the time constant.
    """
    t, b = read_balance(path)
    ca = b["C_Ca"]
    c = ca["res"]/vres
    # Slope of the cumulative deposit over the second half of the pass, where
    # the domain is steady.
    i0 = len(t)//2
    A = np.vstack([t[i0:], np.ones(len(t) - i0)]).T
    slope, _ = np.linalg.lstsq(A, ca["dep"][i0:], rcond=None)[0]
    K = slope/c[-1]
    veff = ca["fluid"][-1]/c[-1]
    # Each species has its own effective holdup: the same molar deficit sits in
    # a different fraction of a different concentration, and the deficit itself
    # scales as 1/D.  Carbon needs its own.
    veff_c4 = b["C_C4"]["fluid"][-1]/(b["C_C4"]["res"][-1]/vres)
    tau = (vres_prod + veff)/K
    with open(".probe", "w") as f:
        f.write(f"{K:.12e} {veff:.12e} {tau:.12e} {veff_c4:.12e}\n")
    print(f"probe: K = {K:.6e} m3/s, V_eff(Ca) = {veff:.6e} m3, "
          f"V_eff(C4) = {veff_c4:.6e} m3, tau = {tau:.6e} s")
    return K, veff, tau


def worst_ledger(path):
    t, b = read_balance(path)
    worst = 0.0
    where = None
    for s in SPECIES:
        tot0 = b[s]["res"][0] + b[s]["fluid"][0] + b[s]["dep"][0]
        rel = np.abs(b[s]["resid"])/abs(tot0)
        if rel.max() > worst:
            worst = rel.max()
            where = (s, t[int(rel.argmax())])
    return worst, where


def report(vres, ca0):
    K, veff, tau, veff_c4 = np.loadtxt(".probe")
    lines = []
    lines.append("V-19: reservoir depletion balance")
    lines.append("=" * 72)
    lines.append("")
    lines.append("Constants measured in pass P (probe, reservoir effectively infinite)")
    lines.append(f"  K      deposition per unit concentration   {K:.6e} m3/s")
    lines.append(f"  V_eff  domain effective holdup, Ca         {veff:.6e} m3")
    lines.append(f"         domain effective holdup, C(4)       {veff_c4:.6e} m3")
    lines.append(f"  V_res  reservoir volume (dictionary)       {vres:.6e} m3")
    lines.append(f"  tau = (V_res + V_eff)/K                    {tau:.6e} s")
    lines.append("")

    verdicts = []

    # --- AC1: pass D against the closed form -------------------------------
    t, b = read_balance("pass_D/conservationCheck_fluid.dat")
    c = b["C_Ca"]["res"]/vres
    c0 = c[0]
    pred = c0*np.exp(-(t - t[0])/tau)
    err = np.abs(c - pred)/ca0
    lines.append("AC1  pass D, reservoir calcium against c0 exp(-t/tau)")
    lines.append(f"  c_res(0)                                   {c0:.9f} mol/m3")
    lines.append(f"  c_res(2 tau) measured                      {c[-1]:.9f} mol/m3")
    lines.append(f"  c_res(2 tau) closed form                   {pred[-1]:.9f} mol/m3")
    lines.append(f"  maximum |measured - closed form| / c0      {100*err.max():.4f} %")
    lines.append(f"  criterion                                  < 1 %")
    ok1 = err.max() < 0.01
    verdicts.append(("AC1 closed form, no make-up", ok1))
    lines.append("")

    # Calcite draws calcium and carbon one for one out of SOLUTION.  That is
    # the exact statement, and it is what the deposit ledger tests.
    dep_ca = b["C_Ca"]["dep"][-1]
    dep_c4 = b["C_C4"]["dep"][-1]
    ratio = dep_c4/dep_ca
    mismatch = abs(dep_c4 - dep_ca)
    # Sodium and chloride are consumed by nothing, so whatever solution-side
    # sink the diagnostic reports for them is the floor below which a
    # stoichiometric statement cannot be made.
    floor = max(abs(b["C_Na"]["dep"][-1]), abs(b["C_Cl"]["dep"][-1]))
    na_rel = abs(b["C_Na"]["dep"][-1])/(b["C_Na"]["fluid"][0])
    cl_rel = abs(b["C_Cl"]["dep"][-1])/(b["C_Cl"]["fluid"][0])
    lines.append("AC1b calcite draws calcium and carbon one for one")
    lines.append(f"  N_deposit Ca at 2 tau                      {dep_ca:.9e} mol")
    lines.append(f"  N_deposit C(4) at 2 tau                    {dep_c4:.9e} mol")
    lines.append(f"  ratio C(4)/Ca, deviation from unity        {abs(ratio-1):.3e}")
    lines.append(f"  |N_dep C(4) - N_dep Ca|                    {mismatch:.6e} mol")
    lines.append("  floor: the same sink reported for the species nothing consumes")
    lines.append(f"  |N_deposit Na|                             "
                 f"{abs(b['C_Na']['dep'][-1]):.6e} mol  ({na_rel:.3e} of inventory)")
    lines.append(f"  |N_deposit Cl|                             "
                 f"{abs(b['C_Cl']['dep'][-1]):.6e} mol  ({cl_rel:.3e} of inventory)")
    lines.append("  criterion: the mismatch is at or below that floor")
    okc = mismatch <= floor
    verdicts.append(("AC1b calcium and carbon drawn one for one", okc))
    lines.append("")

    # The reservoir carbon is the same exponential displaced, but each species
    # is stored in its own effective holdup, so the displacement carries the
    # ratio of circuit volumes.
    cc = b["C_C4"]["res"]/vres
    fac = (vres + veff)/(vres + veff_c4)
    predc = cc[0] - fac*(c[0] - pred)
    errc = np.abs(cc - predc)/ca0
    lines.append("     reservoir carbon, c_C4(t) = c_C4(0) - f (c_Ca(0) - c_Ca(t))")
    lines.append(f"     with f = (V_res+V_eff,Ca)/(V_res+V_eff,C4)  {fac:.9f}")
    lines.append(f"     maximum |measured - closed form| / c0    {100*errc.max():.4f} %")
    lines.append(f"     the same comparison with f = 1           "
                 f"{100*(np.abs(cc - (cc[0] - (c[0] - pred)))/ca0).max():.4f} %")
    lines.append("")

    # --- AC2: the ledger ----------------------------------------------------
    lines.append("AC2  circuit ledger, worst relative residual over all species")
    ok2 = True
    for name, path in (("P", "pass_P"), ("D", "pass_D"), ("M", "pass_M")):
        w, where = worst_ledger(f"{path}/conservationCheck_fluid.dat")
        lines.append(f"  pass {name}   {w:.3e}   (worst at {where[0]}, t = {where[1]:g} s)")
        ok2 = ok2 and (w < 1e-10)
    lines.append("  criterion                                  < 1e-10")
    verdicts.append(("AC2 circuit balance closes", ok2))
    lines.append("")

    # --- AC3: make-up -------------------------------------------------------
    tm, bm = read_balance("pass_M/conservationCheck_fluid.dat")
    cm = bm["C_Ca"]["res"]/vres
    Q = K
    cmk = ca0
    cinf = Q*cmk/(K + Q)
    taum = (vres + veff)/(K + Q)
    predm = cinf + (cm[0] - cinf)*np.exp(-(tm - tm[0])/taum)
    errm = np.abs(cm - predm)/ca0
    lines.append("AC3  pass M, make-up at Q = K, composition c0")
    lines.append(f"  c_inf = Q c_mk/(K+Q)                       {cinf:.9f} mol/m3")
    lines.append(f"  tau'  = (V_res+V_eff)/(K+Q)                {taum:.6e} s")
    lines.append(f"  c_res(2 tau') measured                     {cm[-1]:.9f} mol/m3")
    lines.append(f"  c_res(2 tau') closed form                  {predm[-1]:.9f} mol/m3")
    lines.append(f"  maximum |measured - closed form| / c0      {100*errm.max():.4f} %")
    lines.append(f"  criterion                                  < 1 %")
    ok3 = errm.max() < 0.01
    verdicts.append(("AC3 closed form with make-up", ok3))
    lines.append("")

    # sodium and chloride are not consumed and are replaced at their own
    # concentration, so they must not move
    for s in ("C_Na", "C_Cl"):
        cs = bm[s]["res"]/vres
        drift = abs(cs[-1] - cs[0])/cs[0]
        lines.append(f"     {s} reservoir drift over pass M        {drift:.3e} (relative)")
    lines.append("")

    lines.append("Verdict")
    for name, ok in verdicts:
        lines.append(f"  {'PASS' if ok else 'FAIL'}  {name}")

    print("\n".join(lines))


if __name__ == "__main__":
    if sys.argv[1] == "probe":
        probe(sys.argv[2], float(sys.argv[3]), float(sys.argv[4]))
    elif sys.argv[1] == "report":
        report(float(sys.argv[2]), float(sys.argv[3]))
    else:
        raise SystemExit(
            "usage: post.py probe <dat> <Vres_probe> <Vres_run>"
            " | post.py report <Vres_run> <c0>")
