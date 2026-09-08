#!/usr/bin/env python3
"""
Build the accelerated half of the Wang-panel family.

Track M1b of the Paakkonen match programme (ADR-094).  The deposit macro-step
was repaired and validated on scaleFoam master at d58cf2b (specification
the deposit macro-step specification, evidence
the research repository), so the six 360 min histories are
run accelerated.

Each curve is two runs, the construction cases/validation/paakkonen/pm_accel
uses:

  s_<leg>          the leg exactly as pm_generate.py builds it, run
                   UNACCELERATED to 605 s.  This is the flow, temperature and
                   concentration development, and it is the state both the
                   accelerated run and the fouling-resistance reference start
                   from.  Its function objects give the clean-wall interface
                   temperature the resistance is measured against.

  a_<leg>          a RESTART from s_<leg>/605, with acceleration from
                   625 s and macro-step landings on a 900 s grid to 21,605 s.
                   Its history is read from the solver's own
                   foulingAcceleration.dat rather than from function objects,
                   which fire on runTime.write() and are suppressed inside an
                   equilibration window.

A settle is reused across legs only where velocity, flux and water are
identical.  The six legs are six distinct conditions, so each has its own.

    python3 make_accel.py --settle --all        # write the six settle cases
    python3 make_accel.py --restart rf54_v020_q592 ...   # after a settle lands
"""

import argparse
import importlib.util
import os
import shutil
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ANCHOR = os.path.abspath(os.path.join(HERE, "..", "pm_anchor"))
# The settle and the accelerated run sit at the same depth as every other
# case of the family, because the generated Allrun reaches the chemistry
# database by a path relative to the case directory.
SETTLE = HERE
ACCEL = HERE

spec = importlib.util.spec_from_file_location(
    "pm_anchor_generate", os.path.join(ANCHOR, "pm_generate.py"))
pmg = importlib.util.module_from_spec(spec)
sys.modules["pm_anchor_generate"] = pmg
spec.loader.exec_module(pmg)

gen = importlib.util.spec_from_file_location(
    "pm_rfwang_generate", os.path.join(HERE, "pm_generate.py"))
pmw = importlib.util.module_from_spec(gen)
sys.modules["pm_rfwang_generate"] = pmw
gen.loader.exec_module(pmw)

SETTLE_END = 605.0
ACCEL_END = 21605.0
ACCEL_START = 625.0        # one full write interval of flow clock after 605 s
LANDING = 900              # s of fouling clock between landings

CONTROLDICT = """\
FoamFile
{{
    version         2;
    format          ascii;
    class           dictionary;
    object          controlDict;
}}

// ============================================================
// Accelerated leg "{name}" of the Wang-panel family (ADR-094, track M1b).
//
//   {purpose}
//
//   inlet velocity   {velocity} m/s
//   heat flux        {flux:.0f} W/m2
//   Ea               {e_a} J/mol,  A_r {a_r} mol/(m2 s)
//   restart          s_{name}/605, the unaccelerated development
//   acceleration     from {accel_start:.0f} s, landings every {landing} s of fouling clock
//   endTime          {endtime:.0f} s of fouling clock (360 min after the 5 s development)
//
// The history is read from foulingAcceleration.dat, which the solver writes at
// the END of the equilibration window after each macro-step, so the deposit and
// the fields it drives belong to one fouling time.  Function objects fire on
// runTime.write() and are suppressed inside a window, so none are asked for.
// ============================================================

application     scaleFoam;

startFrom       latestTime;

startTime       0;

stopAt          endTime;

endTime         {endtime:.0f};

deltaT          0.1;

writeControl    adjustableRunTime;

writeInterval   1000000;

purgeWrite      0;

writeFormat     ascii;

writePrecision  8;

writeCompression off;

timeFormat      general;

timePrecision   8;

runTimeModifiable true;

adjustTimeStep  no;

chemistryInterval 1;

splittingMethod Strang;

foulingAcceleration
{{
    enabled                 true;
    startTime               {accel_start:.0f};
    maxDeltaT               {landing};
    maxDeltaScale           5e-06;
    deltaRef                1e-06;
    equilibrationSteps      200;      // cap
    equilibrationTime       20;       // cap
    equilibrationTolerance  1e-05;
    equilibrationCheckSteps 10;
    equilibrationMinSteps   100;
    writeInterval           {landing};
    writeOffset             5;
    reportInterval          1;
    kappaScale              {kappa_s};
}}

functions
{{
}}

// ************************************************************************* //
"""

RUNCASE = """\
#!/bin/bash
# Accelerated leg "{name}" of the Wang-panel family.  Build it first with
#   python3 ../../make_accel.py --restart {leg}
# $1 is the binary; the default is this branch's own.
cd "${{0%/*}}" || exit 1
BIN=${{1:-$HOME/scaleFoam-wt/bin-pm-rfwang/scaleFoam}}
START=$(date +%s)
stdbuf -oL -eL "$BIN" > log.scaleFoam 2>&1
RC=$?
echo "EXIT_RC=$RC wallClock=$(( $(date +%s) - START )) s" | tee -a wallclock.txt
"""


def leg_row(leg):
    for row in pmw.FAMILY:
        if row[0] == leg:
            return row
    sys.exit(f"unknown leg {leg}")


def make_settle(leg):
    name, velocity, flux, panel, purpose = leg_row(leg)
    r = pmg.make_run(
        f"s_{name}", velocity, pmw.E_A, pmw.A_R, "oneside", "base", "on",
        flux=flux, endtime=SETTLE_END, threads=4,
        purpose=f"Settle for the accelerated leg {name}: {purpose}",
        feedback=True, outdir=SETTLE)
    return r


def make_restart(leg):
    name, velocity, flux, panel, purpose = leg_row(leg)
    src = os.path.join(SETTLE, f"s_{name}")
    snap = os.path.join(src, "605")
    if not os.path.isdir(snap):
        sys.exit(f"make_accel: {snap} is missing; run the settle first")
    dst = os.path.join(ACCEL, f"a_{name}")
    os.makedirs(dst, exist_ok=True)
    for d in ("constant", "system", "605"):
        if os.path.isdir(os.path.join(dst, d)):
            shutil.rmtree(os.path.join(dst, d))
        shutil.copytree(os.path.join(src, d), os.path.join(dst, d))
    for f in ("profile_U.csv", "profile_k.csv", "profile_omega.csv",
              "w03_fouling.pqi", "speciesProperties.base"):
        shutil.copy(os.path.join(src, f), os.path.join(dst, f))

    open(os.path.join(dst, "system", "controlDict"), "w").write(
        CONTROLDICT.format(
            name=name, purpose=purpose, velocity=velocity, flux=flux,
            e_a=pmw.E_A, a_r=pmw.A_R, accel_start=ACCEL_START,
            landing=LANDING, endtime=ACCEL_END,
            kappa_s="%.7f" % pmg.DEPOSIT_KS))
    p = os.path.join(dst, "Runcase")
    open(p, "w").write(RUNCASE.format(name=name, leg=leg))
    os.chmod(p, 0o755)
    print(f"make_accel: {dst} built from {src} at 605 s")
    return dst


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--settle", action="store_true")
    ap.add_argument("--restart", action="store_true")
    ap.add_argument("--all", action="store_true")
    ap.add_argument("legs", nargs="*")
    a = ap.parse_args()
    legs = a.legs or ([r[0] for r in pmw.FAMILY] if a.all else [])
    if not legs:
        sys.exit("give --all or one or more leg names")
    if a.settle:
        rows = [make_settle(l) for l in legs]
        print(f"{'settle':18s} {'U':>6s} {'endTime':>8s}")
        for r in rows:
            print(f"{r['name']:18s} {r['velocity']:6.3f} {r['endtime']:8.1f}")
    if a.restart:
        for l in legs:
            make_restart(l)


if __name__ == "__main__":
    main()
