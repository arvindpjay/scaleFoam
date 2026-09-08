#!/usr/bin/env python3
"""
T-07 sub-case generator: the wall-shear term on the induction time.

Every sub-case is the same plane-Couette fixture the T-05 family uses, so the
wall shear is the closed-form mu U_lid / H on every face and the term's value
is known in advance.  The only difference between two sub-cases is the handful
of values printed in the header of the sub-case's own Allrun.

Spec: the research repository
"""

import os
import shutil

HERE = os.path.dirname(os.path.abspath(__file__))
TEMPLATE = os.path.join(HERE, "template")

MU = 8.0e-4        # Pa s, the fixture's constant dynamic viscosity
H_CHANNEL = 0.002  # m, fluid channel height
TAU_REF = 0.02     # Pa, the declared reference: the 0.05 m/s lid's own shear
A_R = 1.366        # mol/(m2 s), the anchor's declared prefactor


def tau_wall(u_lid):
    """Fully developed plane-Couette wall shear stress [Pa]."""
    return MU * u_lid / H_CHANNEL


# name, U_lid [m/s], exponent p (None = the keys are absent altogether),
# t_ind uniform [s], frozen source, acceleration, purpose
CASES = [
    ("a0_ref",      0.05, None, 1.0e6, False, False,
     "gate on with no shear keys at all; the reference every off-path claim "
     "is made against"),
    ("a1_p0",       0.05, 0.0,  1.0e6, False, False,
     "shear keys present with the exponent zero, which is the option off"),
    ("a2_matched",  0.05, 1.0,  1.0e6, False, False,
     "exponent one at a lid whose own wall shear IS the reference, so the "
     "term is one to the accuracy of the computed shear"),

    ("b_v005",      0.05, 1.0,  1.0e6, False, False,
     "0.05 m/s lid, exponent one: t_ind factor 1"),
    ("b_v010_p1",   0.10, 1.0,  1.0e6, False, False,
     "0.10 m/s lid, exponent one: t_ind factor 2"),
    ("b_v010_p2",   0.10, 2.0,  1.0e6, False, False,
     "0.10 m/s lid, exponent two: t_ind factor 4"),

    ("c_frozen",    0.10, 1.0,  1.0e6, True,  False,
     "0.10 m/s lid with the wall shear captured once and held"),

    ("d_macro",     0.10, 1.0,  30.0,  False, True,
     "macro-stepping on, t_ind 30 s lengthened to 60 s by the term"),
    ("d_macro_ref", 0.10, None, 60.0,  False, True,
     "macro-stepping on, t_ind 60 s prescribed directly and no shear term; "
     "the twin d_macro must reproduce it"),
]

# Guard sub-cases: each runs the smallest reach that reaches its guard.
# name, extra speciesProperties lines, must-abort, expected message fragment
GUARDS = [
    ("g1_tauref_missing",
     ["inductionGate               true;",
      "inductionTimeUniform        1e6;",
      "inductionShearExponent      1;"],
     True,
     "inductionShearTauRef must be > 0 Pa"),
    ("g2_gate_off",
     ["inductionShearExponent      1;",
      "inductionShearTauRef        0.02;"],
     True,
     "while inductionGate is false"),
    ("g3_negative_exponent",
     ["inductionGate               true;",
      "inductionTimeUniform        1e6;",
      "inductionShearExponent      -1;",
      "inductionShearTauRef        0.02;"],
     False,
     "is negative, so the induction time SHORTENS"),
]


ALLRUN_HEADER = """#!/bin/bash
cd "${0%/*}" || exit 1
. ${WM_PROJECT_DIR:?}/bin/tools/RunFunctions

# ============================================================
# T-07 sub-case: @NAME@
#   @PURPOSE@
#
#   Lid velocity      U_lid   = @ULID@ m/s
#   Wall shear        tau_w   = @TAUW@ Pa   (mu U_lid / H, uniform)
#   Reference shear   tau_ref = @TAUREF@ Pa
#   Exponent          p       = @PEXP@
#   Expected factor   f       = @FEXP@
#   Prescribed t_ind          = @TIND@ s, so the gate sees @TINDEFF@ s
#   Fouling macro-step        = @ACCEL@
#
# Spec: the research repository
# ============================================================
"""

DEV_END = 40.0      # s, end of the flow development phase
PROD_END = 140.0    # s, end of the production phase
LAND = 40.0         # s of fouling clock per macro-step landing


def gate_lines(p_exp, t_ind, frozen):
    lines = [
        "inductionGate               true;",
        "inductionTimeUniform        %r;" % t_ind,
    ]
    if p_exp is not None:
        lines.append("inductionShearExponent      %r;" % p_exp)
        lines.append("inductionShearTauRef        %r;" % TAU_REF)
        if frozen:
            lines.append("shearFactorSource           frozen;")
    return lines


def write_case(name, u_lid, p_exp, t_ind, frozen, accel, purpose,
               guard_lines=None):
    dest = os.path.join(HERE, name)
    if os.path.isdir(dest):
        shutil.rmtree(dest)
    shutil.copytree(TEMPLATE, dest)

    cd = os.path.join(dest, "system", "fluid", "changeDictionaryDict")
    with open(cd) as fh:
        text = fh.read()
    text = text.replace("ULID", repr(u_lid))
    with open(cd, "w") as fh:
        fh.write(text)

    tw = tau_wall(u_lid)
    f_exp = 1.0 if p_exp in (None, 0.0) else (tw/TAU_REF)**p_exp

    if guard_lines is not None:
        block = "\n".join(guard_lines)
    else:
        block = "\n".join(gate_lines(p_exp, t_ind, frozen))

    body = ALLRUN_HEADER
    body = body.replace("@NAME@", name)
    body = body.replace("@PURPOSE@", purpose)
    body = body.replace("@ULID@", repr(u_lid))
    body = body.replace("@TAUW@", "%.10g" % tw)
    body = body.replace("@TAUREF@", "%.10g" % TAU_REF)
    body = body.replace("@PEXP@", "-" if p_exp is None else repr(p_exp))
    body = body.replace("@FEXP@", "%.10g" % f_exp)
    body = body.replace("@TIND@", "%.10g" % t_ind)
    body = body.replace("@TINDEFF@", "%.10g" % (t_ind*f_exp))
    body = body.replace("@ACCEL@", "on" if accel else "off")

    body += r"""
set -e

# The shared construction guards: every stage at least one write interval
# long, and setFields checked rather than trusted where a case seeds a field.
# cases/scripts/caseGuards.sh carries both.
. "${0%/*}/../../../scripts/caseGuards.sh"

runApplication blockMesh
runApplication topoSet
restore0Dir
runApplication splitMeshRegions -cellZones -overwrite

rm -f 0/solid/{U,p_rgh,C_Ca,C_C4,C_Na,C_Cl,cellToRegion}
rm -f 0/fluid/cellToRegion

cp constant.orig/regionProperties constant/
cp constant.orig/g constant/
cp constant.orig/fluid/thermophysicalProperties constant/fluid/
cp constant.orig/fluid/turbulenceProperties constant/fluid/
cp constant.orig/solid/thermophysicalProperties constant/solid/

cp ../../../../chemistry/phreeqc.dat constant/
sed "s/-parms  .*/-parms  __AR__  54000  2  10000/" t07_fouling.pqi \
    > constant/t07_fouling.pqi

runApplication -s fluid changeDictionary -region fluid
runApplication -s solid changeDictionary -region solid

set +e

# --- Phase 1: flow development, 0 to __DEV__ s, gate off ----------------
# The gate is off here on purpose: the clock must not start until the flow
# has developed, because a developing wall shear would put a transient into
# a term that the specification reads at the developed value.
cat speciesProperties.base > constant/fluid/speciesProperties

sfg_stage_window "flow development" 0 __DEV__ __DEV__
foamDictionary system/controlDict -entry endTime -set __DEV__
foamDictionary system/controlDict -entry deltaT -set 0.005
foamDictionary system/controlDict -entry writeInterval -set __DEV__
foamDictionary system/controlDict -entry startFrom -set startTime
foamDictionary system/controlDict -entry writeControl -set runTime

scaleFoam > log.scaleFoam.phase1 2>&1
RC1=$?
if [ $RC1 -ne 0 ]; then
    echo "phase 1 exited $RC1 -- see log.scaleFoam.phase1"
    exit $RC1
fi

# --- Phase 2: production, __DEV__ to __END__ s, frozen flow, gate on ----
{
  cat speciesProperties.base
  echo ""
  cat <<'GATEEOF'
__BLOCK__
GATEEOF
} > constant/fluid/speciesProperties

sfg_stage_window production __DEV__ __END__ 20
foamDictionary system/controlDict -entry endTime -set __END__
foamDictionary system/controlDict -entry deltaT -set 0.1
foamDictionary system/controlDict -entry writeInterval -set 20
foamDictionary system/controlDict -entry startFrom -set latestTime
foamDictionary system/fluid/fvSolution -entry PIMPLE/frozenFlow -set true
__ACCELBLOCK__

scaleFoam > log.scaleFoam.phase2 2>&1
RC2=$?
if [ $RC2 -ne 0 ]; then
    echo "phase 2 exited $RC2 -- see log.scaleFoam.phase2"
    exit $RC2
fi
echo "done"
"""
    accel_block = ""
    if accel:
        accel_block = """
cat >> system/controlDict <<'ACCEOF'

foulingAcceleration
{
    enabled                 true;
    startTime               __DEV__;
    maxDeltaT               __LAND__;
    maxDeltaScale           1e-04;
    deltaRef                1e-06;
    equilibrationSteps      50;
    equilibrationTime       5;
    equilibrationTolerance  0;
    writeInterval           __LAND__;
    writeOffset             __DEV__;
    reportInterval          1;
}
ACCEOF"""

    body = body.replace("__AR__", repr(A_R))
    body = body.replace("__BLOCK__", block)
    body = body.replace("__ACCELBLOCK__", accel_block)
    body = body.replace("__DEV__", "%g" % DEV_END)
    body = body.replace("__END__", "%g" % PROD_END)
    body = body.replace("__LAND__", "%g" % LAND)

    ap = os.path.join(dest, "Allrun")
    with open(ap, "w") as fh:
        fh.write(body)
    os.chmod(ap, 0o755)
    return dest


def main():
    for row in CASES:
        write_case(*row)
        print("built", row[0])
    for name, lines, must_abort, frag in GUARDS:
        write_case(name, 0.05, None, 1.0e6, False, False,
                   "guard: expects '%s'" % frag, guard_lines=lines)
        print("built", name)

    with open(os.path.join(HERE, "guards.txt"), "w") as fh:
        for name, lines, must_abort, frag in GUARDS:
            fh.write("%s\t%d\t%s\n" % (name, 1 if must_abort else 0, frag))


if __name__ == "__main__":
    main()
