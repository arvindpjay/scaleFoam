#!/usr/bin/env python3
"""
T-05 sub-case generator.

Builds each sub-case of the wall-shear residence-time factor test family from
one template, so that the only difference between two sub-cases is the handful
of values printed in the header of the sub-case's own Allrun.

Spec: the research repository
"""

import os
import shutil
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
TEMPLATE = os.path.join(HERE, "template")

MU = 8.0e-4        # Pa s, the fixture's constant dynamic viscosity
H_CHANNEL = 0.002  # m, fluid channel height


def tau_wall(u_lid):
    """Fully developed plane-Couette wall shear stress [Pa]."""
    return MU * u_lid / H_CHANNEL


# name, U_lid [m/s], A_r [mol/(m2 s)], phase-1 factor, phase-2 factor,
# tau_ref [Pa], exponent m, phase-2 end time [s], purpose,
# chemistry interval [timesteps], chemistry zone [wall-normal cell rows]
CASES = [
    # (a) uniform shear at the reference reproduces the off path
    ("a0_off",       0.05, 1.366,   None, None,          None, None, 100.0,
     "reference run with the factor off"),
    ("a1_m0",        0.05, 1.366,   "on", "on",           0.02, 0.0, 100.0,
     "factor on with exponent zero, so f is one on every face"),
    # The factor is carried in the production phase only: the wall shear
    # reaches mu U_lid / H after the flow has developed, so tau_ref equals it
    # only there.
    ("a2_matched",   0.05, 1.366,   None, "on",           0.02, 1.0, 100.0,
     "factor on with tau_ref set to the fixture's own uniform wall shear"),

    # (b) the rate ratio follows the shear ratio
    ("b_v005_off",   0.05, 0.01366, None, None,          None, None, 100.0,
     "0.05 m/s lid, factor off"),
    ("b_v005_on",    0.05, 0.01366, None, "on",           0.02, 1.0, 100.0,
     "0.05 m/s lid, factor on in the production phase"),
    ("b_v010_off",   0.10, 0.01366, None, None,          None, None, 100.0,
     "0.10 m/s lid, factor off"),
    ("b_v010_on",    0.10, 0.01366, None, "on",           0.02, 1.0, 100.0,
     "0.10 m/s lid, factor on in the production phase"),
    ("b_v010_frozen", 0.10, 0.01366, None, "frozen",       0.02, 1.0, 100.0,
     "0.10 m/s lid, factor on with the shear captured once and held"),

    # (c) conservation on the closed domain, both branches of the factor
    # The chemistry zone covers the whole channel here and the chemistry runs
    # a hundred times less often, so that the drift the PhreeqcRM round trip
    # carries is small and an inert tracer measures it exactly.  See README.
    ("c_supp",       0.05, 13.66,   "on", "on",           0.01, 1.0, 1000.0,
     "suppressing branch, f = 0.5", 100, 20),
    ("c_extrap",     0.05, 13.66,   "on", "on",           0.04, 1.0, 1000.0,
     "extrapolating branch, f = 2.0", 100, 20),
]

# Guard sub-cases: each runs the smallest reach that reaches its guard.
# name, extra speciesProperties lines, must-abort, expected message fragment
GUARDS = [
    ("g1_thermal_refused",
     ["shearFactor                 true;",
      "shearFactorTauRef           0.02;",
      "depositionModel             thermal;",
      "thermalA                    1.0;",
      "thermalEa                   54000;"],
     True,
     "shearFactor and depositionModel thermal cannot be used"),
    ("g2_tauref_zero",
     ["shearFactor                 true;",
      "shearFactorTauRef           0;"],
     True,
     "shearFactorTauRef must be > 0 Pa"),
    ("g3_wallonly",
     ["shearFactor                 true;",
      "shearFactorTauRef           0.02;"],
     True,
     "shearFactor requires kineticsWallOnly true"),
    ("g4_negative_exponent",
     ["shearFactor                 true;",
      "shearFactorTauRef           0.02;",
      "shearFactorExponent         -1;"],
     False,
     "is negative, so the deposition rate RISES with wall shear"),
]


ALLRUN_HEADER = """#!/bin/bash
cd "${0%/*}" || exit 1
. ${WM_PROJECT_DIR:?}/bin/tools/RunFunctions

# ============================================================
# T-05 sub-case: @NAME@
#   @PURPOSE@
#
#   Lid velocity      U_lid   = @ULID@ m/s
#   Wall shear        tau_w   = @TAUW@ Pa   (mu U_lid / H, uniform)
#   Prefactor         A_r     = @AR@ mol/(m2 s)
#   Shear factor      phase 1 = @SF1@, phase 2 = @SF2@
#   Reference shear   tau_ref = @TAUREF@
#   Exponent          m       = @MEXP@
#
# Spec: the research repository
# ============================================================
"""


def write_case(root, name, u_lid, a_r, sf1, sf2, tau_ref, m_exp, end_time,
               purpose, chem_interval=10, chem_layers=5,
               wall_only=True, guard_lines=None):
    dest = os.path.join(root, name)
    if os.path.isdir(dest):
        shutil.rmtree(dest)
    shutil.copytree(TEMPLATE, dest)

    # The lid velocity is the one value the boundary conditions carry.
    cd = os.path.join(dest, "system", "fluid", "changeDictionaryDict")
    with open(cd) as fh:
        text = fh.read()
    text = text.replace("ULID", repr(u_lid))
    with open(cd, "w") as fh:
        fh.write(text)

    tw = tau_wall(u_lid)

    def species_block(on, tau_ref_v, m_v):
        lines = []
        if guard_lines is not None:
            lines.extend(guard_lines)
            return lines
        if on:
            lines.append("shearFactor                 true;")
            lines.append("shearFactorTauRef           %r;" % tau_ref_v)
            lines.append("shearFactorExponent         %r;" % m_v)
            if on == "frozen":
                lines.append("shearFactorSource           frozen;")
        return lines

    base = os.path.join(dest, "speciesProperties.base")
    with open(base) as fh:
        base_text = fh.read()
    if not wall_only:
        base_text = base_text.replace(
            "kineticsWallOnly            true;",
            "kineticsWallOnly            false;")
    base_text = base_text.replace(
        "chemistryLayers             5;",
        "chemistryLayers             %d;" % chem_layers)
    with open(base, "w") as fh:
        fh.write(base_text)

    p1 = "\n".join(species_block(sf1, tau_ref, m_exp))
    p2 = "\n".join(species_block(sf2, tau_ref, m_exp))

    body = ALLRUN_HEADER
    body = body.replace("@NAME@", name)
    body = body.replace("@PURPOSE@", purpose)
    body = body.replace("@ULID@", repr(u_lid))
    body = body.replace("@TAUW@", "%.6g" % tw)
    body = body.replace("@AR@", repr(a_r))
    body = body.replace("@SF1@", sf1 if sf1 else "off")
    body = body.replace("@SF2@", sf2 if sf2 else "off")
    body = body.replace("@TAUREF@",
                        ("%r Pa" % tau_ref) if tau_ref is not None else "-")
    body = body.replace("@MEXP@", ("%r" % m_exp) if m_exp is not None else "-")

    body += r"""
set -e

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

runApplication -s fluid changeDictionary -region fluid
runApplication -s solid changeDictionary -region solid

cp ../../../../chemistry/phreeqc.dat constant/
sed "s/-parms  .*/-parms  __AR__  54000  2  10000/" t05_fouling.pqi \
    > constant/t05_fouling.pqi

set +e
"""
    body = body.replace("__AR__", repr(a_r))

    body += """
# --- Phase 1: flow development, 0 to 40 s -------------------------------
{
  cat speciesProperties.base
  echo ""
"""
    if p1:
        body += "  cat <<'SFEOF'\n" + p1 + "\nSFEOF\n"
    body += """} > constant/fluid/speciesProperties

foamDictionary system/controlDict -entry endTime -set 40
foamDictionary system/controlDict -entry deltaT -set 0.005
foamDictionary system/controlDict -entry writeInterval -set 40
foamDictionary system/controlDict -entry startFrom -set startTime
foamDictionary system/controlDict -entry chemistryInterval -set __CHEMI__

scaleFoam > log.scaleFoam.phase1 2>&1
RC1=$?
if [ $RC1 -ne 0 ]; then
    echo "phase 1 exited $RC1 -- see log.scaleFoam.phase1"
    exit $RC1
fi

# --- Phase 2: production, 40 s to __END__ s, frozen flow ----------------
{
  cat speciesProperties.base
  echo ""
"""
    if p2:
        body += "  cat <<'SFEOF'\n" + p2 + "\nSFEOF\n"
    body += """} > constant/fluid/speciesProperties

foamDictionary system/controlDict -entry endTime -set __END__
foamDictionary system/controlDict -entry deltaT -set 0.1
foamDictionary system/controlDict -entry writeInterval -set __WINT__
foamDictionary system/controlDict -entry startFrom -set latestTime
foamDictionary system/controlDict -entry chemistryInterval -set __CHEMI__
foamDictionary system/fluid/fvSolution -entry PIMPLE/frozenFlow -set true

scaleFoam > log.scaleFoam.phase2 2>&1
RC2=$?
if [ $RC2 -ne 0 ]; then
    echo "phase 2 exited $RC2 -- see log.scaleFoam.phase2"
    exit $RC2
fi
echo "done"
"""
    body = body.replace("__CHEMI__", "%d" % chem_interval)
    body = body.replace("__END__", "%g" % (40.0 + end_time))
    body = body.replace("__WINT__", "%g" % (end_time / 10.0))

    ap = os.path.join(dest, "Allrun")
    with open(ap, "w") as fh:
        fh.write(body)
    os.chmod(ap, 0o755)
    return dest


def write_guard_case(root, name, lines, wall_only, end_time=0.0):
    """A guard sub-case runs the smallest reach that reaches its guard."""
    dest = write_case(
        root, name, 0.05, 1.366, None, None, None, None, 1.0,
        "option guard", wall_only=wall_only, guard_lines=lines)

    # Every guard here is evaluated while the fields are constructed, before
    # the first timestep, so the run needs no time at all.
    ap = os.path.join(dest, "Allrun")
    with open(ap) as fh:
        text = fh.read()
    text = text.replace("-entry endTime -set 40", "-entry endTime -set 0")
    text = text.split("# --- Phase 2")[0]
    text = text.replace("""RC1=$?
if [ $RC1 -ne 0 ]; then
    echo "phase 1 exited $RC1 -- see log.scaleFoam.phase1"
    exit $RC1
fi""", """RC1=$?
echo "exit $RC1"
exit 0""")
    with open(ap, "w") as fh:
        fh.write(text)
    os.chmod(ap, 0o755)
    return dest


def main():
    root = HERE
    for entry in CASES:
        (name, u, ar, sf1, sf2, tref, m, tend, purpose) = entry[:9]
        ci = entry[9] if len(entry) > 9 else 10
        cl = entry[10] if len(entry) > 10 else 5
        d = write_case(root, name, u, ar, sf1, sf2, tref, m, tend, purpose,
                       chem_interval=ci, chem_layers=cl)
        print("wrote %s" % os.path.relpath(d, root))
    for (name, lines, _abort, _msg) in GUARDS:
        wall_only = (name != "g3_wallonly")
        d = write_guard_case(root, name, lines, wall_only)
        print("wrote %s" % os.path.relpath(d, root))
    return 0


if __name__ == "__main__":
    sys.exit(main())
