#!/bin/bash
# Seed the transported excess components from PhreeqcRM's own equilibration.
#
# The excess H and O components are bookkeeping quantities with no hand-written
# value: PhreeqcRM reports them in mol/L and the solver scales by 1000, so a
# value written by hand would leave a step at the edge of the chemistry zone.
# One pass of a single 1e-6 s step, with chemistry over the whole domain and
# the rate coefficient set to zero, makes the seed whatever the library itself
# produces from this case's own SOLUTION 1.  The water is identical in every
# run of the family, so one seed serves all of them.
#
#   ./seed_excess.sh          # prints the two values in mol/m3
cd "${0%/*}" || exit 1
export FOAM_USER_APPBIN=$HOME/OpenFOAM/andam-v2312/platforms/linux64GccDPInt32Opt/bin
export PATH=$FOAM_USER_APPBIN:$PATH
. ${WM_PROJECT_DIR:?}/bin/tools/RunFunctions

rm -rf _seed && cp -r re6000 _seed && cd _seed
./Allclean > /dev/null 2>&1

sed -i "s/^chemistryDepth.*/chemistryDepth              1.0;/" speciesProperties.base
sed -i "s/-parms  [^ ]*  /-parms  0  /" w03_fouling.pqi

runApplication blockMesh > /dev/null 2>&1
runApplication topoSet > /dev/null 2>&1
restore0Dir > /dev/null 2>&1
runApplication splitMeshRegions -cellZones -overwrite > /dev/null 2>&1
rm -f 0/solid/{U,p_rgh,C_Ca,C_C4,C_Na,C_Cl,C_Hex,C_Oex,k,omega,nut,cellToRegion}
rm -f 0/fluid/cellToRegion
cp constant.orig/regionProperties constant/
cp constant.orig/g constant/
cp constant.orig/fluid/thermophysicalProperties constant/fluid/
cp constant.orig/fluid/turbulenceProperties constant/fluid/
cp constant.orig/solid/thermophysicalProperties constant/solid/
cp ../../../../../chemistry/phreeqc.dat constant/
sed "s/^phreeqcThreads.*/phreeqcThreads      1;/" speciesProperties.base \
    > constant/fluid/speciesProperties
echo "" >> constant/fluid/speciesProperties
echo "temperatureDependentD       true;" >> constant/fluid/speciesProperties
cp w03_fouling.pqi constant/w03_fouling.pqi
runApplication -s fluid changeDictionary -region fluid > /dev/null 2>&1
runApplication -s solid changeDictionary -region solid > /dev/null 2>&1

foamDictionary system/controlDict -entry endTime -set 1e-06 > /dev/null
foamDictionary system/controlDict -entry deltaT -set 1e-06 > /dev/null
foamDictionary system/controlDict -entry writeInterval -set 1e-06 > /dev/null
foamDictionary system/controlDict -entry startFrom -set startTime > /dev/null
foamDictionary system/controlDict -entry chemistryInterval -set 1 > /dev/null
foamDictionary system/fluid/fvSolution -entry PIMPLE/frozenFlow -set false > /dev/null

stdbuf -oL -eL scaleFoam > log.scaleFoam.seed 2>&1 || {
    echo "seed pass failed, see _seed/log.scaleFoam.seed"; exit 1; }

python3 - <<'PYEOF'
import re
for f in ("C_Hex", "C_Oex"):
    t = open(f"1e-06/fluid/{f}").read()
    m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s*\n\d+\s*\n\(\s*([-\d.eE+]+)", t)
    if not m:
        m = re.search(r"internalField\s+uniform\s+([-\d.eE+]+)\s*;", t)
    print(f"{f} = {float(m.group(1)):.12e}  mol/m3")
PYEOF
