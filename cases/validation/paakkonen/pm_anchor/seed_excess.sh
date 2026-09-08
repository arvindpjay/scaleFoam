#!/bin/bash
# Seed the transported excess hydrogen and oxygen from PhreeqcRM's own
# equilibration, for one water construction.
#
# The two excess components are bookkeeping quantities with no hand-written
# value: PhreeqcRM reports them in mol/L and the solver scales by 1000, so a
# value written by hand would leave a step at the edge of the chemistry zone.
# One pass of a single 1e-6 s step, with the chemistry zone opened to the whole
# domain and the rate coefficient set to zero, makes the seed whatever the
# library itself produces from this case's own SOLUTION 1.  This follows
# ../w03t_reanchor_c and ../m1a_mesh_study/seed_excess.sh.
#
#   ./seed_excess.sh base       # appends base to water/seeds.csv
#   ./seed_excess.sh closed
#   ./seed_excess.sh openair

cd "${0%/*}" || exit 1
source /home/andam/scaleFoam-wt/pm-anchor/env.sh
. ${WM_PROJECT_DIR:?}/bin/tools/RunFunctions

WATER=${1:-base}
case "$WATER" in
    base)    SRC=d54_v018 ;;
    closed)  SRC=w1_v018 ;;
    openair) SRC=w2_v018 ;;
    *) echo "unknown water: $WATER"; exit 1 ;;
esac

rm -rf _seed_$WATER && cp -r "$SRC" "_seed_$WATER" && cd "_seed_$WATER" || exit 1
./Allclean > /dev/null 2>&1

# The placeholder never reaches a run: it is replaced here by zero, and the
# reactive-zone cells are repopulated from the library's own equilibration.
sed -i "s/SEED_PENDING/0/g" 0.orig/C_Hex 0.orig/C_Oex \
    system/fluid/changeDictionaryDict
sed -i "s/^chemistryDepth.*/chemistryDepth              1.0;/" \
    speciesProperties.base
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
    echo "seed pass failed, see _seed_$WATER/log.scaleFoam.seed"; exit 1; }

python3 - "$WATER" <<'PYEOF'
import os, re, sys
water = sys.argv[1]
out = {}
for f in ("C_Hex", "C_Oex"):
    t = open(f"1e-06/fluid/{f}").read()
    m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s*\n\d+\s*\n\(\s*([-\d.eE+]+)", t)
    if not m:
        m = re.search(r"internalField\s+uniform\s+([-\d.eE+]+)\s*;", t)
    out[f] = float(m.group(1))
    print(f"{f} = {out[f]:.12e}  mol/m3")
p = "../water/seeds.csv"
rows = {}
if os.path.exists(p):
    for line in open(p).read().splitlines()[1:]:
        if line.strip():
            k, h, o = line.split(",")
            rows[k] = (h, o)
rows[water] = (f"{out['C_Hex']:.12e}", f"{out['C_Oex']:.12e}")
with open(p, "w") as fh:
    fh.write("key,C_Hex,C_Oex\n")
    for k in sorted(rows):
        fh.write(f"{k},{rows[k][0]},{rows[k][1]}\n")
print(f"wrote {p}")
PYEOF
