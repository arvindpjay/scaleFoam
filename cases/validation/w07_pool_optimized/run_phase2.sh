#!/bin/bash
cd "${0%/*}" || exit 1
. ${WM_PROJECT_DIR:?}/bin/tools/RunFunctions

# ============================================================
# W-07 OPTIMIZED Phase 2: Chemistry + deposition (300 to 1500 s)
# Live flow, no acceleration, chemistryInterval=1
# ============================================================

echo "=== Phase 2: Live flow + chemistry (300 to 1500 s) ==="

# --- Restore fresh uniform species fields at t=300 ---
echo "Restoring uniform species fields at t=300..."
for sp in C_Ca C_C4 C_Na C_Cl; do
    cp 0/fluid/$sp 300/fluid/$sp
    foamDictionary 300/fluid/$sp -entry FoamFile/location -set '"300/fluid"'
done

# --- Configure Phase 2 ---
foamDictionary system/controlDict -entry endTime -set 1500
foamDictionary system/controlDict -entry deltaT -set 0.005
foamDictionary system/controlDict -entry writeInterval -set 200
foamDictionary system/controlDict -entry startFrom -set latestTime
foamDictionary system/controlDict -entry chemistryInterval -set 1
foamDictionary system/controlDict -entry foulingAcceleration/enabled -set false
foamDictionary system/controlDict -entry adjustTimeStep -set no
foamDictionary system/fluid/fvSolution -entry PIMPLE/nCorrectors -set 3
foamDictionary system/fluid/fvSolution -entry PIMPLE/nOuterCorrectors -set 2
foamDictionary system/fluid/fvSolution -entry PIMPLE/frozenFlow -set false

echo "Settings:"
echo "  endTime:   1500 s (1200 s of chemistry)"
echo "  dt:        0.005 s"
echo "  chemistryInterval: 1 (every timestep)"
echo "  writeInterval:     200 s"
echo ""

START=$(date +%s)
scaleFoam > log.scaleFoam.phase2 2>&1
RC=$?
END=$(date +%s)

if [ $RC -ne 0 ]; then
    echo "ERROR: Phase 2 failed (exit code $RC)"
    tail -30 log.scaleFoam.phase2
    exit 1
fi
echo "Phase 2 complete. Wall-clock: $((END-START)) s"

# --- Post-process ---
echo "Generating cell centres for final time..."
LAST=$(foamListTimes -latestTime -region fluid 2>/dev/null | tail -1)
postProcess -func writeCellCentres -region fluid -time "$LAST" > /dev/null 2>&1

# --- Summary ---
echo ""
echo "=== Phase 2 Results ==="
grep "scaleThickness" log.scaleFoam.phase2 | tail -3
grep "precipitationRate" log.scaleFoam.phase2 | tail -1
echo ""
echo "=== Phase 2 complete ==="
