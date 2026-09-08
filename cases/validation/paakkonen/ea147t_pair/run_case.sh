#!/bin/bash
# Run one case of the EA147T pair to completion.
#
# The case's own Allrun does the work: it cleans, meshes, splits the regions,
# runs the flow-development phase and then the production phase.  This wrapper
# exists so that a run can be launched detached with a recorded process id and
# so that the solver on PATH is stated rather than inherited by accident.
#
#   ./run_case.sh re6000
#
# Launch detached, which is how these are actually started on a shared machine:
#
#   setsid nohup nice -n 10 ./run_case.sh re6000 > re6000/run.log 2>&1 </dev/null &
#
cd "${0%/*}" || exit 1
c="${1:?usage: run_case.sh <re6000|re12000>}"
[ -x "$c/Allrun" ] || { echo "no such case: $c (run ea147t_generate.py)"; exit 1; }

export FOAM_USER_APPBIN=$HOME/OpenFOAM/andam-v2312/platforms/linux64GccDPInt32Opt/bin
export PATH=$FOAM_USER_APPBIN:$PATH
command -v scaleFoam || { echo "scaleFoam not on PATH"; exit 1; }

echo "=== $(date -u +%Y-%m-%dT%H:%M:%SZ)  starting $c ==="
S=$(date +%s)
( cd "$c" && ./Allrun ) > "$c/allrun.out" 2>&1
rc=$?
E=$(date +%s)
echo "=== $(date -u +%Y-%m-%dT%H:%M:%SZ)  $c finished rc=$rc after $((E-S)) s ==="
exit $rc
