#!/bin/bash
# Drive one Wang-panel leg end to end on this laptop: the unaccelerated settle
# to 605 s, then the accelerated restart to 21,605 s of fouling clock.
#
#   ./drive_leg.sh <leg>            e.g. ./drive_leg.sh rf54_v020_q592
#
# One solver process runs at a time inside a lane, so the count of lanes is the
# count of solver processes the machine is carrying for this family.
# strict mode is off: the OpenFOAM bashrc reads unset variables
LEG=$1
FAM="$(cd "${0%/*}" && pwd)"

# One lane per leg. The claim file is made atomically, so a leg started by one
# lane is skipped by any other lane that reaches it.
mkdir -p "$FAM/lanes"
if ! mkdir "$FAM/lanes/$LEG.claim" 2>/dev/null; then
    echo "lane $LEG: already claimed by another lane, skipping"
    exit 0
fi

source /usr/lib/openfoam/openfoam2312/etc/bashrc
export PHREEQCRM_DIR=$HOME/scaleFoam/deps/PhreeqcRM/install
export FOAM_USER_APPBIN=$HOME/scaleFoam-wt/bin-pm-rfwang
export PATH=$FOAM_USER_APPBIN:$PATH
export LD_LIBRARY_PATH=$PHREEQCRM_DIR/lib:$LD_LIBRARY_PATH

if [ ! -d "$FAM/s_$LEG" ]; then
    echo "=== lane $LEG: generate the settle case ==="
    cd "$FAM" || exit 1
    python3 make_accel.py --settle "$LEG" || exit 1
fi

echo "=== lane $LEG: settle ==="
cd "$FAM/s_$LEG" || exit 1
./Allrun > allrun.out 2>&1
RC=$?
echo "SETTLE_RC=$RC"
[ $RC -eq 0 ] || exit $RC
[ -d "$FAM/s_$LEG/605" ] || { echo "SETTLE has no 605 snapshot"; exit 2; }

echo "=== lane $LEG: build the accelerated restart ==="
cd "$FAM" || exit 1
python3 make_accel.py --restart "$LEG" || exit 3

echo "=== lane $LEG: accelerated history ==="
cd "$FAM/a_$LEG" || exit 1
./Runcase
echo "LANE_DONE=$LEG"
