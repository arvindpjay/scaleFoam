#!/bin/bash
# Build the three runs of this family.  Each is a RESTART of a finished
# unaccelerated run: the mesh, the prepared constant/ and one snapshot are
# copied from that run, so the accelerated and the unaccelerated histories
# share an initial state exactly and no development phase is paid for twice.
# The system/ directory of each run is tracked in git and is NOT overwritten
# here: it carries the endTime and the foulingAcceleration settings.
#
#   d01_repro       pm_rf/rf147_v027_q576 at 3605 s   (the defect, master build)
#   d02_fixed       the same                          (the repair)
#   a01_rf54_accel  pm_rf/rf54_v027_q576  at  605 s   (the acceptance run)
#   a02_rf147_accel pm_rf/rf147_v027_q576 at  605 s   (the same, on the twin
#                                                      whose 4.98 h reference
#                                                      is complete)
#
# Usage: ./make_restart.sh [run ...]     (default: all three)
cd "${0%/*}" || exit 1

RF=${RF_CASES:-$HOME/scaleFoam-wt/pm-rf/cases/validation/paakkonen/pm_rf}

build()
{
    RUN=$1; SRC=$2; SNAP=$3
    if [ ! -d "$RF/$SRC/$SNAP" ]; then
        echo "make_restart: $RF/$SRC/$SNAP is missing"
        return 1
    fi
    mkdir -p "$RUN"
    rm -rf "$RUN/constant" "$RUN/$SNAP"
    cp -r "$RF/$SRC/constant" "$RUN/"
    cp -r "$RF/$SRC/$SNAP" "$RUN/"
    for f in profile_U.csv profile_k.csv profile_omega.csv \
             w03_fouling.pqi speciesProperties.base; do
        cp "$RF/$SRC/$f" "$RUN/$f"
    done
    echo "make_restart: $RUN built from $SRC at $SNAP s"
}

RUNS=${*:-"d01_repro d02_fixed a01_rf54_accel a02_rf147_accel"}
for r in $RUNS; do
    case "$r" in
        d01_repro)      build d01_repro      rf147_v027_q576 3605 ;;
        d02_fixed)      build d02_fixed      rf147_v027_q576 3605 ;;
        a01_rf54_accel) build a01_rf54_accel rf54_v027_q576   605 ;;
        a02_rf147_accel) build a02_rf147_accel rf147_v027_q576 605 ;;
        *) echo "make_restart: unknown run $r"; exit 1 ;;
    esac
done
