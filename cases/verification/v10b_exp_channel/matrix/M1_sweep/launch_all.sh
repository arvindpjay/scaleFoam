#!/bin/bash
# Launch the M1 sweep — 8 cases in parallel.
# Source OpenFOAM in each subshell; background the Allrun_m1 wrapper.
set -u
cd "${0%/*}" || exit 1

CASES=(
    M1-0_crit
    M1-0_ref
    M1-a_Re200
    M1-b_Re800
    M1-c_Ca1p5
    M1-d_Ca2p5
    M1-e_q39
    M1-f_q65
)

echo "Launching $(date '+%H:%M:%S')"
for c in "${CASES[@]}"; do
    (
        cd "$c" || exit 1
        source /usr/lib/openfoam/openfoam2312/etc/bashrc >/dev/null 2>&1
        ./Allrun_m1 > run.log 2>&1
        echo "$c finished $(date '+%H:%M:%S') rc=$?"
    ) &
    echo "  launched $c  pid=$!"
    sleep 1
done
wait
echo "All done $(date '+%H:%M:%S')"
