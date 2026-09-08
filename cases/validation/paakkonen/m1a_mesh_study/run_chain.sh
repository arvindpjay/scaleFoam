#!/bin/bash
# Run a chain of M1a cases one after another: a smoke test of 10 s of
# simulated time, then the full run.  One retry per stage, because a run
# can be lost to a transient on a heavily shared machine.  Appends a dated
# line to PROGRESS.md as each case finishes.
cd "${0%/*}" || exit 1
export FOAM_USER_APPBIN=$HOME/OpenFOAM/andam-v2312/platforms/linux64GccDPInt32Opt/bin
export PATH=$FOAM_USER_APPBIN:$PATH

log() { echo "$(date -u +%Y-%m-%dT%H:%M:%SZ)  $*" >> PROGRESS.md; }

for c in "$@"; do
    ok=0
    for attempt in 1 2; do
        ( cd "$c" && sed 's/^ENDTIME=.*/ENDTIME=10/' Allrun > Allrun.smoke \
          && chmod +x Allrun.smoke && nice -n 15 ./Allrun.smoke > smoke.out 2>&1 ) \
          && { ok=1; break; }
        log "$c smoke attempt $attempt failed"
    done
    if [ $ok -eq 0 ]; then
        log "$c SMOKE FAILED twice, chain stopped (see $c/smoke.out)"
        exit 1
    fi
    zone=$(grep -m1 "Chemistry zone" "$c/log.scaleFoam.phase2" | sed 's/^ *//')
    kin=$(grep -m1 -i "Kinetics assigned" "$c/log.scaleFoam.phase2" | sed 's/^ *//')
    log "$c smoke passed. $zone. $kin"

    ok=0
    for attempt in 1 2; do
        S=$(date +%s)
        ( cd "$c" && nice -n 15 ./Allrun > allrun.out 2>&1 ) && { ok=1; break; }
        E=$(date +%s)
        log "$c run attempt $attempt failed after $((E-S)) s"
    done
    E=$(date +%s)
    if [ $ok -eq 0 ]; then
        log "$c RUN FAILED twice, chain stopped (see $c/allrun.out)"
        exit 1
    fi
    endt=$(ls -d "$c"/[0-9]* 2>/dev/null | sed "s|$c/||" | sort -g | tail -1)
    log "$c complete: $((E-S)) s wall clock, last snapshot t = $endt s"
done
log "chain finished: $*"
