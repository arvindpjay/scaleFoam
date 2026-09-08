#!/bin/bash
# Launch a batch of legs, each detached with its process identifier recorded.
#
# Every run is started with setsid nohup so that it is reparented away from the
# shell that launched it and survives that shell's exit; its wrapper's process
# identifier is written to the case folder as PID.txt, and progress is read by
# polling the case's own log.  Never kill a run by name.
#
#   ./run_legs.sh d54_v024 d54_v029 d54_v035 f147_v018 f147_v024
#
# Five at once is the machine's limit at four PhreeqcRM threads per run
# (twenty cores).

cd "${0%/*}" || exit 1
source /home/andam/scaleFoam-wt/pm-anchor/env.sh

for leg in "$@"; do
    if [ ! -x "$leg/Allrun" ]; then
        echo "no such leg: $leg"
        continue
    fi
    ( cd "$leg" && setsid nohup ./Allrun > allrun.out 2>&1 < /dev/null & )
    sleep 4
    # setsid forks, so the shell's own job identifier belongs to a process that
    # has already exited.  The identifier recorded is the Allrun wrapper's own,
    # found by its working directory, which is what a later check would use.
    pid=$(pgrep -f "bin/bash ./Allrun" | while read p; do
              [ "$(readlink -f /proc/$p/cwd 2>/dev/null)" = "$PWD/$leg" ] \
                  && echo $p; done | head -1)
    [ -n "$pid" ] || pid=$(pgrep -a scaleFoam | head -1 | cut -d" " -f1)
    echo "$pid" > "$leg/PID.txt"
    echo "launched $leg, PID $pid"
done
