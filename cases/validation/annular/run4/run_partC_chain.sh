#!/bin/bash
# Front migration, part C: run the stainless 18 h porous-basis variant once the
# confirmatory free-flow run has left the machine.  The aluminium variant runs
# alongside the free-flow run, which the workstation has room for at 4 threads.
# The workstation is shared, so nothing here starts a second solver of its own.
#
# The wait condition is the marker the free-flow run itself prints when it is
# done, not a process-name match: a name match would also catch any shell that
# happens to mention the sub-case, and the loop would never end.
cd "${0%/*}" || exit 1
export FOAM_USER_APPBIN=$HOME/scaleFoam-wt/f17c/bin
export PATH=$FOAM_USER_APPBIN:$PATH
export OMP_NUM_THREADS=4

while ! grep -q "    done in " log.allrun.freeflow 2>/dev/null; do sleep 30; done
echo "=== chain: the free-flow run has finished, $(date) ==="

for c in steel_porous; do
    echo "=== chain: $c starting $(date) ==="
    ./Allrun "$c" > "log.allrun.$c" 2>&1
    echo "=== chain: $c finished $(date) ==="
done
echo "=== chain: reducing and plotting $(date) ==="
python3 plot_c.py > log.plot_c 2>&1
echo "=== chain: done $(date) ==="
