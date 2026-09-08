#!/bin/bash
# Pull everything the work machine holds for this family into the laptop
# worktree, so the post-processing reads one tree.
#   - the settles and the accelerated histories from its own worktree
#   - the two unaccelerated cross-check runs from its master clone
FAM=/home/andam/scaleFoam-wt/pm-rfwang/cases/validation/paakkonen/pm_rfwang
REM=/home/arjay/scaleFoam-wt/pm-rfwang/cases/validation/paakkonen/pm_rfwang
REMU=/home/arjay/scaleFoam/cases/validation/paakkonen/pm_rfwang

for d in $(ssh johwsl "ls -d $REM/s_* $REM/a_* 2>/dev/null"); do
    n=$(basename "$d")
    echo "pulling $n"
    rsync -a --exclude='processor*' "johwsl:$d/" "$FAM/$n/"
done
for n in rf54_v020_q592 rf54_v027_q592; do
    echo "pulling the unaccelerated $n"
    mkdir -p "$FAM/$n"
    rsync -a "johwsl:$REMU/$n/postProcessing" "johwsl:$REMU/$n/system" \
             "johwsl:$REMU/$n/conservationCheck_fluid.dat" "$FAM/$n/" 2>/dev/null
done
echo "pull complete"
