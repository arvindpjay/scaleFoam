#!/bin/bash
# A second laptop lane. It waits until this machine is carrying fewer than five
# solver processes, then takes the last laptop leg. The per-leg claim means the
# first chain skips whichever leg this lane has already started.
FAM=/home/andam/scaleFoam-wt/pm-rfwang/cases/validation/paakkonen/pm_rfwang
LEG=rf54_v040_q592
while [ "$(pgrep -c -x scaleFoam)" -ge 5 ]; do sleep 30; done
echo "a slot came free at $(date)"
"$FAM/drive_leg.sh" "$LEG"
echo "SECOND_LANE_DONE=$LEG rc=$?"
