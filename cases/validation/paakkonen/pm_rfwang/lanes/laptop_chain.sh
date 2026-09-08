#!/bin/bash
# The laptop's Wang-panel lane: it waits for the leg already running, then
# takes the two remaining laptop legs one after another, so the family never
# holds more than one solver process of its own on this machine.
FAM=/home/andam/scaleFoam-wt/pm-rfwang/cases/validation/paakkonen/pm_rfwang
WAITPID=$(cat "$FAM/lanes/rf54_v020_q592.LANEPID")
while kill -0 "$WAITPID" 2>/dev/null; do sleep 20; done
echo "lane rf54_v020_q592 released the slot at $(date)"
for leg in rf54_v033_q592 rf54_v040_q592; do
    "$FAM/drive_leg.sh" "$leg"
    echo "CHAIN_LEG_DONE=$leg rc=$?"
done
echo "LAPTOP_CHAIN_DONE"
