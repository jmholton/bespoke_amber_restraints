#!/bin/bash
# Start the HIP64 arms (setup_s68_hip64.sh) one at a time as GPUs free up, holding this session's concurrent runs at
# <= MAXRUN so one of voltron's 8 GPUs stays free for a large-supercell run (user, 2026-11-29).  A run counts as
# active while any process carries "run_local.csh ff19_opc_<name> " (launch wrappers included, so a build in progress
# counts).  Run on octamus1:  setsid nohup bash queue_hip64.sh > queue_hip64.log 2>&1 &
# settings (environment variables; see compute_settings.sourceme.template):
export AMBER_WORK=${AMBER_WORK:-$PWD}
A=$AMBER_WORK/amide; MAXRUN=${MAXRUN:-7}
todo="${*:-DZ_u DP_u DZr_u}"
for v in $todo; do
  while :; do
    n=$(pgrep -af "run_local.csh ff19_opc" | grep -v -e grep -e pgrep | grep -o 'run_local.csh ff19_opc[^ ]*' | sort -u | wc -l)
    [ -e $A/queue_hip64.stop ] && { echo "$(date) stop file, exiting"; exit 0; }
    [ $n -lt $MAXRUN ] && break
    sleep 300
  done
  echo "$(date) $n active; launching $v"
  bash $A/launch_s68_controls.sh $v:build_s68_$v
  sleep 120
done
echo "$(date) queue done"
