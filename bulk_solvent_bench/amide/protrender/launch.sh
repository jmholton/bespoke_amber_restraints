# settings (environment variables; see compute_settings.sourceme.template):
export AMBER_WORK=${AMBER_WORK:-$PWD}
cd /; setsid nohup bash $AMBER_WORK/amide/protrender/run_all.sh > $AMBER_WORK/amide/protrender/logs/run_all.log 2>&1 < /dev/null &
