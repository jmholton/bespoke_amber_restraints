#!/bin/bash
# settings (environment variables; see compute_settings.sourceme.template):
export AMBER_WORK=${AMBER_WORK:-$PWD}
W=$AMBER_WORK/amide/protrender
echo $* | tr ' ' '\n' | xargs -P 9 -I{} bash -c "bash $W/render.sh {} 'full prot' > $W/logs/render_{}.log 2>&1 || echo 'FAILED {}'"
echo ALLDONE
