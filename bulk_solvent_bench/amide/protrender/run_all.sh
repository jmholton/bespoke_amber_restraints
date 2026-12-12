#!/bin/bash
# render iterations 100-199 of s68_DD, full and protein-only, 10 at a time
# settings (environment variables; see compute_settings.sourceme.template):
export AMBER_WORK=${AMBER_WORK:-$PWD}
W=$AMBER_WORK/amide/protrender
seq ${1:-100} ${2:-199} | xargs -P 10 -I{} bash -c "bash $W/render.sh {} 'full prot' > $W/logs/render_{}.log 2>&1 || echo 'FAILED {}'"
echo ALLDONE
