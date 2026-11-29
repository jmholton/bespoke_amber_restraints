#!/bin/bash
W=/scratch/jamesh/projects/amber/amide/protrender
echo $* | tr ' ' '\n' | xargs -P 9 -I{} bash -c "bash $W/render.sh {} 'full prot' > $W/logs/render_{}.log 2>&1 || echo 'FAILED {}'"
echo ALLDONE
