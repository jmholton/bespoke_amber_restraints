#!/bin/bash
# render iterations 100-199 of s68_DD, full and protein-only, 10 at a time
W=/scratch/jamesh/projects/amber/amide/protrender
seq ${1:-100} ${2:-199} | xargs -P 10 -I{} bash -c "bash $W/render.sh {} 'full prot' > $W/logs/render_{}.log 2>&1 || echo 'FAILED {}'"
echo ALLDONE
