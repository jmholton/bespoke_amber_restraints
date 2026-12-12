#!/bin/bash
# mean protein structure and per-atom fluctuation of s68_DD over itr 100-149 (Q3) and 150-199 (Q4), frames
# translation-aligned to the same fixed reference as render.sh
# settings (environment variables; see compute_settings.sourceme.template):
export AMBER_WORK=${AMBER_WORK:-$PWD}
D=$AMBER_WORK/1aho_hurry_test/ff19_opc_s68_DD; W=$AMBER_WORK/amide/protrender
C=/programs/cpptraj/7.12.6/bin/cpptraj; mask=$(paste -sd, $W/align_ranges.txt); mkdir -p $W/ptraj
for N in $(seq 100 199); do
  [ -s $W/ptraj/prot_$N.nc ] && continue
  n=$(printf "list\n" | $C -p $D/padded.parm7 -y $D/amber_$N.nc 2>&1 | awk '/Number of atoms in NetCDF/{gsub("[()]","");print $8;exit}')
  printf "parm $W/parm/resized_$n.parm7 [full]\nparm $W/parm/prot.parm7 [p]\nreference $W/ref_prot.rst7 parm [p] [ref]\ntrajin $D/amber_$N.nc parm [full]\nstrip !@1-3856\nrmsd ref [ref] norotate @$mask\ntrajout $W/ptraj/prot_$N.nc\n" | $C > /dev/null 2>&1
done
for q in "Q3 100 149" "Q4 150 199"; do set -- $q
  ( for N in $(seq $2 $3); do echo "trajin $W/ptraj/prot_$N.nc"; done
    echo "average crdset AVG"; echo "atomicfluct out $W/fluct_$1.dat byatom"; echo "run"
    echo "crdout AVG $W/avg_$1.pdb" ) | $C -p $W/parm/prot.parm7 > $W/avg_$1.log 2>&1
done
ls -la $W/avg_Q?.pdb $W/fluct_Q?.dat
