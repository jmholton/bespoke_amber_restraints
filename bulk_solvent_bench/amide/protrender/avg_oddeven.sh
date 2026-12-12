#!/bin/bash
# settings (environment variables; see compute_settings.sourceme.template):
export AMBER_WORK=${AMBER_WORK:-$PWD}
W=$AMBER_WORK/amide/protrender; C=/programs/cpptraj/7.12.6/bin/cpptraj
for q in "EV 100" "OD 101"; do set -- $q
  ( for N in $(seq $2 2 199); do echo "trajin $W/ptraj/prot_$N.nc"; done
    echo "average crdset AVG"; echo "run"; echo "crdout AVG $W/avg_$1.pdb" ) | $C -p $W/parm/prot.parm7 > $W/avg_$1.log 2>&1
done
