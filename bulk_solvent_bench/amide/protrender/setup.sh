#!/bin/bash
# one-time: fixed reference (final align_ref.crd, 6808 atoms) stripped to protein; protein-only parm; mask
# settings (environment variables; see compute_settings.sourceme.template):
export AMBER_WORK=${AMBER_WORK:-$PWD}
set -e
D=$AMBER_WORK/1aho_hurry_test/ff19_opc_s68_DD; W=$AMBER_WORK/amide/protrender
C=/programs/cpptraj/7.12.6/bin/cpptraj; mkdir -p $W/parm
cp $D/align_ranges.txt $W/; cp $D/align_ref.crd $W/
printf "parmstrip @6809-11284\nparmwrite out $W/parm/resized_6808.parm7\n" | $C -p $D/padded.parm7 > $W/parm/strip_6808.log 2>&1
printf "parmstrip !@1-3856\nparmwrite out $W/parm/prot.parm7\n" | $C -p $D/padded.parm7 > $W/parm/strip_prot.log 2>&1
printf "trajin $W/align_ref.crd\nstrip !@1-3856\ntrajout $W/ref_prot.rst7\n" | $C -p $W/parm/resized_6808.parm7 > $W/ref.log 2>&1
ls -la $W/parm $W/ref_prot.rst7; tail -3 $W/ref.log
