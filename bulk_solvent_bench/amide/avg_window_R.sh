#!/bin/bash
# R of maps averaged over k consecutive iterations (2026-11-28; user: "see if convergence properties could be improved
# by things like going to 1 ns instead of 0.5 ns steps ... does the final quarter have ~1% R vs the third quarter?").
# Each avg_N.mtz is the phased Fcalc average of one iteration's 0.5 ns (25 frames). Averaging k consecutive ones (phased
# sum, as the pipeline's avglast) gives the map of a k*0.5 ns window, so k=2 is what a 1 ns iteration's map would be
# (except that restraints change between the two halves). R vs reference.mtz exactly as optimize_weights (diff.com
# "correct F"), reproduces fofc_Rplot.txt for k=1.
# usage: avg_window_R.sh rundir first last "k1 k2 ..."   -> prints  k  block_start  R%
# settings (environment variables; see compute_settings.sourceme.template):
export AMBER_WORK=${AMBER_WORK:-$PWD}
R=$AMBER_WORK/bespoke_amber_restraints
D=$(cd $1 && pwd); i0=$2; i1=$3; ks=${4:-"1 2 4 8 16 25 50"}
W=/dev/shm/$USER/avgwin_$$; mkdir -p $W; cd $W; cp $D/reference.mtz .
for k in $ks; do
  for ((s=i0; s+k-1<=i1; s+=k)); do
    files=""; for ((i=s; i<s+k; i++)); do files="$files $D/avg_$i.mtz"; done
    /bin/tcsh -f -c "set path = ( $R \$path ); $R/addup_mtzs_runme.com $files srun=" > addup.log 2>&1
    sc=$(awk -v k=$k 'BEGIN{print 1/k}')
    printf "labin file 1 E1=Fsum E2=PHIsum\nscale file 1 $sc\nlabou file 1 E1=FCavg E2=PHICavg\n" | cad hklin1 sum.mtz hklout avg_lastN.mtz > cad.log 2>&1
    r=$(/bin/tcsh -f $R/diff.com reference.mtz avg_lastN.mtz 2>&1 | awk '/correct F:/{print $7+0}')
    echo "$k $s ${r:-NA}"
  done
done
cd /; rm -rf $W
