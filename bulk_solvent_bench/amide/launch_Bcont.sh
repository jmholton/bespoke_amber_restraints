#!/bin/bash
# Per-atom B continuations (2026-11-28; user: "I want B=0 mostly to stop runaway weights" ... "yes, start the per-atom
# B continuations").  Uniform render B is absorbed by diff.com's scaleit (refine anisotropic), so uniform B 0 would
# change nothing; what can stop a pegged weight is letting that atom's own B drop (floor 0) so its peak sharpens.
# Fork ff19_opc_s68_<arm> at itr 200 (state as release_series.sh: per-iteration trajectories and sub-stage restarts
# left out, amber_200.nc kept) into ff19_opc_s68_<arm>_pB and continue to itr 300 with the same code (code_391d233) and
# b5sd1 settings, except:
#   Bfac_file=Bfac.pdb, seeded at B 5.00 on every atom (= the uniform render_B=5 so far, so the first render is unchanged)
#   Bfac_maxmod=2 Bfac_modmode=mult   per-atom B updated from the difference map every itr, x/÷ up to 2 per step
#   Bfac_min=0 Badjust_itr=1 thrubond_avg_B=0 (no through-bond smoothing) render_B_adjust=0
# Releases stay on (release_itr=1), so releases per itr and pegged weights are the readout against itr 101-199.
# gemmi's anti-aliasing blur (+max(0, 7.43 - lowest B)) is uniform within a render, so per-atom B contrast survives
# and the uniform part is absorbed by the scaling.
# Spec <arm>:gpu (user: "also do an arm using the GPU fft") -> ff19_opc_s68_<arm>_pBg, identical but rendered by
# nc2mtz_gpu.com (render_engine=gpu, code_gpudraft_1125 = code_391d233 + the GPU render option): exact structure factors
# with no anti-aliasing blur, so atoms whose B goes to ~0 are rendered as such.  The run directory's own
# optimize_weights_runme.com is replaced by that snapshot's (the forked copy predates render_engine).
# Run from $AMBER_WORK (on the GPU host):  bash amide/launch_Bcont.sh [DD DE DD:gpu]
# settings (environment variables; see compute_settings.sourceme.template):
export AMBER_WORK=${AMBER_WORK:-$PWD}
S=$AMBER_WORK; H=$S/1aho_hurry_test; mx=300; fork=200
for spec in ${*:-DD DE}; do
  v=${spec%%:*}; eng=gemmi; code=code_391d233; sfx=pB
  [ "$spec" != "$v" ] && [ "${spec#*:}" = gpu ] && { eng=gpu; code=code_gpudraft_1125; sfx=pBg; }
  src=$H/ff19_opc_s68_$v; name=ff19_opc_s68_${v}_$sfx; d=$H/$name
  if pgrep -f "run_local.csh $name " >/dev/null; then echo "$name running, skipping"; continue; fi
  if [ ! -e $d ]; then
    [ -e $src/amber_$fork.rst7 ] || { echo "no amber_$fork.rst7 in $src"; continue; }
    rsync -a --exclude='amber_[0-9]*.nc' --exclude='amber_[0-9]*_*' --exclude='start_*.rst7' $src/ $d/
    cp -p $src/amber_$fork.nc $d/
    rm -f $d/stop $d/exit $d/phase2*
    cp -p $d/Bfac.pdb $d/Bfac_before_pB.pdb
    awk '/^ATOM|^HETAT/{printf("%s%6.2f%s\n",substr($0,1,60),5,substr($0,67));next} {print}' $d/Bfac_before_pB.pdb > $d/Bfac.pdb
    [ $eng = gpu ] && cp -p $H/$code/optimize_weights_runme.com $d/optimize_weights_runme.com
    echo "forked from $src at itr $fork $(date); per-atom B from 5.00, mult x2, floor 0, no smoothing; render $eng ($code)" > $d/fork.txt
  fi
  ( cd $H; setsid nohup bash -c "BUILD=build_s68_$v /bin/tcsh -f $S/run_local.csh $name $mx b5sd1 $code render_engine=$eng \
      min_align_weight=0 Bfac_file=Bfac.pdb Bfac_maxmod=2 Bfac_modmode=mult Bfac_min=0 Badjust_itr=1 \
      thrubond_avg_B=0 render_B_adjust=0" </dev/null >> $S/$name.log 2>&1 & )
  echo "launched $name: $(cat $d/fork.txt)"
  sleep 5
done
