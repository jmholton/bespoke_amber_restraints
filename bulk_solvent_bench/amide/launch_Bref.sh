#!/bin/bash
# Restrained-atom B options and alternative reference maps (2026-11-29; user: "yes, try new B options. also consider
# switching reference map to be that of lowest-Rfree-yet run ... another experiment is to use Fo@PHIc or unweighted
# 2Fo-Fc map as reference").  Each arm forks ff19_opc_s68_DD at itr 200 (as launch_Bcont.sh) and runs to itr 300 with
# code_brestr_1129 (= repo HEAD e55ce4f + the uncommitted Bfac_restrained option; gemmi render) and b5sd1 settings:
#   Bfr   per-atom B (as DD_pB: Bfac.pdb from 5.00, mult x2, floor 0, no smoothing) + Bfac_restrained=freeze
#   B0    same + Bfac_restrained=0 (restrained atoms at B 0, the rest evolve)
#   Bp5   as B0 with Bfac_min=0.5: mult mode is absorbing at 0 (newB = B x dB), so in B0 a released atom stays at B 0
#         forever; at 0.5 it can climb back.  gemmi renders 0.5 and 0 alike (blur tops the lowest B up to 7.43).
#         B0 stopped at itr ~236 (touch exit), 2026-11-29.
#   rA    uniform B 5 as s68_DD; reference = alt48 2mFo-DFc (msander 48-copy ensemble after phenix, R-free 0.0940)
#   rFo   uniform B 5; reference = Fobs at alt48 phases, work set only
#   r2F   uniform B 5; reference = unweighted 2Fo-Fmodel at alt48 phases, work set only
#   c     uniform B 5, original reference: control continuation of s68_DD with the same code
#   rZ    uniform B 5; reference = the original one with the free set (flag 0, 1767 refl) set missing
#         (refmaps/make_nofree.py; user: "try making a reference map with zeroed out Rfree"), so neither the reference
#         map nor the Fo-Fc map the weights and B read contains a test-set term
#   BfrZ  Bfr with the rZ reference: is the per-atom B gain in R-free real once the B update cannot see the free set?
# Reference arms: reference.mtz replaced, reference.map deleted (regenerated from it on the next iteration).
# Pipeline R (fofc_Rplot) is R against reference.mtz, so score reference arms against Fobs (refmaps/fobs_R.py).
# Run from $AMBER_WORK (on the GPU host):  bash amide/launch_Bref.sh Bfr B0 rA rFo r2F
# settings (environment variables; see compute_settings.sourceme.template):
export AMBER_WORK=${AMBER_WORK:-$PWD}
S=$AMBER_WORK; H=$S/1aho_hurry_test; R=$S/amide/refmaps; mx=300; fork=200; code=code_brestr_1129
PB="min_align_weight=0 Bfac_file=Bfac.pdb Bfac_maxmod=2 Bfac_modmode=mult Bfac_min=0 Badjust_itr=1 thrubond_avg_B=0 render_B_adjust=0"
declare -A OPT=( [Bfr]="$PB Bfac_restrained=freeze" [B0]="$PB Bfac_restrained=0" [Bp5]="$PB Bfac_min=0.5 Bfac_restrained=0" [rA]="min_align_weight=0" \
                 [rFo]="min_align_weight=0" [r2F]="min_align_weight=0" [c]="min_align_weight=0" \
                 [rZ]="min_align_weight=0" [BfrZ]="$PB Bfac_restrained=freeze" )
declare -A REF=( [rA]=ref_alt48_2mFoDFc.mtz [rFo]=ref_alt48_FoPHIc.mtz [r2F]=ref_alt48_2FoFc.mtz [rZ]=ref_orig_nofree.mtz [BfrZ]=ref_orig_nofree.mtz )
src=$H/ff19_opc_s68_DD
for a in ${*:-Bfr B0}; do
  [ -n "${OPT[$a]}" ] || { echo "unknown arm $a"; continue; }
  name=ff19_opc_s68_DD_$a; d=$H/$name
  if pgrep -f "run_local.csh $name " >/dev/null; then echo "$name running, skipping"; continue; fi
  if [ ! -e $d ]; then
    rsync -a --exclude='amber_[0-9]*.nc' --exclude='amber_[0-9]*_*' --exclude='start_*.rst7' $src/ $d/
    cp -p $src/amber_$fork.nc $d/
    rm -f $d/stop $d/exit $d/phase2*
    cp -p $H/$code/optimize_weights_runme.com $d/optimize_weights_runme.com
    note="code $code; options ${OPT[$a]}"
    case $a in B*) cp -p $d/Bfac.pdb $d/Bfac_before_fork.pdb
      awk '/^ATOM|^HETAT/{printf("%s%6.2f%s\n",substr($0,1,60),5,substr($0,67));next} {print}' $d/Bfac_before_fork.pdb > $d/Bfac.pdb
      note="$note; per-atom B from 5.00";; esac
    if [ -n "${REF[$a]}" ]; then
      mv $d/reference.mtz $d/reference_orig.mtz; cp -p $R/${REF[$a]} $d/reference.mtz; rm -f $d/reference.map $d/reference_sigma.map
      note="$note; reference.mtz = ${REF[$a]}"
    fi
    echo "forked from $src at itr $fork $(date); $note" > $d/fork.txt
  fi
  ( cd $H; setsid nohup bash -c "BUILD=build_s68_DD /bin/tcsh -f $S/run_local.csh $name $mx b5sd1 $code ${OPT[$a]}" \
      </dev/null >> $S/$name.log 2>&1 & )
  echo "launched $name: $(cat $d/fork.txt)"
  sleep 5
done
