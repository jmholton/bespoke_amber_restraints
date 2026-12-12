#!/bin/bash
# Protein-only vs full-system Fcalc of s68_DD iterations (2026-11-28; user: "do the protein-only re-render on s68_DD").
# Per iteration N: amber_N.nc (all atoms, 25 frames) with padded.parm7 resized to its atom count (as nc2mtz does),
# translation-aligned (rmsd norotate, as optimize_weights) to ONE fixed reference (final align_ref.crd, final
# align_ranges.txt mask) so all iterations share a frame; then rendered by nc2mtz_gemmi.com with the run's settings
# (P212121, reso 0.965, B 5, rate 1.5, wrap, Bfac_file none).  mode full: all atoms; prot: atoms 1-3856 (protein).
# Structure factors are additive, so F_solvent = F_full - F_prot.
# amber_N.nc carry no box; the cell is fixed (ntp=0), so it is set to the P212121 cell before trajout.
# usage: render.sh N "full prot"     -> $W/{full,prot}_N.mtz
# settings (environment variables; see compute_settings.sourceme.template):
export AMBER_WORK=${AMBER_WORK:-$PWD}
export PROGRAMS=${PROGRAMS:-/programs}
set -e; BB=${BB:-0}; mkdir -p $AMBER_WORK/amide/protrender/b$BB
N=$1; modes=${2:-"full prot"}
D=$AMBER_WORK/1aho_hurry_test/ff19_opc_s68_DD
W=$AMBER_WORK/amide/protrender; B=$AMBER_WORK/bespoke_amber_restraints
C=/programs/cpptraj/7.12.6/bin/cpptraj; NP=3856
export PATH=$B:$PROGRAMS/amber22/bin:$PATH   # render with Amber22 cpptraj as the pipeline does (7.12.6 only for parmstrip; its pdb writer runs SSBOND/CRYST1 together)
mask=$(paste -sd, $W/align_ranges.txt)
n=$(printf "list\n" | $C -p $D/padded.parm7 -y $D/amber_$N.nc 2>&1 | awk '/Number of atoms in NetCDF/{gsub("[()]","");print $8;exit}')
[ -n "$n" ] || n=$(printf "list\n" | $C -p $D/padded.parm7 | awk '$4=="atoms,"{print $3;exit}')
P=$W/parm/resized_$n.parm7
if [ ! -s $P ]; then mkdir -p $W/parm; printf "parmstrip @%d-11284\nparmwrite out $P.$$\n" $((n+1)) | $C -p $D/padded.parm7 > $W/parm/strip_$n.$$.log 2>&1; mv -f $P.$$ $P; fi   # unique temp: parallel jobs may build the same size
for m in $modes; do
  [ -s $W/b$BB/${m}_$N.mtz ] && continue
  T=/dev/shm/$USER/protrender_b${BB}_${m}_$N; rm -rf $T; mkdir -p $T; cd $T
  cp $D/xtal_properties.sourceme .
  if [ $m = prot ]; then strip="strip !@1-$NP"; parm=$W/parm/prot.parm7; ref=$W/ref_prot.rst7
  else strip=""; parm=$P; ref=""; fi
  if [ $m = prot ]; then
    printf "parm $P [full]\nparm $parm [p]\nreference $ref parm [p] [ref]\ntrajin $D/amber_$N.nc parm [full]\n$strip\nrmsd ref [ref] norotate @$mask\nbox x 45.9 y 40.7 z 30.1 alpha 90 beta 90 gamma 90\ntrajout traj.nc\n" | $C > align.log 2>&1
  else
    printf "parm $P [full]\nparm $W/parm/prot.parm7 [p]\nreference $W/ref_prot.rst7 parm [p] [ref]\ntrajin $D/amber_$N.nc parm [full]\nrmsd ref [ref] norotate @$mask\nbox x 45.9 y 40.7 z 30.1 alpha 90 beta 90 gamma 90\ntrajout traj.nc\n" | $C > align.log 2>&1
  fi
  /bin/tcsh -f $B/nc2mtz_gemmi.com P212121 super_mult=1,1,1 traj.nc topfile=$parm reso=0.965 B=$BB Bfac_file=none \
     minB=0 maxB=999.99 keeptraj=0 wrap=1 rate=1.5 addmtzs=1 tempfile=$T/nc2mtz_ > nc2mtz.log 2>&1
  [ -s avg.mtz ] || { echo "$m $N: render failed"; tail -5 nc2mtz.log; exit 9; }
  cp avg.mtz $W/b$BB/${m}_$N.mtz.tmp && mv $W/b$BB/${m}_$N.mtz.tmp $W/b$BB/${m}_$N.mtz
  cd /; rm -rf $T
done
