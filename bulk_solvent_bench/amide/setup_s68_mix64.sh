#!/bin/bash
# His64 tautomer mixtures tied to the Cys12/Cys63 disulfide conformer, and a swapped-graft control (2026-11-28; user:
# "for His64 tautomer. perhaps it is a mixture? Clearly something is compensating for the strain in Cys12 altlocs").
# In all 29 s68/salt runs His64 NE2 strain is higher in copies 3+4 (alt-B Cys12/Cys63 graft) than in copies 1+2 (alt A):
# HIE64 A ~0.02 / B ~0.35, HID64 A ~0.3 / B ~0.65 per copy (amide/his64_copy_101-198.txt).
#   DX    HID54; His64 HIE in copies 1+2 (alt A), HID in copies 3+4 (alt B)
#   DY    HID54; His64 HID in copies 1+2 (alt A), HIE in copies 3+4 (alt B)
#   DDsw  DD with the graft swapped: alt-B Cys12/Cys63 in copies 1+2 (res 12/63/76/127), alt A in 3+4
#   DEsw  DE with the graft swapped
#   DDb13, DEb13  DD / DE with alt B in copies 1+3, alt A in 2+4 (breaks copy index and copy pairing; user: "try breaking
#         that confound")
#   LS1-LS4  each pose carries all four (Cys12/Cys63 conformer, His64 tautomer) states, one per copy, so both disulfide
#         conformers have one HID64 and one HIE64 copy (2026-11-29; user: "we need more combinations of graft locations
#         and His protonations. Would surprise me if both Cys12 altlocs had exactly the same protonation over the whole
#         pose").  Latin square over copies (A/B conformer, E/D tautomer):
#            copy1 copy2 copy3 copy4
#         LS1  AE    AD    BE    BD
#         LS2  AD    BE    BD    AE
#         LS3  BE    BD    AE    AD
#         LS4  BD    AE    AD    BE
#         so each copy index takes each state once across the four arms.
# Does the strain follow the disulfide conformer or the copy index?  Everything else as build_s68_DD (salt, ACY, stubs);
# DD and DE share one amberme.pdb.  Then: launch_s68_controls.sh DX:build_s68_DX DY:build_s68_DY ...
# usage: setup_s68_mix64.sh [arms]
# settings (environment variables; see compute_settings.sourceme.template):
export AMBER_WORK=${AMBER_WORK:-$PWD}
set -e
H=$AMBER_WORK/1aho_hurry_test; s=$H/build_s68_DD
declare -A P64=( [DX]="E E D D" [DY]="D D E E" [DDsw]="D D D D" [DEsw]="E E E E" [DDb13]="D D D D" [DEb13]="E E E E" \
           [LS1]="E D E D" [LS2]="D E D E" [LS3]="E D E D" [LS4]="D E D E" )
# copies that get the alt-B Cys12/Cys63 graft (build_s68_DD has it in 3 4)
declare -A GB=( [DX]="3 4" [DY]="3 4" [DDsw]="1 2" [DEsw]="1 2" [DDb13]="1 3" [DEb13]="1 3" \
           [LS1]="3 4" [LS2]="2 3" [LS3]="1 2" [LS4]="1 4" )
for v in ${*:-DX DY DDsw DEsw DDb13 DEb13}; do
  d=$H/build_s68_$v
  [ -e $d/Prod.rst7 ] && { echo "$d already built"; continue; }
  mkdir -p $d
  for f in refined.pdb tleap_stub.in netfrc0_stub.in omegafix_stub.in NH4.cif NH4.frcmod NH4.mol2 NH4.pdb anion.pdb \
           cation.pdb HIS.pdb HIS_settings_asu.txt restraint_suffix.in Invert.in refme.mtz reference.mtz ACY.cif \
           ACY.frcmod ACY.mol2 ACY.pdb xtal_properties.sourceme salt068_amberme.pdb amberme.pdb; do
    [ -e $s/$f ] && cp -p $s/$f $d/
  done
  ln -sf ../compute_settings.sourceme $d/compute_settings.sourceme
  # HIE64 = blank line (tleap default -> the stub's CHIE amide, as in build_s68_DE); HID54 in every copy
  set -- ${P64[$v]}
  t() { [ $1 = D ] && echo HID || echo ""; }
  printf "HID A54\n%s A64\nHID A118\n%s A128\nHID A182\n%s A192\nHID A246\n%s A256\n" "$(t $1)" "$(t $2)" "$(t $3)" "$(t $4)" \
    | sed 's/^ *A/ A/' > $d/protonation.txt
  if [ "${GB[$v]}" != "3 4" ]; then
    # copies in GB get the deposit's alt B; the others go back to alt A (pre-graft lines of salt068_amberme.pdb)
    awk -v gb="${GB[$v]}" 'BEGIN{n=split(gb,g," "); for(i=1;i<=n;i++) isb[g[i]]=1}\
         function cp(r){return int((r-1)/64)+1}\
         FILENAME==ARGV[1]{if(/^ATOM|^HETAT/ && substr($0,17,1)=="B" && substr($0,18,3)=="CYS"){r=substr($0,23,4)+0;\
          if((r-12)%64==0||(r-63)%64==0) if(cp(r) in isb) xyz[r" "substr($0,13,4)]=substr($0,31,24)}; next}\
         FILENAME==ARGV[2]{if(/^ATOM|^HETAT/ && substr($0,18,3)=="CYS"){r=substr($0,23,4)+0;\
          if(((r-12)%64==0||(r-63)%64==0) && !(cp(r) in isb)) orig[r" "substr($0,13,4)]=$0}; next}\
         /^ATOM|^HETAT/ && substr($0,18,3)=="CYS"{k=(substr($0,23,4)+0)" "substr($0,13,4);\
          if(k in xyz){$0=substr($0,1,30) xyz[k] "  0.45" substr($0,61); ++nb}\
          else if(k in orig){$0=orig[k]; ++na}} {print}\
         END{print nb" atoms to alt B (copies "gb"), "na" atoms at alt A" > "/dev/stderr"}' \
      $H/centroids/centroids_in_density.pdb $s/salt068_amberme.pdb $s/amberme.pdb > $d/amberme.pdb.new
    mv $d/amberme.pdb.new $d/amberme.pdb
  fi
  echo "s68_$v: $(tr '\n' ' ' < $d/protonation.txt)| $(grep -c . $d/amberme.pdb) lines"
done
