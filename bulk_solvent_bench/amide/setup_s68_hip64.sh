#!/bin/bash
# His+ at His64 (2026-11-29; user: "ok try the new His protonations. but leave one GPU for a large-supercell run").
# His64 has only been run as HID or HIE; at the crystallisation pH 6.8 about a third of a pKa-6.5 His is His+.  The
# alt-B Cys12/Cys63 copies keep about 0.3 extra His64 strain whatever the neutral tautomer, so test His+ there.
# Same-salt convention (_u, as setup_s68_samesalt.sh): DD's amberme.pdb unchanged (11 NH4 / 19 ACY), the extra
# charge left to PME's uniform neutralizing background.  HID54 everywhere; alt-B graft in copies 3+4 as build_s68_DD.
#   DP_u   HIP64 in all four copies                                         net +4
#   DZ_u   HIE64 in the alt-A copies (1+2), HIP64 in the alt-B copies (3+4)    net +2
#   DZr_u  HIP64 in the alt-A copies, HIE64 in the alt-B copies (control)      net +2
# The C-terminal His64 amide needs a CHIP: the stub defines CHIE/CHID as HIE/HID + the NHE cap; CHIP is the same on
# ff19SB HIP (tleap maps a chain-final HIP to CHIP), total charge +1.
# usage: setup_s68_hip64.sh [arms]   (then launch_s68_controls.sh DP_u:build_s68_DP_u ...)
# settings (environment variables; see compute_settings.sourceme.template):
export AMBER_WORK=${AMBER_WORK:-$PWD}
set -e
H=$AMBER_WORK/1aho_hurry_test; s=$H/build_s68_DD
declare -A P64=( [DP_u]="HIP HIP HIP HIP" [DZ_u]="HIE HIE HIP HIP" [DZr_u]="HIP HIP HIE HIE" )
for v in ${*:-DP_u DZ_u DZr_u}; do
  d=$H/build_s68_$v
  [ -e $d/Prod.rst7 ] && { echo "$d already built"; continue; }
  mkdir -p $d
  for f in refined.pdb tleap_stub.in netfrc0_stub.in omegafix_stub.in NH4.cif NH4.frcmod NH4.mol2 NH4.pdb anion.pdb \
           cation.pdb HIS.pdb HIS_settings_asu.txt restraint_suffix.in Invert.in refme.mtz reference.mtz ACY.cif \
           ACY.frcmod ACY.mol2 ACY.pdb xtal_properties.sourceme salt068_amberme.pdb amberme.pdb; do
    [ -e $s/$f ] && cp -p $s/$f $d/
  done
  ln -sf ../compute_settings.sourceme $d/compute_settings.sourceme
  if ! grep -q '^CHIP = copy HIP' $d/tleap_stub.in; then
    awk '/^x = loadpdb/ && !done{
      print "# CHIP: the same His64 amide on HIP (ND1-H and NE2-H, His+), for protonation.txt \"HIP A64\" (tleap maps a"
      print "# chain-final HIP to CHIP).  Internal ff19SB HIP + the NHE cap atoms and charges; total charge +1."
      print "CHIP = copy HIP"; print "set CHIP.1.O name \"OXT\""
      print "hipN = createAtom O N -0.4630"; print "set hipN element N"; print "set hipN position { 6.2522 3.7981 -0.0000 }"
      print "add CHIP.1 hipN"; print "bond CHIP.1.C hipN"
      print "hipH1 = createAtom HN1 H 0.2315"; print "set hipH1 element H"; print "set hipH1 position { 7.2583 3.7092 -0.0000 }"
      print "add CHIP.1 hipH1"; print "bond hipN hipH1"
      print "hipH2 = createAtom HN2 H 0.2315"; print "set hipH2 element H"; print "set hipH2 position { 5.8262 4.7138 -0.0000 }"
      print "add CHIP.1 hipH2"; print "bond hipN hipH2"
      print "set CHIP tail null"; print "set CHIP.1 connect1 null"; print "set CHIP.1 name \"HIP\""; done=1}
      {print}' $d/tleap_stub.in > $d/tleap_stub.in.new && mv $d/tleap_stub.in.new $d/tleap_stub.in
  fi
  set -- ${P64[$v]}
  t() { [ $1 = HIE ] && echo "" || echo $1; }    # HIE64 blank: tleap default -> the stub's CHIE amide
  printf "HID A54\n%s A64\nHID A118\n%s A128\nHID A182\n%s A192\nHID A246\n%s A256\n" "$(t $1)" "$(t $2)" "$(t $3)" "$(t $4)" \
    | sed 's/^ *A/ A/' > $d/protonation.txt
  echo "s68_$v: $(tr '\n' ' ' < $d/protonation.txt)| CHIP in stub: $(grep -c '^CHIP = copy HIP' $d/tleap_stub.in)"
done
