#!/bin/bash
# New His tests (2026-11-30; user: "get some new His protonation tests going").  Same-salt convention (_u) as
# setup_s68_samesalt.sh: build_s68_DD's amberme.pdb (11 NH4 / 19 ACY; alt-B Cys12/Cys63 in copies 3+4), extra charge
# left to PME's neutralizing background.
# Partial His54+ with the MD-preferred HIE64 (pH 6.8: about a third of a pKa-6.5 His is His+; X-ray: His54 HD1 firm,
# HE2 partial).  QD_u / MD_u did this with HID64 only:
#   QE_u   HIP54 in copy 1 (alt A) only, HID54 in 2-4, HIE64                 net +1
#   ME_u   HIP54 in copies 1+3 (one alt A, one alt B), HID54 2+4, HIE64     net +2
# NH4+ on the His64 NE2 side.  X-ray says HID64 (HD1 present, HE2 absent); MD prefers HIE64.  His64 NE2 sits 3.03 A
# from crystal water HOH27 (148/269/390 in copies 2-4).  An NH4+ there can donate to an unprotonated NE2, i.e. it
# favours HID64, the X-ray state.  (DE_n/DD_n put NH4+ on the ND1 side, HOH51, which favours HIE64.)
#   DD_n27   HID54, HID64, NH4+ at HOH27                                      net 0
#   DE_n27   HID54, HIE64, NH4+ at HOH27 (control: NH4+ facing NE2-H)         net 0
# The 4 NH4+ farthest from protein are moved to the sites, so the salt is unchanged.
# usage: setup_s68_his1130.sh [arms]   (then launch_s68_controls.sh QE_u:build_s68_QE_u ...)
# settings (environment variables; see compute_settings.sourceme.template):
export AMBER_WORK=${AMBER_WORK:-$PWD}
export AMBER_PYTHON=${AMBER_PYTHON:-python3}
set -e
H=$AMBER_WORK/1aho_hurry_test; s=$H/build_s68_DD
P=$AMBER_PYTHON
declare -A P54=( [QE_u]="HIP HID HID HID" [ME_u]="HIP HID HIP HID" [DD_n27]="HID HID HID HID" [DE_n27]="HID HID HID HID" )
declare -A P64=( [QE_u]=HIE [ME_u]=HIE [DD_n27]=HID [DE_n27]=HIE )
for v in ${*:-QE_u ME_u DD_n27 DE_n27}; do
  d=$H/build_s68_$v
  [ -e $d/Prod.rst7 ] && { echo "$d already built"; continue; }
  mkdir -p $d
  for f in refined.pdb tleap_stub.in netfrc0_stub.in omegafix_stub.in NH4.cif NH4.frcmod NH4.mol2 NH4.pdb anion.pdb \
           cation.pdb HIS.pdb HIS_settings_asu.txt restraint_suffix.in Invert.in refme.mtz reference.mtz ACY.cif \
           ACY.frcmod ACY.mol2 ACY.pdb xtal_properties.sourceme salt068_amberme.pdb amberme.pdb; do
    [ -e $s/$f ] && cp -p $s/$f $d/
  done
  ln -sf ../compute_settings.sourceme $d/compute_settings.sourceme
  set -- ${P54[$v]}
  h=${P64[$v]}; [ $h = HIE ] && h=""      # HIE64 blank: tleap default -> the stub's CHIE amide
  printf "%s A54\n%s A64\n%s A118\n%s A128\n%s A182\n%s A192\n%s A246\n%s A256\n" $1 "$h" $2 "$h" $3 "$h" $4 "$h" \
    | sed 's/^ *A/ A/' > $d/protonation.txt
  if [[ $v == *_n27 ]]; then
    $P - $d/amberme.pdb << 'PYEOF'
import sys, numpy as np
f = sys.argv[1]
L = open(f).read().split('\n')
cell = np.array([float(x) for x in [l for l in L if l.startswith('CRYST1')][0][6:33].split()])
isat = lambda l: l.startswith(('ATOM', 'HETATM'))
xyz = lambda l: np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
def mind(p, q):
    dd = q - p; dd -= cell * np.round(dd / cell); return np.sqrt((dd ** 2).sum(1)).min()
atoms = [l for l in L if isat(l)]
prot = np.array([xyz(l) for l in atoms if l[17:20] not in ('HOH', 'WAT', 'ACY', 'NH4') and l[76:78].strip() != 'H'])
sites = {}
for k, r in enumerate((27, 148, 269, 390)):
    w = [l for l in atoms if l[17:20] == 'HOH' and int(l[22:26]) == r and l[12:16] == ' O  ']
    assert len(w) == 1, r
    ne2 = xyz([l for l in atoms if int(l[22:26]) == 64 + 64 * k and l[12:16] == ' NE2'][0])
    x = xyz(w[0]); dn = mind(x, ne2[None])
    assert abs(dn - 3.03) < 0.1, (r, dn)
    sites[r] = (x, w[0][60:66])
nh4 = sorted({int(l[22:26]) for l in atoms if l[17:20] == 'NH4'},
             key=lambda r: -mind(xyz([l for l in atoms if l[17:20] == 'NH4' and int(l[22:26]) == r and l[12:16] == ' N  '][0]), prot))
move = dict(zip(nh4[:4], sites))
out = []
for l in L:
    if isat(l) and l[17:20] == 'HOH' and int(l[22:26]) in sites:
        continue
    if isat(l) and l[17:20] == 'NH4' and int(l[22:26]) in move:
        r = int(l[22:26]); n = xyz([m for m in atoms if m[17:20] == 'NH4' and int(m[22:26]) == r and m[12:16] == ' N  '][0])
        x, b = sites[move[r]]
        l = l[:30] + '%8.3f%8.3f%8.3f' % tuple(xyz(l) - n + x) + '  1.00' + b + l[66:]
    out.append(l)
open(f, 'w').write('\n'.join(out))
for r, w in move.items():
    print('  NH4 %d -> HOH %d site (B %s)' % (r, w, sites[w][1].strip()))
PYEOF
  fi
  echo "s68_$v: $(tr '\n' ' ' < $d/protonation.txt)| NH4 $(awk '/^ATOM|^HETAT/ && substr($0,18,3)=="NH4" && substr($0,13,4)==" N  "' $d/amberme.pdb | wc -l) ACY $(awk '/^ATOM|^HETAT/ && substr($0,18,3)=="ACY" && substr($0,13,4)==" C  "' $d/amberme.pdb | wc -l) HOH $(grep -c -E ' (HOH|WAT) ' $d/amberme.pdb)"
done
