#! /bin/tcsh -f
# 1aho_supercell_example_runme.com
# A large 1aho supercell (default 4x4x6: 96 unit cells, 384 copies, about 650,000 atoms) built and run with the
# bespoke_amber_restraints tools, holding the restraint weights that optimize_weights_runme.com converged for the
# single unit cell, for MD of a crystal big enough for diffuse scattering.
#
#   Part 1  Sections 1-9 of 1aho_example_runme.com in hurry mode at this super_mult: data, salt force fields, the
#           supercell model (super_refine1/thisone.pdb) and its reference points (centroids/).  Hurry, because the
#           converged single-cell runs (the s68 series) were built from the hurry template, and Section 9's
#           phenix supercell refinement is out of reach at 384 copies.
#   Part 2  amber1 (as the example's Section 10, with three differences):
#           - every copy gets its own Cys12/Cys63 disulfide conformer (the deposit's alt A or alt B) and His54 and
#             His64 states, at random with set fractions (no pattern between neighbours was seen in the single-cell
#             runs: a copy's strain depends on its own states only);
#           - the His64 C-terminal amide (CHIE/CHID) comes from the seed run's tleap stub;
#           - the restraints carry the seed run's converged weights: each supercell reference point takes the
#             weight of the seed restraint on the same atom at the same position modulo the unit cell (a copy whose
#             disulfide conformer differs from the seed copy at its position takes the seed's mean weight for that
#             atom in that conformer).  The seed's water restraints that its repick moved off the deposit sites
#             (13 per 1aho cell, up to 1 A) move the nearest model water and its reference point with them, so
#             every seed restraint but the salt's lands in every cell.
#           Salt and waters come from add_salt_runme.com (0.68 M NH4 acetate plus counter-ions for the net charge),
#           and leap2amber.com builds and equilibrates.  At this size pmemd's long-range vdW correction would
#           overflow; leap2amber.com splits the crowded LJ types (split_ljtypes.com, see PRESSURE.md).
#   Part 3  prod1: optimize_weights_runme.com seeded from amber1 with the weights and B held (run_local.csh's
#           "fixed" variant: max_mult=1, weight_scaledown=1, weight_negscaledown=1, no release or repick, every atom
#           rendered at B 5) and the s68 runs' water handling (hydration by pressure), until maxitr or ./exit.
#
# Usage: in a fresh working directory with bespoke_amber_restraints (and starter_kit) linked as for
#   1aho_example_runme.com, and the site's compute_settings.sourceme:
#     ln -s /path/to/bespoke_amber_restraints .
#     ln -s bespoke_amber_restraints/1aho_starter_kit starter_kit
#     bespoke_amber_restraints/1aho_supercell_example_runme.com [key=value ...] |& tee super.log
#   Each part skips when its output exists, so a killed run resumes by running the same command.
#   One iteration (0.5 ns plus maps) takes about an hour on one TITAN V at 4x4x6.

#==============================================================================
# Settings (any of them on the command line as key=value)
#==============================================================================
set pdbid      = 1aho
set super_mult = 4,4,6
set salt       = ( NH4 ACY )
set salt_conc  = 0.68
# the converged single-cell weights: an optimize_weights run directory and the iteration to take them from
# (e.g. the last optN directory of a finished 1aho_example_runme.com).  No default: give seed_run=<dir> on the
# command line, or "set seed_run = <dir>" in compute_settings.sourceme.
set seed_run   = ""
set seed_itr   = 200
# copies of the seed cell (1-4) that carry the deposit's alt-B disulfide (the s68 builds graft it into 3 and 4)
set seed_altB  = "3 4"
# per-copy states: fractions of all copies (exact counts, independent shuffles, fixed seed)
set frac_altB  = 0.45     # Cys12/Cys63 alt B (deposit occupancy 0.45); the rest alt A
set frac_HIE64 = 0.50     # His64 HIE (MD prefers it); the rest HID (X-ray prefers it)
set frac_HIP54 = 0.25     # His54 His+ (pH 6.8, mostly HID); the rest HID
set mix_seed   = 20261130
# charge of one copy with the His64 amide and neutral His (each His+ adds 1)
set copy_charge = 2
# production
set prod_ns    = 0.5
set maxitr     = 2000

# site settings first, so that key=value on the command line overrides them
if (-e compute_settings.sourceme) source compute_settings.sourceme

foreach Arg ( $* )
  set assign = `echo $Arg | awk '{print ( /=/ )}'`
  set Key = `echo $Arg | awk -F "=" '{print $1}'`
  set Val = `echo $Arg | awk '{print substr($0,index($0,"=")+1)}'`
  if( $assign ) then
    set test = `set | awk -F "\t" '{print $1}' | egrep "^${Key}"'$' | wc -l`
    if ( $test ) then
      set $Key = "$Val"
      echo "$Key = $Val"
    else
      echo "WARNING: unknown setting $Key"
    endif
  endif
end

set pwd  = `pwd`
set pdir = ${pwd}/bespoke_amber_restraints
set t    = tempfile
set path = ( $pdir $path )
if (! -d $pdir) then
  set BAD = "no bespoke_amber_restraints here: ln -s <repo> bespoke_amber_restraints"
  goto exit
endif
if (! $?AMBERHOME && -e /programs/amber22/amber.csh) then
  set _here = $cwd
  cd /programs/amber22 && source amber.csh
  cd $_here
endif
if (! $?AMBERHOME) then
  set BAD = "AMBERHOME is not set: source your Amber's amber.csh, or set it up in compute_settings.sourceme"
  goto exit
endif
if ("$seed_run" == "") then
  set BAD = "no seed_run: give seed_run=<optimize_weights run directory> (e.g. the last optN of 1aho_example_runme.com)"
  goto exit
endif
foreach f ( restraints_for_${seed_itr}.pdb tleap_stub.in NH4.mol2 NH4.frcmod ACY.mol2 ACY.frcmod )
  if (! -e ${seed_run}/$f) then
    set BAD = "seed run $seed_run has no $f"
    goto exit
  endif
end


#==============================================================================
# PART 1 - Sections 1-9 of the 1aho example at this super_mult (hurry)
#==============================================================================
if (-e super_refine1/thisone.pdb && -e centroids/centroids_in_density.pdb) then
  echo "=== Part 1: supercell model and reference points already made, skipping ==="
else
  echo "=== Part 1: 1aho_example_runme.com Sections 1-9, hurry, super_mult=$super_mult (details: part1.log) ==="
  tcsh -f ${pdir}/1aho_example_runme.com hurry super_mult=$super_mult stop_after=9 >&! part1.log
  if ( $status || ! -e super_refine1/thisone.pdb ) then
    tail -n 5 part1.log
    set BAD = "1aho_example_runme.com Sections 1-9 failed (part1.log)"
    goto exit
  endif
endif
source xtal_properties.sourceme


#==============================================================================
# PART 2 - amber1: per-copy states, salt and water, converged weights, leap2amber
#==============================================================================
if (-e amber1/Prod.rst7) then
  echo "=== Part 2: amber1 already built, skipping ==="
  goto part2done
endif
echo "=== Part 2: amber1 ==="
mkdir -p amber1
if (-e compute_settings.sourceme) ln -sf ../compute_settings.sourceme amber1/
cd amber1
# salt force fields and tleap stub (with the His64 amide) exactly as the seed run used them
foreach f ( NH4.mol2 NH4.frcmod ACY.mol2 ACY.frcmod tleap_stub.in )
  cp ${seed_run}/$f .
end
foreach lig ( $salt )
  foreach ext ( cif pdb )
    if (-e ../ligands/${lig}.${ext}) cp ../ligands/${lig}.${ext} .
  end
end
ln -sf ../refme.mtz .
cp ../super_refine1/thisone.pdb refined.pdb
set CELL = `awk '/^CRYST1/{print $2,$3,$4,$5,$6,$7}' refined.pdb`

# reference points in the model's chain scheme (Section 10's consolidation; the fulllength template keeps altlocs)
if (! -e refpoints_consolidated.pdb) then
  echo "  consolidating the reference points to the model's chain scheme (reorg_refpoints.log)..."
  reorganize_pdb_runme.com ../centroids/centroids_in_density.pdb refpdb=../centroids/fulllength_super.pdb \
    outfile=refpoints_consolidated.pdb phenix_bumpcheck=0 declash=0 debug=0 >&! reorg_refpoints.log
  if (! -e refpoints_consolidated.pdb) then
    set BAD = "reference-point consolidation failed (amber1/reorg_refpoints.log)"
    goto exit
  endif
endif

# --- per-copy states.  A copy = a His54 in the model; its Cys12, Cys63 and His64 are 42 before, 9 and 10 after.
echo "  per-copy states: alt B $frac_altB, HIE64 $frac_HIE64, His+54 $frac_HIP54 (seed $mix_seed)"
echo $modulo $frac_altB $frac_HIE64 $frac_HIP54 $mix_seed |\
cat - refined.pdb |\
awk 'NR==1{mod=$1;f[1]=$2;f[2]=$3;f[3]=$4;seed=$5;next}\
  /^ATOM|^HETAT/ && substr($0,13,4)==" CA " && substr($0,18,3)~/^HI/ && (substr($0,23,4)+0)%mod==54{\
    ++n;ch[n]=substr($0,22,1);r54[n]=substr($0,23,4)+0}\
  END{for(k=1;k<=3;++k){srand(seed+k-1);for(i=1;i<=n;++i)o[i]=i;\
        for(i=n;i>1;--i){j=int(rand()*i)+1;x=o[i];o[i]=o[j];o[j]=x}\
        m=int(f[k]*n+0.5);for(i=1;i<=n;++i)on[k,o[i]]=(i<=m)}\
      for(i=1;i<=n;++i)printf("%d %s %d %s %s %s\n",i,ch[i],r54[i],(on[1,i]?"B":"A"),(on[3,i]?"HIP":"HID"),(on[2,i]?"HIE":"HID"))}' |\
cat >! copy_states.txt
set ncopies = `cat copy_states.txt | wc -l`
set nB   = `awk '$4=="B"' copy_states.txt | wc -l`
set nHIP = `awk '$5=="HIP"' copy_states.txt | wc -l`
set nHIE = `awk '$6=="HIE"' copy_states.txt | wc -l`
echo "  $ncopies copies: $nB alt B, $nHIP His+54, $nHIE HIE64 (copy_states.txt: copy chain His54 disulfide His54 His64)"
set expect = `echo $nsymops $super_mult | awk '{gsub(/[,x]/," "); print $1*$2*$3*$4}'`
if ( $ncopies != $expect ) then
  set BAD = "found $ncopies copies (His54 CA atoms) in refined.pdb, expected $expect"
  goto exit
endif
awk '{printf("%s %s%d\n%s %s%d\n",$5,$2,$3,$6,$2,$3+10)}' copy_states.txt >! protonation.txt

# disulfide conformers: alt-B copies take the alt-B reference-point coordinates of Cys12 and Cys63
awk 'FILENAME==ARGV[1]{if($4=="B"){b[$2" "($3-42)]=1;b[$2" "($3+9)]=1};next}\
  FILENAME==ARGV[2]{if(/^ATOM|^HETAT/ && substr($0,17,1)=="B" && substr($0,18,3)=="CYS"){\
     k=substr($0,22,1)" "(substr($0,23,4)+0); if(k in b) xyz[k" "substr($0,13,4)]=substr($0,31,24)}; next}\
  /^ATOM|^HETAT/ && substr($0,18,3)=="CYS"{k=substr($0,22,1)" "(substr($0,23,4)+0);\
     if(k in b){if((k" "substr($0,13,4)) in xyz){$0=substr($0,1,30) xyz[k" "substr($0,13,4)] substr($0,55);++n}else ++miss}}\
  {print}\
  END{print n" atoms moved to alt B, "miss+0" kept at alt A for want of an alt-B reference point" > "/dev/stderr"}' \
  copy_states.txt refpoints_consolidated.pdb refined.pdb >! mixed.pdb

# --- restraint weights from the seed run.  A reference point takes the weight of the seed restraint on the same atom
# at the same place modulo the unit cell: the nearest within 0.05 A, where the partner name of a symmetric group
# (OD1/OD2, OE1/OE2, NH1/NH2, ring CD1/CD2, CE1/CE2) also counts, because MD swaps them.  The seed run repicked some of
# its water restraints off the deposit sites (by up to 1 A): each of those takes the nearest water reference point in
# every cell, and the reference point and its model water move to the seed site.  A copy whose disulfide conformer
# differs from the seed copy at its place takes the seed mean for that atom in that conformer.  Salt restraints can't
# carry over (add_salt places the salt at random).
echo "  restraint weights from ${seed_run}/restraints_for_${seed_itr}.pdb"
rm -f water_moves.txt
awk -v a=$smallCELL[1] -v b=$smallCELL[2] -v c=$smallCELL[3] -v mod=$modulo -v sbl="$seed_altB" -v moves=water_moves.txt \
  'BEGIN{n=split(sbl,q," ");for(i=1;i<=n;++i)sb[q[i]]=1;\
     na=int(a);nb=int(b);nc=int(c);ga=a/na;gb=b/nb;gc=c/nc;\
     n=split("ASP:OD1:OD2 GLU:OE1:OE2 ARG:NH1:NH2 PHE:CD1:CD2 PHE:CE1:CE2 TYR:CD1:CD2 TYR:CE1:CE2",p," ");\
     for(i=1;i<=n;++i){split(p[i],e,":");sym[e[1]" "e[2]]=e[3];sym[e[1]" "e[3]]=e[2]}}\
  function wrap(v,L){v-=L*int(v/L);if(v<0)v+=L;if(v>=L)v-=L;return v}\
  function mi(d,L){d-=L*int(d/L);if(d>L/2)d-=L;if(d<-L/2)d+=L;return d}\
  function fl(v){return (v<0 && v!=int(v))?int(v)-1:int(v)}\
  function nm(l,  x){x=substr(l,13,4);gsub(/ /,"",x);return x}\
  FILENAME==ARGV[1]{if(! /^ATOM|^HETAT/)next;++ns;\
     sn[ns]=nm($0);sr[ns]=substr($0,18,3);sw[ns]=substr($0,61,6)+0;\
     sx[ns]=wrap(substr($0,31,8)+0,a);sy[ns]=wrap(substr($0,39,8)+0,b);sz[ns]=wrap(substr($0,47,8)+0,c);\
     bk=(int(sx[ns]/ga)%na)" "(int(sy[ns]/gb)%nb)" "(int(sz[ns]/gc)%nc);bl[bk]=bl[bk]" "ns;\
     r=substr($0,23,4)+0;cp=int((r-1)/mod)+1;rr=(r-1)%mod+1;\
     if(sr[ns]=="CYS" && (rr==12||rr==63)){cf=(cp in sb)?"B":"A";m=rr" "sn[ns]" "cf;cs[m]+=sw[ns];cn[m]++};next}\
  FILENAME==ARGV[2]{alt[$2" "($3-42)]=$4;alt[$2" "($3+9)]=$4;next}\
  /^CRYST/{print;next}\
  ! /^ATOM|^HETAT/{next}\
  {++nl;line[nl]=$0;x=substr($0,31,8)+0;y=substr($0,39,8)+0;z=substr($0,47,8)+0;\
   wx=wrap(x,a);wy=wrap(y,b);wz=wrap(z,c);n0=nm($0);r0=substr($0,18,3);hoh=(r0=="HOH"||r0=="WAT");\
   ix=int(wx/ga);iy=int(wy/gb);iz=int(wz/gc);best=0;bd=(hoh?1.0:0.05);\
   for(i=-1;i<=1;++i)for(j=-1;j<=1;++j)for(k=-1;k<=1;++k){\
     bk=((ix+i+na)%na)" "((iy+j+nb)%nb)" "((iz+k+nc)%nc);if(!(bk in bl))continue;\
     nn=split(bl[bk],cand," ");for(h=1;h<=nn;++h){s=cand[h];\
       if(sr[s]!=r0 && !(hoh && (sr[s]=="HOH"||sr[s]=="WAT")))continue;\
       if(sn[s]!=n0 && sn[s]!=sym[r0" "n0])continue;\
       dx=mi(sx[s]-wx,a);dy=mi(sy[s]-wy,b);dz=mi(sz[s]-wz,c);d=sqrt(dx*dx+dy*dy+dz*dz);\
       if(d<bd){bd=d;best=s;bx=dx;by=dy;bz=dz}}}\
   if(best){mt[nl]=best;md[nl]=bd;nx[nl]=x+bx;ny[nl]=y+by;nz[nl]=z+bz;\
     key=best" "fl(nx[nl]/a)" "fl(ny[nl]/b)" "fl(nz[nl]/c);mk[nl]=key;\
     if(!(key in own) || bd<md[own[key]])own[key]=nl}}\
  END{for(i=1;i<=nl;++i){l=line[i];\
     if(mt[i] && own[mk[i]]==i){s=mt[i];\
       if(md[i]>0.01 && substr(l,18,3)~/HOH|WAT/){new=sprintf("%8.3f%8.3f%8.3f",nx[i],ny[i],nz[i]);\
         print substr(l,31,24) new > moves;l=substr(l,1,30) new substr(l,55);++mv}\
       printf("%s%6.2f%s\n",substr(l,1,60),sw[s],substr(l,67));++hit;continue}\
     rr=(substr(l,23,4)+0-1)%mod+1;ch=substr(l,22,1)" "(substr(l,23,4)+0);L=substr(l,17,1);m=rr" "nm(l)" "L;\
     if(substr(l,18,3)=="CYS" && (rr==12||rr==63) && L~/[AB]/ && L==alt[ch] && cn[m]){\
       printf("%s%6.2f%s\n",substr(l,1,60),cs[m]/cn[m],substr(l,67));++fb;continue}\
     ++miss}\
   print hit+0" reference points take a seed weight by position ("mv+0" waters moved to the seed site), "fb+0" (switched disulfide conformers) the seed mean, "miss+0" none (left out)" > "/dev/stderr"}' \
  ${seed_run}/restraints_for_${seed_itr}.pdb copy_states.txt refpoints_consolidated.pdb |\
cat >! weighted_refpoints.pdb
if (-s water_moves.txt) then
  awk 'FILENAME==ARGV[1]{mv[substr($0,1,24)]=substr($0,25,24);next}\
    /^ATOM|^HETAT/ && substr($0,18,3)~/HOH|WAT/ && (substr($0,31,24) in mv){$0=substr($0,1,30) mv[substr($0,31,24)] substr($0,55);++n}\
    {print}\
    END{print n+0" model waters moved to the seed water sites" > "/dev/stderr"}' water_moves.txt mixed.pdb >! ${t}mixed.pdb
  mv ${t}mixed.pdb mixed.pdb
endif

centroids_nearby_runme.com mixed.pdb reffile=weighted_refpoints.pdb \
  softener=2 weight=Bfac maxdist=1 hohscale=1 \
  outfile=restraints_for_0.pdb debug=0 >&! c2r_0.log
if (! -e restraints_for_0.pdb) then
  tail -n 5 c2r_0.log
  set BAD = "centroids_nearby failed (amber1/c2r_0.log)"
  goto exit
endif
cp restraints_for_0.pdb current_restraints.pdb
cp restraints_for_0.pdb initial_restraints.pdb
egrep "^ATOM|^HETAT" restraints_for_0.pdb | awk '{w=substr($0,61,6)*0.01;n++;s+=w;if(w>=0.1)k++} END{printf("  %d restraints, mean k %.3f, %d with k >= 0.1 (reach the MD)\n",n,s/n,k)}'

# --- salt and water: 0.68 M NH4 acetate plus counter-ions for the net charge (the example's Section 10)
foreach ion ( $salt )
  set icharge = `awk '/TRIPOS.ATOM/,/TRIPOS.BOND/{sum+=$NF} END{printf("%.1g",sum)}' ${ion}.mol2`
  set ispos = `echo $icharge | awk '{print ($1 > 0)}'`
  if ($ispos) then
    set cation = "$ion"
    ln -sf ${ion}.pdb cation.pdb
  else
    set anion = "$ion"
    ln -sf ${ion}.pdb anion.pdb
  endif
end
set charge = `echo $ncopies $copy_charge $nHIP | awk '{print $1*$2+$3}'`
echo "  supercell charge $charge ($ncopies copies x $copy_charge + $nHIP His+); adding salt and waters (add_salt.log)..."
add_salt_runme.com mixed.pdb conc=$salt_conc RIP=4 RIW=3 charge=$charge anion=$anion cation=$cation >&! add_salt.log
if (! -e salty.pdb) then
  set BAD = "add_salt_runme.com made no salty.pdb (amber1/add_salt.log)"
  goto exit
endif
grep "new charge should be" add_salt.log
echo "  reorganizing (reorganize_final.log)..."
reorganize_pdb_runme.com salty.pdb ignore_zero=0 refpdb=mixed.pdb \
  outfile=reorganized.pdb phenix_bumpcheck=0 declash=1 >&! reorganize_final.log
if (! -e reorganized.pdb) then
  set BAD = "reorganize_pdb_runme.com failed (amber1/reorganize_final.log)"
  goto exit
endif
filter_pdb.awk -v skip=water reorganized.pdb | egrep -v "^END" >! amberme.pdb
filter_pdb.awk -v skip=H -v only=water,atoms reorganized.pdb >> amberme.pdb

# padding waters (the example's Section 10): the void volume to 150% of water capacity
egrep -v HOH amberme.pdb >! dry.pdb
echo | rwcontents xyzin dry.pdb >! ${t}rwcontents.log
set waterslots = `awk '/Cell volume/{V=$NF;n=55*6.022e23/1e27*V} /% of cell without atoms/{print int(n*$NF/100),int(n)}' ${t}rwcontents.log`
set gotwater = `grep "O   HOH" amberme.pdb | wc -l`
set padwater = `echo $waterslots $gotwater | awk '{v=$1*1.5;t=$2-$3;print 0+sprintf("%.2g",(v>t?v:t))}'`
echo "  room for $waterslots[1] waters, $gotwater placed, padwater = $padwater"

# tleap stub: the seed's, with this cell
awk -v cell="$CELL[1] $CELL[2] $CELL[3]" '/^set x box/{split(cell,c," ");printf("set x box { %s %s %s }\n",c[1],c[2],c[3]);next} {print}' \
  tleap_stub.in >! ${t}stub.in
mv ${t}stub.in tleap_stub.in

# the seed's build options (amide/build_s68.csh).  No declash_waters, unlike hurry mode in the example: the seed was
# built without it, and here it dropped 40 waters per cell (2 of them restrained at k = 3.4 and 6.0) for contacts that
# are all hydrogen overlaps (>= 0.7 A; tleap's waters all face one way), mostly between partial-occupancy water pairs.
# Cool clears those, and the tleap-rebuilt Lys30/Lys50 side chains landing on salt ions (down to 0.18 A), by itself.
echo "  leap2amber: tleap, then Cool, Heat, Equi, EquiMin, Prod (leap2amber_0.log)..."
leap2amber.com amberme.pdb stages=Cool,Heat,Equi,EquiMin,Prod leaprc=leaprc.protein.ff19SB \
  protons=protonation.txt watertype=opc flexwater=0 \
  refpoints=initial_restraints.pdb restraint_mult=1 \
  pdbscale=0.01 gamma_ln=1.0 barostat=1 \
  leapfile=tleap_stub.in padwater=$padwater \
  cool_ns=0.001 heat_ns=0.5 equi_ns=0.5 prod_ns=0.5 \
  cool_slowdown=5 heat_slowdown=1 equi_slowdown=1 \
  restrain_omega=0 omega_weight=0 chiral_weight=0 \
  debug=0 >&! leap2amber_0.log
egrep -h "split_ljtypes|parmstrip:|net charge" leap2amber_0.log
if (! -e Prod.rst7) then
  tail -n 8 leap2amber_0.log
  set BAD = "leap2amber.com did not produce Prod.rst7 (amber1/leap2amber_0.log)"
  goto exit
endif
if (! -e reference.mtz) ln -sf ../centroids/reference0.mtz reference.mtz
cd ..
if (! -e template_dir) ln -sf amber1 template_dir
part2done:

# starting pressure_scale (waters per bar), as the example works it out after Section 10
if (! -s pressure_scale.txt) then
  echo $smallCELL $super_mult |\
  awk '{gsub(/[,x]/," ");print}' |\
  cat - amber1/xtal.prmtop |\
  awk 'NR==1{d=atan2(0,-1)/180;m=$7*$8*$9;ca=cos($4*d);cb=cos($5*d);cg=cos($6*d);\
         V=m*$1*$2*$3*sqrt(1-ca*ca-cb*cb-cg*cg+2*ca*cb*cg);next}\
       /^%FLAG/{f=$2;getline;next}\
       f=="MASS"{for(i=1;i<=NF;++i)mass[++na]=$i}\
       f=="RESIDUE_LABEL"{for(i=1;i<=length($0);i+=4){r=substr($0,i,4);gsub(/ /,"",r);if(r!="")lab[++nr]=r}}\
       f=="RESIDUE_POINTER"{for(i=1;i<=NF;++i)ptr[++np]=$i}\
       END{ptr[nr+1]=na+1;for(r=1;r<=nr;++r)if(lab[r]!="WAT"&&lab[r]!="HOH")for(i=ptr[r];i<ptr[r+1];++i)M+=mass[i];\
           n=(V-1.212*M)/29.9;printf("%.4g %d %.0f %.0f\n",4.5e-5*n,n,V,M)}' >! pressure_scale.txt
endif
set pscale = `awk '{print $1}' pressure_scale.txt`


#==============================================================================
# PART 3 - prod1: optimize_weights with the weights and B held
#==============================================================================
mkdir -p prod1
if (-e compute_settings.sourceme) ln -sf ../compute_settings.sourceme prod1/
cd prod1
if (! -e amber_0.rst7) then
  echo "=== Part 3: seeding prod1 from amber1/Prod ==="
  cp ${pdir}/optimize_weights_runme.com .
  cp ../amber1/restraints_for_0.pdb current_restraints.pdb
  cp current_restraints.pdb restraints_for_0.pdb
  cp ../amber1/Prod.rst7 amber_0.rst7
  cp ../amber1/Prod.in  amber_0.in
  cp ../amber1/Prod.out amber_0.out
  cp ../amber1/Prod.out barometer_0.out
  if (-e ../amber1/leap2amber_0.log) cp ../amber1/leap2amber_0.log .
  ln -sf ../amber1/Prod.nc amber_0.nc
  cp ../centroids/centroids_in_density.pdb all_possible_refpoints.pdb
  foreach f ( xtal.prmtop padded.parm7 orignames.pdb chir_omega0.rst tleap_stub.in protonation.txt amberme.pdb \
              NH4.mol2 NH4.frcmod ACY.mol2 ACY.frcmod )
    if (-e ../amber1/$f) cp ../amber1/$f .
  end
  cp chir_omega0.rst chir_omega.rst
  cp ../xtal_properties.sourceme .
endif
rm -f exit
echo "=== Part 3: prod1, weights and B held, $prod_ns ns per iteration to itr $maxitr (prod1/runme.log; touch prod1/exit to stop) ==="
# the s68 runs' options (run_local.csh) with its "fixed" variant
./optimize_weights_runme.com prod_ns=$prod_ns weight_power=1 \
   teleport_waters=1 hydrate_itr=1 add_radius=2.1 \
   pressure_avglast=auto pressure_scale=${pscale},auto void_scale=0 \
   min_lig_weight=0 cutoff_weight=0.1 allatom_weight=0 randel_itr=0 \
   min_align_weight=0 align_target=centroids align_nstlim=250000 \
   halfrho_neg=auto halfrho_pos=auto \
   max_mult=1 Bfac_maxmod=0 release_itr=0 repick_itr=0 weight_scaledown=1 weight_negscaledown=1 \
   align_altloc_maxB=1 Bfac_file=none render_B=5 render_B_adjust=0 Badjust_itr=0 thrubond_avg_B=0 \
   maxitr=$maxitr >>& runme.log
cd ..

set allok
exit:
if ( $?BAD ) then
  echo "ERROR: $BAD"
  exit 9
endif
exit 0
